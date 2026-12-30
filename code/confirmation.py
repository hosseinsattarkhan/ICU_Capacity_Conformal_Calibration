"""Table 'Confirmation': synthetic cell (cap 0.5%, heterogeneous regions), 40 replications per sample size.

The comparator set includes network SAA plus one constant buffer tuned on the same N days as the radius.

Usage: python confirmation.py <10|20|45>    then    python confirmation.py report
"""
import sys
import numpy as np, pandas as pd
from allocation import TAIL, required_pool
from network import B, H, solve, unmet

LEVELS = np.array([.2, .35, .5, .6, .7, .8, .85, .9, .93, .96, .98, .995])
S_GRID = np.arange(0, 3000.1, 4.0)
TUNE = [0.1, 0.25, 0.5, 1.0]
R, M, ALPHA, TAU, REPS = 30, 6, 0.005, 0.005, 40
GROUPS = [np.arange(i, i + M) for i in range(0, R, M)]

def run(N, seed):
    rng = np.random.default_rng(seed)
    f = rng.uniform(100, 400, R); s = f * rng.uniform(.04, .12, R); e = f.copy()
    shape = np.where(np.arange(R) % 2, 1.0, 50.0); mult = np.exp(rng.normal(0, 0.4, R))

    def noise(n):
        common = np.repeat((rng.gamma(4, 1, (n, R // M)) - 4) / 2, M, 1)
        return mult * (0.6 * common + 0.8 * (rng.gamma(shape, 1, (n, R)) - shape) / np.sqrt(shape))

    kap = np.array([TAU * e[g].sum() for g in GROUPS])
    xi = noise(N)
    demand = lambda n: np.maximum(f + s * noise(n), 0)
    val, test = demand(N), demand(1500)
    pooled = np.quantile(xi, (xi.argsort(0).argsort(0) + 0.5) / N)

    def pool_needed(y, days):
        y = np.maximum.accumulate(np.maximum(y, e), axis=0)
        y = np.vstack([e, y, y[-1] + TAIL[:, None] * s])
        total = (y - e).sum(1)
        grid = np.stack([np.interp(S_GRID, total, y[:, j]) for j in range(R)], 1)
        out = required_pool(np.stack([unmet(grid, d, kap, GROUPS) for d in days]), S_GRID, ALPHA)
        return S_GRID[-1] if np.isnan(out) else out

    nu = LEVELS * (B + H) - B
    kk = (B - H) / (2 * np.sqrt(B * H - nu * (B - H)))

    def network(sample, rho):
        Q = np.quantile(sample, LEVELS, axis=0)
        y = np.empty((len(LEVELS), R))
        for h, g in enumerate(GROUPS):
            x = np.ascontiguousarray(sample[:, g])
            for l, p in enumerate(LEVELS):
                start = np.maximum(f[g] + s[g] * (Q[l, g] + rho * kk[l]), e[g])
                y[l, g] = solve(start, e[g], f[g], s[g], x, rho, B - p * (B + H), kap[h], 250)
        return y

    out = {"proportional": pool_needed(e + S_GRID[::12, None] * e / e.sum(), test),
           "common quantile": pool_needed(f + s * np.quantile(xi, LEVELS)[:, None], test)}
    for tag, sample in (("regional", xi), ("pooled", pooled)):
        saa = network(sample, 0.0)
        out[f"SAA {tag}"] = pool_needed(saa, test)
        dro = {r: network(sample, r) for r in TUNE}
        out[f"DRO {tag}"] = pool_needed(dro[min(TUNE, key=lambda r: pool_needed(dro[r], val))], test)
        buf = {0.0: saa, **{c: network(sample + c, 0.0) for c in TUNE}}
        out[f"SAA+buffer {tag}"] = pool_needed(buf[min(buf, key=lambda c: pool_needed(buf[c], val))], test)
    return out

if sys.argv[1] != "report":
    N = int(sys.argv[1])
    pd.DataFrame([run(N, 7000 + k) for k in range(REPS)]).assign(N=N).to_csv(f"../results/confirm_runs_N{N}.csv", index=False)
    print("done", N)
else:
    rows = []
    for N in (10, 20, 45):
        d = pd.read_csv(f"../results/confirm_runs_N{N}.csv").drop(columns="N")
        non = [c for c in d.columns if not c.startswith("DRO")]
        best_non = min(non, key=lambda c: d[c].mean())
        dro = min(("DRO regional", "DRO pooled"), key=lambda c: d[c].mean())
        diff = 100 * (d[dro] / d[best_non] - 1)
        rows.append((N, best_non, round(d[best_non].mean(), 1), dro, round(d[dro].mean(), 1), round(diff.mean(), 2),
                     round(diff.std() / np.sqrt(len(d)), 2), int((diff < 0).sum())))
    t = pd.DataFrame(rows, columns=["N", "best_nonDRO", "beds", "best_DRO", "DRO_beds", "DRO_minus_nonDRO_pct", "se", "wins_of_40"])
    t.to_csv("../results/confirm_cell.csv", index=False)
    print(t.to_string(index=False))
