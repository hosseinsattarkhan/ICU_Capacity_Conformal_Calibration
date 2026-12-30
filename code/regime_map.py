"""Synthetic regime map: joint sample size, regional heterogeneity and transfer cap.

Usage: python regime_map.py run   (repeat until it prints "complete")  |  python regime_map.py report
"""
import os, sys, time
import numpy as np, pandas as pd
from allocation import TAIL, required_pool
from network import B, H, solve, unmet

LEVELS = np.array([.2, .35, .5, .6, .7, .8, .85, .9, .93, .96, .98, .995])
S_GRID = np.arange(0, 3000.1, 4.0)
RHOS = [0.0, 0.1, 0.25, 0.5, 1.0]
R, M, ALPHA, REPS = 30, 6, 0.005, 12
GROUPS = [np.arange(i, i + M) for i in range(0, R, M)]
CELLS = [(N, het, tau) for tau in (0.005, 0.03) for het in (0, 1) for N in (10, 20, 45, 90)]

def run(N, het, tau, seed):
    rng = np.random.default_rng(seed)
    f = rng.uniform(100, 400, R); s = f * rng.uniform(.04, .12, R); e = f.copy()
    shape = np.where(np.arange(R) % 2, 1.0, 50.0) if het else np.full(R, 4.0)
    mult = np.exp(rng.normal(0, 0.4, R)) if het else np.ones(R)      # scale error unknown to the planner

    def noise(n):
        common = np.repeat((rng.gamma(4, 1, (n, R // M)) - 4) / 2, M, 1)
        own = (rng.gamma(shape, 1, (n, R)) - shape) / np.sqrt(shape)
        return mult * (0.6 * common + 0.8 * own)

    kap = np.array([tau * e[g].sum() for g in GROUPS])
    xi = noise(N)
    demand = lambda n: np.maximum(f + s * noise(n), 0)
    small, large, test = demand(N), demand(1500), demand(1500)
    pooled = np.quantile(xi, (xi.argsort(0).argsort(0) + 0.5) / N)     # pooled marginals, same dependence

    def pool_needed(y, days):
        y = np.maximum.accumulate(np.maximum(y, e), axis=0)
        y = np.vstack([e, y, y[-1] + TAIL[:, None] * s])
        total = (y - e).sum(1)
        grid = np.stack([np.interp(S_GRID, total, y[:, j]) for j in range(R)], 1)
        v = required_pool(np.stack([unmet(grid, d, kap, GROUPS) for d in days]), S_GRID, ALPHA)
        return S_GRID[-1] if np.isnan(v) else v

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
        paths = {r: network(sample, r) for r in RHOS}
        out[f"SAA {tag}"] = pool_needed(paths[0.0], test)
        for how, val in (("feasible", small), ("oracle", large)):
            best = min(RHOS[1:], key=lambda r: pool_needed(paths[r], val))
            out[f"DRO {tag} {how}"] = pool_needed(paths[best], test)
    return out

if sys.argv[1] == "run":
    os.makedirs("../cache", exist_ok=True)
    start = time.time()
    for i, (N, het, tau) in enumerate(CELLS):
        name = f"../cache/regime_{i}.csv"
        if os.path.exists(name):
            continue
        if time.time() - start > 230:
            sys.exit(f"stopped before cell {i} of {len(CELLS)}; run again")
        pd.DataFrame([run(N, het, tau, 900 + k) for k in range(REPS)]).assign(N=N, het=het, tau=tau).to_csv(name, index=False)
    print("complete")
else:
    if os.path.exists("../cache/regime_0.csv"):
        df = pd.concat([pd.read_csv(f"../cache/regime_{i}.csv") for i in range(len(CELLS))])
    else:
        df = pd.read_csv("../results/regime_map_runs.csv")
    df.to_csv("../results/regime_map_runs.csv", index=False)
    rows = []
    for (tau, het, N), g in df.groupby(["tau", "het", "N"]):
        m = g.drop(columns=["N", "het", "tau"]).mean()
        non = m[["proportional", "common quantile", "SAA regional", "SAA pooled"]]
        row = dict(tau=tau, heterogeneous=het, N=N, best_nonDRO=non.idxmin(), beds=round(non.min()))
        for how in ("feasible", "oracle"):
            dro = m[[f"DRO regional {how}", f"DRO pooled {how}"]]
            row[f"DRO_{how}_vs_best_pct"] = round(100 * (dro.min() / non.min() - 1), 1)
            row[f"DRO_{how}_vs_SAA_twin_pct"] = round(100 * (m[f"DRO regional {how}"] / m["SAA regional"] - 1), 1)
        rows.append(row)
    table = pd.DataFrame(rows)
    table.to_csv("../results/regime_map.csv", index=False)
    print(table.to_string(index=False))
