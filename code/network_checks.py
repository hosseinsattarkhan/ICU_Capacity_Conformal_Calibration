"""Checks of the equal-cost case: (1) recourse formula against the transfer LP, (2) three-term worst case against
brute force, (3) first-order solver against exact optimisation.
"""
import itertools
import numpy as np
from scipy.optimize import linprog, minimize_scalar
from network import B, H, C, GAIN, PAIRS, FIXED, pieces, solve, objective

rng = np.random.default_rng(0)

def primal(x, kappa):
    n = x.size
    arcs = [(i, j) for i in range(n) for j in range(n) if i != j]
    cost = np.r_[np.full(n, B), np.full(n, H), np.full(len(arcs), C)]
    A = np.zeros((n, 2 * n + len(arcs)))
    A[:, :n], A[:, n:2 * n] = np.eye(n), -np.eye(n)
    for k, (i, j) in enumerate(arcs):
        A[j, 2 * n + k] += 1; A[i, 2 * n + k] -= 1
    cap = np.r_[np.zeros(2 * n), np.ones(len(arcs))]
    return linprog(cost, A_ub=[cap], b_ub=[kappa], A_eq=A, b_eq=x, method="highs").fun

gap1 = max(abs(primal(x, k) - pieces(x, np.ones(4), 0.0, k, np.empty(4)))
           for x, k in ((rng.normal(0, 3, 4), rng.uniform(0, 6)) for _ in range(300)))
print(f"recourse formula vs transfer LP, max gap: {gap1:.1e}")

gap2 = 0.0
for _ in range(200):
    n = 4; x = rng.normal(0, 3, n); sig = rng.uniform(.5, 2, n); v = rng.uniform(0, .5); k = rng.uniform(0, 6)
    brute = -np.inf
    for mu in np.linspace(0, GAIN, 41):
        for p in np.linspace(-H, B - min(C + mu, B + H), 41):
            for bits in itertools.product((0, 1), repeat=n):
                pi = p + np.array(bits) * min(C + mu, B + H)
                brute = max(brute, pi @ x + v * np.sum((sig * pi) ** 2) - mu * k)
    gap2 = max(gap2, abs(brute - pieces(x, sig, v, k, np.empty(n))))
print(f"three-piece formula vs brute force, max gap: {gap2:.1e}")

def exact(f, sig, xi, rho, price, kappa, e):
    """LP in (y, t) for fixed v, golden-section over log v."""
    N, n = xi.shape
    def lp(v):
        nv = n + N + 3 * N * n                                   # y, t, a[i,k,j]
        rows, rhs = [], []
        for i in range(N):
            for k in range(3):
                r = np.zeros(nv); r[n + i] = -1
                r[n + N + (i * 3 + k) * n:n + N + (i * 3 + k + 1) * n] = 1
                rows.append(r); rhs.append(FIXED[k] * kappa)
                for j in range(n):
                    for pi in PAIRS[k]:
                        r = np.zeros(nv); r[n + N + (i * 3 + k) * n + j] = -1; r[j] = -pi
                        rows.append(r); rhs.append(-pi * (f[j] + sig[j] * xi[i, j]) - v * sig[j] ** 2 * pi ** 2)
        c = np.r_[np.full(n, price), np.full(N, 1 / N), np.zeros(3 * N * n)]
        res = linprog(c, A_ub=np.array(rows), b_ub=rhs, method="highs",
                      bounds=[(e[j], None) for j in range(n)] + [(None, None)] * (nv - n))
        return res.fun + (rho ** 2 / (4 * v) if rho > 0 else 0)
    if rho == 0:
        return lp(0.0)
    return minimize_scalar(lambda u: lp(np.exp(u)), bounds=(-9, 2), method="bounded").fun

gaps = []
for trial in range(12):
    n, N = 4, 25
    f = rng.uniform(80, 200, n); sig = f * rng.uniform(.03, .1, n); e = 0.95 * f
    xi = rng.standard_normal((N, n)); rho = [0, 0.5][trial % 2]; price = rng.uniform(-.5, 3); kappa = 8.0
    best = exact(f, sig, xi, rho, price, kappa, e)
    y = solve(np.maximum(f, e), e, f, sig, xi, rho, price, kappa, 300)
    v = [0.0] if rho == 0 else np.exp(np.linspace(-9, 2, 600))
    val = min(objective(y, f, sig, xi, rho, price, kappa, u) for u in v)
    gaps.append((val - best) / sig.sum())
print(f"solver suboptimality, max over 12 instances (per unit of total std dev): {max(gaps):.4f}")
