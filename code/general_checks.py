"""Theorem 1: compare the vertex formula with (1) the primal transfer LP and (2) dense search over the dual."""
import itertools
import numpy as np
from scipy.optimize import linprog
from general import vertex_pieces, three_pieces, pieces

rng = np.random.default_rng(11)

def primal(x, b, h, cout, cin, kap):
    n = x.size
    cost = np.r_[b, h, cout, cin]                       # unmet, idle, flow out, flow in
    A = np.zeros((n + 1, 4 * n))
    A[:n] = np.c_[np.eye(n), -np.eye(n), -np.eye(n), np.eye(n)]
    A[n, 2 * n:3 * n], A[n, 3 * n:] = 1, -1             # total out = total in
    cap = np.r_[np.zeros(3 * n), np.ones(n)]
    return linprog(cost, A_ub=[cap], b_ub=[kap], A_eq=A, b_eq=np.r_[x, 0], method="highs").fun

def draw(n):
    return (rng.uniform(1, 9, n), rng.uniform(.2, 3, n), rng.uniform(0, 2.5, n), rng.uniform(0, 2.5, n))

gap1 = gap3 = 0.0
for _ in range(600):
    n = rng.integers(2, 7); b, h, cout, cin = draw(n); x = rng.normal(0, 3, n); kap = rng.uniform(0, 8)
    lo, up, mu = vertex_pieces(b, h, cout, cin)
    gap1 = max(gap1, abs(primal(x, b, h, cout, cin, kap) - pieces(x, np.ones(n), 0.0, kap, lo, up, mu, np.empty(n))))
    a = pieces(x, np.ones(n), 0.3, kap, *three_pieces(n, 5., 1., 1.), np.empty(n))
    z = pieces(x, np.ones(n), 0.3, kap, *vertex_pieces(np.full(n, 5.), np.ones(n), np.zeros(n), np.ones(n)), np.empty(n))
    gap3 = max(gap3, abs(a - z))
print(f"vertex formula vs primal LP (rho=0), max gap: {gap1:.1e}; equal costs vs three terms: {gap3:.1e}")

gap2 = excess = 0.0
for _ in range(60):
    n = 3; b, h, cout, cin = draw(n); x = rng.normal(0, 3, n); kap = rng.uniform(0, 8); s = rng.uniform(.5, 2, n)
    v = rng.uniform(.01, .4)
    lo, up, mu = vertex_pieces(b, h, cout, cin)
    formula = pieces(x, s, v, kap, lo, up, mu, np.empty(n))
    best = -np.inf
    for m in np.linspace(0, 16, 161):
        for p in np.linspace(np.max(-h - cin) - m, np.min(b + cout), 161):
            l, u = np.maximum(-h, p - cout), np.minimum(b, p + cin + m)
            best = max(best, np.maximum(l * (x + v * s**2 * l), u * (x + v * s**2 * u)).sum() - m * kap)
    excess = max(excess, best - formula); gap2 = max(gap2, formula - best)
print(f"dense dual search exceeds formula by at most {excess:.1e}; formula exceeds search by at most {gap2:.2f} (grid coarseness)")
