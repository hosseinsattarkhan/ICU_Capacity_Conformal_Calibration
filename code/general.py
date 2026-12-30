"""Theorem 1: hub network with region-specific costs b_j (unmet), h_j (idle), cout_j (charged to the region with spare
capacity, c^r in the manuscript), cin_j (charged to the region with excess demand, c^s) and a cap kappa on transfers.
The worst-case expected cost needs O(n^2) separable terms, each a vertex (p, mu) with a box [lo_j, up_j].
"""
import numpy as np
from numba import njit

def vertex_pieces(b, h, cout, cin):
    """Return lo (K, n), up (K, n), mu (K)."""
    U = np.min(b + cout); Lmax = np.max(-h - cin)
    vert = np.r_[cout - h, U]
    diag = np.r_[b - cin, -h - cin]
    pts = [(p, 0.0) for p in np.r_[vert, diag]] + [(p, s - p) for p in vert for s in diag]
    pts = [(p, mu) for p, mu in pts if mu >= -1e-12 and p <= U + 1e-12 and p + mu >= Lmax - 1e-12]
    boxes = {}
    for p, mu in pts:
        lo = np.maximum(-h, p - cout); up = np.minimum(b, p + cin + mu)
        key = (tuple(np.round(lo, 9)), tuple(np.round(up, 9)))
        if key not in boxes or mu < boxes[key][2]:
            boxes[key] = (lo, up, max(mu, 0.0))
    v = list(boxes.values())
    return np.array([x[0] for x in v]), np.array([x[1] for x in v]), np.array([x[2] for x in v])

def three_pieces(n, b, h, c):
    """Equal costs: the three terms (requires c <= b + h)."""
    lo = np.tile(np.array([-h, b - c, -h])[:, None], (1, n))
    up = np.tile(np.array([-h + c, b, b])[:, None], (1, n))
    return lo, up, np.array([0.0, 0.0, b + h - c])

@njit(cache=True)
def pieces(x, sig, v, kappa, lo, up, mu, pi):
    best, arg = -1e300, 0
    for k in range(mu.size):
        tot = -mu[k] * kappa
        for j in range(x.size):
            q = v * sig[j] ** 2
            a, c = lo[k, j], up[k, j]
            va, vc = a * (x[j] + q * a), c * (x[j] + q * c)
            tot += va if va > vc else vc
        if tot > best:
            best, arg = tot, k
    for j in range(x.size):
        q = v * sig[j] ** 2
        a, c = lo[arg, j], up[arg, j]
        pi[j] = a if a * (x[j] + q * a) > c * (x[j] + q * c) else c
    return best

@njit(cache=True)
def solve(y0, e, f, sig, xi, rho, price, kappa, lo, up, mu, scale, iters):
    """min over y >= e of worst-case expected recourse + price * sum(y). scale = typical b + h per region."""
    n, N = y0.size, xi.shape[0]
    y, avg, pi, x, g = y0.copy(), np.zeros(n), np.empty(n), np.empty(n), np.empty(n)
    v = 0.0
    if rho > 0:
        v = rho / (2 * np.max(scale) * np.sqrt(np.sum(sig ** 2)) * 0.6)
    count = 0
    for t in range(iters):
        g[:] = price
        second = 0.0
        for i in range(N):
            for j in range(n):
                x[j] = f[j] + sig[j] * xi[i, j] - y[j]
            pieces(x, sig, v, kappa, lo, up, mu, pi)
            for j in range(n):
                g[j] -= pi[j] / N
                second += (sig[j] * pi[j]) ** 2 / N
        if rho > 0:
            v = 0.5 * v + 0.5 * rho / (2 * np.sqrt(second))
        step = 2.4 / np.sqrt(t + 4.0)
        for j in range(n):
            y[j] = max(e[j], y[j] - step * sig[j] * g[j] / scale[j])
        if t >= iters // 2:
            avg += y
            count += 1
    return avg / count
