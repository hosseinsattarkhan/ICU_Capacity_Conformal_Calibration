"""Two-stage allocation with capped transfers inside each group, type-2 Wasserstein ambiguity, equal costs.

x = d - y (demand minus capacity). Recourse: Q(x) = max { pi'x - mu*kappa } over -h <= pi_j <= b,
max(pi) - min(pi) <= c + mu, mu >= 0. The worst case needs three separable terms (Corollary 1).
"""
import numpy as np
from numba import njit

B, H, C = 5.0, 1.0, 1.0
GAIN = B + H - C
PAIRS = np.array([[-H, -H + C], [B - C, B], [-H, B]])
FIXED = np.array([0.0, 0.0, GAIN])                      # multiplier of kappa for each piece

HHS = [["CT","ME","MA","NH","RI","VT"], ["NJ","NY","PR"], ["DE","DC","MD","PA","VA","WV"],
       ["AL","FL","GA","KY","MS","NC","SC","TN"], ["IL","IN","MI","MN","OH","WI"],
       ["AR","LA","NM","OK","TX"], ["IA","KS","MO","NE"], ["CO","MT","ND","SD","UT","WY"],
       ["AZ","CA","HI","NV"], ["AK","ID","OR","WA"]]

@njit(cache=True)
def pieces(x, sig, v, kappa, pi):
    """max over the three pieces for one sample x; writes the maximising pi."""
    best, arg = -1e300, 0
    for k in range(3):
        tot = -FIXED[k] * kappa
        for j in range(x.size):
            a, c = PAIRS[k, 0], PAIRS[k, 1]
            va = a * x[j] + v * sig[j] ** 2 * a * a
            vc = c * x[j] + v * sig[j] ** 2 * c * c
            tot += va if va > vc else vc
        if tot > best:
            best, arg = tot, k
    for j in range(x.size):
        a, c = PAIRS[arg, 0], PAIRS[arg, 1]
        pi[j] = a if a * x[j] + v * sig[j] ** 2 * a * a > c * x[j] + v * sig[j] ** 2 * c * c else c
    return best

@njit(cache=True)
def solve(y0, e, f, sig, xi, rho, price, kappa, iters):
    """min over y >= e of worst-case expected recourse + price * sum(y)."""
    n, N = y0.size, xi.shape[0]
    y, avg, pi, x, g = y0.copy(), np.zeros(n), np.empty(n), np.empty(n), np.empty(n)
    v = 0.0
    if rho > 0:
        v = rho / (2 * B * np.sqrt(np.sum(sig ** 2)) * 0.6)
    count = 0
    for t in range(iters):
        g[:] = price
        second = 0.0
        for i in range(N):
            for j in range(n):
                x[j] = f[j] + sig[j] * xi[i, j] - y[j]
            pieces(x, sig, v, kappa, pi)
            for j in range(n):
                g[j] -= pi[j] / N
                second += (sig[j] * pi[j]) ** 2 / N
        if rho > 0:
            v = 0.5 * v + 0.5 * rho / (2 * np.sqrt(second))       # first-order condition in lambda
        step = 1.2 / np.sqrt(t + 4.0)
        for j in range(n):
            y[j] = max(e[j], y[j] - step * sig[j] * g[j] / (B + H) * 2)
        if t >= iters // 2:
            avg += y
            count += 1
    return avg / count

def objective(y, f, sig, xi, rho, price, kappa, v):
    pi = np.empty(y.size)
    val = np.mean([pieces(f + sig * z - y, sig, v, kappa, pi) for z in xi])
    return val + (rho ** 2 / (4 * v) if rho > 0 else 0.0) + price * y.sum()

def unmet(y, d, kappa, groups):
    """Unmet demand after capped transfers; y is (levels, R)."""
    x = d[None, :] - y
    out = 0.0
    for h, idx in enumerate(groups):
        xh = x[:, idx]
        out = out + np.maximum(np.maximum(np.maximum(xh, 0).sum(1) - kappa[h], xh.sum(1)), 0)
    return out / d.sum()
