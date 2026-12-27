"""Check of the single-region type-2 Wasserstein newsvendor closed form z* = q_{b/(b+h)} + rho (b-h)/(2 sqrt(b h)).
"""
import numpy as np
from scipy.optimize import linprog

rng = np.random.default_rng(1)
xi = np.sort(rng.gamma(4, 0.5, 40) - 2)
grid = np.linspace(-8, 14, 441)
dist2 = (grid[None, :] - xi[:, None]) ** 2           # transport cost sample -> grid point

def worst(z, b, h, rho):
    n, m = dist2.shape
    f = np.maximum(b * (grid - z), h * (z - grid))
    A_eq = np.kron(np.eye(n), np.ones(m))
    r = linprog(-np.tile(f, n), A_ub=dist2.reshape(1, -1), b_ub=[rho**2],
                A_eq=A_eq, b_eq=np.full(n, 1 / n), bounds=(0, None), method="highs")
    return -r.fun

for b, h, rho in [(5, 1, 0.5), (9, 1, 1.0), (1, 3, 0.5)]:
    q = np.quantile(xi, b / (b + h), method="inverted_cdf")
    z = q + rho * (b - h) / (2 * np.sqrt(b * h))
    value = np.mean(np.maximum(b * (xi - q), h * (q - xi))) + rho * np.sqrt(b * h)
    near = [worst(z + d, b, h, rho) for d in (-0.3, 0, 0.3)]
    print(f"b={b} h={h} rho={rho}: formula value={value:.3f}  LP value={near[1]:.3f}  "
          f"LP at z-0.3/z+0.3 = {near[0]:.3f}/{near[2]:.3f}")
