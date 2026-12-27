"""Numerical checks of Propositions 1 (regime-dependent buffers) and 2 (bounds on the robustness premium).
"""
import numpy as np
from network import B, H, C, PAIRS, FIXED, pieces

rng = np.random.default_rng(3)
gap7 = 0.0
for _ in range(2000):
    n = 5; x = rng.normal(0, 3, n); s = rng.uniform(.3, 3, n); v = rng.uniform(0, 1); kap = rng.uniform(0, 8)
    shifted = max(sum(np.maximum(l * (x + v * s**2 * (l + u)), u * (x + v * s**2 * (l + u))) - v * l * u * s**2).sum()
                  - a * kap for (l, u), a in zip(PAIRS, FIXED))
    gap7 = max(gap7, abs(shifted - pieces(x, s, v, kap, np.empty(n))))
print(f"Prop 1 identity, max gap: {gap7:.1e}")

low_viol = up_viol = -np.inf
vs = np.exp(np.linspace(-10, 3, 1500))
for _ in range(60):
    n, N = 4, 20; x = rng.normal(0, 3, (N, n)); s = rng.uniform(.3, 3, n); kap = rng.uniform(0, 8); rho = rng.uniform(.01, 1)
    pi = np.empty((N, n)); saa = 0.0
    for i in range(N):
        saa += pieces(x[i], s, 0.0, kap, pi[i]) / N
    worst = min(rho**2 / (4 * v) + np.mean([pieces(z, s, v, kap, np.empty(n)) for z in x]) for v in vs)
    low = saa + rho * np.sqrt(np.mean(((s * pi)**2).sum(1)))
    up = saa + rho * max(B, H) * np.linalg.norm(s)
    low_viol = max(low_viol, low - worst); up_viol = max(up_viol, worst - up)
print(f"Prop 2 lower bound, largest violation: {low_viol:.1e}; upper bound: {up_viol:.1e}")
