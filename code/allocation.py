"""Shared-pool allocation rules written as one-parameter families of total capacity.

For the type-2 Wasserstein newsvendor (b > h), the KKT conditions give, at common marginal value nu,
    y_r = f_r + s_r * ( Q_r(p) + rho_r * kappa(p) ),   p = (b + nu) / (b + h),
    kappa(p) = (b - h) / (2 * sqrt(b*h - nu*(b - h))),
so the DRO allocation is the sample-quantile allocation plus a region-specific buffer.
"""
import numpy as np

B, H = 5.0, 1.0
P = np.linspace(0, 1, 201)
NU = P * (B + H) - B
KAPPA = (B - H) / (2 * np.sqrt(B * H - NU * (B - H)))
TAIL = np.linspace(0.25, 30, 80)          # common extra std. units once p has reached 1

def family(Q, rho=0.0, add=0.0):
    """Q: (R, len(P)) residual quantiles. Returns standardised capacity (R, levels), nondecreasing."""
    rho = np.broadcast_to(rho, (len(Q),))[:, None]
    add = np.broadcast_to(add, (len(Q),))[:, None]
    base = Q + rho * KAPPA[None, :] + add
    return np.concatenate([base, base[:, -1:] + TAIL[None, :]], axis=1)

def loss_curve(u, f, s, e, d, S_grid):
    """Unmet fraction on one day as a function of the pool size."""
    z = np.maximum(f[:, None] + s[:, None] * u - e[:, None], 0)          # (R, levels)
    pool = z.sum(0)
    unmet = np.maximum((d - e)[:, None] - z, 0).sum(0) / d.sum()
    start = np.maximum(d - e, 0).sum() / d.sum()
    return np.interp(S_grid, np.r_[0.0, pool], np.r_[start, unmet])

def proportional_curve(e, d, S_grid, weight):
    z = S_grid[:, None] * (weight / weight.sum())[None, :]
    return np.maximum(d - e - z, 0).sum(1) / d.sum()

def quantiles(res):
    """res: (n, R) residuals -> (R, len(P))."""
    return np.quantile(res, P, axis=0).T

def drift(res):
    """W2 distance between the older and newer half of each region's residual window."""
    h = len(res) // 2
    a, b = np.quantile(res[:h], P, axis=0), np.quantile(res[h:], P, axis=0)
    return np.sqrt(((a - b) ** 2).mean(0))

def required_pool(L, S_grid, alpha):
    """Smallest constant pool with average unmet fraction <= alpha over the days in L (days, S)."""
    mean = np.minimum.accumulate(L.mean(0))
    if mean[-1] > alpha:
        return np.nan
    return float(np.interp(alpha, mean[::-1], S_grid[::-1]))

def crc_index(L_cal, alpha, bound):
    """CRC for the clipped loss min(unmet, bound)."""
    ok = np.flatnonzero((np.minimum(L_cal, bound).sum(0) + bound) / (len(L_cal) + 1) <= alpha)
    return int(ok[0]) if len(ok) else L_cal.shape[1] - 1

def validation_selected(curves, chosen, val, test, S_grid, alpha):
    """Choose the best DRO and best non-DRO rule on validation periods only, then compare them on test periods.

    `chosen` maps a rule name to the key of its curve (radius or buffer already tuned on validation).
    """
    v = {n: required_pool(curves[k][val], S_grid, alpha) for n, k in chosen.items()}
    non = min((n for n in v if not n.startswith("DRO")), key=v.get)
    dro = min((n for n in v if n.startswith("DRO")), key=v.get)
    a, b = (required_pool(curves[chosen[n]][test], S_grid, alpha) for n in (non, dro))
    return dict(val_nonDRO=non, test_beds_nonDRO=round(a, 1), val_DRO=dro, test_beds_DRO=round(b, 1),
                DRO_vs_nonDRO_pct=round(100 * (b / a - 1), 2))
