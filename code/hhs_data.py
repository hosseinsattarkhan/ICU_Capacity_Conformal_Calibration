"""HHS data preparation, 7-day forecaster and standardised residuals (shared by the real-data experiments)."""
import numpy as np, pandas as pd

HOR, WIN = 7, 90

df = pd.read_csv("../data/hhs_icu_small.csv", parse_dates=["date"])
df = df[(df.date >= "2020-08-01") & ~df.state.isin(["AS", "VI"])]
wide = df.pivot(index="date", columns="state", values="staffed_adult_icu_bed_occupancy")
assert wide.isna().sum().sum() == 0
med = wide.rolling(15, min_periods=5).median()                      # trailing window only
bad = (wide / med - 1).abs() > 0.4                                  # reporting spikes
wide = wide.mask(bad, med).clip(lower=1)
dates, Y = wide.index, wide.to_numpy(float)
T, R = Y.shape
print(f"{T} days, {R} regions, {int(bad.sum().sum())} spike values replaced")

ret = np.zeros((T, R)); ret[1:] = Y[1:] / Y[:-1] - 1
def features(t):
    nat = Y[t].sum() / Y[t - 7].sum() - 1
    return np.c_[np.ones(R), Y[t] / Y[t - 7] - 1, Y[t] / Y[t - 14] - 1, np.full(R, nat)]
def vol(t):
    return np.abs(ret[t - 13:t + 1]).mean(0)

train = [t for t in range(14, T - HOR) if dates[t + HOR] <= pd.Timestamp("2021-01-31")]
Xtr = np.vstack([features(t) for t in train])
gtr = np.concatenate([Y[t + HOR] / Y[t] - 1 for t in train])
beta = np.linalg.lstsq(Xtr, gtr, rcond=None)[0]
V = np.concatenate([vol(t) for t in train])
sig = np.linalg.lstsq(np.c_[np.ones(len(V)), V], np.abs(gtr - Xtr @ beta), rcond=None)[0]

F = np.full((T, R), np.nan); Sg = F.copy(); Z = F.copy()
for t in range(14, T):
    F[t] = Y[t] * (1 + features(t) @ beta)
    Sg[t] = Y[t] * np.maximum(sig[0] + sig[1] * vol(t), 0.01)
    if t + HOR < T:
        Z[t] = (Y[t + HOR] - F[t]) / Sg[t]

