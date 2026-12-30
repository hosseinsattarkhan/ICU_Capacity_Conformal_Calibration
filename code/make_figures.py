"""Figures 1-9 of the manuscript, drawn from ../results and ../data into ../figures."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
R = "../results/"
RED, GREY, BLUE = "#c0504d", "#8c8c8c", "#4f81bd"
plt.rcParams.update({"font.size": 9})

def save(fig, name):
    fig.savefig(name, dpi=220, bbox_inches="tight"); plt.close(fig)

def box(ax, x, y, w, h, text, fc="#eef3fa"):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                fc=fc, ec="#3b5a85", lw=1))
    ax.text(x, y, text, ha="center", va="center", fontsize=8.5)

def arrow(ax, a, b, color="#333333", style="-|>"):
    ax.annotate("", xy=b, xytext=a, arrowprops=dict(arrowstyle=style, color=color, lw=1.1))

# flowchart
fig, ax = plt.subplots(figsize=(6.4, 6.2)); ax.set_xlim(0, 10); ax.set_ylim(0, 11); ax.axis("off")
box(ax, 5, 10.4, 6.4, .8, "Data: regional demand history and covariates")
box(ax, 5, 9.1, 6.4, .8, "Forecast and scale model (fitted on the first period)")
box(ax, 5, 7.8, 6.4, .8, "Rolling window of joint standardised residuals\n(regional or pooled)")
box(ax, 1.7, 6.0, 2.8, 1.1, "Simple rules\nproportional,\npooled quantile", "#f2f2f2")
box(ax, 5, 6.0, 2.8, 1.1, "Network SAA,\nSAA with buffer", "#f2f2f2")
box(ax, 8.3, 6.0, 2.8, 1.1, "Network DRO\n(Theorem 1)", "#fbe9e8")
box(ax, 5, 4.3, 6.4, .8, "Monotone allocation path over pool sizes")
box(ax, 2.6, 2.7, 4.4, .9, "Smallest constant pool\nmeeting the target (test)")
box(ax, 7.4, 2.7, 4.4, .9, "Pool chosen period by period\nby static or adaptive CRC")
box(ax, 5, 1.1, 6.4, .8, "Apply capped transfers; measure unmet demand")
for a, b in [((5, 10), (5, 9.5)), ((5, 8.7), (5, 8.2)), ((3.4, 7.4), (1.7, 6.6)), ((5, 7.4), (5, 6.6)), ((6.6, 7.4), (8.3, 6.6)),
             ((1.7, 5.4), (3.4, 4.7)), ((5, 5.4), (5, 4.7)), ((8.3, 5.4), (6.6, 4.7)), ((3.8, 3.9), (2.6, 3.2)),
             ((6.2, 3.9), (7.4, 3.2)), ((2.6, 2.2), (3.8, 1.5)), ((7.4, 2.2), (6.2, 1.5))]:
    arrow(ax, a, b)
save(fig, "../figures/Figure1.png")

# transfers
fig, (a, b) = plt.subplots(1, 2, figsize=(8, 3.3), gridspec_kw=dict(wspace=0.05))
for ax in (a, b): ax.set_xlim(0, 10); ax.set_ylim(0, 7); ax.axis("off")
box(a, 5, 3.5, 2.6, 1.0, "Hub\ncap $\\kappa$", "#fff2cc")
for y, t in ((5.8, "Region 1\nexcess demand"), (1.2, "Region 2\nexcess demand")): box(a, 1.6, y, 2.6, 1.0, t, "#fbe9e8")
for y, t in ((5.8, "Region 3\nspare capacity"), (1.2, "Region 4\nspare capacity")): box(a, 8.4, y, 2.6, 1.0, t, "#e2f0d9")
for p in ((2.9, 5.4), (2.9, 1.6)): arrow(a, p, (4.1, 3.9 if p[1] > 3 else 3.1))
for p in ((7.1, 5.4), (7.1, 1.6)): arrow(a, (5.9, 3.9 if p[1] > 3 else 3.1), p)
a.text(3.9, 5.0, "$c^s$", fontsize=10); a.text(5.8, 5.0, "$c^r$", fontsize=10)
box(b, 2, 4.4, 3.2, 1.7, "Region 1\nexcess +10", "#fbe9e8"); box(b, 8, 4.4, 3.2, 1.7, "Region 2\nexcess −6", "#e2f0d9")
arrow(b, (3.8, 4.4), (6.2, 4.4)); b.text(5, 4.8, "4 patients", ha="center")
b.text(5, 2.1, "Unmet 6, idle 2, moved 4\n$Q = 5·6 + 1·2 + 1·4 = 36$\n(56 without transfers)", ha="center", va="center", fontsize=9)
save(fig, "../figures/Figure2.png")

# protocol timeline
T = pd.Timestamp
rows = [("United States ICU", "2020-08-01", "2021-01-31", "2021-05-01", "2021-10-24", "2021-11-01", "2022-07-28"),
        ("Italy ICU", "2020-09-01", "2021-01-31", "2021-05-01", "2021-10-24", "2021-11-01", "2022-07-28")]
fig, ax = plt.subplots(2, 1, figsize=(8, 3.0), gridspec_kw=dict(height_ratios=[2, 1], hspace=0.6))
def seg(ax, y, s, e, color, label):
    ax.barh(y, (T(e) - T(s)).days, left=T(s), color=color, height=.55)
    ax.text(T(s) + (T(e) - T(s)) / 2, y, label, ha="center", va="center", fontsize=8)
for i, (n, a0, a1, v0, v1, t0, t1) in enumerate(rows):
    seg(ax[0], i, a0, a1, "#bfbfbf", "fit"); seg(ax[0], i, v0, v1, "#9dc3e6", "validation"); seg(ax[0], i, t0, t1, "#f4b183", "test")
ax[0].set_yticks([0, 1], [r[0] for r in rows]); ax[0].invert_yaxis(); ax[0].xaxis_date()
seg(ax[1], 0, "2022-02-05", "2023-08-31", "#bfbfbf", "fit"); seg(ax[1], 0, "2023-10-01", "2024-04-30", "#9dc3e6", "validation")
seg(ax[1], 0, "2024-11-01", "2026-12-19", "#f4b183", "test (October to May)")
ax[1].set_yticks([0], ["Influenza"]); ax[1].xaxis_date()
for x in ax: x.spines[["top", "right"]].set_visible(False)
save(fig, "../figures/Figure3.png")

# demand series
h = pd.read_csv("../data/hhs_icu_small.csv", parse_dates=["date"])
h = h[(h.date >= "2020-08-01") & ~h.state.isin(["AS", "VI"])].pivot(index="date", columns="state", values="staffed_adult_icu_bed_occupancy")
med = h.rolling(15, min_periods=5).median(); h = h.mask((h / med - 1).abs() > .4, med).sum(axis=1)
it = pd.read_csv("../data/italy_icu_regions.csv", parse_dates=["date"]).pivot(index="date", columns="region", values="icu_patients")
it = it.loc["2020-09-01":"2022-07-28"].sum(axis=1)
fl = pd.read_csv("../data/flu_admissions_states.csv", parse_dates=["date"]).pivot(index="date", columns="region", values="admissions")
fl = fl.dropna().sum(axis=1)
fig, ax = plt.subplots(3, 1, figsize=(8, 5.6))
for x, s, name, v, t in zip(ax, [h, it, fl], ["United States: occupied adult ICU beds", "Italy: COVID-19 ICU patients", "Influenza: weekly admissions"],
                            [("2021-05-01", "2021-10-24")] * 2 + [("2023-10-01", "2024-04-30")],
                            [("2021-11-01", "2022-07-28")] * 2 + [("2024-11-01", "2026-12-19")]):
    x.plot(s.index, s.values, color="#1f3864", lw=1); x.set_title(name, fontsize=9)
    x.axvspan(T(v[0]), T(v[1]), color="#9dc3e6", alpha=.3); x.axvspan(T(t[0]), T(t[1]), color="#f4b183", alpha=.3)
    x.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); save(fig, "../figures/Figure4.png")

# regime map
reg = pd.read_csv(R + "regime_map.csv")
cells = [(0.005, 0), (0.005, 1), (0.03, 0), (0.03, 1)]
labels = [f"{100*t:g}% {'mixed' if m else 'identical'}" for t, m in cells]
fig, ax = plt.subplots(1, 2, figsize=(9, 3.2))
for a, col, title in zip(ax, ["DRO_feasible_vs_SAA_twin_pct", "DRO_feasible_vs_best_pct"], ["vs SAA twin (%)", "vs best non-DRO (%)"]):
    M = np.array([reg[(reg.tau == t) & (reg.heterogeneous == m)].sort_values("N")[col].to_numpy() for t, m in cells])
    a.imshow(M, cmap="RdBu_r", vmin=-7, vmax=7, aspect="auto")
    a.set_xticks(range(4), [10, 20, 45, 90]); a.set_yticks(range(4), labels); a.set_xlabel("N"); a.set_title(title)
    for i in range(4):
        for j in range(4): a.text(j, i, f"{M[i, j]:+.1f}", ha="center", va="center")
fig.tight_layout(); save(fig, "../figures/Figure5.png")

# confirmation
Ns = [10, 20, 45]; d = [pd.read_csv(R + f"confirm_runs_N{n}.csv") for n in Ns]
fig, ax = plt.subplots(figsize=(6, 3))
for col, lab, c, mk in (("DRO regional", "DRO", RED, "o"), ("SAA+buffer regional", "SAA + tuned buffer", BLUE, "s")):
    r = [100 * (x[col] / x["SAA regional"] - 1) for x in d]
    ax.errorbar(Ns, [v.mean() for v in r], yerr=[v.std() / np.sqrt(len(v)) for v in r], color=c, marker=mk, label=lab, capsize=3)
ax.axhline(0, color="k", lw=.7); ax.set_xticks(Ns); ax.set_xlabel("Joint sample size N"); ax.set_ylabel("Capacity vs SAA (%)"); ax.legend()
save(fig, "../figures/Figure6.png")

# beds, three data sets
def label(r):
    r = r.replace("SAA+buffer buf-", "SAA + buffer, ").replace("DRO net-", "DRO, ")
    r = r.replace("net-", "SAA, ") if r.startswith("net-") else r
    for k in ("SAA+buffer", "SAA", "DRO"):
        for t in ("pooled", "regional"):
            if r == f"{k} {t}": r = f"{k.replace('+', ' + ')}, {t}"
    return {"proportional": "Proportional", "common quantile": "Pooled quantile", "pooled quantile": "Pooled quantile"}.get(r, r)
det = pd.read_csv(R + "sensitivity_and_flu_detail.csv")
sets = [("United States (beds)", pd.read_csv(R + "network_real_tau0.005.csv")[["rule", "beds_needed"]]),
        ("Italy (beds)", pd.read_csv(R + "italy.csv")[["rule", "beds_needed"]]),
        ("Influenza (admissions)", det[det.data == "flu"][["rule", "beds"]].rename(columns={"beds": "beds_needed"}))]
fig, ax = plt.subplots(1, 3, figsize=(11, 3.4))
for a, (title, t) in zip(ax, sets):
    t = t.sort_values("beds_needed", ascending=False)
    a.barh([label(r) for r in t.rule], t.beds_needed, color=[RED if r.startswith("DRO") else GREY for r in t.rule])
    a.set_title(title); a.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); save(fig, "../figures/Figure7.png")

# CRC: realised / target
us = pd.read_csv(R + "network_real_tau0.005.csv"); ia = pd.read_csv(R + "italy.csv"); ad = pd.read_csv(R + "italy_adaptive.csv"); f = pd.read_csv(R + "flu_crc.csv")
groups = {"United States": (100 * us.crc_unmet_pct / 0.5, None),
          "Italy": (100 * ia.crc_unmet_pct / 3.35, 100 * ad.adaptive_unmet_pct / 3.35),
          "Influenza": (100 * f[~f.adaptive].unmet_pct / 5.59, 100 * f[f.adaptive].unmet_pct / 5.59)}
fig, ax = plt.subplots(figsize=(6.4, 3.0))
for i, (name, (st, adp)) in enumerate(groups.items()):
    for off, v, c, lab in ((-.18, st, GREY, "Static CRC"), (.18, adp, BLUE, "Adaptive CRC")):
        if v is None: continue
        ax.bar(i + off, v.mean(), .34, color=c, yerr=[[v.mean() - v.min()], [v.max() - v.mean()]], capsize=3, label=lab if i == 1 else None)
        ax.text(i + off, v.max() + 3, f"{v.mean():.0f}", ha="center")
ax.axhline(100, color=RED, ls="--", lw=1, label="Target"); ax.set_xticks(range(3), list(groups)); ax.set_ylabel("Unmet demand, % of target")
ax.set_ylim(0, 175); ax.legend(ncol=3, fontsize=8); ax.spines[["top", "right"]].set_visible(False)
save(fig, "../figures/Figure8.png")

# sensitivity
s = pd.read_csv(R + "sensitivity_and_flu.csv")
names = {"hhs": "US", "italy": "Italy", "flu": "Influenza"}
lab = [f"{names[r.data]}: {r.setting.replace('tau', 'cap').replace('cap 0', 'cap 0%') if r.setting != 'tau 0' else 'cap 0%'}" for r in s.itertuples()]
lab = [l.replace("0%%", "0%") for l in lab]
fig, ax = plt.subplots(figsize=(6.4, 4.4))
for i, r in enumerate(s.itertuples()):
    if r.ci_lo > -50: ax.plot([r.ci_lo, r.ci_hi], [i, i], color=GREY, lw=1.5)
    ax.plot(r.DRO_vs_best_pct, i, "o", color=RED, ms=5)
ax.axvline(0, color="k", lw=.8); ax.axvline(-2, color=BLUE, ls="--", lw=1); ax.text(-1.9, -0.9, "usefulness bar (−2%)", color=BLUE, fontsize=8)
ax.set_yticks(range(len(s)), lab); ax.invert_yaxis(); ax.set_xlabel("Capacity needed by DRO relative to best non-DRO rule (%)"); ax.set_xlim(-3, 12)
ax.spines[["top", "right"]].set_visible(False)
save(fig, "../figures/Figure9.png")
