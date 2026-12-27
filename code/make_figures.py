"""Draw the two figures of the study from the files in ../results."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

reg = pd.read_csv("../results/regime_map.csv")
cells = [(0.005, 0), (0.005, 1), (0.03, 0), (0.03, 1)]
labels = [f"{100*t:g}% {'mixed' if h else 'identical'}" for t, h in cells]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
for a, col, title in zip(ax, ["DRO_feasible_vs_SAA_twin_pct", "DRO_feasible_vs_best_pct"], ["vs SAA twin", "vs best non-DRO"]):
    M = np.array([reg[(reg.tau == t) & (reg.heterogeneous == h)].sort_values("N")[col].to_numpy() for t, h in cells])
    a.imshow(M, cmap="RdBu_r", vmin=-7, vmax=7, aspect="auto")
    a.set_xticks(range(4), [10, 20, 45, 90]); a.set_yticks(range(4), labels); a.set_xlabel("N"); a.set_title(title)
    for i in range(4):
        for j in range(4):
            a.text(j, i, f"{M[i, j]:+.1f}", ha="center", va="center", fontsize=9)
fig.tight_layout(); fig.savefig("../figures/regime_map.png", dpi=300); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for a, name, title in zip(ax, ["network_real_tau0.005", "italy"], ["United States", "Italy"]):
    d = pd.read_csv(f"../results/{name}.csv").sort_values("beds_needed", ascending=False)
    label = (d.rule.str.replace("SAA+buffer buf-", "SAA + buffer, ", regex=False)
             .str.replace("DRO net-", "DRO, ", regex=False).str.replace("^net-", "SAA, ", regex=True)
             .str.replace("^SAA pooled$", "SAA, pooled", regex=True).str.replace("^SAA regional$", "SAA, regional", regex=True)
             .str.replace("^DRO ", "DRO, ", regex=True).str.replace("DRO, , ", "DRO, ", regex=False)
             .str.replace("^SAA\\+buffer ", "SAA + buffer, ", regex=True))
    a.barh(label, d.beds_needed, color=["#c0504d" if r.startswith("DRO") else "#8c8c8c" for r in d.rule])
    a.set_title(title); a.set_xlabel("Beds needed (DRO in red)")
fig.tight_layout(); fig.savefig("../figures/beds_needed.png", dpi=300); plt.close(fig)
