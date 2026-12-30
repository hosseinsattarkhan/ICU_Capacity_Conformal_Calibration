"""Result tables of the manuscript (synthetic, confirmation, US, Italy, influenza, sensitivity, validation-selected)."""
import numpy as np, pandas as pd

def md(head, rows):
    cells = [[str(x) for x in r] for r in [head] + list(rows)]
    w = []
    for col in zip(*cells):                    # relative column widths from the longest word
        word = max(len(t) for c in col for t in c.split())
        w.append(3 * max(word + 2, 8, min(22, max(len(c) for c in col[1:]))))
    lines = ["| " + " | ".join(r) + " |" for r in cells]
    return "\n".join([lines[0], "|" + "|".join("-" * n for n in w) + "|"] + lines[1:])

reg = pd.read_csv("../results/regime_map.csv")
t_reg = md(["Cap", "Regions", "N", "vs SAA twin (%)", "vs best non-DRO (%)"],
           [(f"{100*r.tau:g}%", "mixed" if r.heterogeneous else "identical", r.N,
             f"{r.DRO_feasible_vs_SAA_twin_pct:+.1f}", f"{r.DRO_feasible_vs_best_pct:+.1f}") for r in reg.itertuples()])
con = pd.read_csv("../results/confirm_cell.csv")
t_con = md(["N", "Best non-DRO", "Beds", "Best DRO", "Beds", "Difference % (s.e.)"],
           [(r.N, r.best_nonDRO, r.beds, r.best_DRO, r.DRO_beds, f"{r.DRO_minus_nonDRO_pct:+.2f} ({r.se:.2f})") for r in con.itertuples()])
NAMES = {"proportional": "Proportional", "common quantile": "Pooled quantile", "net-pooled": "SAA, pooled",
         "net-regional": "SAA, regional", "DRO net-pooled": "DRO, pooled", "DRO net-regional": "DRO, regional",
         "SAA+buffer buf-pooled": "SAA + buffer, pooled", "SAA+buffer buf-regional": "SAA + buffer, regional",
         "SAA pooled": "SAA, pooled", "SAA regional": "SAA, regional", "DRO pooled": "DRO, pooled",
         "DRO regional": "DRO, regional", "SAA+buffer pooled": "SAA + buffer, pooled",
         "SAA+buffer regional": "SAA + buffer, regional"}
hhs = pd.read_csv("../results/network_real_tau0.005.csv")
t_hhs = md(["Rule", "Beds needed", "vs best non-DRO (%)", "95% interval (beds)", "Static CRC unmet (%)", "CRC beds"],
           [(NAMES[r.rule], int(r.beds_needed), f"{r._4:+.1f}" if False else f"{r.pct_vs_best_nonDRO:+.1f}",
             f"{r.ci_lo_beds:.0f} to {r.ci_hi_beds:.0f}", f"{r.crc_unmet_pct:.2f}", int(r.crc_beds)) for r in hhs.itertuples()])
ita = pd.read_csv("../results/italy.csv"); ada = pd.read_csv("../results/italy_adaptive.csv").set_index("rule")
t_ita = md(["Rule", "Beds needed", "vs best non-DRO (%)", "Static CRC unmet (%)", "Adaptive unmet (%)"],
           [(NAMES[r.rule], f"{r.beds_needed:.1f}", f"{r.pct_vs_best_nonDRO:+.1f}", f"{r.crc_unmet_pct:.2f}",
             f"{ada.loc[r.rule, 'adaptive_unmet_pct']:.2f}") for r in ita.itertuples()])

det = pd.read_csv("../results/sensitivity_and_flu_detail.csv")
fl = det[det.data == "flu"].sort_values("beds")
ref = pd.read_csv("../results/sensitivity_and_flu.csv")
fref = ref[ref.data == "flu"].nonDRO.iloc[0]
crc = pd.read_csv("../results/flu_crc.csv").set_index(["rule", "adaptive"])
NAMES["pooled quantile"] = "Pooled quantile"
t_flu = md(["Rule", "Capacity needed", "vs best non-DRO (%)", "Static CRC unmet (%)", "Adaptive unmet (%)"],
           [(NAMES[r.rule], f"{r.beds:.0f}", f"{100*(r.beds/fref-1):+.1f}", f"{crc.loc[(r.rule, False), 'unmet_pct']:.2f}",
             f"{crc.loc[(r.rule, True), 'unmet_pct']:.2f}") for r in fl.itertuples()])
LAB = {"hhs": "United States", "italy": "Italy", "flu": "Influenza"}
NAMES["cost-aware quantile"] = "Cost-aware quantile"
VS = pd.read_csv("../results/validation_selected_sensitivity.csv").set_index(["data", "setting"])
t_sens = md(["Data", "Setting", "Best non-DRO", "Capacity", "Best DRO", "Difference (%)", "95% interval (%)", "Validation-selected (%)"],
            [(LAB[r.data], r.setting.replace('tau', 'cap').replace('cap 0', 'cap 0%'), NAMES[r.best_nonDRO], f"{r.nonDRO:.0f}" if r.data != "italy" else f"{r.nonDRO:.1f}",
              f"{r.DRO:.0f}" if r.data != "italy" else f"{r.DRO:.1f}", f"{r.DRO_vs_best_pct:+.1f}",
              "not informative" if r.ci_lo < -50 else f"{r.ci_lo:+.1f} to {r.ci_hi:+.1f}", f"{VS.loc[(r.data, r.setting), 'DRO_vs_nonDRO_pct']:+.2f}") for r in ref.itertuples()])
sel = []
for lab, key, row in (("United States", "hhs", None), ("Italy", "italy", None), ("Influenza", "sensitivity", "flu")):
    v = pd.read_csv(f"../results/validation_selected_{key}.csv")
    v = v[v.data == row].iloc[0] if row else v.iloc[0]
    nice = lambda n: NAMES.get(n, n)
    sel.append((lab, nice(v.val_nonDRO), f"{v.test_beds_nonDRO:.1f}", nice(v.val_DRO), f"{v.test_beds_DRO:.1f}", f"{v.DRO_vs_nonDRO_pct:+.2f}"))
t_select = md(["Data", "Non-DRO rule chosen", "Test need", "DRO rule chosen", "Test need", "Difference (%)"], sel)
out = [("Synthetic regime map", t_reg), ("Confirmation", t_con), ("United States", t_hhs), ("Italy", t_ita),
       ("Influenza", t_flu), ("Sensitivity", t_sens), ("Validation-selected comparisons", t_select)]
open("../results/tables.md", "w").write("".join(f"## {n}\n\n{t}\n\n" for n, t in out))
print("written ../results/tables.md")
