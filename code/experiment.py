"""Sensitivity analysis (costs, transfer cap) and influenza admissions.

Target: half of the unmet fraction without a pool on the validation period. A DRO rule counts as useful only if it
needs at least 2% less pool than the best non-DRO rule. Sensitivity runs use every fourth day.

Usage: python experiment.py run [flu|italy|hhs]     (repeat until "complete")
       python experiment.py report [flu|italy|hhs]
"""
import os, sys, time
import numpy as np, pandas as pd
from allocation import TAIL, required_pool, crc_index, validation_selected
from general import vertex_pieces, three_pieces, solve

LEVELS = np.array([.2, .35, .5, .6, .7, .8, .85, .9, .93, .96, .98, .995])
ABBR = dict(zip("""Alabama,Alaska,Arizona,Arkansas,California,Colorado,Connecticut,Delaware,District of Columbia,Florida,Georgia,Hawaii,Idaho,Illinois,Indiana,Iowa,Kansas,Kentucky,Louisiana,Maine,Maryland,Massachusetts,Michigan,Minnesota,Mississippi,Missouri,Montana,Nebraska,Nevada,New Hampshire,New Jersey,New Mexico,New York,North Carolina,North Dakota,Ohio,Oklahoma,Oregon,Pennsylvania,Puerto Rico,Rhode Island,South Carolina,South Dakota,Tennessee,Texas,Utah,Vermont,Virginia,Washington,West Virginia,Wisconsin,Wyoming""".split(","),
    "AL AK AZ AR CA CO CT DE DC FL GA HI ID IL IN IA KS KY LA ME MD MA MI MN MS MO MT NE NV NH NJ NM NY NC ND OH OK OR PA PR RI SC SD TN TX UT VT VA WA WV WI WY".split()))
HHS = [["CT","ME","MA","NH","RI","VT"], ["NJ","NY","PR"], ["DE","DC","MD","PA","VA","WV"],
       ["AL","FL","GA","KY","MS","NC","SC","TN"], ["IL","IN","MI","MN","OH","WI"], ["AR","LA","NM","OK","TX"],
       ["IA","KS","MO","NE"], ["CO","MT","ND","SD","UT","WY"], ["AZ","CA","HI","NV"], ["AK","ID","OR","WA"]]
ITA = [["Piemonte", "Valle d'Aosta", "Lombardia", "Liguria"],
       ["P.A. Bolzano", "P.A. Trento", "Veneto", "Friuli Venezia Giulia", "Emilia-Romagna"],
       ["Toscana", "Umbria", "Marche", "Lazio"], ["Abruzzo", "Molise", "Campania", "Puglia", "Basilicata", "Calabria"],
       ["Sicilia", "Sardegna"]]

def prepare(wide, hor, lags, vol_n, win, train_end, val, test_from, months=None, offset=5.0, step=1, areas=None):
    dates, Y, names = wide.index, wide.to_numpy(float), list(wide.columns)
    T, R = Y.shape
    rel = np.zeros((T, R)); rel[1:] = (Y[1:] - Y[:-1]) / (Y[:-1] + offset)
    l1, l2 = lags
    def feat(t):
        nat = (Y[t].sum() - Y[t - l1].sum()) / (Y[t - l1].sum() + offset)
        return np.c_[np.ones(R), (Y[t] - Y[t - l1]) / (Y[t - l1] + offset), (Y[t] - Y[t - l2]) / (Y[t - l2] + offset),
                     np.full(R, nat)]
    vol = lambda t: np.abs(rel[t - vol_n + 1:t + 1]).mean(0)
    start = max(l2, vol_n)
    train = [t for t in range(start, T - hor) if dates[t + hor] <= pd.Timestamp(train_end)]
    X = np.vstack([feat(t) for t in train])
    g = np.concatenate([(Y[t + hor] - Y[t]) / (Y[t] + offset) for t in train])
    beta = np.linalg.lstsq(X, g, rcond=None)[0]
    V = np.concatenate([vol(t) for t in train])
    sig = np.linalg.lstsq(np.c_[np.ones(len(V)), V], np.abs(g - X @ beta), rcond=None)[0]
    F, Sg, Z = (np.full((T, R), np.nan) for _ in range(3))
    for t in range(start, T):
        F[t] = Y[t] + (Y[t] + offset) * (feat(t) @ beta)
        Sg[t] = (Y[t] + offset) * np.maximum(sig[0] + sig[1] * vol(t), 0.01)
        if t + hor < T:
            if len(dates) < 2 or (dates[t + hor] - dates[t]) == hor * pd.Series(dates).diff().median():
                Z[t] = (Y[t + hor] - F[t]) / Sg[t]
    days = np.array([t for t in range(start + hor + win, T - hor) if dates[t] >= pd.Timestamp(val[0])])
    day = dates[days]
    v = (day >= val[0]) & (day <= val[1]); te = day >= test_from
    if months:
        te = te & np.isin(day.month, months)
    keep = np.flatnonzero(v | te)[::step]
    groups = [np.array([names.index(n) for n in a if n in names]) for a in areas]
    assert sorted(np.concatenate(groups).tolist()) == list(range(R))
    return dict(Y=Y, F=F, Sg=Sg, Z=Z, R=R, hor=hor, win=win, groups=groups, days=days[keep],
                val=v[keep], test=te[keep], all_days=days, all_val=v, all_test=te)

def load(name, step):
    if name == "hhs":
        from hhs_data import Y, F, Sg, Z, dates, wide
        d = dates[np.arange(111, len(dates) - 7)]
        days = np.arange(111, len(dates) - 7)[d >= "2021-05-01"]
        day = dates[days]; v = (day >= "2021-05-01") & (day <= "2021-10-24"); te = day >= "2021-11-01"
        keep = np.flatnonzero(v | te)[::step]
        names = list(wide.columns)
        return dict(Y=Y, F=F, Sg=Sg, Z=Z, R=Y.shape[1], hor=7, win=90, days=days[keep], val=v[keep], test=te[keep],
                    groups=[np.array([names.index(s) for s in g if s in names]) for g in HHS])
    if name == "italy":
        w = pd.read_csv("../data/italy_icu_regions.csv", parse_dates=["date"]).pivot(
            index="date", columns="region", values="icu_patients").loc["2020-09-01":"2022-07-28"]
        return prepare(w, 7, (7, 14), 14, 90, "2021-01-31", ("2021-05-01", "2021-10-24"), "2021-11-01",
                       step=step, areas=ITA)
    w = pd.read_csv("../data/flu_admissions_states.csv", parse_dates=["date"]).pivot(
        index="date", columns="region", values="admissions").dropna()
    w.columns = [ABBR[c] for c in w.columns]
    return prepare(w, 1, (1, 2), 4, 26, "2023-08-31", ("2023-10-01", "2024-04-30"), "2024-11-01",
                   months=[10, 11, 12, 1, 2, 3, 4, 5], step=step, areas=HHS)

BASE = dict(b=5.0, h=1.0, c=1.0, tau=0.005)
SETTINGS = {"base": {}, "tau 0": dict(tau=0.0), "tau 2%": dict(tau=0.02), "b=3": dict(b=3.0), "b=10": dict(b=10.0),
            "c=0.25": dict(c=0.25), "c=3": dict(c=3.0)}
RUNS = [("flu", "base", 1, [0.1, 0.25, 0.5, 1.0])]
RUNS += [("italy", s, 4, [0.1, 0.5, 1.0]) for s in list(SETTINGS) + ["regional costs"]]
RUNS += [("hhs", s, 4, [0.1, 0.5, 1.0]) for s in SETTINGS]

def rules(grid):
    out = []
    for tag in ("regional", "pooled"):
        out.append((f"SAA {tag}", tag, 0.0, 0.0))
        out += [(f"DRO {tag}|{c}", tag, c, 0.0) for c in grid]
        out += [(f"SAA+buffer {tag}|{c}", tag, 0.0, c) for c in grid]
    return out

class Problem:
    def __init__(self, data, setting):
        self.d = data
        self.iters = 250 if data["win"] == 26 else 200
        p = {**BASE, **SETTINGS.get(setting, {})}
        R = data["R"]
        self.tau, self.h = p["tau"], p["h"]
        self.hetero = setting == "regional costs"
        self.b = np.resize([3.0, 5.0, 8.0], R) if self.hetero else np.full(R, p["b"])
        self.weight = self.b / self.b.mean()
        self.pieces = []
        for g in data["groups"]:
            n = len(g)
            if self.hetero:
                self.pieces.append(vertex_pieces(self.b[g], np.full(n, p["h"]), np.full(n, .5), np.full(n, .5)))
            else:
                self.pieces.append(three_pieces(n, p["b"], p["h"], p["c"]))

    def kappa(self, t):
        return np.array([self.tau * self.d["Y"][t, g].sum() for g in self.d["groups"]])

    def window(self, t, tag):
        d = self.d
        past = d["Z"][:t - d["hor"] + 1]
        res = past[~np.isnan(past).any(1)][-d["win"]:]      # latest residuals whose horizon is exact
        if tag == "regional":
            return res
        return np.quantile(res, (res.argsort(0).argsort(0) + 0.5) / len(res))

    def path(self, t, tag, rho, buf):
        d = self.d
        f, s, e, kap = d["F"][t], d["Sg"][t], d["Y"][t], self.kappa(t)
        xi = self.window(t, tag) + buf
        Q = np.quantile(xi, LEVELS, axis=0)
        B = self.b.mean()
        y = np.empty((len(LEVELS), d["R"]))
        for h, g in enumerate(d["groups"]):
            x = np.ascontiguousarray(xi[:, g])
            lo, up, mu = self.pieces[h]
            scale = self.b[g] + self.h
            for l, p in enumerate(LEVELS):
                start = np.ascontiguousarray(np.maximum(f[g] + s[g] * (Q[l, g] + rho), e[g]))
                y[l, g] = solve(start, e[g], f[g], s[g], x, rho, B - p * (B + self.h), kap[h], lo, up, mu, scale, self.iters)
        return y

    def loss(self, y, t):
        """Unmet fraction after capped transfers (weighted by b_j when costs differ); y is (levels, R)."""
        d = self.d
        x = d["Y"][t + d["hor"]][None, :] - y
        kap, out = self.kappa(t), 0.0
        for h, g in enumerate(d["groups"]):
            order = np.argsort(-self.weight[g], kind="stable")
            xh, w = x[:, g][:, order], self.weight[g][order]
            short = np.maximum(xh, 0)
            moved = np.minimum(np.minimum(short.sum(1), np.maximum(-xh, 0).sum(1)), kap[h])
            cum = np.cumsum(short, axis=1)
            used = np.minimum(cum, moved[:, None]) - np.minimum(cum - short, moved[:, None])
            out = out + ((short - used) * w).sum(1)
        return out / (d["Y"][t + d["hor"]] * self.weight).sum()

def grid_for(name):
    return {"hhs": np.arange(0, 30000.1, 10.0), "italy": np.arange(0, 6000.1, 2.0),
            "flu": np.arange(0, 60000.1, 10.0)}[name]

def cache(name, setting, rule):
    return f"../cache/x_{name}_{setting}_{rule}.npy".replace(" ", "").replace("%", "pc")

def selected():
    """Optional data-set filter given as second argument."""
    return [r for r in RUNS if len(sys.argv) < 3 or r[0] == sys.argv[2]]

def run():
    os.makedirs("../cache", exist_ok=True)
    start, data = time.time(), {}
    for name, setting, step, grid in selected():
        for rule, tag, rho, buf in rules(grid):
            file = cache(name, setting, rule)
            if os.path.exists(file):
                continue
            if time.time() - start > 225:
                sys.exit(f"stopped before {name} / {setting} / {rule}")
            if name not in data:
                data[name] = load(name, step)
            prob = Problem(data[name], setting)
            np.save(file, np.stack([prob.path(t, tag, rho, buf) for t in data[name]["days"]]))
    print("complete")

def evaluate(name, setting, step, grid, data):
    prob, S = Problem(data, setting), grid_for(name)
    Y, F, Sg, days = data["Y"], data["F"], data["Sg"], data["days"]

    def curve(y, t):
        e = Y[t]
        y = np.maximum.accumulate(np.maximum(y, e), axis=0)
        y = np.vstack([e, y, y[-1] + TAIL[:, None] * Sg[t]])
        total = (y - e).sum(1)
        return prob.loss(np.stack([np.interp(S, total, y[:, j]) for j in range(data["R"])], 1), t)

    curves = {r[0]: np.array([curve(y, t) for y, t in zip(np.load(cache(name, setting, r[0])), days)])
              for r in rules(grid)}
    curves["proportional"] = np.array([prob.loss(Y[t] + S[:, None] * Y[t] / Y[t].sum(), t) for t in days])
    curves["pooled quantile"] = np.array([curve(F[t] + Sg[t] * np.quantile(prob.window(t, "pooled"), LEVELS)[:, None], t)
                                          for t in days])
    if prob.hetero:                                   # cost-aware baseline: region-specific fractiles
        def aware(t):
            res, B = prob.window(t, "pooled"), prob.b.mean()
            nu = LEVELS * (B + prob.h) - B
            pj = np.clip((prob.b[None, :] + nu[:, None]) / (prob.b + prob.h), 0, 1)
            return F[t] + Sg[t] * np.stack([np.quantile(res[:, j], pj[:, j]) for j in range(data["R"])], 1)
        curves["cost-aware quantile"] = np.array([curve(aware(t), t) for t in days])
    val, test = data["val"], data["test"]
    alpha = 0.5 * curves["proportional"][val, 0].mean()
    chosen = {k: k for k in curves if "|" not in k}
    for tag in ("regional", "pooled"):
        chosen[f"DRO {tag}"] = min((f"DRO {tag}|{c}" for c in grid), key=lambda k: required_pool(curves[k][val], S, alpha))
        chosen[f"SAA+buffer {tag}"] = min([f"SAA {tag}"] + [f"SAA+buffer {tag}|{c}" for c in grid],
                                          key=lambda k: required_pool(curves[k][val], S, alpha))
    need = {n: required_pool(curves[k][test], S, alpha) for n, k in chosen.items()}
    non = min((n for n in need if not n.startswith("DRO")), key=need.get)
    dro = min((n for n in need if n.startswith("DRO")), key=need.get)
    rng = np.random.default_rng(7)
    n, BL = int(test.sum()), 4
    boot = [np.concatenate([np.arange(s, s + BL) for s in rng.integers(0, n - BL, n // BL + 1)])[:n] for _ in range(300)]
    diff = [100 * (required_pool(curves[chosen[dro]][test][i], S, alpha) /
                   max(required_pool(curves[chosen[non]][test][i], S, alpha), 1e-9) - 1) for i in boot]
    lo, hi = np.nanquantile([x for x in diff if np.isfinite(x) and x < 1000], [.025, .975])
    summary = dict(data=name, setting=setting, target_pct=round(100 * alpha, 3), test_periods=n, best_nonDRO=non,
                   nonDRO=round(need[non], 1), best_DRO=dro, DRO=round(need[dro], 1),
                   DRO_vs_best_pct=round(100 * (need[dro] / need[non] - 1), 2), ci_lo=round(lo, 2), ci_hi=round(hi, 2),
                   proportional=round(need["proportional"], 1))
    detail = [dict(data=name, setting=setting, rule=k, chosen=v, beds=round(need[k], 1),
                   test_unmet_at_S0=round(100 * curves[v][test, 0].mean(), 3)) for k, v in chosen.items()]
    pre = dict(data=name, setting=setting, **validation_selected(curves, chosen, val, test, S, alpha))
    return summary, detail, curves, chosen, alpha, S, pre

def report():
    data, summaries, details, crc, pres = {}, [], [], [], []
    suffix = "_" + sys.argv[2] if len(sys.argv) > 2 else ""
    for name, setting, step, grid in selected():
        if (name, step) not in data:
            data[(name, step)] = load(name, step)
        d = data[(name, step)]
        s, det, curves, chosen, alpha, S, pre = evaluate(name, setting, step, grid, d)
        summaries.append(s); details += det; pres.append(pre)
        if name == "flu":                             # weekly data: all periods kept, so CRC can be run
            hor, ncal, cap = d["hor"], 26, 0.5
            for rule, key in chosen.items():
                L = curves[key]
                for adaptive in (False, True):
                    a, got, beds, hist = alpha, [], [], {}
                    for i in np.flatnonzero(d["test"]):
                        if adaptive and (i - hor) in hist:
                            a = float(np.clip(a + 0.05 * (alpha - hist[i - hor]), cap / (ncal + 1), 5 * alpha))
                        j = crc_index(L[max(i - hor - ncal + 1, 0):i - hor + 1], a, cap)
                        hist[i] = L[i, j]; got.append(L[i, j]); beds.append(S[j])
                    crc.append(dict(rule=rule, adaptive=adaptive, target_pct=round(100 * alpha, 2),
                                    unmet_pct=round(100 * np.mean(got), 2), pool=round(np.mean(beds))))
    pd.DataFrame(summaries).to_csv(f"../results/sensitivity_and_flu{suffix}.csv", index=False)
    pd.DataFrame(details).to_csv(f"../results/sensitivity_and_flu_detail{suffix}.csv", index=False)
    pd.DataFrame(pres).to_csv(f"../results/validation_selected_sensitivity{suffix}.csv", index=False)
    print(pd.DataFrame(pres).to_string(index=False))
    if crc:
        pd.DataFrame(crc).to_csv(f"../results/flu_crc{suffix}.csv", index=False)
    print(pd.DataFrame(summaries).to_string(index=False))
    print(pd.DataFrame(details).query("data=='flu'")[["rule", "chosen", "beds"]].to_string(index=False) if any(r["data"] == "flu" for r in details) else "")
    print(pd.DataFrame(crc).to_string(index=False))

if __name__ == "__main__":
    run() if sys.argv[1] == "run" else report()
