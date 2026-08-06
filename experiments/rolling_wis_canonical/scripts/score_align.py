"""Item 2 scoring: WIS + decomposition + coverage + bias per
(origin, horizon, model, engine); block bootstrap over origins for pairwise
comparisons vs M3-NUTS; gating experiment. Outputs:
  results/item2/scores.csv           per-forecast scores
  results/item2/bootstrap_relwis.csv bootstrap summary
  results/item2/gating.csv           gating comparison
"""
import numpy as np
import pandas as pd

from epiradar_core.scoring import weighted_interval_score, interval_coverage

OUT = "results/alignment_b"
fc = pd.read_csv(f"{OUT}/forecasts.csv")
weekly = pd.read_csv("data/alignment/owid_jpn_xbb_2022W44_2023W26.csv")
C = weekly["new_cases"].to_numpy(dtype=float)

rows = []
for (o, h, m, e), g in fc.groupby(["origin", "horizon", "model", "engine"]):
    y = C[o - 1 + h]  # week index: origin w0 (1-indexed) -> forecast week w0+h
    s = weighted_interval_score(g, y)
    rows.append(dict(
        origin=o, horizon=h, model=m, engine=e, y=float(y),
        wis=s["wis"], dispersion=s["dispersion"], under=s["under"],
        over=s["over"],
        cov50=interval_coverage(g, y, 0.50),
        cov95=interval_coverage(g, y, 0.95),
        bias=float(g.loc[np.isclose(g["quantile"], 0.5), "value"].iloc[0]) - y,
    ))
scores = pd.DataFrame(rows)
scores.to_csv(f"{OUT}/scores.csv", index=False)
print("scores:", scores.shape)

# ---------- pairwise bootstrap vs M3-NUTS (resample origins) ----------------
rng = np.random.default_rng(42)
B = 1000
ref = ("M3", "NUTS")
others = [("naive", "point"), ("cori", "poisson"), ("M1", "NUTS"),
          ("M3", "EAKF")]
origins = np.sort(scores["origin"].unique())

piv = scores.pivot_table(index=["origin", "horizon"],
                         columns=["model", "engine"], values="wis")

boot_rows = []
for om, oe in others:
    diffs = piv[(om, oe)].to_numpy() - piv[ref].to_numpy()  # per forecast
    ratio_obs = piv[(om, oe)].mean() / piv[ref].mean()
    # bootstrap: resample origins, keep all horizons per origin
    rel = np.zeros(B)
    diff = np.zeros(B)
    mat_o = piv[(om, oe)].unstack("origin")
    mat_r = piv[ref].unstack("origin")
    for b in range(B):
        oo = rng.choice(origins, size=len(origins), replace=True)
        rel[b] = mat_o[oo].to_numpy().mean() / mat_r[oo].to_numpy().mean()
        diff[b] = (mat_o[oo].to_numpy() - mat_r[oo].to_numpy()).mean()
    boot_rows.append(dict(
        comparison=f"M3-NUTS vs {om}-{oe}",
        rel_wis_other_over_m3=float(ratio_obs),
        rel_ci_lo=float(np.percentile(rel, 2.5)),
        rel_ci_hi=float(np.percentile(rel, 97.5)),
        mean_wis_diff=float(diffs.mean()),
        diff_ci_lo=float(np.percentile(diff, 2.5)),
        diff_ci_hi=float(np.percentile(diff, 97.5)),
    ))
boot = pd.DataFrame(boot_rows)
boot.to_csv(f"{OUT}/bootstrap_relwis.csv", index=False)
print(boot.to_string(index=False))

# ---------- gating experiment ----------------------------------------------
# rule: origin flagged (k unidentifiable) if >=2 zero-report weeks in last 4
# weeks OR mean incidence of last 4 weeks < 1000/week -> use M1 forecast.
flag = {}
for o in origins:
    last4 = C[o - 4: o]
    flag[o] = bool((last4 == 0).sum() >= 2 or last4.mean() < 1000)
print("gated origins (use M1):", [int(o) for o in origins if flag[o]])

m3 = scores[(scores.model == "M3") & (scores.engine == "NUTS")].set_index(
    ["origin", "horizon"])
m1 = scores[(scores.model == "M1") & (scores.engine == "NUTS")].set_index(
    ["origin", "horizon"])
gate = m3.copy()
for o in origins:
    if flag[o]:
        gate.loc[o, ["wis", "dispersion", "under", "over", "cov50", "cov95",
                     "bias"]] = m1.loc[o, ["wis", "dispersion", "under",
                                           "over", "cov50", "cov95",
                                           "bias"]].to_numpy()

res = dict(
    n_gated=int(sum(flag.values())),
    wis_m3_all=float(m3["wis"].mean()),
    wis_gated=float(gate["wis"].mean()),
    cov95_m3_all=float(m3["cov95"].mean()),
    cov95_gated=float(gate["cov95"].mean()),
    cov50_m3_all=float(m3["cov50"].mean()),
    cov50_gated=float(gate["cov50"].mean()),
)
# bootstrap CI for WIS improvement (gated - m3), resample origins
mat_g = gate["wis"].unstack("origin")
mat_m = m3["wis"].unstack("origin")
d = np.zeros(B)
for b in range(B):
    oo = rng.choice(origins, size=len(origins), replace=True)
    d[b] = mat_g[oo].to_numpy().mean() - mat_m[oo].to_numpy().mean()
res.update(diff_ci_lo=float(np.percentile(d, 2.5)),
           diff_ci_hi=float(np.percentile(d, 97.5)))
pd.DataFrame([res]).to_csv(f"{OUT}/gating.csv", index=False)
print(res)

# ---------- aggregate table for summary -------------------------------------
agg = scores.groupby(["model", "engine"]).agg(
    mean_wis=("wis", "mean"), med_wis=("wis", "median"),
    dispersion=("dispersion", "mean"), under=("under", "mean"),
    over=("over", "mean"), cov50=("cov50", "mean"), cov95=("cov95", "mean"),
    bias=("bias", "mean")).reset_index()
agg.to_csv(f"{OUT}/scores_agg.csv", index=False)
print(agg.to_string(index=False))

agg_h = scores.groupby(["model", "engine", "horizon"]).agg(
    mean_wis=("wis", "mean"), cov95=("cov95", "mean"),
    cov50=("cov50", "mean")).reset_index()
agg_h.to_csv(f"{OUT}/scores_by_horizon.csv", index=False)
print("DONE")
