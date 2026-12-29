"""Subgroup analyses, stratified analyses and E-value (addressing confounding by indication)."""
import os
import warnings; warnings.filterwarnings("ignore")
import pandas as pd, numpy as np
import statsmodels.formula.api as smf

DATA_DIR = os.environ.get("PIC_DATA_DIR", "data")
OUT_DIR = os.environ.get("PIC_OUT_DIR", "results")
os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_csv(os.path.join(DATA_DIR, "pn_cohort2.csv"))
d = df[df["dbil_max_umol"].notna()].copy()
d["delay"] = (d["age_pn_start_d"]>3).astype(int)
out=[]
def P(s=""): out.append(str(s))

def fit(f, data):
    return smf.logit(f, data=data).fit(disp=0)
def get(m, term="delay"):
    b,se,p = m.params[term], m.bse[term], m.pvalues[term]
    return np.exp(b), np.exp(b-1.96*se), np.exp(b+1.96*se), p

def evalue(orv, p0):
    """VanderWeele E-value for odds ratio; p0 = risk in unexposed."""
    if orv is None or not np.isfinite(orv) or orv <= 0: return np.nan
    o = orv if orv >= 1 else 1/orv
    rr = o / (1 - p0 + p0*o)
    if rr < 1: rr = 1/rr
    return rr + np.sqrt(rr*(rr-1))

P("# Subgroup analysis and E-value (addressing feeding-confounding concerns)")
P()
P(f"Full sample n={len(d)}, PNAC={int(d.pnac_main.sum())}, event rate in non-delayed p0={d.loc[d.delay==0,'pnac_main'].mean():.3f}")
P()

# ---- main model baseline
m0 = fit("pnac_main ~ delay + bw_kg + sepsis + nec + surgery", d)
o0 = get(m0)
P("## 0. Main model (reference)")
P(f"- Delayed initiation >3 d: OR {o0[0]:.2f} ({o0[1]:.2f}-{o0[2]:.2f}), p={o0[3]:.3f}")
P()

# ---- subgroup analyses
P("## 1. Subgroup analyses: excluding possible feeding-failure-related cases")
P()
P("| Analysis set | n | Events | OR (95%CI) | p | Covariates |")
P("|---|---|---|---|---|---|")
subs = [
 ("All (main model)", d, "bw_kg + sepsis + nec + surgery"),
 ("Excluding NEC (P77)", d[d.nec==0], "bw_kg + sepsis + surgery"),
 ("Excluding surgery", d[d.surgery==0], "bw_kg + sepsis + nec"),
 ("Excluding NEC or surgery", d[(d.nec==0)|(d.surgery==0)], "bw_kg + sepsis"),
 ("Excluding NEC and surgery", d[(d.nec==0)&(d.surgery==0)], "bw_kg + sepsis"),
]
subres={}
for lab, sub, cov in subs:
    try:
        m = fit(f"pnac_main ~ delay + {cov}", sub)
        o = get(m)
        subres[lab]=(sub, o)
        P(f"| {lab} | {len(sub)} | {int(sub.pnac_main.sum())} | {o[0]:.2f} ({o[1]:.2f}-{o[2]:.2f}) | {o[3]:.3f} | {cov} |")
    except Exception as e:
        P(f"| {lab} | {len(sub)} | {int(sub.pnac_main.sum())} | Did not converge | - | {cov} |")
P()

# ---- stratified
P("## 2. Stratified analyses")
P()
P("| Stratum | n | Events | OR (95%CI) | p |")
P("|---|---|---|---|---|")
strata = [
 ("No sepsis", d[d.sepsis==0]),
 ("Sepsis", d[d.sepsis==1]),
 ("BW <1.5 kg", d[d.bw_kg<1.5]),
 ("BW >=1.5 kg", d[d.bw_kg>=1.5]),
 ("Preterm (P07)", d[d.preterm==1]),
 ("Not preterm", d[d.preterm==0]),
]
for lab, sub in strata:
    try:
        if sub.pnac_main.sum() < 5 or sub.delay.nunique()<2:
            P(f"| {lab} | {len(sub)} | {int(sub.pnac_main.sum())} | Too few events | - |"); continue
        m = fit("pnac_main ~ delay + bw_kg", sub)
        o = get(m)
        P(f"| {lab} | {len(sub)} | {int(sub.pnac_main.sum())} | {o[0]:.2f} ({o[1]:.2f}-{o[2]:.2f}) | {o[3]:.3f} |")
    except Exception:
        P(f"| {lab} | {len(sub)} | {int(sub.pnac_main.sum())} | Did not converge | - |")
P()

# ---- E-value
P("## 3. E-value (robustness to unmeasured confounding)")
P()
P(f"Event rate in unexposed p0 = {d.loc[d.delay==0,'pnac_main'].mean():.4f}")
P()
P("| Estimate | OR | E-value (point) | E-value (CI lower bound) |")
P("|---|---|---|---|")
p0 = d.loc[d.delay==0,'pnac_main'].mean()
rows=[("Main model (adjusted)", o0[0], o0[1])]
mc = fit("pnac_main ~ delay", d); oc=get(mc)
rows.append(("Crude OR", oc[0], oc[1]))
for lab, orv, lo in rows:
    ev = evalue(orv, p0)
    evlo = evalue(lo, p0) if lo>1 else 1.0
    P(f"| {lab} | {orv:.2f} | **{ev:.2f}** | {evlo:.2f} |")
P()
P("> Interpretation: the E-value is the minimum strength of association that an unmeasured")
P("> confounder would need with both the exposure and the outcome to fully explain away the observed effect.")
P("> As a rule of thumb, E-value > 2 suggests reasonable robustness; < 1.5 indicates fragility.")
P()

# ---- subgroup + evalue summary
if "Excluding NEC and surgery" in subres:
    sub, o = subres["Excluding NEC and surgery"]
    ev = evalue(o[0], d.loc[d.delay==0,'pnac_main'].mean())
    P(f"E-value after excluding NEC and surgery: {ev:.2f} (OR {o[0]:.2f})")
    P()

txt="\n".join(out)
open(os.path.join(OUT_DIR, "results_subgroups_evalue.md"),"w",encoding="utf-8").write(txt)
print(txt)
