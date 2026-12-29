"""Quality-improvement / guideline-adherence framing feasibility assessment (evaluation only)."""
import os
import warnings; warnings.filterwarnings("ignore")
import pandas as pd, numpy as np
import statsmodels.formula.api as smf

DATA_DIR = os.environ.get("PIC_DATA_DIR", "data")
OUT_DIR = os.environ.get("PIC_OUT_DIR", "results")
os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_csv(os.path.join(DATA_DIR, "pn_cohort2.csv"))
df["male"] = (df["gender"].astype(str).str.upper().str[0]=="M").astype(int)
d = df[df.dbil_max_umol.notna()].copy()
d["delay"] = (d.age_pn_start_d>3).astype(int)
out=[]
def P(s=""): out.append(str(s))

P("# QI / guideline-adherence framing feasibility (evaluation only, no manuscript change)")
P()
P(f"Main cohort n={len(d)} (with direct bilirubin); with calculable PN initiation n={len(df)}")
P()

# 1) by birth weight
P("## 1. Initiation timing stratified by birth weight")
P()
bins=[0,1.5,2.5,4.0,10]
d["bwgrp"]=pd.cut(d.bw_kg,bins=bins,labels=["<1.5 kg","1.5-2.5 kg","2.5-4.0 kg",">4.0 kg"])
tab=d.groupby("bwgrp",observed=True).apply(lambda g: pd.Series({
    "n":len(g),
    "le24h":round((g.age_pn_start_d<=1).mean()*100,1),
    "le48h":round((g.age_pn_start_d<=2).mean()*100,1),
    "le72h":round((g.age_pn_start_d<=3).mean()*100,1),
    "med_age":round(g.age_pn_start_d.median(),1),
}), include_groups=False)
P("| Birth weight | n | <=24 h % | <=48 h % | <=72 h % | Median age (d) |")
P("|---|---|---|---|---|---|")
for i,r in tab.iterrows():
    P(f"| {i} | {int(r.n)} | {r.le24h} | {r.le48h} | {r.le72h} | {r.med_age} |")
P()

# 2) what predicts delay
P("## 2. Factors associated with delayed initiation (outcome = delay >3 d)")
P()
m = smf.logit("delay ~ bw_kg + male + preterm + sepsis + nec + surgery", data=d).fit(disp=0)
P("| Variable | OR (95%CI) | p |")
P("|---|---|---|")
for t in ["bw_kg","male","preterm","sepsis","nec","surgery"]:
    b,se,p = m.params[t], m.bse[t], m.pvalues[t]
    P(f"| {t} | {np.exp(b):.2f} ({np.exp(b-1.96*se):.2f}-{np.exp(b+1.96*se):.2f}) | {p:.3f} |")
P(f"\nPseudo R2 = {m.prsquared:.3f} (lower indicates less explainable variation)")
P()

# 3) delay vs downstream outcomes
P("## 3. Delayed initiation versus downstream outcomes (QI-relevant metrics)")
P()
def med(col, g):
    s=d.loc[d.delay==g,col].dropna()
    return f"{s.median():.1f} ({s.quantile(.25):.1f}-{s.quantile(.75):.1f})"
P("| Outcome | Delayed (n=232) | Early (n=204) |")
P("|---|---|---|")
for col,lab in [("pn_days_span","PN duration (d)"),("los_days","Length of stay (d)")]:
    P(f"| {lab} | {med(col,1)} | {med(col,0)} |")
P(f"| Died % | {d.loc[d.delay==1,'died'].mean()*100:.1f} | {d.loc[d.delay==0,'died'].mean()*100:.1f} |")
P()

# 4) subgroup sizes if restricted to likely-preterm proxies
P("## 4. Subgroups restricted to likely-preterm proxies (main guideline target population)")
P()
for lab, sub in [("BW <2.5 kg", d[d.bw_kg<2.5]), ("BW <1.5 kg", d[d.bw_kg<1.5]),
                 ("ICD preterm P07", d[d.preterm==1])]:
    P(f"- {lab}: n={len(sub)}, <=24 h {(sub.age_pn_start_d<=1).mean()*100:.1f}%, <=48 h {(sub.age_pn_start_d<=2).mean()*100:.1f}%, median {sub.age_pn_start_d.median():.1f} d")
P()

# 5) first-day dose vs guideline threshold (within those started day 0-1)
P("## 5. Guideline threshold comparison: first-day dose among day 0-1 initiators")
P()
early = d[d.age_pn_start_d<=1]
P(f"- Initiated <=1 d: n={len(early)}")
P(f"- Median first-day amino acids {early.aa_first_gkgd.median():.2f} g/kg/d (IQR {early.aa_first_gkgd.quantile(.25):.2f}-{early.aa_first_gkgd.quantile(.75):.2f})")
P(f"- Reaching ESPGHAN minimum 1.5 g/kg/d: {(early.aa_first_gkgd>=1.5).sum()}/{len(early)} = {(early.aa_first_gkgd>=1.5).mean()*100:.1f}%")
P(f"- Reaching 2.5 g/kg/d (day-2 target): {(early.aa_first_gkgd>=2.5).sum()}/{len(early)} = {(early.aa_first_gkgd>=2.5).mean()*100:.1f}%")
P()

txt="\n".join(out)
open(os.path.join(OUT_DIR, "results_qi_feasibility.md"),"w",encoding="utf-8").write(txt)
print(txt)
