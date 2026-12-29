"""Exposure reconstruction: cumulative PN dose versus initiation timing."""
import os
import warnings; warnings.filterwarnings("ignore")
import pandas as pd, numpy as np
import statsmodels.formula.api as smf

DATA_DIR = os.environ.get("PIC_DATA_DIR", "data")
OUT_DIR = os.environ.get("PIC_OUT_DIR", "results")
os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_csv(os.path.join(DATA_DIR, "pn_cohort2.csv"))
df["male"] = (df["gender"].astype(str).str.upper().str[0]=="M").astype(int)
d = df[df["dbil_max_umol"].notna()].copy()
d["delay"] = (d["age_pn_start_d"]>3).astype(int)
d["aa10"] = d["aa_cum_gkg"]/10.0
d["lipid10"] = d["lipid_cum_gkg"]/10.0
out=[]
def P(s=""): out.append(str(s))

P("# Exposure reconstruction: cumulative PN dose vs initiation timing")
P()
P(f"Analytic sample n={len(d)}, PNAC={int(d.pnac_main.sum())}, with lipid={int(d.lipid_cum_gkg.notna().sum())}")
P()

P("## 1. Spearman correlation between exposures")
P()
cols = ["age_pn_start_d","aa_cum_gkg","lipid_cum_gkg","pn_days_span","aa_first_gkgd"]
c = d[cols].corr(method="spearman").round(2)
P("| | " + " | ".join(cols) + " |")
P("|---"*(len(cols)+1) + "|")
for i in cols:
    P(f"| {i} | " + " | ".join(f"{c.loc[i,j]:.2f}" for j in cols) + " |")
P()

def fit(f, data=d):
    return smf.logit(f, data=data).fit(disp=0)
def row(m, term):
    b,se,p = m.params[term], m.bse[term], m.pvalues[term]
    return f"{np.exp(b):.2f} ({np.exp(b-1.96*se):.2f}-{np.exp(b+1.96*se):.2f}), p={p:.3f}"

P("## 2. Odds ratios for each exposure (outcome = pnac_main)")
P()
P("| Exposure (unit) | Crude OR | +BW | +BW+sepsis+NEC+surgery |")
P("|---|---|---|---|")
expos = [("delay","Delayed initiation >3 d"),("age_pn_start_d","Age at initiation (per +1 d)"),
         ("aa10","Cumulative amino acids (per +10 g/kg)"),("lipid10","Cumulative lipid (per +10 g/kg)"),
         ("aa_first_gkgd","First-day amino acids (per +1 g/kg/d)")]
for x,lab in expos:
    try:
        m1=fit(f"pnac_main ~ {x}"); m2=fit(f"pnac_main ~ {x} + bw_kg")
        m3=fit(f"pnac_main ~ {x} + bw_kg + sepsis + nec + surgery")
        P(f"| {lab} | {row(m1,x)} | {row(m2,x)} | {row(m3,x)} |")
    except Exception as e:
        P(f"| {lab} | failed: {e} | - | - |")
P()

P("## 3. Can cumulative amino acids be separated from PN duration?")
P()
m_a = fit("pnac_main ~ aa10 + bw_kg + sepsis + nec + surgery")
m_b = fit("pnac_main ~ aa10 + pn_days_span + bw_kg + sepsis + nec + surgery")
P(f"- Without PN duration: cumulative amino acids per +10 g/kg -> OR {row(m_a,'aa10')}")
P(f"- With PN duration: cumulative amino acids per +10 g/kg -> OR {row(m_b,'aa10')}; PN duration per +1 d -> OR {row(m_b,'pn_days_span')}")
P()

P("## 4. Cumulative amino acid quartiles (dose-response)")
P()
d2 = d[d.aa_cum_gkg.notna()].copy()
d2["q"] = pd.qcut(d2.aa_cum_gkg, 4, labels=["Q1","Q2","Q3","Q4"])
tab = d2.groupby("q", observed=True).agg(n=("pnac_main","size"), pnac=("pnac_main","sum"),
                                          aa=("aa_cum_gkg","median"), span=("pn_days_span","median"))
tab["rate"] = (tab.pnac/tab.n*100).round(1)
P("| Quartile | n | PNAC | Incidence % | Median cumulative AA | Median PN days |")
P("|---|---|---|---|---|---|")
for i,r in tab.iterrows():
    P(f"| {i} | {int(r.n)} | {int(r.pnac)} | {r.rate} | {r.aa:.1f} | {int(r.span)} |")
d2["q4"] = (d2.q=="Q4").astype(int)
try:
    mq = fit("pnac_main ~ q4 + bw_kg + sepsis + nec + surgery", d2)
    P()
    P(f"Adjusted OR for Q4 vs Q1-Q3: {row(mq,'q4')}")
except Exception as e:
    P(f"Quartile model failed: {e}")
P()

P("## 5. Lipid subgroup")
P()
dl = d[d.lipid_cum_gkg.notna()].copy()
try:
    ml1 = fit("pnac_main ~ lipid10", dl)
    ml2 = fit("pnac_main ~ lipid10 + bw_kg + sepsis + nec + surgery", dl)
    P(f"- Crude: per +10 g/kg -> OR {row(ml1,'lipid10')}")
    P(f"- Adjusted: per +10 g/kg -> OR {row(ml2,'lipid10')}")
except Exception as e:
    P(f"Failed: {e}")

txt="\n".join(out)
open(os.path.join(OUT_DIR, "results_exposure.md"),"w",encoding="utf-8").write(txt)
print(txt)
