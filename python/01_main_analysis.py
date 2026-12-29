"""Main exposure-outcome association analysis for the PIC NICU parenteral nutrition cohort.

Reads a de-identified cohort CSV (not included in this repository; requires
authorized access to the PIC database under its data-use agreement) and writes
a Markdown results report.
"""
import os
import warnings
warnings.filterwarnings("ignore")
import pandas as pd, numpy as np
import statsmodels.api as sm
import statsmodels.formula.api as smf

DATA_DIR = os.environ.get("PIC_DATA_DIR", "data")
OUT_DIR = os.environ.get("PIC_OUT_DIR", "results")
os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_csv(os.path.join(DATA_DIR, "pn_cohort.csv"))
out = []
def P(s=""): out.append(str(s))

P("# PIC NICU parenteral nutrition cohort: exposure-outcome association analysis")
P()
P(f"Exported records: {len(df)}")
P()

# ---- sample flow
d = df.copy()
d["aa_first_gkgd"] = d["aa_first_gkgd"].clip(upper=6)
d["male"] = (d["gender"].astype(str).str.upper().str[0]=="M").astype(int)
n_all = len(d)
d_bili = d[d["dbil_max_umol"].notna()].copy()
P("## 1. Sample flow")
P(f"- With calculable PN initiation parameters: {n_all}")
P(f"- With direct bilirubin measured during admission: {len(d_bili)} ({len(d_bili)/n_all:.1%})")
P(f"- Missing direct bilirubin: {n_all-len(d_bili)} (excluded from main analysis; treated as non-cases in sensitivity analysis)")
P()

# ---- descriptive
P("## 2. Baseline characteristics (by main PNAC definition)")
P()
def desc(col, label, fmt="{:.2f}"):
    a = d_bili.loc[d_bili.pnac_main==1, col].dropna()
    b = d_bili.loc[d_bili.pnac_main==0, col].dropna()
    if a.empty or b.empty: return f"| {label} | - | - | - |"
    try:
        from scipy import stats
        if col in ("male","preterm","sepsis","nec","surgery","died","rds"):
            tab = pd.crosstab(d_bili[col], d_bili.pnac_main)
            chi = stats.chi2_contingency(tab)[1] if tab.shape==(2,2) else np.nan
            p = f"{chi:.3f}" if chi==chi else "-"
            return f"| {label} | {a.mean()*100:.1f}% | {b.mean()*100:.1f}% | {p} |"
        else:
            p = stats.mannwhitneyu(a,b).pvalue
            return f"| {label} | {fmt.format(a.median())} | {fmt.format(b.median())} | {p:.3f} |"
    except Exception as e:
        return f"| {label} | {a.median():.2f} | {b.median():.2f} | - |"

P("| Variable | PNAC (n=%d) | Non-PNAC (n=%d) | p |" % ((d_bili.pnac_main==1).sum(), (d_bili.pnac_main==0).sum()))
P("|---|---|---|---|")
P(f"| Age at PN start, days | {(d_bili.loc[d_bili.pnac_main==1,'age_pn_start_d']).median():.1f} | {(d_bili.loc[d_bili.pnac_main==0,'age_pn_start_d']).median():.1f} | - |".replace("| - |","|"))
P(desc("age_pn_start_d","Age at PN start (days)","{:.1f}"))
P(desc("aa_first_gkgd","First-day amino acids (g/kg/d)","{:.2f}"))
P(desc("bw_kg","Weight at initiation (kg)","{:.2f}"))
P(desc("pn_days_span","PN duration, span (days)","{:.0f}"))
P(desc("dbil_max_umol","Peak direct bilirubin (umol/L)","{:.1f}"))
P(desc("los_days","Length of stay (days)","{:.1f}"))
P(desc("male","Male"))
P(desc("preterm","Preterm (ICD P07)"))
P(desc("sepsis","Sepsis (P36)"))
P(desc("nec","NEC (P77)"))
P(desc("surgery","Surgery"))
P(desc("died","Died"))
P()

# ---- logistic
P("## 3. Association between exposure and PNAC (logistic regression)")
P()
def fit(formula, data):
    m = smf.logit(formula, data=data).fit(disp=0)
    return m

def orrow(m, term, label):
    b = m.params.get(term); se = m.bse.get(term); p = m.pvalues.get(term)
    if b is None or (isinstance(b,float) and np.isnan(b)): return None
    return f"{np.exp(b):.2f} ({np.exp(b-1.96*se):.2f}-{np.exp(b+1.96*se):.2f})", p

dd = d_bili.copy()
dd["age7"] = dd["age_pn_start_d"]/7.0
dd["delay"] = (dd["age_pn_start_d"] > 3).astype(int)

models = []
for outcome in ["pnac_main","pnac_cnt","pnac_loose","pnac_strict"]:
    sub = dd[dd[outcome].notna()].copy()
    if sub[outcome].sum() < 15: continue
    for expo, lab in [("delay","Delayed initiation >3 d"),("age7","Age at initiation (per +7 d)"),("aa_first_gkgd","First-day amino acids (per +1 g/kg/d)")]:
        try:
            m1 = fit(f"{outcome} ~ {expo}", sub)
            m2 = fit(f"{outcome} ~ {expo} + bw_kg", sub)
            m3 = fit(f"{outcome} ~ {expo} + bw_kg + sepsis + nec + surgery", sub)
        except Exception as e:
            continue
        r1 = orrow(m1, expo, lab); r2 = orrow(m2, expo, lab); r3 = orrow(m3, expo, lab)
        if not r1: continue
        models.append((outcome, lab, sub[outcome].sum(), len(sub), r1, r2, r3))

P("| Outcome definition | Exposure | Events/N | Crude OR (95%CI) | +BW | +BW+sepsis+NEC+surgery |")
P("|---|---|---|---|---|---|")
for outcome, lab, ev, n, r1, r2, r3 in models:
    P(f"| {outcome} | {lab} | {ev}/{n} | {r1[0]} p={r1[1]:.3f} | {r2[0] if r2 else '-'} | {r3[0] if r3 else '-'} |")
P()

# ---- sensitivity grid for key exposure
P("## 4. Stability of the key exposure across 9 outcome definitions")
P()
P("| Direct bilirubin threshold | PN duration definition | Events | Delayed >3 d OR (95%CI) | p |")
P("|---|---|---|---|---|")
for thr, tlab in [(25.65,">1.5 mg/dL"),(34.2,">2.0 mg/dL"),(51.3,">3.0 mg/dL")]:
    for days, dlab in [(7,"span>=7"),(14,"span>=14"),(21,"span>=21")]:
        y = ((dd["pn_days_span"]>=days) & (dd["dbil_max_umol"]>thr)).astype(int)
        tmp = dd.assign(y=y)
        if y.sum() < 10: continue
        try:
            m = fit("y ~ delay + bw_kg + sepsis + nec + surgery", tmp)
            r = orrow(m,"delay","")
            P(f"| {tlab} | {dlab} | {int(y.sum())} | {r[0]} | {r[1]:.3f} |")
        except Exception:
            P(f"| {tlab} | {dlab} | {int(y.sum())} | Model did not converge | - |")
P()

# ---- cnt-based grid
P("### Supplement: PN duration defined by count of ordered days (cnt)")
P()
P("| Direct bilirubin threshold | PN duration definition | Events | Delayed >3 d OR (95%CI) | p |")
P("|---|---|---|---|---|")
for thr, tlab in [(25.65,">1.5 mg/dL"),(34.2,">2.0 mg/dL"),(51.3,">3.0 mg/dL")]:
    for days, dlab in [(7,"cnt>=7"),(14,"cnt>=14"),(21,"cnt>=21")]:
        y = ((dd["pn_days_cnt"]>=days) & (dd["dbil_max_umol"]>thr)).astype(int)
        tmp = dd.assign(y=y)
        if y.sum() < 10: continue
        try:
            m = fit("y ~ delay + bw_kg + sepsis + nec + surgery", tmp)
            r = orrow(m,"delay","")
            P(f"| {tlab} | {dlab} | {int(y.sum())} | {r[0]} | {r[1]:.3f} |")
        except Exception:
            P(f"| {tlab} | {dlab} | {int(y.sum())} | Model did not converge | - |")
P()

txt = "\n".join(out)
open(os.path.join(OUT_DIR, "results_main.md"),"w",encoding="utf-8").write(txt)
print(txt)
