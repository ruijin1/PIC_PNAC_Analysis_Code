"""Supplementary analyses: exposure-threshold sensitivity, missing-data handling, dose-response."""
import os
import warnings; warnings.filterwarnings("ignore")
import pandas as pd, numpy as np
import statsmodels.formula.api as smf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_DIR = os.environ.get("PIC_DATA_DIR", "data")
OUT_DIR = os.environ.get("PIC_OUT_DIR", "results")
os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_csv(os.path.join(DATA_DIR, "pn_cohort2.csv"))
df["male"] = (df["gender"].astype(str).str.upper().str[0]=="M").astype(int)
d = df[df["dbil_max_umol"].notna()].copy()
out=[]
def P(s=""): out.append(str(s))

def fit(f, data): return smf.logit(f, data=data).fit(disp=0)
def get(m, t):
    b,se,p = m.params[t], m.bse[t], m.pvalues[t]
    return np.exp(b), np.exp(b-1.96*se), np.exp(b+1.96*se), p

P("# Supplementary analyses: threshold sensitivity, missing data, dose-response")
P()

# 1) threshold sensitivity
P("## 1. Delayed-initiation threshold sensitivity (outcome fixed to main definition)")
P()
P("| Threshold definition | Delayed n | Events | Adjusted OR (95%CI) | p |")
P("|---|---|---|---|---|")
rows=[]
for cut in [2,3,5,7,10]:
    dd = d.copy()
    dd["x"] = (dd.age_pn_start_d>cut).astype(int)
    if dd.x.sum()<20 or dd[dd.x==1].pnac_main.sum()<10: continue
    m = fit("pnac_main ~ x + bw_kg + sepsis + nec + surgery", dd)
    o=get(m,"x")
    P(f"| >{cut} d | {int(dd.x.sum())} | {int(dd[dd.x==1].pnac_main.sum())} | {o[0]:.2f} ({o[1]:.2f}-{o[2]:.2f}) | {o[3]:.3f} |")
P()

# 2) missing bilirubin as non-case
P("## 2. Missing direct bilirubin treated as non-case (n=459)")
P()
a = df.copy(); a["y"]=a.pnac_main.fillna(0).astype(int)
a["x"]=(a.age_pn_start_d>3).astype(int)
m = fit("y ~ x + bw_kg + sepsis + nec + surgery", a)
o=get(m,"x")
P(f"- n={len(a)}, events={int(a.y.sum())}, adjusted OR {o[0]:.2f} ({o[1]:.2f}-{o[2]:.2f}), p={o[3]:.3f}")
P("- Reference: main analysis n=436, events=60, OR 1.99 (1.07-3.69)")
P()

# 3) dose-response by age bins
P("## 3. Dose-response: age-at-initiation bins")
P()
bins = [-2,1,3,7,14,400]
d["agebin"] = pd.cut(d.age_pn_start_d, bins=bins, labels=["<=1 d","2-3 d","4-7 d","8-14 d",">14 d"])
tab = d.groupby("agebin", observed=True).agg(n=("pnac_main","size"), ev=("pnac_main","sum"))
tab["rate"]=(tab.ev/tab.n*100).round(1)
P("| Age at initiation | n | PNAC | Incidence % |")
P("|---|---|---|---|")
for i,r in tab.iterrows():
    P(f"| {i} | {int(r.n)} | {int(r.ev)} | {r.rate} |")
P()
# trend test by continuous age
d["agenum"]=d.age_pn_start_d
mt = fit("pnac_main ~ agenum + bw_kg + sepsis + nec + surgery", d)
o=get(mt,"agenum")
P(f"Continuous trend (per +1 d): OR {o[0]:.3f} ({o[1]:.3f}-{o[2]:.3f}), p={o[3]:.4f}")
P()

# figure
fig, ax = plt.subplots(figsize=(6.2,3.8))
x = np.arange(len(tab))
ax.bar(x, tab.rate, color="#1D9E75", width=0.6)
for i,(idx,r) in enumerate(tab.iterrows()):
    ax.text(i, r.rate+0.8, f"{r.rate:.1f}%\n(n={int(r.n)})", ha="center", fontsize=8, color="#2C2C2A")
ax.set_xticks(x); ax.set_xticklabels(tab.index.astype(str), fontsize=9)
ax.set_ylabel("PNAC incidence (%)", fontsize=9)
ax.set_xlabel("Age at parenteral nutrition initiation", fontsize=9)
ax.set_title("PNAC incidence across age-at-initiation strata", fontsize=10)
ax.set_ylim(0, max(tab.rate)*1.35)
for s in ["top","right"]: ax.spines[s].set_visible(False)
ax.grid(axis="y", color="#E5E3DC", linewidth=0.6); ax.set_axisbelow(True)
plt.tight_layout(); plt.savefig(os.path.join(OUT_DIR, "fig_dose_response.png"), dpi=300)
P("Figure saved as fig_dose_response.png")

txt="\n".join(out)
open(os.path.join(OUT_DIR, "results_sensitivity.md"),"w",encoding="utf-8").write(txt)
print(txt)
