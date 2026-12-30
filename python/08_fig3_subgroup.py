"""Figure 3: subgroup and stratified analyses."""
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
d = df[df["dbil_max_umol"].notna()].copy()
d["delay"] = (d["age_pn_start_d"]>3).astype(int)

def fit(f, data): return smf.logit(f, data=data).fit(disp=0)
def get(m):
    b,se = m.params["delay"], m.bse["delay"]
    return np.exp(b), np.exp(b-1.96*se), np.exp(b+1.96*se), m.pvalues["delay"]

blocks = []
def add(header, lab, sub, cov):
    m = fit(f"pnac_main ~ delay + {cov}", sub); o = get(m)
    blocks.append((header, lab, f"{o[0]:.2f} ({o[1]:.2f}-{o[2]:.2f})", f"{int(sub.pnac_main.sum())}/{len(sub)}", o[0], o[1], o[2]))

add("Subgroup", "All patients", d, "bw_kg + sepsis + nec + surgery")
add("", "Excluding NEC", d[d.nec==0], "bw_kg + sepsis + surgery")
add("", "Excluding surgery", d[d.surgery==0], "bw_kg + sepsis + nec")
add("", "Excluding NEC or surgery", d[(d.nec==0)|(d.surgery==0)], "bw_kg + sepsis")
add("", "Excluding NEC and surgery", d[(d.nec==0)&(d.surgery==0)], "bw_kg + sepsis")
add("Stratified", "No sepsis", d[d.sepsis==0], "bw_kg")
add("", "Sepsis", d[d.sepsis==1], "bw_kg")
add("", "BW < 1.5 kg", d[d.bw_kg<1.5], "bw_kg")
add("", "BW >= 1.5 kg", d[d.bw_kg>=1.5], "bw_kg")
add("", "Preterm (P07)", d[d.preterm==1], "bw_kg")
add("", "Not preterm", d[d.preterm==0], "bw_kg")

t = pd.DataFrame(blocks, columns=["blk","lab","txt","ev","or","lo","hi"])
t.to_csv(os.path.join(OUT_DIR, "subgroup_summary.csv"), index=False)

from matplotlib.transforms import blended_transform_factory

# Native 18.0 cm width at 300 dpi (2126 px) so font sizes stay true on submission
FIGSIZE_W, FIGSIZE_H = 7.087, 5.35
fig, ax = plt.subplots(figsize=(FIGSIZE_W, FIGSIZE_H))
fig.subplots_adjust(left=0.30, right=0.55, top=0.87, bottom=0.17)

ypos = []
cur = len(t)+1.5
for i,row in t.iterrows():
    if i>0 and t.loc[i,"blk"]=="Stratified":
        cur -= 1.0
    ypos.append(cur); cur -= 1.0
ypos = np.array(ypos)

ax.errorbar(t["or"], ypos, xerr=[t["or"]-t["lo"], t["hi"]-t["or"]], fmt="o",
            color="#1D9E75", ecolor="#5F5E5A", elinewidth=1.2, capsize=3, markersize=6)
ax.axvline(1.0, color="#888780", linestyle="--", linewidth=0.9)

# Right-hand text columns: x in figure coordinates (outside the plotting area),
# y in data coordinates -> columns never collide with error bars or each other.
blend = blended_transform_factory(fig.transFigure, ax.transData)
X_OR, X_EV = 0.60, 0.97
for i,row in t.iterrows():
    ax.text(X_OR, ypos[i], row["txt"], transform=blend, va="center", ha="left",
            fontsize=8, color="#2C2C2A")
    ax.text(X_EV, ypos[i], row["ev"], transform=blend, va="center", ha="right",
            fontsize=8, color="#2C2C2A")
ax.set_yticks(ypos)
ax.set_yticklabels(t["lab"], fontsize=8.5)
ax.set_xscale("log")
ax.set_xlim(0.18, 8)
ax.set_xticks([0.2,0.5,1,2,5])
ax.set_xticklabels(["0.2","0.5","1","2","5"], fontsize=8)
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
ax.set_ylim(ypos.min()-0.9, ypos.max()+1.6)
ax.set_xlabel("Adjusted odds ratio (delayed PN initiation >3 d)", fontsize=9)
ax.text(X_OR, ypos.max()+1.1, "OR (95% CI)", transform=blend, fontsize=8,
        color="#5F5E5A", ha="left", va="bottom")
ax.text(X_EV, ypos.max()+1.1, "Events/N", transform=blend, fontsize=8,
        color="#5F5E5A", ha="right", va="bottom")
for s in ["top","right","left"]: ax.spines[s].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.grid(axis="x", color="#E5E3DC", linewidth=0.6)
ax.set_axisbelow(True)
ax.set_title("Delayed PN initiation and PNAC: subgroup and stratified analyses", fontsize=9.5)
plt.savefig(os.path.join(OUT_DIR, "fig3_subgroup.png"), dpi=300)
print(t[["lab","or","lo","hi","ev"]].to_string(index=False))
print("saved")
