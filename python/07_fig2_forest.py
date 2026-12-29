"""Figure 2: forest plot of outcome-definition sensitivity."""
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

df = pd.read_csv(os.path.join(DATA_DIR, "pn_cohort.csv"))
df["aa_first_gkgd"] = df["aa_first_gkgd"].clip(upper=6)
d = df[df["dbil_max_umol"].notna()].copy()
d["delay"] = (d["age_pn_start_d"] > 3).astype(int)

rows=[]
for thr,tlab in [(25.65,">1.5"),(34.2,">2.0"),(51.3,">3.0")]:
    for days in [7,14,21]:
        d["y"] = ((d["pn_days_span"]>=days)&(d["dbil_max_umol"]>thr)).astype(int)
        if d["y"].sum()<10: continue
        m = smf.logit("y ~ delay + bw_kg + sepsis + nec + surgery", data=d).fit(disp=0)
        b,se = m.params["delay"], m.bse["delay"]
        rows.append((f"Dbil {tlab} / PN>={days}d", np.exp(b), np.exp(b-1.96*se), np.exp(b+1.96*se), int(d["y"].sum())))
r = pd.DataFrame(rows, columns=["lab","or","lo","hi","n"])
r.to_csv(os.path.join(OUT_DIR, "forest.csv"), index=False)

fig, ax = plt.subplots(figsize=(7.2,4.2))
y = np.arange(len(r))[::-1]
ax.errorbar(r["or"], y, xerr=[r["or"]-r["lo"], r["hi"]-r["or"]], fmt="o", color="#1D9E75",
            ecolor="#5F5E5A", elinewidth=1.2, capsize=3, markersize=6)
ax.axvline(1.0, color="#888780", linestyle="--", linewidth=0.9)
ax.set_yticks(y)
ax.set_yticklabels([f"{l}  (n={n})" for l,n in zip(r["lab"], r["n"])], fontsize=9)
ax.set_xlabel("Adjusted odds ratio for delayed PN initiation (>3 d)", fontsize=9)
ax.set_xscale("log")
ax.set_xticks([0.6,0.8,1,1.5,2,3,4])
ax.set_xticklabels(["0.6","0.8","1","1.5","2","3","4"], fontsize=8)
ax.set_title("Sensitivity of the PN-timing / PNAC association across outcome definitions", fontsize=10)
for s in ["top","right"]: ax.spines[s].set_visible(False)
ax.grid(axis="x", color="#E5E3DC", linewidth=0.6)
ax.set_axisbelow(True)
plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "fig2_forest.png"), dpi=300)
print(r.to_string(index=False))
print("saved")
