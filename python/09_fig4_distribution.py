"""Figure 4: distribution and cumulative curve of age at PN initiation."""
import os
import warnings; warnings.filterwarnings("ignore")
import pandas as pd, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_DIR = os.environ.get("PIC_DATA_DIR", "data")
OUT_DIR = os.environ.get("PIC_OUT_DIR", "results")
os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_csv(os.path.join(DATA_DIR, "pn_cohort2.csv"))
c = df[df.dbil_max_umol.notna()].copy()   # n=436, same as manuscript
age = c.age_pn_start_d.clip(lower=0).values

n = len(age)
p1 = (age <= 1).mean()*100
p2 = (age <= 2).mean()*100
p3 = (age <= 3).mean()*100
p7 = (age <= 7).mean()*100
over28 = (age > 28).sum()
print(f"n={n}  <=1d {p1:.1f}%  <=2d {p2:.1f}%  <=3d {p3:.1f}%  <=7d {p7:.1f}%  >28d {over28}")

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.2, 3.7))

bins = np.arange(0, 30, 1)
ax1.hist(age, bins=bins, color="#9FE1CB", edgecolor="#0F6E56", linewidth=0.5)
ax1.set_xlim(0, 29); ax1.set_xticks([0,1,2,3,7,14,21,28])
ax1.set_xlabel("Age at PN initiation (days)", fontsize=8.5)
ax1.set_ylabel("Number of infants", fontsize=8.5)
ax1.tick_params(labelsize=8)
ax1.set_title("a  Distribution", fontsize=9.5, loc="left")
ax1.text(14.5, ax1.get_ylim()[1]*0.92, f">{28} days: n={over28}", fontsize=7.5, color="#5F5E5A")
for s in ["top","right"]: ax1.spines[s].set_visible(False)

s = np.sort(age)
ecdf = np.arange(1, n+1)/n*100
ax2.step(np.r_[0, s], np.r_[0, ecdf], where="post", color="#0F6E56", linewidth=1.3)
ax2.set_xlim(0, 29); ax2.set_ylim(0, 100)
ax2.set_xticks([0,1,2,3,7,14,21,28])
ax2.set_xlabel("Age at PN initiation (days)", fontsize=8.5)
ax2.set_ylabel("Cumulative proportion (%)", fontsize=8.5)
ax2.tick_params(labelsize=8)
ax2.set_title("b  Cumulative distribution", fontsize=9.5, loc="left")
for x, pct, lab in [(1, p1, "24 h"), (2, p2, "48 h"), (3, p3, "72 h")]:
    ax2.axvline(x, color="#888780", linestyle="--", linewidth=0.7)
    ax2.plot([x], [pct], "o", color="#D85A30", markersize=4.5)
    ax2.annotate(f"{lab}: {pct:.1f}%", xy=(x, pct), xytext=(x+1.2, pct-9),
                 fontsize=7.8, color="#993C1D")
for s_ in ["top","right"]: ax2.spines[s_].set_visible(False)
ax2.grid(axis="y", color="#E5E3DC", linewidth=0.5); ax2.set_axisbelow(True)

plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "fig4_distribution.png"), dpi=300, bbox_inches="tight")
plt.savefig(os.path.join(OUT_DIR, "fig4_distribution.pdf"), bbox_inches="tight")
print("saved")
