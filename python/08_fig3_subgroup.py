"""Figure 3: subgroup and stratified analyses.

Point estimates and 95% confidence intervals are drawn on a logarithmic axis;
the OR (95% CI) and Events/N columns sit in a dedicated right-hand axes so the
two columns and the header do not overlap. Outputs the summary CSV, a 300-dpi
PNG and an LZW-compressed RGB TIFF at 180 mm width.
"""
import os
import warnings
warnings.filterwarnings("ignore")
import pandas as pd
import numpy as np
import statsmodels.formula.api as smf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

DATA_DIR = os.environ.get("PIC_DATA_DIR", "data")
OUT_DIR = os.environ.get("PIC_OUT_DIR", "results")
os.makedirs(OUT_DIR, exist_ok=True)

df = pd.read_csv(os.path.join(DATA_DIR, "pn_cohort2.csv"))
d = df[df["dbil_max_umol"].notna()].copy()
d["delay"] = (d["age_pn_start_d"] > 3).astype(int)


def fit(f, data):
    return smf.logit(f, data=data).fit(disp=0)


def get(m):
    b, se = m.params["delay"], m.bse["delay"]
    return np.exp(b), np.exp(b - 1.96 * se), np.exp(b + 1.96 * se), m.pvalues["delay"]


blocks = []


def add(header, lab, sub, cov):
    m = fit(f"pnac_main ~ delay + {cov}", sub)
    o = get(m)
    blocks.append((header, lab, f"{o[0]:.2f} ({o[1]:.2f}-{o[2]:.2f})",
                   f"{int(sub.pnac_main.sum())}/{len(sub)}", o[0], o[1], o[2]))


add("Subgroup", "All patients", d, "bw_kg + sepsis + nec + surgery")
add("", "Excluding NEC", d[d.nec == 0], "bw_kg + sepsis + surgery")
add("", "Excluding surgery", d[d.surgery == 0], "bw_kg + sepsis + nec")
add("", "Excluding NEC or surgery", d[(d.nec == 0) | (d.surgery == 0)], "bw_kg + sepsis")
add("", "Excluding NEC and surgery", d[(d.nec == 0) & (d.surgery == 0)], "bw_kg + sepsis")
add("Stratified", "No sepsis", d[d.sepsis == 0], "bw_kg")
add("", "Sepsis", d[d.sepsis == 1], "bw_kg")
add("", "BW < 1.5 kg", d[d.bw_kg < 1.5], "bw_kg")
add("", "BW >= 1.5 kg", d[d.bw_kg >= 1.5], "bw_kg")
add("", "Preterm (P07)", d[d.preterm == 1], "bw_kg")
add("", "Not preterm", d[d.preterm == 0], "bw_kg")

t = pd.DataFrame(blocks, columns=["blk", "lab", "txt", "ev", "or", "lo", "hi"])
t.to_csv(os.path.join(OUT_DIR, "subgroup_summary.csv"), index=False)

# ---- y positions: extra gap between the Subgroup and Stratified blocks
cur = len(t) + 1.0
ypos = []
for i, row in t.iterrows():
    if i > 0 and t.loc[i, "blk"] == "Stratified":
        cur -= 1.0
    ypos.append(cur)
    cur -= 1.0
ypos = np.array(ypos, dtype=float)

# ---- figure: left forest panel + right numeric columns
# width 2126 px @ 300 dpi to match Figure 1/2/4 in the submission package
fig_w = 2126 / 300.0
fig = plt.figure(figsize=(fig_w, 5.35), dpi=300)
gs = fig.add_gridspec(1, 2, width_ratios=[3.0, 2.1], wspace=0.02,
                      left=0.30, right=0.99, bottom=0.16, top=0.86)
ax = fig.add_subplot(gs[0, 0])
ax_txt = fig.add_subplot(gs[0, 1])
ax_txt.set_axis_off()

ax.errorbar(t["or"], ypos, xerr=[t["or"] - t["lo"], t["hi"] - t["or"]], fmt="o",
            color="#1D9E75", ecolor="#5F5E5A", elinewidth=1.2, capsize=3, markersize=6)
ax.axvline(1.0, color="#888780", linestyle="--", linewidth=0.9)
ax.set_yticks(ypos)
ax.set_yticklabels(t["lab"], fontsize=8.8, color="#2C2C2A")
ax.set_xscale("log")
ax.set_xlim(0.18, 14)
ax.set_xticks([0.2, 0.5, 1, 2, 5, 10])
ax.set_xticklabels(["0.2", "0.5", "1", "2", "5", "10"], fontsize=8.2)
ax.set_xlabel("Adjusted odds ratio (delayed PN initiation >3 d)", fontsize=9.2, color="#2C2C2A", labelpad=6)
for s in ["top", "right", "left"]:
    ax.spines[s].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.grid(axis="x", color="#E5E3DC", linewidth=0.6)
ax.set_axisbelow(True)
ax.set_ylim(-0.8, ypos.max() + 1.6)

# Right-hand numeric columns, aligned to the same y coordinates
ylim = ax.get_ylim()
ax_txt.set_ylim(ylim)
ax_txt.set_xlim(0, 1)
y_head = ypos.max() + 0.9
ax_txt.text(0.04, y_head, "OR (95% CI)", fontsize=8.3, color="#5F5E5A", va="center", ha="left")
ax_txt.text(0.96, y_head, "Events/N", fontsize=8.3, color="#5F5E5A", va="center", ha="right")
for i, row in t.iterrows():
    ax_txt.text(0.04, ypos[i], row["txt"], fontsize=8.3, color="#2C2C2A", va="center", ha="left")
    ax_txt.text(0.96, ypos[i], row["ev"], fontsize=8.3, color="#2C2C2A", va="center", ha="right")

fig.suptitle("Delayed PN initiation and PNAC: subgroup and stratified analyses",
             fontsize=10.5, color="#2C2C2A", x=0.5, y=0.95)

png_path = os.path.join(OUT_DIR, "fig3_subgroup.png")
tif_path = os.path.join(OUT_DIR, "06_Figure3_Subgroup.tif")
fig.savefig(png_path, dpi=300)
plt.close(fig)

# Re-save as LZW-compressed RGB TIFF @ 300 dpi to match the other submission figures
im = Image.open(png_path).convert("RGB")
im.save(tif_path, format="TIFF", dpi=(300, 300), compression="tiff_lzw")
print(t[["lab", "or", "lo", "hi", "ev"]].to_string(index=False))
print("PNG:", png_path, im.size)
print("TIF:", tif_path)
