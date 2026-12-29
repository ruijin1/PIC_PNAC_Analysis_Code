"""Figure 1: study flow diagram."""
import os
import warnings; warnings.filterwarnings("ignore")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT_DIR = os.environ.get("PIC_OUT_DIR", "results")
os.makedirs(OUT_DIR, exist_ok=True)

fig, ax = plt.subplots(figsize=(7.2, 6.4))
ax.set_xlim(0, 100); ax.set_ylim(-7, 100); ax.axis("off")

BLUE_F, BLUE_E = "#E6F1FB", "#185FA5"
GRAY_F, GRAY_E = "#F1EFE8", "#B4B2A9"
TEAL_F, TEAL_E = "#E1F5EE", "#0F6E56"

def box(x, y, w, h, txt, fc, ec, fs=8.5, bold=False, dashed=False):
    p = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2",
                       linewidth=0.8, edgecolor=ec, facecolor=fc,
                       linestyle=(0,(3,2)) if dashed else "solid")
    ax.add_patch(p)
    ax.text(x+w/2, y+h/2, txt, ha="center", va="center", fontsize=fs,
            fontweight="500" if bold else "400", color="#2C2C2A", linespacing=1.45)

def arrow(x1, y1, x2, y2, dashed=False):
    a = FancyArrowPatch((x1,y1), (x2,y2), arrowstyle="-|>", mutation_scale=9,
                        linewidth=0.9, color="#5F5E5A",
                        linestyle=(0,(3,2)) if dashed else "solid",
                        shrinkA=2, shrinkB=2)
    ax.add_patch(a)

CW, CX = 44, 24          # center box width / x
EW, EX = 26, 74          # exclusion box width / x
H = 8.5

rows = [
 (83, "NICU admissions screened\nn = 3,214", None),
 (67, "Pediatric amino acid PN\norders during NICU stay\nn = 825", "No PN orders\nn = 2,389"),
 (51, "PN start age and weight\nboth ascertainable\nn = 459", "No weight within \u00b12 d\nof PN start\nn = 366"),
 (35, "Direct bilirubin measured\nduring admission\nn = 436", "No direct bilirubin\nn = 23"),
]
for y, txt, exc in rows:
    box(CX, y, CW, H, txt, BLUE_F, BLUE_E)
    if exc:
        box(EX, y, EW, H, exc, GRAY_F, GRAY_E, fs=8, dashed=True)
        arrow(CX+CW, y+H/2, EX, y+H/2, dashed=True)

arrow(CX+CW/2, 83, CX+CW/2, 67+H)
arrow(CX+CW/2, 67, CX+CW/2, 51+H)
arrow(CX+CW/2, 51, CX+CW/2, 35+H)

box(CX, 19, CW, H, "Final analytic cohort\nn = 436", TEAL_F, TEAL_E, bold=True)
arrow(CX+CW/2, 35, CX+CW/2, 19+H)

# split
ax.plot([CX+CW/2, CX+CW/2], [19, 13], color="#5F5E5A", linewidth=0.9)
ax.plot([CX+10, CX+CW-10], [13, 13], color="#5F5E5A", linewidth=0.9)
arrow(CX+10, 13, CX+10, 6.5)
arrow(CX+CW-10, 13, CX+CW-10, 6.5)
box(CX-2, -2, 22, 8.5, "PNAC\nn = 60", TEAL_F, TEAL_E, bold=True)
box(CX+CW-20, -2, 22, 8.5, "No PNAC\nn = 376", GRAY_F, GRAY_E)

ax.text(50, 96, "Study flow", ha="center", fontsize=11, fontweight="500", color="#2C2C2A")
ax.text(50, 92.5, "PNAC = PN \u226514 d + direct bilirubin >2 mg/dL", ha="center", fontsize=8, color="#5F5E5A")

plt.tight_layout()
plt.savefig(os.path.join(OUT_DIR, "fig1_study_flow.png"), dpi=300, bbox_inches="tight")
plt.savefig(os.path.join(OUT_DIR, "fig1_study_flow.pdf"), bbox_inches="tight")
print("saved png+pdf")
