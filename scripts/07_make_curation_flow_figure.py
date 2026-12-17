"""Step 7 - Draws Figure 1 (flow of series and series pairs) for the manuscript.

Every count is copied from Table 2 (curation cascade) and Table 4 (pair screening) of the
manuscript; if those tables change, edit the numbers here and re-run:
    python scripts/07_make_curation_flow_figure.py   (writes results/figures/)
"""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

plt.rcParams.update({"font.family": "serif", "font.size": 9,
                     "mathtext.fontset": "cm", "pdf.fonttype": 42})

# (main box text, exclusion text for the step that leads INTO this box)
SERIES = [
    ("All series in the NBIA digest\n912 series, 65 patients", None),
    ("CT series\n764 series, 65 patients", "Not CT: 148"),
    ("At least 40 images\n487 series, 65 patients", "Fewer than 40 images: 277"),
    ("Not a reformat, scout or derived series\n314 series, 65 patients",
     "Reformat, scout or derived: 173"),
    ("Not a chest-only reconstruction\n273 series, 64 patients", "Chest-only: 41"),
    ("Pelvic coverage confirmed\n267 series, 61 patients", "No pelvic coverage: 6"),
]
PAIRS = [
    ("Two curated series in the same study\n128 pairs, 37 patients", None),
    ("Near-identical spatial extent (IoU \u2265 0.90)\n49 pairs, 20 patients",
     "Non-axial 7; duplicate slice\npositions 3; IoU < 0.90: 69"),
    ("Same acquisition: number, and\ntime range within 1 s\n25 pairs, 13 patients",
     "Acquisition number or\ntime not matched: 24"),
    ("Slice thickness differs, kernel identical\n18 pairs, 10 patients",
     "Thickness not isolated: 7"),
]
ENDS = [
    "Original exploratory pilot\n8 series pairs, 6 patients\n20 ROI pairs",
    "Post hoc sensitivity analysis\n11 series pairs, 9 patients\n24 ROI pairs",
]

BW, BH, EW, GAP = 3.1, 0.46, 2.05, 0.27    # inches: main box w/h, exclusion box w, vertical gap
FILL, EXFILL, ENDFILL, EDGE = "#eef2f7", "#ffffff", "#dfe8f3", "#333333"
XA = BW / 2                                   # centre line of the main column
EX = BW + 0.28 + EW / 2                       # centre line of the exclusion boxes

patches, texts, lines, arrows = [], [], [], []


def box(x, y, w, h, text, fill, size=9):
    patches.append((x, y, w, h, fill))
    texts.append((x, y, text, dict(ha="center", va="center", fontsize=size, linespacing=1.2)))


def chain(ytop, steps):
    """Stack boxes downwards from ytop; return y of the bottom edge."""
    y, prev_h = ytop, None
    for txt, excl in steps:
        h = BH + (0.19 if txt.count("\n") > 1 else 0)
        if prev_h is None:
            y -= h / 2
        else:
            arrows.append((XA, y - prev_h / 2, XA, y - prev_h / 2 - GAP))
            ymid = y - prev_h / 2 - GAP / 2
            eh = 0.2 + 0.15 * (excl.count("\n") + 1)
            arrows.append((XA, ymid, EX - EW / 2, ymid))
            box(EX, ymid, EW, eh, excl, EXFILL, size=8)
            y -= prev_h / 2 + GAP + h / 2
        box(XA, y, BW, h, txt, FILL)
        prev_h = h
    return y - prev_h / 2


y = 0.0
texts.append((0, y, "(a) Series curation", dict(ha="left", va="top", fontsize=10, fontweight="bold")))
y = chain(y - 0.28, SERIES)

arrows.append((XA, y, XA, y - 0.75))
texts.append((XA + 0.1, y - 0.19, "all same-study pairs of curated series",
              dict(ha="left", va="center", fontsize=8, style="italic")))
texts.append((0, y - 0.42, "(b) Screening for same-acquisition reconstruction pairs",
              dict(ha="left", va="center", fontsize=10, fontweight="bold",
                   bbox=dict(fc="white", ec="none", pad=1.5))))
y = chain(y - 0.75, PAIRS)

EH, EWID = 0.68, 2.55
xs = (EWID / 2, BW + 0.28 + EW - EWID / 2)
lines.append(((XA, XA), (y, y - 0.2)))
lines.append((xs, (y - 0.2, y - 0.2)))
for xe, txt in zip(xs, ENDS):
    arrows.append((xe, y - 0.2, xe, y - 0.45))
    box(xe, y - 0.45 - EH / 2, EWID, EH, txt, ENDFILL)
ybottom = y - 0.45 - EH

PAD = 0.05
W, H = BW + 0.28 + EW + 2 * PAD, -ybottom + 2 * PAD
fig = plt.figure(figsize=(W, H))               # 1 data unit = 1 inch, so text always fits
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(-PAD, W - PAD)
ax.set_ylim(ybottom - PAD, PAD)
ax.axis("off")
for x, yy, w, h, fill in patches:
    ax.add_patch(FancyBboxPatch((x - w / 2, yy - h / 2), w, h,
                                boxstyle="round,pad=0,rounding_size=0.05",
                                fc=fill, ec=EDGE, lw=0.8))
for x, yy, t, kw in texts:
    ax.text(x, yy, t, **kw)
for xx, yy in lines:
    ax.plot(xx, yy, color=EDGE, lw=0.8)
for x0, y0, x1, y1 in arrows:
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle="-|>", lw=0.8, color=EDGE,
                                shrinkA=0, shrinkB=0, mutation_scale=8))
os.makedirs("results/figures", exist_ok=True)
fig.savefig("results/figures/Figure1_curation_flow.pdf")
fig.savefig("results/figures/Figure1_curation_flow.png", dpi=300)
print("figure size (in):", round(W, 2), "x", round(H, 2))
