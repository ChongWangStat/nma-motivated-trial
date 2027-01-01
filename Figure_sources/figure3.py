"""Figure 3 of manuscript 2046815: null reference distributions in the illustrative example.

Run: python figure3.py   (needs numpy, matplotlib and Pillow)
Writes Figure3.png next to the manuscript (used by LaTeX) and Figure3.pdf and Figure_3.TIF in this folder (for upload).
All curves are the closed-form normal-model distributions of Section 2.3.3; nothing is simulated.
Inputs are the example of Section 3.4: existing z = -1.7664, information share w = 0.7224, observed t = -2.6784.
"""
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Z_OLD, W, T_OBS = -1.7663697444722706, 0.7224498809558089, -2.678391464056291
A = 1.6448536269514722            # existing two-sided p < .10
SW, SWC = math.sqrt(W), math.sqrt(1 - W)
Phi = lambda x: 0.5 * (1 + math.erf(x / math.sqrt(2)))
phi = lambda x: math.exp(-x * x / 2) / math.sqrt(2 * math.pi)

def g(u, c):                      # Pr(|T| >= c | existing z = u), equation (4)
    return 1 - Phi((c - SW * u) / SWC) + Phi((-c - SW * u) / SWC)

def q(c, n=4000):                 # Pr(|T| >= c | |U| > A), equations (3) and (7)
    us = np.linspace(A, 9, n)
    f = np.array([g(u, c) * phi(u) for u in us])
    return 2 * np.trapezoid(f, us) / 0.10

def solve(f, lo=0.0, hi=6.0):     # root of a decreasing function
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return (lo + hi) / 2

def dens_m1(t):                   # density of T given |U| > A
    m, s = SW * t, SWC            # U | T = t is N(sqrt(w) t, 1 - w)
    return phi(t) * (Phi((-A - m) / s) + 1 - Phi((A - m) / s)) / 0.10

c1 = solve(lambda c: q(c) - 0.05)
c2 = solve(lambda c: g(Z_OLD, c) - 0.05)
centre = SW * Z_OLD
panels = [
    ("A", "Unadjusted analysis", "existing result varies as if it had not been selected",
     lambda t: phi(t), 1.959963984540054, 2 * Phi(-abs(T_OBS))),
    ("B", "Method 1", "existing result varies over values that meet the rule p < .10",
     dens_m1, c1, q(abs(T_OBS))),
    ("C", "Method 2", "existing result held at its observed value",
     lambda t: phi((t - centre) / SWC) / SWC, c2, g(Z_OLD, abs(T_OBS))),
]
print("critical values: unadjusted 1.960, Method 1 %.3f, Method 2 %.3f; centre %.3f, sd %.3f" % (c1, c2, centre, SWC))
print("p-values: unadjusted %.4f, Method 1 %.4f, Method 2 %.4f" % tuple(p[5] for p in panels))
print("Pr(|T| >= 1.96 | existing result fixed) = %.3f" % g(Z_OLD, 1.959963984540054))

INK, MUTED, BLUE = "#191919", "#666666", "#257de0"
from matplotlib import font_manager
installed = {f.name for f in font_manager.fontManager.ttflist}
FONT = next(f for f in ("Arial", "Liberation Sans", "Helvetica", "DejaVu Sans") if f in installed)
plt.rcParams.update({"font.family": FONT, "font.size": 10,
                     "axes.edgecolor": "#b5b5b5", "axes.linewidth": 0.8, "pdf.fonttype": 42})
fig, axes = plt.subplots(3, 1, figsize=(6.3, 6.0), sharex=True)
x = np.linspace(-4.6, 4.6, 1841)
for ax, (tag, name, note, dens, crit, p) in zip(axes, panels):
    y = np.array([dens(v) for v in x])
    ax.fill_between(x, y, color=BLUE, alpha=0.10, linewidth=0)
    for side in (x <= -crit, x >= crit):
        ax.fill_between(x[side], y[side], color=BLUE, alpha=0.55, linewidth=0)
    ax.plot(x, y, color=BLUE, linewidth=1.5)
    ax.plot([T_OBS, T_OBS], [0, 0.60], color=MUTED, linewidth=1.1, linestyle=(0, (6, 4)))
    ax.set_ylim(0, 1.22); ax.set_xlim(-4.6, 4.6); ax.set_yticks([])
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.tick_params(axis="x", length=3, color="#b5b5b5", labelcolor=MUTED)
    ax.text(0.0, 0.97, tag, transform=ax.transAxes, fontweight="bold", fontsize=12, color=INK, va="top")
    ax.text(0.055, 0.97, name, transform=ax.transAxes, fontweight="bold", color=INK, va="top")
    ax.text(0.055, 0.80, note, transform=ax.transAxes, color=MUTED, va="top", fontsize=9)
    ax.text(0.995, 0.97, "p = %.3f" % p, transform=ax.transAxes, color=INK, va="top", ha="right", fontweight="bold")
    ax.text(0.995, 0.80, "reject if |t| ≥ %.2f" % crit, transform=ax.transAxes, color=MUTED, va="top", ha="right", fontsize=9)
minus = lambda v: ("%.2f" % v).replace("-", "\u2212")
axes[0].text(T_OBS + 0.10, 0.55, "observed t = " + minus(T_OBS), color=INK, ha="left", va="center", fontsize=9)
axes[2].plot([centre, centre], [0, phi(0) / SWC], color=MUTED, linewidth=0.8)
axes[2].annotate("centered at " + minus(centre) + ", not at 0", xy=(centre, 0.36), xytext=(-0.55, 0.36), color=INK,
                 fontsize=9, ha="left", va="center",
                 arrowprops=dict(arrowstyle="-", color=MUTED, linewidth=0.8, shrinkA=3, shrinkB=0))
axes[2].set_xlabel("Combined test statistic t", color=INK)
axes[1].set_ylabel("Null density", color=INK)
fig.subplots_adjust(left=0.07, right=0.985, top=0.985, bottom=0.085, hspace=0.16)
here = Path(__file__).resolve().parent
fig.savefig(here.parent / "Figure3.png", dpi=300)
fig.savefig(here / "Figure3.pdf")
from PIL import Image
Image.open(here.parent / "Figure3.png").convert("RGB").save(here / "Figure_3.TIF", compression="tiff_lzw", dpi=(300, 300))
