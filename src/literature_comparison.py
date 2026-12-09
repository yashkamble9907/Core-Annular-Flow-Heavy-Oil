"""
Compare the ideal laminar CAF model with experimental / theoretical results compiled in
  B. Xie, F. Jiang, H. Lin, M. Zhang, Z. Gui, J. Xiang, "Review of Core Annular Flow",
  Energies 16 (2023) 1496, https://doi.org/10.3390/en16031496

For each study, the model predicts the frictional pressure-gradient reduction factor
(G_oil alone / G_CAF at the same oil flow rate) at the reported viscosity and water/oil input ratio.
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from caf_model import reduction_factor

MU_W = 1.0e-3  # Pa.s, water


def eta_for_input_ratio(qw_over_qo, m):
    """Core radius ratio that gives a water/oil volumetric input ratio Qw/Qo (bisection)."""
    f = lambda e: (1 - e**2) ** 2 / (e**4 / m + 2 * e**2 * (1 - e**2)) - qw_over_qo
    lo, hi = 1e-6, 1 - 1e-12          # f(lo) > 0, f(hi) < 0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
    return 0.5 * (lo + hi)


def predicted_factor(mu_o, qw_over_qo):
    m = mu_o / MU_W
    return reduction_factor(eta_for_input_ratio(qw_over_qo, m), m)


# (label, oil viscosity range [Pa.s], water/oil input ratio range, reported reduction, reported low, high, kind)
studies = [
    ("Clark & Shapiro (1949)\nhorizontal, 24% water", (0.8, 1.0), (0.24/0.76, 0.24/0.76), "7.8–10.5×", 7.8, 10.5, "total"),
    ("Cavicchio et al.\nvertical, up to 1729 cP", (1.729, 1.729), (0.07, 0.5), "up to 100×", 100, 100, "frictional"),
    ("Parda & Bannwart\nvertical 1-inch, 17.6 Pa·s", (17.6, 17.6), (0.07, 0.5), "700–2000×", 700, 2000, "frictional"),
]

rows, fig, ax = [], *plt.subplots(figsize=(8.5, 4.6))
for i, (lab, (mu1, mu2), (r1, r2), rep, lo, hi, kind) in enumerate(studies):
    preds = [predicted_factor(mu, r) for mu in (mu1, mu2) for r in (r1, r2)]
    pmin, pmax = min(preds), max(preds)
    rows.append((lab.replace("\n", ", "), f"{mu1:g}–{mu2:g}" if mu1 != mu2 else f"{mu1:g}",
                 f"{r1:.2f}–{r2:.2f}" if r1 != r2 else f"{r1:.2f}", rep, kind, f"{pmin:,.0f}–{pmax:,.0f}×"))
    if lo == hi:   # single reported value ("up to"): draw a marker
        ax.plot(i - 0.12, lo, "v", ms=11, color="#0275d8")
    else:
        ax.plot([i - 0.12] * 2, [lo, hi], lw=8, color="#0275d8", solid_capstyle="round",
                label="Reported (Xie et al. 2023 review)" if i == 0 else None)
    ax.plot([i + 0.12] * 2, [pmin, pmax], lw=8, color="#d9534f", solid_capstyle="round",
            label="Ideal laminar CAF model (this repo)" if i == 0 else None)
ax.set_yscale("log"); ax.set_xticks(range(len(studies))); ax.set_xticklabels([s[0] for s in studies], fontsize=8.5)
ax.set_xlim(-0.6, len(studies) - 0.4)
ax.set_ylabel("Pressure-gradient reduction factor"); ax.grid(True, axis="y", which="both", alpha=0.3)
ax.set_title("Model vs literature: the ideal model is an upper bound")
ax.legend(loc="upper left", fontsize=8.5)
fig.tight_layout()
out = os.path.join(os.path.dirname(__file__), "..", "results")
fig.savefig(os.path.join(out, "literature_comparison.png"), dpi=150)

hdr = f"{'Study':48} {'mu_oil Pa.s':>11} {'Qw/Qo':>10} {'Reported':>11} {'Type':>11} {'Model':>14}"
txt = "\n".join([hdr] + [f"{a:48} {b:>11} {c:>10} {d:>11} {e:>11} {f:>14}" for a, b, c, d, e, f in rows])
open(os.path.join(out, "literature_comparison.txt"), "w").write(txt + "\n")
print(txt)
