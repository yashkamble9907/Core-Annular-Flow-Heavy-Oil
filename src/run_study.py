"""Run validation and parametric study; write figures and a results table to ../results."""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from caf_model import (velocity_profile, flow_rates, solve_fd, reduction_factor,
                       power_saving_factor, holdup_ratio, optimum_core_ratio,
                       pressure_gradient_for_oil_rate)

OUT = os.path.join(os.path.dirname(__file__), "..", "results")
os.makedirs(OUT, exist_ok=True)

# Base case: heavy oil in a 1-inch (25.4 mm ID) lab pipe
R = 0.0127          # m
mu_o = 1.0          # Pa.s  (heavy crude ~1000 cP)
mu_w = 0.001        # Pa.s  (water at ~20 C)
eta = 0.9
a = eta * R
Qo = 0.5e-3 / 60    # 0.5 L/min oil

lines = []
G = pressure_gradient_for_oil_rate(Qo, R, a, mu_o, mu_w)
G0 = 8 * mu_o * Qo / (np.pi * R**4)
_, Qw = flow_rates(R, a, mu_o, mu_w, G)
lines.append(f"Base case: D = {2*R*1000:.1f} mm, mu_o = {mu_o*1000:.0f} cP, mu_w = {mu_w*1000:.0f} cP, eta = {eta}")
lines.append(f"Oil flow rate                       : {Qo*6e4:.2f} L/min")
lines.append(f"Required water flow rate            : {Qw*6e4:.3f} L/min  (water cut {Qw/(Qo+Qw)*100:.1f} %)")
lines.append(f"Pressure gradient, oil alone        : {G0:,.0f} Pa/m")
lines.append(f"Pressure gradient, core-annular flow: {G:,.1f} Pa/m")
lines.append(f"Reduction factor G0/G               : {G0/G:,.0f}x")
lines.append(f"Pumping power saving factor         : {power_saving_factor(eta, mu_o/mu_w):,.0f}x")
lines.append(f"Holdup ratio h                      : {holdup_ratio(eta, mu_o/mu_w):.3f}")

# ---- 1. validation: finite-volume vs analytical
r, w_fd = solve_fd(R, a, mu_o, mu_w, G, n=400)
w_an = velocity_profile(r, R, a, mu_o, mu_w, G)
err = np.max(np.abs(w_fd - w_an)) / np.max(w_an)
lines.append(f"Numerical vs analytical max error   : {err*100:.4f} % (400 radial cells)")
conv = []
for n in [23, 47, 97, 199, 401, 797]:
    rr, ww = solve_fd(R, a, mu_o, mu_w, G, n=n)
    conv.append((n, np.max(np.abs(ww - velocity_profile(rr, R, a, mu_o, mu_w, G))) / np.max(w_an)))

fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].plot(w_an, r * 1000, "k-", lw=2, label="Analytical")
ax[0].plot(w_fd[::12], r[::12] * 1000, "o", ms=5, mfc="none", color="#d9534f", label="Finite-volume solver")
ax[0].axhline(a * 1000, ls="--", color="grey", lw=1)
ax[0].text(0.02 * w_an.max(), a * 1000 + 0.15, "oil/water interface", fontsize=9, color="grey")
ax[0].set_xlabel("Axial velocity w [m/s]"); ax[0].set_ylabel("Radial position r [mm]")
ax[0].set_title("Velocity profile in core-annular flow"); ax[0].legend()
ns, es = zip(*conv)
ax[1].loglog(ns, es, "o-", color="#0275d8")
ax[1].set_xlabel("Radial cells N"); ax[1].set_ylabel("Max relative error")
ax[1].set_title("Grid-convergence study"); ax[1].grid(True, which="both", alpha=0.3)
ax[1].set_xticks(ns); ax[1].set_xticklabels([str(v) for v in ns]); ax[1].minorticks_off()
fig.tight_layout(); fig.savefig(os.path.join(OUT, "velocity_profile_validation.png"), dpi=150)

# ---- 2. pressure-gradient reduction vs core ratio for several viscosity ratios
etas = np.linspace(0.3, 0.995, 300)
fig, ax = plt.subplots(figsize=(6.5, 4.2))
for m in [10, 100, 1000, 10000]:
    ax.semilogy(etas, reduction_factor(etas, m), lw=2, label=f"m = {m}")
    eo = optimum_core_ratio(m)
    ax.plot(eo, reduction_factor(eo, m), "k.", ms=9)
ax.set_xlabel("Core-to-pipe radius ratio  a/R"); ax.set_ylabel("Pressure-gradient reduction  G$_{oil}$/G$_{CAF}$")
ax.set_title("Drag reduction by water lubrication (dots = optimum)")
ax.grid(True, which="both", alpha=0.3); ax.legend(title="viscosity ratio m", loc="lower left", fontsize=8, ncol=2)
fig.tight_layout(); fig.savefig(os.path.join(OUT, "reduction_factor.png"), dpi=150)

# ---- 3. pumping-power saving and holdup ratio
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
for m in [100, 1000, 10000]:
    ax[0].semilogy(etas, power_saving_factor(etas, m), lw=2, label=f"m = {m}")
    ax[1].plot(etas, holdup_ratio(etas, m), lw=2, label=f"m = {m}")
ax[0].set_xlabel("a/R"); ax[0].set_ylabel("Pumping power saving factor"); ax[0].set_title("Total pumping power (oil + water)")
ax[1].set_xlabel("a/R"); ax[1].set_ylabel("Holdup ratio h"); ax[1].set_title("Holdup ratio (core moves faster than annulus)")
for x in ax: x.grid(True, which="both", alpha=0.3); x.legend()
fig.tight_layout(); fig.savefig(os.path.join(OUT, "power_and_holdup.png"), dpi=150)

lines.append("")
lines.append("Optimum core ratio and maximum reduction factor:")
lines.append(f"{'m':>8} {'eta_opt':>9} {'max G0/G':>12} {'water cut at opt %':>20}")
for m in [10, 100, 1000, 10000]:
    eo = optimum_core_ratio(m)
    q = (1 - eo**2) ** 2 / (eo**4 / m + 2 * eo**2 * (1 - eo**2))
    lines.append(f"{m:>8} {eo:>9.4f} {reduction_factor(eo, m):>12,.1f} {q/(1+q)*100:>20.2f}")

txt = "\n".join(lines)
open(os.path.join(OUT, "summary.txt"), "w").write(txt + "\n")
print(txt)
