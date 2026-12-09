"""Quick checks: run `python tests_validate.py`."""
import sys, numpy as np
sys.path.insert(0, "src")
from caf_model import *

R, a, mo, mw, G = 0.0127, 0.9 * 0.0127, 1.0, 0.001, 2.6
# 1. numerical solver matches analytical solution
r, w = solve_fd(R, a, mo, mw, G, n=401)
assert np.max(abs(w - velocity_profile(r, R, a, mo, mw, G))) / w.max() < 1e-4
# 2. integrating the velocity profile reproduces the closed-form flow rates
rr = np.linspace(0, R, 200001); ww = velocity_profile(rr, R, a, mo, mw, G)
Qo, Qw = flow_rates(R, a, mo, mw, G)
f = 2 * np.pi * rr * ww
assert abs(np.trapezoid(f[rr <= a], rr[rr <= a]) / Qo - 1) < 1e-3
# 3. equal viscosities -> single-phase Poiseuille: factor = fraction of flow inside r<a = 2eta^2 - eta^4
assert abs(reduction_factor(0.6, 1.0) - (2 * 0.6**2 - 0.6**4)) < 1e-12
# 4. optimum core ratio tends to 1/sqrt(2) for very viscous oil
assert abs(optimum_core_ratio(1e8) - 1 / np.sqrt(2)) < 1e-6
print("All validation checks passed.")
