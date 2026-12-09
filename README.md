# Core-Annular Flow (CAF): Water-Lubricated Transport of Heavy Oil

Analytical and numerical model of **core-annular flow**, where a viscous oil core is carried through a pipe
inside a thin lubricating water film. It is a companion study to my final-year project, in which I simulated the same
flow in **Ansys Fluent**. This repo gives an independent, fast check on pressure drop, velocity profile and
holdup, along with a parametric study that would be expensive to run in CFD.

<p align="center"><img src="results/velocity_profile_validation.png" width="850"></p>

## Why it matters
Heavy crude (1,000 to 100,000 cP) is very expensive to pump. If water (about 1 cP) flows next to the wall and the oil
stays in the core, wall friction is set by water, not oil. The pressure drop can fall by **two to three orders of
magnitude**. This is the principle behind lubricated pipelining of heavy oil and bitumen.

## Model
Steady, laminar, fully developed, concentric "perfect" CAF in a horizontal pipe of radius *R* with core radius *a*:

| Region | Axial velocity |
|---|---|
| Water annulus, a ≤ r ≤ R | w = G (R² − r²) / 4μ_w |
| Oil core, r ≤ a | w = G (a² − r²) / 4μ_o + G (R² − a²) / 4μ_w |

At equal oil flow rate, the pressure-gradient reduction relative to oil flowing alone is

**G_oil / G_CAF = η⁴ + 2 m η² (1 − η²)**, where η = a/R and m = μ_o/μ_w,

with the maximum at **η_opt = √(m / (2m − 1)) → 0.707** for viscous oils.

A **finite-volume solver** for (1/r) d/dr(r μ dw/dr) = −G (with harmonic-mean face viscosity at the interface) is
validated against the analytical solution and shows second-order grid convergence.

## Key results (`results/summary.txt`)
Base case: 25.4 mm pipe, 1,000 cP oil, 1 cP water, a/R = 0.9, oil rate 0.5 L/min.

| Quantity | Value |
|---|---|
| Pressure gradient, oil alone | 816 Pa/m |
| Pressure gradient, CAF | 2.6 Pa/m |
| **Pressure-gradient reduction** | **≈ 308×** |
| Pumping-power saving (including water) | ≈ 276× |
| Water needed | 0.059 L/min (10.5 % water cut) |
| Holdup ratio h | ≈ 2.0 (oil core moves about twice as fast as the annulus water on average) |
| Numerical vs analytical error | < 0.001 % (401 radial cells) |

Optimum operating points:

| Viscosity ratio m | Optimum a/R (pressure) | Max pressure reduction | Optimum a/R (total power) | Max power saving |
|---|---|---|---|---|
| 100 | 0.709 | 50× | 0.79 | 36× |
| 1,000 | 0.707 | 500× | 0.79 | 361× |
| 10,000 | 0.707 | 5,000× | 0.79 | 3,607× |

**Takeaway:** the best core size for lowest *pressure gradient* (a/R ≈ 0.71) is not the best for lowest *total pumping
power* (a/R ≈ 0.79), because a thicker water film costs extra water pumping. Design should optimise power, not just ΔP.

<p align="center"><img src="results/reduction_factor.png" width="420"> <img src="results/power_and_holdup.png" width="420"></p>

## Comparison with published data
I compared the model with studies compiled in **Xie et al. (2023), "Review of Core Annular Flow", *Energies* 16, 1496**.
For each study, the model predicts the pressure-gradient reduction at the reported oil viscosity and water/oil input
ratio (`src/literature_comparison.py`):

| Study (as reported in the review) | Oil viscosity | Water/oil ratio | Reported reduction | Ideal model |
|---|---|---|---|---|
| Clark & Shapiro (1949), horizontal pipe, 24% water | 0.8–1 Pa·s | 0.32 | 7.8–10.5× (total) | 380–475× |
| Cavicchio et al., vertical pipe | 1.729 Pa·s | 0.07–0.5 | up to 100× (frictional) | 374–865× |
| Parda & Bannwart, 1-inch vertical pipe | 17.6 Pa·s | 0.07–0.5 | 700–2000× (frictional) | 3,793–8,800× |

<p align="center"><img src="results/literature_comparison.png" width="700"></p>

**What this shows:** the ideal model correctly predicts that the reduction grows with oil viscosity (the same trend as the
experiments) and gets the **order of magnitude** right for frictional pressure drop at high viscosity (Parda & Bannwart).
It **over-predicts** in every case, by about 4–50×, because real pipes have wavy and eccentric cores, turbulence in the
water film, oil fouling the wall, and gravity effects in vertical flow. So the analytical model is a reliable
**upper bound** for screening. Quantitative design needs CFD that resolves the interface, which is what my
**Ansys Fluent VOF** final-year project does.

## Run it
```bash
pip install -r requirements.txt
python src/run_study.py              # figures + results/summary.txt
python src/literature_comparison.py  # model vs published data
python tests_validate.py     # analytical/numerical consistency checks
```

## Limitations
This is the idealised laminar, concentric case. Real CAF has a wavy interface, eccentric cores (buoyancy, since
oil is lighter than water), turbulence in the annulus and wall fouling. Those effects are what the **Ansys Fluent
VOF simulation** in my final-year project is for. This model serves as a benchmark and a quick design-screening tool.

## References
- B. Xie, F. Jiang, H. Lin, M. Zhang, Z. Gui, J. Xiang, "Review of Core Annular Flow", *Energies* 16 (2023) 1496. https://doi.org/10.3390/en16031496
- D. D. Joseph, R. Bai, K. P. Chen, Y. Y. Renardy, "Core-annular flows", *Annu. Rev. Fluid Mech.* 29 (1997) 65–90.

---
**Yash Kamble**, B.Tech Chemical Engineering, IIT (ISM) Dhanbad
