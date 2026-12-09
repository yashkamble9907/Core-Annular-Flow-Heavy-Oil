"""
Core-Annular Flow (CAF) model for a high-viscosity oil core lubricated by a water annulus
in a horizontal pipe.

Assumptions (ideal "perfect" CAF, Joseph et al., 1997):
  - steady, laminar, fully developed, axisymmetric flow
  - concentric, smooth (non-wavy) oil/water interface; no slip at the interface
  - buoyancy and interfacial tension neglected

Notation
  R      pipe radius [m]           a   core (oil) radius [m]      eta = a/R
  mu_o   oil viscosity [Pa.s]      mu_w water viscosity [Pa.s]    m   = mu_o/mu_w
  G      driving pressure gradient  -dp/dz  [Pa/m]
"""
import numpy as np


# ---------------------------------------------------------------- analytical solution
def velocity_profile(r, R, a, mu_o, mu_w, G):
    """Axial velocity w(r) [m/s] from the analytical solution."""
    r = np.asarray(r, dtype=float)
    w_annulus = G / (4 * mu_w) * (R**2 - r**2)
    w_core = G / (4 * mu_o) * (a**2 - r**2) + G / (4 * mu_w) * (R**2 - a**2)
    return np.where(r <= a, w_core, w_annulus)


def flow_rates(R, a, mu_o, mu_w, G):
    """Volumetric flow rates (Q_oil, Q_water) [m^3/s]."""
    Qo = np.pi * G * (a**4 / (8 * mu_o) + a**2 * (R**2 - a**2) / (4 * mu_w))
    Qw = np.pi * G / (8 * mu_w) * (R**2 - a**2) ** 2
    return Qo, Qw


def pressure_gradient_for_oil_rate(Qo, R, a, mu_o, mu_w):
    """Pressure gradient G [Pa/m] needed to transport oil at rate Qo with core radius a."""
    return Qo / (np.pi * (a**4 / (8 * mu_o) + a**2 * (R**2 - a**2) / (4 * mu_w)))


def reduction_factor(eta, m):
    """G_single-phase-oil / G_CAF at equal oil flow rate = eta^4 + 2 m eta^2 (1 - eta^2)."""
    eta = np.asarray(eta, dtype=float)
    return eta**4 + 2 * m * eta**2 * (1 - eta**2)


def power_saving_factor(eta, m):
    """Pumping power of single-phase oil / total CAF pumping power (oil + water) at equal oil rate."""
    eta = np.asarray(eta, dtype=float)
    f = reduction_factor(eta, m)              # G0/G
    qw_over_qo = (1 - eta**2) ** 2 / (eta**4 / m + 2 * eta**2 * (1 - eta**2))
    return f / (1 + qw_over_qo)


def holdup_ratio(eta, m):
    """Two-fluid holdup ratio h = (Qo/Qw) / (Vo/Vw) = core velocity / annulus velocity ratio (>1)."""
    eta = np.asarray(eta, dtype=float)
    qo_qw = (eta**4 / m + 2 * eta**2 * (1 - eta**2)) / (1 - eta**2) ** 2
    vo_vw = eta**2 / (1 - eta**2)
    return qo_qw / vo_vw


def optimum_core_ratio(m):
    """eta that maximises the pressure-gradient reduction factor: d/d(eta) = 0."""
    # f = eta^4 (1 - 2m) + 2m eta^2  ->  eta^2 = m / (2m - 1)  (valid for m > 1)
    return np.sqrt(m / (2 * m - 1)) if m > 1 else 1.0


# ---------------------------------------------------------------- numerical solver
def solve_fd(R, a, mu_o, mu_w, G, n=400):
    """
    Finite-volume solution of  (1/r) d/dr( r mu(r) dw/dr ) = -G
    with symmetry at r=0 and no-slip at r=R. Viscosity is evaluated at control-volume faces;
    a face that straddles the interface gets the length-weighted harmonic mean, which keeps
    shear stress continuous across the oil/water interface.
    Returns (r_nodes, w).
    """
    r = np.linspace(0.0, R, n + 1)
    dr = r[1] - r[0]

    def mu_face(r1, r2):
        # harmonic (series-resistance) average of viscosity between nodes r1 < r2
        if r2 <= a:
            return mu_o
        if r1 >= a:
            return mu_w
        return (r2 - r1) / ((a - r1) / mu_o + (r2 - a) / mu_w)

    A = np.zeros((n + 1, n + 1))
    b = np.zeros(n + 1)
    for i in range(1, n):
        rp, rm = r[i] + dr / 2, r[i] - dr / 2
        mup, mum = mu_face(r[i], r[i + 1]), mu_face(r[i - 1], r[i])
        A[i, i - 1] = rm * mum
        A[i, i + 1] = rp * mup
        A[i, i] = -(rm * mum + rp * mup)
        b[i] = -G * r[i] * dr**2
    # r = 0 : integrate over control volume [0, dr/2] -> (dr/2) mu dw/dr = -G (dr/2)^2 / 2
    mup = mu_face(r[0], r[1])
    A[0, 0], A[0, 1] = -mup, mup
    b[0] = -G * dr**2 / 4
    A[n, n] = 1.0  # no slip at wall
    w = np.linalg.solve(A, b)
    return r, w
