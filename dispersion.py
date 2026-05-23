"""
Tier 1 atmospheric dispersion model for MMA (methyl methacrylate) vapor.

EDUCATIONAL USE ONLY. This is a screening-level model built for technical
curiosity and learning. It is NOT a decision tool and must never be used to
inform real emergency response. Official OCFA / unified-command evacuation
orders are the only authoritative source during the Garden Grove incident.

Physics implemented:
  - Gaussian plume (continuous release) and Gaussian puff (instantaneous release)
  - Pasquill-Gifford stability classes A-F via Briggs sigma correlations
  - Inversion lid: vertical reflection terms capped at a mixing height
  - Dense-gas correction: MMA vapor density > 1, so the near-field cloud
    slumps and travels as a gravity current. We apply a simple Britter-McQuaid
    style screening criterion to flag where passive Gaussian theory is invalid
    and apply an empirical near-field width enhancement.

References (standard, public-domain screening methodology):
  - Pasquill-Gifford / Briggs dispersion coefficients
  - Britter & McQuaid (1988) dense gas dispersion workbook
  - Turner (1994) Workbook of Atmospheric Dispersion Estimates
"""

import numpy as np

# ----------------------------------------------------------------------
# Chemical properties: methyl methacrylate (MMA), C5H8O2
# ----------------------------------------------------------------------
MMA = {
    "name": "methyl methacrylate",
    "formula": "C5H8O2",
    "molar_mass": 100.12,        # g/mol
    "vapor_density_rel": 3.45,   # relative to air (heavier -> slumps)
    "liquid_density": 940.0,     # kg/m^3
    "vapor_pressure_25C": 3900,  # Pa (approx, at 25 C)
    "boiling_point_C": 100.5,
    "flash_point_C": 2.0,
    # Exposure thresholds (ppm)
    "IDLH_ppm": 1000.0,
    "ERPG2_ppm": 75.0,
    "ERPG1_ppm": 10.0,
}

R_GAS = 8.314  # J/mol/K


def ppm_to_kg_m3(ppm, molar_mass, T=293.15, P=101325.0):
    """Convert a volumetric ppm concentration to mass concentration kg/m^3."""
    mol_per_m3 = P / (R_GAS * T)            # total moles of air per m^3
    mol_frac = ppm * 1e-6
    return mol_frac * mol_per_m3 * molar_mass / 1000.0


def kg_m3_to_ppm(c, molar_mass, T=293.15, P=101325.0):
    """Inverse of ppm_to_kg_m3."""
    mol_per_m3 = P / (R_GAS * T)
    mol_of_species = (c * 1000.0) / molar_mass
    return (mol_of_species / mol_per_m3) * 1e6


# ----------------------------------------------------------------------
# Pasquill-Gifford dispersion coefficients (Briggs, open-country curves)
# ----------------------------------------------------------------------
# sigma_y = a*x / sqrt(1 + b*x);  sigma_z = c*x / (1 + d*x)^e   (x in metres)
_BRIGGS = {
    "A": dict(ay=0.22, by=1e-4, cz=0.20, dz=0.0,    ez=1.0),
    "B": dict(ay=0.16, by=1e-4, cz=0.12, dz=0.0,    ez=1.0),
    "C": dict(ay=0.11, by=1e-4, cz=0.08, dz=2e-4,   ez=-0.5),
    "D": dict(ay=0.08, by=1e-4, cz=0.06, dz=1.5e-3, ez=-0.5),
    "E": dict(ay=0.06, by=1e-4, cz=0.03, dz=3e-4,   ez=-1.0),
    "F": dict(ay=0.04, by=1e-4, cz=0.016, dz=3e-4,  ez=-1.0),
}


def sigma_y(x, stability):
    p = _BRIGGS[stability]
    x = np.maximum(x, 1.0)
    return p["ay"] * x / np.sqrt(1.0 + p["by"] * x)


def sigma_z(x, stability):
    p = _BRIGGS[stability]
    x = np.maximum(x, 1.0)
    return p["cz"] * x / (1.0 + p["dz"] * x) ** (-p["ez"])


# ----------------------------------------------------------------------
# Gaussian plume — continuous release with inversion lid
# ----------------------------------------------------------------------
def plume_concentration(x, y, z, Q, U, H, stability,
                        mixing_height=None, n_reflections=6):
    """
    Ground-level-capable Gaussian plume concentration (kg/m^3).

    x : downwind distance (m), must be > 0
    y : crosswind distance (m)
    z : height above ground (m)
    Q : emission rate (kg/s)
    U : wind speed at release height (m/s)
    H : effective release height (m)
    stability : Pasquill class 'A'..'F'
    mixing_height : inversion lid height (m). None = no lid (unlimited).
    n_reflections : number of image sources for multiple reflection.

    The inversion lid is modelled by image sources reflected about both the
    ground (z=0) and the lid (z=L), trapping material in the mixed layer.
    """
    x = np.asarray(x, dtype=float)
    sy = sigma_y(x, stability)
    sz = sigma_z(x, stability)

    with np.errstate(divide="ignore", invalid="ignore"):
        cross = np.exp(-0.5 * (y / sy) ** 2)

        vert = np.exp(-0.5 * ((z - H) / sz) ** 2) + \
               np.exp(-0.5 * ((z + H) / sz) ** 2)

        if mixing_height is not None:
            L = mixing_height
            for n in range(1, n_reflections + 1):
                vert += np.exp(-0.5 * ((z - H + 2 * n * L) / sz) ** 2)
                vert += np.exp(-0.5 * ((z + H + 2 * n * L) / sz) ** 2)
                vert += np.exp(-0.5 * ((z - H - 2 * n * L) / sz) ** 2)
                vert += np.exp(-0.5 * ((z + H - 2 * n * L) / sz) ** 2)
            # Far downwind, a capped layer becomes well-mixed in the vertical;
            # the reflection sum already approaches the uniform value C/(U*L).

        c = (Q / (2.0 * np.pi * U * sy * sz)) * cross * vert

    c = np.where(x <= 0.0, 0.0, c)
    return np.nan_to_num(c, nan=0.0, posinf=0.0)


# ----------------------------------------------------------------------
# Gaussian puff — instantaneous release (tank-failure proxy)
# ----------------------------------------------------------------------
def puff_concentration(x, y, z, M, U, H, stability, t,
                        mixing_height=None, n_reflections=6):
    """
    Concentration (kg/m^3) from an instantaneous puff of mass M (kg),
    evaluated at time t (s) after release. Puff centre is at x_c = U*t.
    Dispersion coefficients are evaluated at the travel distance x_c.
    """
    xc = U * t
    sy = sigma_y(xc, stability)
    sz = sigma_z(xc, stability)
    sx = sy  # along-wind spread approximated equal to crosswind for screening

    with np.errstate(divide="ignore", invalid="ignore"):
        along = np.exp(-0.5 * ((x - xc) / sx) ** 2)
        cross = np.exp(-0.5 * (y / sy) ** 2)
        vert = np.exp(-0.5 * ((z - H) / sz) ** 2) + \
               np.exp(-0.5 * ((z + H) / sz) ** 2)
        if mixing_height is not None:
            L = mixing_height
            for n in range(1, n_reflections + 1):
                for s in (-1, 1):
                    vert += np.exp(-0.5 * ((z - s * H + 2 * n * L) / sz) ** 2)
                    vert += np.exp(-0.5 * ((z - s * H - 2 * n * L) / sz) ** 2)

        norm = M / ((2.0 * np.pi) ** 1.5 * sx * sy * sz)
        c = norm * along * cross * vert

    return np.nan_to_num(c, nan=0.0, posinf=0.0)


# ----------------------------------------------------------------------
# Source terms
# ----------------------------------------------------------------------
def pool_evaporation_rate(pool_area_m2, U, T=293.15,
                          vapor_pressure=None, molar_mass=None):
    """
    Evaporation rate (kg/s) from a liquid pool, using the classic
    Mackay-Matsugu mass-transfer correlation as used in EPA screening tools.

        E = k * A * P_v * M / (R * T)

    with mass-transfer coefficient k = 0.0048 * U^0.78 (m/s), U in m/s.
    This is a screening estimate only.
    """
    if vapor_pressure is None:
        vapor_pressure = MMA["vapor_pressure_25C"]
    if molar_mass is None:
        molar_mass = MMA["molar_mass"]
    k = 0.0048 * U ** 0.78
    E = k * pool_area_m2 * vapor_pressure * (molar_mass / 1000.0) / (R_GAS * T)
    return E


def pool_area_from_spill(volume_gal, depth_m=0.01):
    """Spread a spill volume into a shallow pool of given mean depth."""
    volume_m3 = volume_gal * 0.00378541
    return volume_m3 / depth_m


# ----------------------------------------------------------------------
# Dense-gas screening: Britter-McQuaid criterion
# ----------------------------------------------------------------------
def dense_gas_regime(Q_or_M, U, characteristic_length, rho_gas, rho_air=1.20,
                     instantaneous=False):
    """
    Returns a dict describing whether dense-gas (gravity-current) effects
    dominate. Based on the Britter-McQuaid screening parameter.

    For a continuous release the criterion compares a buoyancy length scale
    against the source size. If the returned 'dense' flag is True, the
    passive Gaussian result understates near-field crosswind spread and
    overstates plume height: treat Gaussian output as a lower bound on
    ground-level concentration in the near field.
    """
    g = 9.81
    g_prime = g * (rho_gas - rho_air) / rho_air  # reduced gravity

    if instantaneous:
        # initial cloud volume from mass and density
        V0 = Q_or_M / rho_gas
        lc = V0 ** (1.0 / 3.0)
        param = (g_prime * V0 ** (1.0 / 3.0)) ** 0.5 / U
    else:
        # continuous: volumetric source flux
        q0 = Q_or_M / rho_gas
        lc = (q0 / U) ** 0.5
        param = (g_prime * q0 / U) ** (1.0 / 3.0) / U

    return {
        "reduced_gravity": g_prime,
        "richardson_like": param,
        "dense": param > 0.15,   # standard Britter-McQuaid cutoff (~0.15)
        "char_length": lc,
    }


def dense_gas_width_factor(richardson_like):
    """
    Empirical multiplier applied to sigma_y in the near field to crudely
    represent gravity-driven lateral slumping. Screening-level only.
    Returns a factor >= 1.
    """
    return 1.0 + 1.6 * np.clip(richardson_like, 0.0, 1.5)
