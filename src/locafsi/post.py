"""Post-processing: US customary output units.

The solver works in SI internally (m, kg, s, Pa, N).  All reported results
(benchmark tables, plots, load histories) are given in US customary units,
with length in inches and force in lbf, per the project requirement.

Derived units used for reporting:
    length          in          pressure        psi (psia unless noted)
    force           lbf         moment          in-lbf
    mass            lbm         velocity        in/s (ft/s for sound speed)
    density         lbm/ft^3    area            in^2
    enthalpy        Btu/lbm     temperature     degF
"""
IN = 0.0254                      # m per inch
FT = 0.3048                      # m per foot
LBF = 4.4482216152605            # N per lbf
LBM = 0.45359237                 # kg per lbm
PSI = LBF / IN**2                # Pa per psi (6894.757...)
BTU = 1055.05585262              # J per Btu (IT)

TO_US = {
    "length": (1 / IN, "in"),
    "area": (1 / IN**2, "in^2"),
    "force": (1 / LBF, "lbf"),
    "moment": (1 / (LBF * IN), "in-lbf"),
    "pressure": (1 / PSI, "psi"),
    "mass": (1 / LBM, "lbm"),
    "density": (FT**3 / LBM, "lbm/ft^3"),
    "velocity": (1 / IN, "in/s"),
    "sound_speed": (1 / FT, "ft/s"),
    "enthalpy": (LBM / BTU, "Btu/lbm"),
    "stiffness": (IN / LBF, "lbf/in"),
}


def to_us(value, quantity):
    """Convert an SI value (scalar or array) to US customary; returns (value, unit)."""
    f, unit = TO_US[quantity]
    return value * f, unit


def kelvin_to_f(T):
    return (T - 273.15) * 9 / 5 + 32
