"""

Ablative layer heat load estimate from conduction and convection in the chamber, throat, and nozzle
Geometry is simplified using the areas currently in the CAD file.
Radiative heat is ignored as compared to the convective heat it has insignificant effects on the outcome
and because no radiation represents a worst-case-scenaria.

"""

import math
import csv

# ---------------------------------------------------------------------------
# UNIT CONVERSIONS / CONSTANTS
# ---------------------------------------------------------------------------
PSI_TO_PA = 6894.757
LBM_TO_KG = 0.45359237
FT_TO_M = 0.3048
CAL_G_K_TO_J_KG_K = 4184.0      # cal/(g*K) -> J/(kg*K)
MILLIPOISE_TO_PA_S = 1.0e-4     # millipoise -> Pa*s

# ---------------------------------------------------------------------------
# INPUTS -- ENGINE
# ---------------------------------------------------------------------------
Pc_psi = 600.0           # psi, chamber pressure
Pe_psia = 8.29           # psi, atmosphereic pressure at 15000 ft (design parameter)
T0 = 3363.0              # K, chamber temperature (CEA)
gamma = 1.1831           # chamber gammas (CEA)
mdot_lbm = 5.1464        # lbm/s, total propellant flow
c_star_fps = 6088.1      # ft/s, CEA CSTAR

# ---------------------------------------------------------------------------
# INPUTS -- CEA TRANSPORT PROPERTIES (chamber, throat), equilibrium set
# ---------------------------------------------------------------------------

mu_ch = 1.0145 * MILLIPOISE_TO_PA_S            # Pa*s
mu_th = 0.96267 * MILLIPOISE_TO_PA_S           # Pa*s
cp_ch = 1.0179 * CAL_G_K_TO_J_KG_K             # J/(kg*K)
cp_th = 0.8925 * CAL_G_K_TO_J_KG_K             # J/(kg*K)
Pr_ch = 0.3807                                 # equilibrium Prandtl number
Pr_th = 0.3858

# ---------------------------------------------------------------------------
# INPUTS -- GEOMETRY
# ---------------------------------------------------------------------------
CHAMBER_RADIUS_CM = 4.755  # cm, inner radius of the cylindrical chamber (CAD); sets Ac/At
L_CYL = 0.146426          # m, cylindrical chamber length
THETA_CONV = 25.7         # deg, convergent half-angle
THETA_DIV = 10.8          # deg, divergent half-angle
RC_OVER_RT = 1.5          # throat wall radius of curvature / throat radius (Bartz term)

# Exact wetted (gas-side) areas of each zone from the CAD contour, in cm^2.
AREA_CYLINDER_CM2 = 437.45
AREA_CONVERGENT_CM2 = 70.72
AREA_THROAT_CM2 = 31.04     # curved region around the minimum diameter; None = no separate throat zone
AREA_DIVERGENT_CM2 = 258.19
EXIT_AREA_CM2 = math.pi * 5.39093 ** 2   # exit-plane area from the CAD exit radius, 5.39093 cm (= 91.30 cm^2).
                                         # None = use the area ratio from the design Pe instead

# ---------------------------------------------------------------------------
# INPUTS -- SURFACE AND ABLATOR
# ---------------------------------------------------------------------------
T_S = 2000.0              # K, ablating/char surface temperature estimate
PHI_BLOW = 0.75           # blowing correction on h_g
T_BURN = 15.0             # s, burn duration (design parameter)

H_ABL = 10.0e6            # J/kg, effective heat of ablation
RHO_VIRGIN = 1450.0       # kg/m^3, virgin laminate density (rule-of-mixtures estimate)
K_LAMINATE = 0.55         # W/(m*K), through-thickness conductivity
CP_LAMINATE = 920.0       # J/(kg*K), laminate specific heat

OUTPUT_CSV = "ablative_heat_load.csv"


# ---------------------------------------------------------------------------
# FUNCTIONS -- FLOW AND GEOMETRY
# ---------------------------------------------------------------------------
def throat_area(mdot, c_star, Pc):
    """Throat area, m^2, from mass flow, characteristic velocity, and chamber pressure.
       Used to fact check the actual throat areas from the python file"""
    A_t = mdot * c_star / Pc
    return A_t


def exit_mach_number(P0, Pe, gamma):
    """Exit Mach number from the chamber-to-exit pressure ratio."""
    M_exit = math.sqrt((2.0 / (gamma - 1.0)) * ((P0 / Pe) ** ((gamma - 1.0) / gamma) - 1.0))
    return M_exit


def area_ratio_from_mach(M, gamma):
    """Isentropic A/A* for a given Mach number."""
    term = (2.0 / (gamma + 1.0)) * (1.0 + (gamma - 1.0) / 2.0 * M ** 2)
    ratio = (1.0 / M) * term ** ((gamma + 1.0) / (2.0 * (gamma - 1.0)))
    return ratio


def cylinder_area(R, L):
    """Lateral area of a cylinder, m^2."""
    A = 2.0 * math.pi * R * L
    return A


def resolve_area(exact_cm2, estimate_m2):
    """Wetted area in m^2: rough geometric estimate to complement the exact CAD value."""
    if exact_cm2 is None:
        area = estimate_m2
    else:
        area = exact_cm2 * 1.0e-4
    return area


def min_lateral_area(R1, R2):
    """Smallest possible lateral area, m^2, of a revolved wall running from radius R1 to R2.
    It is the wall's projection onto the plane perpendicular to the axis."""
    A = math.pi * abs(R1 ** 2 - R2 ** 2)
    return A


def mach_from_area_ratio(ratio, gamma):
    """Supersonic Mach number for a given A/A*, by bisection."""
    lo, hi = 1.0, 10.0
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if area_ratio_from_mach(mid, gamma) < ratio:
            lo = mid
        else:
            hi = mid
    M = 0.5 * (lo + hi)
    return M


def cone_area(R1, R2, half_angle_deg):
    """Lateral area of a conical section between radii R1 and R2, m^2."""
    slant = abs(R1 - R2) / math.sin(math.radians(half_angle_deg))
    A = math.pi * (R1 + R2) * slant
    return A


# ---------------------------------------------------------------------------
# FUNCTIONS -- HEAT TRANSFER
# ---------------------------------------------------------------------------
def bartz_sigma(T_wall, T0, M, gamma):
    """Bartz property-variation correction factor."""
    t = 1.0 + (gamma - 1.0) / 2.0 * M ** 2
    sigma = 1.0 / ((0.5 * (T_wall / T0) * t + 0.5) ** 0.68 * t ** 0.12)
    return sigma


def bartz_h_g(D_t, R_curv, Pc, c_star, mu, cp, Pr, A_t_over_A, sigma):
    """Bartz gas-side heat transfer coefficient, W/(m^2*K). SI inputs:
    Pc in Pa, c* in m/s, mu in Pa*s, cp in J/(kg*K)."""
    h_g = (0.026 / D_t ** 0.2) * (mu ** 0.2 * cp / Pr ** 0.6) \
        * (Pc / c_star) ** 0.8 * (D_t / R_curv) ** 0.1 * A_t_over_A ** 0.9 * sigma
    return h_g


def adiabatic_wall_temperature(T0, M, gamma, Pr):
    """Recovery (adiabatic wall) temperature, K, with turbulent r = Pr^(1/3)."""
    r = Pr ** (1.0 / 3.0)
    T_aw = T0 * (1.0 + r * (gamma - 1.0) / 2.0 * M ** 2) / (1.0 + (gamma - 1.0) / 2.0 * M ** 2)
    return T_aw


def convective_flux(h_g, phi_blow, T_aw, T_s):
    """Convective heat flux into the surface, W/m^2."""
    q_conv = h_g * phi_blow * (T_aw - T_s)
    return q_conv


def zone_average_flux(q_a, q_b):
    """Average flux over a zone from the fluxes at its two end stations, W/m^2.
    Geometric mean, because flux changes by large factors along the convergent
    and divergent sections and a plain average would overpredict."""
    q_avg = math.sqrt(q_a * q_b)
    return q_avg


def station_heat_flux(A_over_At, M, mu, cp, Pr, D_t, R_curv, Pc, c_star):
    """Heat flux terms at one station. Returns a dict with h_g, T_aw, and fluxes in W/m^2."""
    sigma = bartz_sigma(T_S, T0, M, gamma)
    h_g = bartz_h_g(D_t, R_curv, Pc, c_star, mu, cp, Pr, 1.0 / A_over_At, sigma)
    T_aw = adiabatic_wall_temperature(T0, M, gamma, Pr)
    q_conv = convective_flux(h_g, PHI_BLOW, T_aw, T_S)
    q_net = q_conv      # no re-radiation credit, so the net flux equals the convective flux
    result = {"h_g": h_g, "T_aw": T_aw, "q_conv": q_conv, "q_net": q_net}
    return result


# ---------------------------------------------------------------------------
# FUNCTIONS -- ABLATOR SIZING
# ---------------------------------------------------------------------------
def recession_depth(q_net, t_burn, h_abl, rho_virgin):
    """Surface recession, m, from net flux and effective heat of ablation."""
    s = q_net * t_burn / (h_abl * rho_virgin)
    return s


def thermal_penetration_depth(k, rho, cp, t_burn):
    """Rough heat penetration depth, m, behind the receding surface."""
    delta = math.sqrt(k / (rho * cp) * t_burn)
    return delta


# ---------------------------------------------------------------------------
# CALCULATION
# ---------------------------------------------------------------------------
def compute_heat_load():
    Pc = Pc_psi * PSI_TO_PA
    Pe = Pe_psia * PSI_TO_PA
    mdot = mdot_lbm * LBM_TO_KG
    c_star = c_star_fps * FT_TO_M

    A_t = throat_area(mdot, c_star, Pc)
    R_t = math.sqrt(A_t / math.pi)
    D_t = 2.0 * R_t
    R_curv = RC_OVER_RT * R_t

    if EXIT_AREA_CM2 is None:
        M_exit = exit_mach_number(Pc, Pe, gamma)
        eps = area_ratio_from_mach(M_exit, gamma)
    else:
        eps = EXIT_AREA_CM2 * 1.0e-4 / A_t
        M_exit = mach_from_area_ratio(eps, gamma)

    R_ch = CHAMBER_RADIUS_CM * 1.0e-2
    contraction_ratio = math.pi * R_ch ** 2 / A_t

    # three stations: (name, A/At, Mach, mu, cp, Pr)
    stations = [
        ("chamber", contraction_ratio, 0.0, mu_ch, cp_ch, Pr_ch),
        ("throat", 1.0, 1.0, mu_th, cp_th, Pr_th),
        ("exit", eps, M_exit, mu_th, cp_th, Pr_th),
    ]

    delta = thermal_penetration_depth(K_LAMINATE, RHO_VIRGIN, CP_LAMINATE, T_BURN)

    st = {}
    for name, A_over_At, M, mu, cp, Pr in stations:
        f = station_heat_flux(A_over_At, M, mu, cp, Pr, D_t, R_curv, Pc, c_star)
        s = recession_depth(f["q_net"], T_BURN, H_ABL, RHO_VIRGIN)
        f.update({"A_over_At": A_over_At, "Mach": M, "recession": s, "layer": s + delta})
        st[name] = f

    # wetted area of each zone
    R_ex = R_t * math.sqrt(eps)
    zones = [
        ("cylinder", resolve_area(AREA_CYLINDER_CM2, cylinder_area(R_ch, L_CYL)), st["chamber"]["q_net"]),
        ("convergent", resolve_area(AREA_CONVERGENT_CM2, cone_area(R_ch, R_t, THETA_CONV)),
         zone_average_flux(st["chamber"]["q_net"], st["throat"]["q_net"])),
        ("throat", resolve_area(AREA_THROAT_CM2, 0.0), st["throat"]["q_net"]),
        ("divergent", resolve_area(AREA_DIVERGENT_CM2, cone_area(R_t, R_ex, THETA_DIV)),
         zone_average_flux(st["throat"]["q_net"], st["exit"]["q_net"])),
    ]

    # sanity check: a revolved wall can never have less area than its projection
    warnings = []
    for name, area, R_a, R_b in [("convergent", zones[1][1], R_ch, R_t), ("divergent", zones[3][1], R_t, R_ex)]:
        a_min = min_lateral_area(R_a, R_b)
        if area < 0.95 * a_min:
            warnings.append(f"{name} area {area * 1.0e4:.1f} cm^2 is below the geometric minimum "
                            f"{a_min * 1.0e4:.1f} cm^2 for radii {R_a * 100:.2f} -> {R_b * 100:.2f} cm")

    zone_rows = []
    Q_dot = 0.0
    for name, area, q_avg in zones:
        Q = q_avg * area
        Q_dot += Q
        zone_rows.append({
            "zone": name,
            "wetted_area_m2": area,
            "avg_net_flux_MW_m2": q_avg / 1.0e6,
            "power_kW": Q / 1.0e3,
            "energy_MJ": Q * T_BURN / 1.0e6,
        })

    E_total = Q_dot * T_BURN

    summary = {
        "D_t_mm": D_t * 1000.0,
        "A_t_cm2": A_t * 1.0e4,
        "expansion_ratio": eps,
        "M_exit": M_exit,
        "Q_dot_W": Q_dot,
        "E_total_J": E_total,
        "q_net_throat_MW_m2": st["throat"]["q_net"] / 1.0e6,
        "h_g_throat": st["throat"]["h_g"],
        "recession_throat_mm": st["throat"]["recession"] * 1000.0,
        "layer_throat_mm": st["throat"]["layer"] * 1000.0,
        "thermal_depth_mm": delta * 1000.0,
        "warnings": warnings,
    }
    return st, zone_rows, summary


# ---------------------------------------------------------------------------
# MAIN
# ---------------------------------------------------------------------------
def main():
    st, zone_rows, s = compute_heat_load()

    with open(OUTPUT_CSV, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=zone_rows[0].keys())
        writer.writeheader()
        writer.writerows(zone_rows)

    print("Sizing from CEA values")
    print("-----------------------")
    print(f"  Throat area, A_t         : {s['A_t_cm2']:.3f} cm^2")
    print(f"  Throat diameter, D_t     : {s['D_t_mm']:.2f} mm")
    print(f"  Expansion ratio (Pc/Pe)  : {s['expansion_ratio']:.3f}  (exit Mach {s['M_exit']:.3f})")

    print("\nHeat flux at each station")
    print("--------------------------")
    print(f"  {'station':<9}{'A/At':>7}{'Mach':>7}{'h_g W/m2K':>12}{'T_aw K':>9}{'q_net MW/m2':>13}{'recession mm':>14}")
    for name, f in st.items():
        print(f"  {name:<9}{f['A_over_At']:>7.2f}{f['Mach']:>7.2f}{f['h_g']:>12.0f}{f['T_aw']:>9.0f}"
              f"{f['q_net'] / 1.0e6:>13.2f}{f['recession'] * 1000.0:>14.2f}")

    print("\nThermal load on the ablative layer")
    print("-----------------------------------")
    for row in zone_rows:
        print(f"  {row['zone']:<11} {row['wetted_area_m2'] * 1.0e4:>7.1f} cm^2   {row['avg_net_flux_MW_m2']:>6.2f} MW/m^2"
              f"   {row['power_kW']:>7.1f} kW")
    print(f"  Total power, Q_dot       : {s['Q_dot_W'] / 1.0e6:.3f} MW")
    print(f"  Total energy over {T_BURN:.0f} s  : {s['E_total_J'] / 1.0e6:.2f} MJ")

    print("\nLayer sizing at the throat (uses placeholder ablator properties)")
    print("------------------------------------------------------------------")
    print(f"  Throat recession         : {s['recession_throat_mm']:.2f} mm")
    print(f"  Heat penetration depth   : {s['thermal_depth_mm']:.2f} mm")
    print(f"  Layer thickness, throat  : {s['layer_throat_mm']:.2f} mm (before margin)")
    for w in s["warnings"]:
        print(f"\n  WARNING: {w}")
    print(f"\nWrote {len(zone_rows)} zones to {OUTPUT_CSV}")


if __name__ == "__main__":
    main()
