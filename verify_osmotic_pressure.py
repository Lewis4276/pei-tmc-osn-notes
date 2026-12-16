#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Verify / reproduce the osmotic-pressure tables in
README_甲苯正庚烷渗透压计算.md

Usage:
    python verify_osmotic_pressure.py

No third-party packages required. Edit the parameters below if you want to
check a different temperature, density, or activity-coefficient model.
"""

import math

# ---------------------------------------------------------------------------
# Inputs (25 °C)
# ---------------------------------------------------------------------------
R = 8.314462618          # J mol^-1 K^-1
T = 298.15               # K
RT = R * T               # J/mol

# Pure-component data: NIST Chemistry WebBook / CRC Handbook (25 °C)
M_T = 92.1405            # g/mol, toluene
M_H = 100.205            # g/mol, n-heptane
rho_T = 0.8623           # g/cm3, toluene at 25 °C
rho_H = 0.6795           # g/cm3, n-heptane at 25 °C

V_T = M_T / rho_T        # cm3/mol
V_H = M_H / rho_H        # cm3/mol

# RT/V in bar: (J/mol) / (cm3/mol * 1e-6 m3/cm3) = Pa; /1e5 = bar
K_T = RT / (V_T * 1e-6) / 1e5
K_H = RT / (V_H * 1e-6) / 1e5

# Infinite-dilution activity coefficients (Aspen NRTL databank, secondary
# compilation; replace with measured/Aspen values if available)
GAMMA_INF_T_IN_H = 1.410   # toluene at infinite dilution in n-heptane
GAMMA_INF_H_IN_T = 1.751   # n-heptane at infinite dilution in toluene
A12 = math.log(GAMMA_INF_T_IN_H)
A21 = math.log(GAMMA_INF_H_IN_T)


def gamma_margules(x_T):
    """Two-suffix Margules; component 1 = toluene, 2 = n-heptane."""
    x_H = 1.0 - x_T
    ln_gT = x_H ** 2 * (A12 + 2.0 * (A21 - A12) * x_T)
    ln_gH = x_T ** 2 * (A21 + 2.0 * (A12 - A21) * x_H)
    return math.exp(ln_gT), math.exp(ln_gH)


def pi_ideal(x_T):
    """Maximum osmotic pressure relative to pure component, ideal solution (bar)."""
    x_H = 1.0 - x_T
    pT = K_T * (-math.log(x_T)) if x_T > 0 else float("inf")
    pH = K_H * (-math.log(x_H)) if x_H > 0 else float("inf")
    return pT, pH


def pi_real(x_T):
    """Margules-corrected estimate (bar)."""
    x_H = 1.0 - x_T
    gT, gH = gamma_margules(x_T)
    pT = K_T * (-math.log(gT * x_T)) if x_T > 0 else float("inf")
    pH = K_H * (-math.log(gH * x_H)) if x_H > 0 else float("inf")
    return pT, pH, gT, gH


def x_from_mass_ratio(r_mass):
    """r_mass = mass_T / mass_H -> x_T."""
    return (r_mass / M_T) / (r_mass / M_T + 1.0 / M_H)


def x_from_volume_ratio(r_vol):
    """r_vol = volume_T / volume_H -> x_T."""
    r_mass = r_vol * rho_T / rho_H
    return x_from_mass_ratio(r_mass)


def delta_pi_selective(x_T, alpha, component="T"):
    """Ideal-solution Delta pi for a membrane with selectivity alpha (bar)."""
    if component == "T":
        x = x_T
        y = alpha * x / (1.0 - x + alpha * x)
        return y, K_T * math.log(y / x) if y > x else 0.0
    else:
        x = 1.0 - x_T
        y = alpha * x / (1.0 - x + alpha * x)
        return y, K_H * math.log(y / x) if y > x else 0.0


def main():
    print("=" * 72)
    print("Constants")
    print(f"RT = {RT:.2f} J/mol; V_T = {V_T:.2f} cm3/mol; V_H = {V_H:.2f} cm3/mol")
    print(f"RT/V_T = {K_T:.2f} bar; RT/V_H = {K_H:.2f} bar")
    print(f"Margules A12 = {A12:.4f}, A21 = {A21:.4f}")
    print("=" * 72)

    print("\n[Table 1] By mole fraction x_T (bar)")
    print(" x_T | ideal pi_T | ideal pi_H | gamma_T gamma_H | real pi_T | real pi_H")
    for i in range(1, 10):
        x = i / 10.0
        pTi, pHi = pi_ideal(x)
        pTr, pHr, gT, gH = pi_real(x)
        print(f" {x:.1f} | {pTi:9.1f} | {pHi:9.1f} | {gT:7.3f} {gH:7.3f} | {pTr:9.1f} | {pHr:9.1f}")

    print("\n[Table 2] Mass ratios T:H (bar)")
    for r in [1/9, 3/7, 1.0, 7/3, 9.0]:
        x = x_from_mass_ratio(r)
        pTi, pHi = pi_ideal(x)
        pTr, pHr, _, _ = pi_real(x)
        print(f" T:H={r:.4f} x_T={x:.4f} ideal {pTi:8.1f}/{pHi:8.1f} real {pTr:8.1f}/{pHr:8.1f}")

    print("\n[Table 2] Volume ratios T:H (bar)")
    for r in [1/9, 3/7, 1.0, 7/3, 9.0]:
        x = x_from_volume_ratio(r)
        pTi, pHi = pi_ideal(x)
        pTr, pHr, _, _ = pi_real(x)
        print(f" T:H={r:.4f} x_T={x:.4f} ideal {pTi:8.1f}/{pHi:8.1f} real {pTr:8.1f}/{pHr:8.1f}")

    print("\n[Table 3] Delta pi for toluene-selective membrane (ideal, bar)")
    for x in [0.5, 0.5798]:
        for a in [1, 2, 5, 10, 100]:
            y, dpi = delta_pi_selective(x, a, "T")
            print(f" x_T={x:.4f} alpha_T={a:3d} y_T={y:.4f} dpi_T={dpi:7.1f}")

    print("\n[Table 3] Delta pi for heptane-selective membrane (ideal, bar)")
    for x in [0.5, 0.5798]:
        for a in [1, 2, 5, 10, 100]:
            y, dpi = delta_pi_selective(x, a, "H")
            print(f" x_T={x:.4f} alpha_H={a:3d} y_H={y:.4f} dpi_H={dpi:7.1f}")

    # ------------------------------------------------------------------
    # Sensitivity checks at x_T = 0.5
    # ------------------------------------------------------------------
    print("\n" + "=" * 72)
    print("Sensitivity at x_T = 0.5 (ideal pi_T, bar)")
    base = K_T * math.log(2.0)
    print(f" base (25 C, rho=0.8623): {base:.1f} bar")
    for dT in [-1.0, 1.0]:
        k = R * (T + dT) / (V_T * 1e-6) / 1e5
        print(f" T = {T + dT:.2f} K: {k * math.log(2.0):.1f} bar ({(k*math.log(2.0)/base-1)*100:+.2f}%)")
    for drho in [-0.005, 0.005]:
        V = M_T / (rho_T * (1 + drho))
        k = RT / (V * 1e-6) / 1e5
        print(f" rho_T {drho*100:+.1f}%: {k * math.log(2.0):.1f} bar ({(k*math.log(2.0)/base-1)*100:+.2f}%)")

    print("\nSensitivity at x_T = 0.5 (real Margules pi_T, bar)")
    gT, _ = gamma_margules(0.5)
    real_base = K_T * (-math.log(gT * 0.5))
    print(f" base (gamma_T={gT:.3f}): {real_base:.1f} bar")
    for dg in [-0.2, -0.1, 0.1, 0.2]:
        g = gT * (1 + dg)
        val = K_T * (-math.log(g * 0.5))
        print(f" gamma_T {dg*100:+.0f}%: {val:.1f} bar ({(val/real_base-1)*100:+.1f}%)")

    # quick self-check against the README examples
    assert abs(pi_ideal(0.5)[0] - 160.8) < 0.2
    assert abs(pi_ideal(0.5)[1] - 116.5) < 0.2
    assert abs(x_from_volume_ratio(1.0) - 0.5798) < 0.001
    assert abs(delta_pi_selective(0.5798, 2, "T")[1] - 54.7) < 0.2
    print("\nSelf-check passed: 50:50 ideal, 5:5 v/v, alpha=2 Delta pi match README.")


if __name__ == "__main__":
    main()
