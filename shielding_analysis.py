#!/usr/bin/env python3 
"""
Analytical Multi-Objective Screening of Lead-Free HDPE/B4C/Bi2O3 and WO3
Nanocomposites for Combined Neutron and Gamma Radiation Shielding

Author : Sumit Hasotkar (ORCID: 0009-0009-0249-0668)
License: MIT
Python : 3.9+ (requires numpy, pandas, matplotlib)

This script reproduces all analytical screening tables, literature validation
statistics, ANSI/ANS-6.4.3 G-P broad-beam buildup curves, and Figures 1-7
reported in the accompanying manuscript.
"""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


# =============================================================================
# 1. Baseline Material Properties & Reference Parameters (Tables 1 & 2)
# =============================================================================
# Photon mass attenuation coefficients (cm^2/g, with coherent scattering):
# NIST XCOM v1.5 (Berger et al., 2010)
# Fast-neutron mass removal cross-sections (cm^2/g):
# Elemental mixture values (Kaplan, 1989)
MATERIALS = {
    "HDPE": {
        "rho": 0.95, # Bulk density (g/cm^3)
        "E": 1.0, # Young's modulus (GPa)
        "nu": 0.42, # Poisson's ratio
        "mu_0662": 0.0882, # mu/rho at 0.662 MeV, 137Cs (cm^2/g)
        "mu_125": 0.0648, # mu/rho at 1.25 MeV, 60Co avg (cm^2/g)
        "sR_rho": 0.1289, # Fast-neutron Sigma_R/rho (cm^2/g)
    },
    "B4C": {
        "rho": 2.52,
        "E": 450.0,
        "nu": 0.17,
        "mu_0662": 0.0727,
        "mu_125": 0.0534,
        "sR_rho": 0.0559,
    },
    "Bi2O3": {
        "rho": 8.90,
        "E": 30.0,
        "nu": 0.28,
        "mu_0662": 0.1103,
        "mu_125": 0.0593,
        "sR_rho": 0.0134,
    },
    "WO3": {
        "rho": 7.16,
        "E": 280.0,
        "nu": 0.25,
        "mu_0662": 0.0929,
        "mu_125": 0.0567,
        "sR_rho": 0.0171,
    },
}

# ANSI/ANS-6.4.3 G-P exposure buildup parameters at 0.662 MeV (Table 2)
GP_PARAMS_0662 = {
    "Neat HDPE": {"b": 2.473, "c": 1.922, "a": -0.165, "Xk": 13.63, "d": 0.078},
    "70/10/20 Bi2O3": {"b": 1.420, "c": 0.880, "a": 0.040, "Xk": 13.50, "d": -0.020},
}

# Macroscopic thermal-neutron total cross-sections at 0.0253 eV (Sears, 1992)
THERMAL_SIGMA_T = {
    0.00: 0.027, # cm^-1 (Neat HDPE)
    0.05: 4.10, # cm^-1 (5 vol% natural B4C)
    0.10: 8.18, # cm^-1 (10 vol% natural B4C)
    0.15: 12.25, # cm^-1 (15 vol% natural B4C)
}


# =============================================================================
# 2. Core Radiation Transport & Micromechanical Models
# =============================================================================
def halpin_tsai_modulus(Em: float, Ef: float, phi_f: float, xi: float = 2.0) -> float:
    """Halpin-Tsai effective elastic modulus for spherical inclusions (xi = 2)."""
    eta = (Ef / Em - 1.0) / (Ef / Em + xi)
    return Em * (1.0 + xi * eta * phi_f) / (1.0 - eta * phi_f)


def bulk_shear_moduli(E: float, nu: float) -> tuple[float, float]:
    """Convert isotropic Young's modulus E (GPa) and Poisson's ratio nu to (K, G)."""
    K = E / (3.0 * (1.0 - 2.0 * nu))
    G = E / (2.0 * (1.0 + nu))
    return K, G


def hs_lower_bound(
    K1: float, G1: float, K2: float, G2: float, phi2: float
) -> tuple[float, float, float]:
    """Hashin-Shtrikman variational lower bound (K_lo, G_lo, E_HS_lo)."""
    if phi2 == 0.0:
        E1 = 9.0 * K1 * G1 / (3.0 * K1 + G1)
        return K1, G1, E1
    K_lo = K1 + phi2 / (1.0 / (K2 - K1) + 3.0 * (1.0 - phi2) / (3.0 * K1 + 4.0 * G1))
    G_lo = G1 + phi2 / (
        1.0 / (G2 - G1)
        + 6.0 * (1.0 - phi2) * (K1 + 2.0 * G1) / (5.0 * G1 * (3.0 * K1 + 4.0 * G1))
    )
    E_lo = 9.0 * K_lo * G_lo / (3.0 * K_lo + G_lo)
    return K_lo, G_lo, E_lo


def gp_buildup_factor(
    x_mfp: float, b: float, c: float, a: float, Xk: float, d: float
) -> float:
    """ANSI/ANS-6.4.3 Geometric-Progression (G-P) buildup factor B(E, x_mfp)."""
    if x_mfp <= 0.0:
        return 1.0
    t_neg2 = np.tanh(-2.0)
    K = c * (x_mfp ** a) + d * (np.tanh(x_mfp / Xk - 2.0) - t_neg2) / (1.0 - t_neg2)
    if np.isclose(K, 1.0, atol=1e-9):
        return 1.0 + (b - 1.0) * x_mfp
    return 1.0 + (b - 1.0) * (K ** x_mfp - 1.0) / (K - 1.0)


def evaluate_composite(phi_b4c: float, phi_z: float, oxide: str) -> dict:
    """Compute coupled shielding and elastic metrics for one HDPE/B4C/Oxide composition."""
    phi_hdpe = round(1.0 - phi_b4c - phi_z, 6)
    if phi_hdpe < -1e-9 or (phi_b4c + phi_z) > 0.30 + 1e-9:
        raise ValueError(
            f"Composition exceeds 30 vol% filler limit: B4C={phi_b4c}, {oxide}={phi_z}"
        )

    m_h, m_b, m_z = MATERIALS["HDPE"], MATERIALS["B4C"], MATERIALS[oxide]

    # Volumetric rule of mixtures for density
    rho_c = phi_hdpe * m_h["rho"] + phi_b4c * m_b["rho"] + phi_z * m_z["rho"]

    # Constituent mass fractions
    w_h = phi_hdpe * m_h["rho"] / rho_c
    w_b = phi_b4c * m_b["rho"] / rho_c
    w_z = phi_z * m_z["rho"] / rho_c

    # Narrow-beam gamma attenuation via Bragg additivity
    mu_m_0662 = w_h * m_h["mu_0662"] + w_b * m_b["mu_0662"] + w_z * m_z["mu_0662"]
    mu_0662 = mu_m_0662 * rho_c
    hvl_0662 = np.log(2.0) / mu_0662
    areal_0662 = rho_c * hvl_0662

    mu_m_125 = w_h * m_h["mu_125"] + w_b * m_b["mu_125"] + w_z * m_z["mu_125"]
    mu_125 = mu_m_125 * rho_c
    hvl_125 = np.log(2.0) / mu_125
    areal_125 = rho_c * hvl_125

    # Fast-neutron macroscopic removal cross-section & relaxation length
    sigma_R = rho_c * (w_h * m_h["sR_rho"] + w_b * m_b["sR_rho"] + w_z * m_z["sR_rho"])
    lambda_R = 1.0 / sigma_R

    # Thermal-neutron transmission at 1.0 cm
    sigma_t = THERMAL_SIGMA_T[round(phi_b4c, 2)]
    thermal_T_1cm_pct = float(np.exp(-sigma_t * 1.0) * 100.0)

    # Sequential two-step homogenization (Halpin-Tsai and H-S lower bound)
    phi_b_eff = phi_b4c / (1.0 - phi_z) if phi_z < 1.0 else 0.0
    Em_prime = halpin_tsai_modulus(m_h["E"], m_b["E"], phi_b_eff, xi=2.0)
    Ec_HT = halpin_tsai_modulus(Em_prime, m_z["E"], phi_z, xi=2.0)

    Kh, Gh = bulk_shear_moduli(m_h["E"], m_h["nu"])
    Kb, Gb = bulk_shear_moduli(m_b["E"], m_b["nu"])
    Kz, Gz = bulk_shear_moduli(m_z["E"], m_z["nu"])
    K_step1, G_step1, _ = hs_lower_bound(Kh, Gh, Kb, Gb, phi_b_eff)
    _, _, Ec_HS_lo = hs_lower_bound(K_step1, G_step1, Kz, Gz, phi_z)

    return {
        "Vol_Label": f"{int(round(phi_hdpe * 100))}/{int(round(phi_b4c * 100))}/{int(round(phi_z * 100))}",
        "Oxide": oxide,
        "phi_HDPE": phi_hdpe,
        "phi_B4C": phi_b4c,
        "phi_Z": phi_z,
        "rho_c": rho_c,
        "mu_m_0662": mu_m_0662,
        "HVL_0662": hvl_0662,
        "Inv_HVL_0662": 1.0 / hvl_0662,
        "Areal_0662": areal_0662,
        "HVL_125": hvl_125,
        "Areal_125": areal_125,
        "Sigma_t": sigma_t,
        "Thermal_T_1cm_pct": thermal_T_1cm_pct,
        "Sigma_R": sigma_R,
        "Lambda_R": lambda_R,
        "Ec_HT": Ec_HT,
        "Ec_HS_lo": Ec_HS_lo,
    }


# =============================================================================
# 3. Literature Validation & Dataset Generation
# =============================================================================
def run_validation() -> tuple[pd.DataFrame, dict]:
    """Validate Bragg mixture model against 9 published polymer-oxide benchmarks."""
    mu_NR_0662 = 0.08300
    mu_Bi2O3_0662 = 0.11030
    mu_HDPE_0662 = 0.08820
    mu_PbO_0662 = 0.10780
    mu_MgO_0662 = 0.07490
    mu_HDPE_1332 = 0.06290
    mu_MgO_1332 = 0.05410

    benchmarks = [
        ("NR + 0 phr Bi2O3 (0.0 wt%)", 0.662, 0.08300, 0.0, mu_NR_0662, mu_Bi2O3_0662, True, "Poltabtim et al. (2021)"),
        ("NR + 20 phr Bi2O3 (16.7 wt%)", 0.662, 0.08800, 20.0 / 120., mu_NR_0662, mu_Bi2O3_0662, True, "Poltabtim et al. (2021)"),
        ("NR + 40 phr Bi2O3 (28.6 wt%)", 0.662, 0.09100, 40.0 / 140., mu_NR_0662, mu_Bi2O3_0662, True, "Poltabtim et al. (2021)"),
        ("NR + 80 phr Bi2O3 (44.4 wt%)", 0.662, 0.09500, 80.0 / 180., mu_NR_0662, mu_Bi2O3_0662, True, "Poltabtim et al. (2021)"),
        ("NR + 150 phr Bi2O3 (60.0 wt%)", 0.662, 0.09700, 150. / 250., mu_NR_0662, mu_Bi2O3_0662, True, "Poltabtim et al. (2021)"),
        ("HDPE + 10 wt% nano-PbO", 0.662, 0.09990, 0.10, mu_HDPE_0662, mu_PbO_0662, False, "Mahmoud et al. (2018)"),
        ("HDPE + 50 wt% nano-PbO", 0.662, 0.11440, 0.50, mu_HDPE_0662, mu_PbO_0662, False, "Mahmoud et al. (2018)"),
        ("HDPE + 10 wt% MgO", 0.662, 0.08865, 0.10, mu_HDPE_0662, mu_MgO_0662, True, "El-Khatib et al. (2023)"),
        ("HDPE + 10 wt% MgO", 1.332, 0.06130, 0.10, mu_HDPE_1332, mu_MgO_1332, True, "El-Khatib et al. (2023)"),
    ]

    rows = []
    for name, E, exp_val, w_f, mu_m, mu_f, is_bulk, ref in benchmarks:
        pred = (1.0 - w_f) * mu_m + w_f * mu_f
        abs_err = abs(exp_val - pred) / exp_val * 100.0
        rows.append({
            "Experimental Composite System": name,
            "Photon Energy (MeV)": E,
            "Exp. mu/rho (cm2/g)": exp_val,
            "Analytical mu/rho (cm2/g)": round(pred, 5),
            "Abs. Error (%)": round(abs_err, 2),
            "Bulk_Benchmark": is_bulk,
            "Reference": ref,
        })

    df_val = pd.DataFrame(rows)
    bulk = df_val[df_val["Bulk_Benchmark"]]
    y_exp = bulk["Exp. mu/rho (cm2/g)"].to_numpy()
    y_pred = bulk["Analytical mu/rho (cm2/g)"].to_numpy()

    mape_bulk = float(np.mean(np.abs(y_exp - y_pred) / y_exp * 100.0))
    r2_bulk = float(1.0 - np.sum((y_exp - y_pred) ** 2) / np.sum((y_exp - np.mean(y_exp)) ** 2))
    mape_all = float(
        np.mean(
            np.abs(df_val["Exp. mu/rho (cm2/g)"] - df_val["Analytical mu/rho (cm2/g)"])
            / df_val["Exp. mu/rho (cm2/g)"]
            * 100.0
        )
    )
    return df_val, {"MAPE_bulk_pct": mape_bulk, "R2_bulk": r2_bulk, "MAPE_all_pct": mape_all}


def build_screening_datasets() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Generate all 21 valid formulations (phi_total <= 0.30) per oxide system."""
    b4c_grid = [0.00, 0.05, 0.10, 0.15]
    z_grid = [0.00, 0.05, 0.10, 0.15, 0.20, 0.25]

    bi_rows, wo_rows = [], []
    for pb in b4c_grid:
        for pz in z_grid:
            if round(pb + pz, 6) <= 0.30:
                bi_rows.append(evaluate_composite(pb, pz, "Bi2O3"))
                wo_rows.append(evaluate_composite(pb, pz, "WO3"))

    df_bi = pd.DataFrame(bi_rows)
    df_wo = pd.DataFrame(wo_rows)

    # Combined manuscript table layout
    df_combined = pd.DataFrame({
        "Vol% (HDPE/B4C/Z)": df_bi["Vol_Label"],
        "rho_c Bi2O3 (g/cm3)": df_bi["rho_c"].round(4),
        "HVL 0.662 Bi2O3 (cm)": df_bi["HVL_0662"].round(2),
        "Areal 0.662 Bi2O3 (g/cm2)": df_bi["Areal_0662"].round(2),
        "Ec_HT Bi2O3 (GPa)": df_bi["Ec_HT"].round(2),
        "rho_c WO3 (g/cm3)": df_wo["rho_c"].round(4),
        "HVL 0.662 WO3 (cm)": df_wo["HVL_0662"].round(2),
        "Areal 0.662 WO3 (g/cm2)": df_wo["Areal_0662"].round(2),
        "Ec_HT WO3 (GPa)": df_wo["Ec_HT"].round(2),
    })
    return df_bi, df_wo, df_combined


def build_gp_buildup_table() -> pd.DataFrame:
    """Compute narrow-beam and broad-beam dose transmission from 0 to 6 mfp at 0.662 MeV."""
    x_grid = np.linspace(0.0, 6.0, 61)
    rows = []
    for x in x_grid:
        nb = float(np.exp(-x))
        b_hdpe = gp_buildup_factor(x, **GP_PARAMS_0662["Neat HDPE"])
        b_bi = gp_buildup_factor(x, **GP_PARAMS_0662["70/10/20 Bi2O3"])
        rows.append({
            "x_mfp": round(float(x), 2),
            "Narrow_Beam_T": nb,
            "B_Neat_HDPE": b_hdpe,
            "Broad_Beam_T_HDPE": b_hdpe * nb,
            "B_70_10_20_Bi2O3": b_bi,
            "Broad_Beam_T_Bi2O3": b_bi * nb,
        })
    return pd.DataFrame(rows)


# =============================================================================
# 4. Publication-Grade Figure Generation (Figures 1-7, 300 DPI)
# =============================================================================
def generate_figures(df_bi: pd.DataFrame, df_wo: pd.DataFrame, df_gp: pd.DataFrame, out_dir: Path) -> None:
    """Render and save Figures 1-7 at 300 DPI."""
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.size": 10,
        "axes.linewidth": 0.9,
        "axes.grid": True,
        "grid.alpha": 0.3,
        "figure.dpi": 300,
    })

    NAVY, GREEN, ORANGE = "#0B2E59", "#1E7D4B", "#D95F02"
    BLUE, GRAY, GOLD = "#3182BD", "#636363", "#E6AB02"

    sub_bi = df_bi[np.isclose(df_bi["phi_B4C"], 0.10)].sort_values("phi_Z")
    sub_wo = df_wo[np.isclose(df_wo["phi_B4C"], 0.10)].sort_values("phi_Z")

    # Figure 1: HVL at 0.662 MeV vs phi_Z at fixed 10 vol% B4C
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.plot(sub_bi["phi_Z"], sub_bi["HVL_0662"], "-o", color=NAVY, lw=2.0, ms=6, label=r"HDPE/B$_4$C/Bi$_2$O$_3$")
    ax.plot(sub_wo["phi_Z"], sub_wo["HVL_0662"], "-s", color=GREEN, lw=2.0, ms=6, label=r"HDPE/B$_4$C/WO$_3$")
    ax.set_xlabel(r"High-$Z$ Oxide Volume Fraction, $\phi_Z$")
    ax.set_ylabel("Half-Value Layer at 0.662 MeV (cm)")
    ax.set_xlim(0.0, 0.205)
    ax.set_ylim(0.0, 8.0)
    ax.set_xticks([0.00, 0.05, 0.10, 0.15, 0.20])
    ax.legend(frameon=True)
    fig.tight_layout()
    fig.savefig(out_dir / "Figure_1_HVL_Sensitivity.png", dpi=300)
    plt.close(fig)

    # Figure 2: Thermal-neutron transmission vs thickness (0-10 cm)
    x_cm = np.linspace(0.0, 10.0, 400)
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    for phi_b, label, col in [
        (0.00, r"Neat HDPE (0 vol% B$_4$C)", BLUE),
        (0.05, r"5 vol% B$_4$C", ORANGE),
        (0.10, r"10 vol% B$_4$C", GRAY),
        (0.15, r"15 vol% B$_4$C", GOLD),
    ]:
        ax.semilogy(x_cm, np.exp(-THERMAL_SIGMA_T[phi_b] * x_cm), color=col, lw=2.0, label=label)
    ax.set_xlabel("Shield Thickness, $x$ (cm)")
    ax.set_ylabel(r"Thermal-Neutron Transmission Factor, $I/I_0$")
    ax.set_xlim(0.0, 10.0)
    ax.set_ylim(1e-4, 1.2)
    ax.legend(frameon=True, loc="lower right")
    fig.tight_layout()
    fig.savefig(out_dir / "Figure_2_Thermal_Neutron_Transmission.png", dpi=300)
    plt.close(fig)

    # Figure 3: Fast-neutron Sigma_R retention at fixed 10 vol% B4C
    neat_sR = MATERIALS["HDPE"]["rho"] * MATERIALS["HDPE"]["sR_rho"]
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.plot(sub_bi["phi_Z"], sub_bi["Sigma_R"], "-o", color=NAVY, lw=2.0, ms=6, label=r"10 vol% B$_4$C + Bi$_2$O$_3$")
    ax.plot(sub_wo["phi_Z"], sub_wo["Sigma_R"], "-s", color=GREEN, lw=2.0, ms=6, label=r"10 vol% B$_4$C + WO$_3$")
    ax.axhline(neat_sR, color="black", ls="--", lw=1.8, label=rf"Neat HDPE Baseline ({neat_sR:.4f} cm$^{{-1}}$)")
    ax.set_xlabel(r"High-$Z$ Oxide Volume Fraction, $\phi_Z$")
    ax.set_ylabel(r"Fast-Neutron Removal Cross-Section, $\Sigma_R$ (cm$^{-1}$)")
    ax.set_xlim(0.0, 0.205)
    ax.set_ylim(0.115, 0.130)
    ax.set_xticks([0.00, 0.05, 0.10, 0.15, 0.20])
    ax.legend(frameon=True, loc="lower left")
    fig.tight_layout()
    fig.savefig(out_dir / "Figure_3_Fast_Neutron_SigmaR.png", dpi=300)
    plt.close(fig)

    # Figure 4: Head-to-head bar chart at 70/10/20 vol%
    bi70 = df_bi[df_bi["Vol_Label"] == "70/10/20"].iloc[0]
    wo70 = df_wo[df_wo["Vol_Label"] == "70/10/20"].iloc[0]
    labels = [
        "HVL (0.662 MeV)\n[cm]",
        "HVL (1.25 MeV)\n[cm]",
        "Areal Density (0.662)\n[g/cm$^2$]",
        "Areal Density (1.25)\n[g/cm$^2$]",
    ]
    vals_bi = [bi70["HVL_0662"], bi70["HVL_125"], bi70["Areal_0662"], bi70["Areal_125"]]
    vals_wo = [wo70["HVL_0662"], wo70["HVL_125"], wo70["Areal_0662"], wo70["Areal_125"]]
    idx = np.arange(len(labels))
    width = 0.35
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    b1 = ax.bar(idx - width / 2, vals_bi, width, color=NAVY, label=r"70/10/20 HDPE/B$_4$C/Bi$_2$O$_3$")
    b2 = ax.bar(idx + width / 2, vals_wo, width, color=GREEN, label=r"70/10/20 HDPE/B$_4$C/WO$_3$")
    ax.bar_label(b1, fmt="%.2f", padding=3, fontsize=9)
    ax.bar_label(b2, fmt="%.2f", padding=3, fontsize=9)
    ax.set_xticks(idx)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Metric Value (Lower = Better)")
    ax.set_ylim(0.0, 14.0)
    ax.legend(frameon=True, loc="upper left")
    fig.tight_layout()
    fig.savefig(out_dir / "Figure_4_Benchmark_70_10_20.png", dpi=300)
    plt.close(fig)

    # Figure 5: Micromechanical stiffness envelope
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.plot(sub_wo["phi_Z"], sub_wo["Ec_HT"], "-s", color=GREEN, lw=2.0, ms=6, label=r"WO$_3$ — Halpin–Tsai ($\xi=2$)")
    ax.plot(sub_bi["phi_Z"], sub_bi["Ec_HT"], "-o", color=NAVY, lw=2.0, ms=6, label=r"Bi$_2$O$_3$ — Halpin–Tsai ($\xi=2$)")
    ax.plot(sub_wo["phi_Z"], sub_wo["Ec_HS_lo"], "--", color=GREEN, lw=1.8, label=r"WO$_3$ — H–S Lower Bound ($E_{\mathrm{HS}}^-$)")
    ax.plot(sub_bi["phi_Z"], sub_bi["Ec_HS_lo"], "--", color=NAVY, lw=1.8, label=r"Bi$_2$O$_3$ — H–S Lower Bound ($E_{\mathrm{HS}}^-$)")
    ax.set_xlabel(r"High-$Z$ Oxide Volume Fraction, $\phi_Z$")
    ax.set_ylabel(r"Effective Elastic Modulus, $E_c$ (GPa)")
    ax.set_xlim(0.0, 0.205)
    ax.set_ylim(1.0, 2.6)
    ax.set_xticks([0.00, 0.05, 0.10, 0.15, 0.20])
    ax.legend(frameon=True, loc="upper left", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(out_dir / "Figure_5_Stiffness_Envelope.png", dpi=300)
    plt.close(fig)

    # Figure 6: Broad-beam G-P buildup dose transmission (0-6 mfp)
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    ax.semilogy(df_gp["x_mfp"], df_gp["Broad_Beam_T_HDPE"], "-", color=ORANGE, lw=2.2, label=r"Broad-Beam: Neat HDPE (Low $Z_{\mathrm{eq}}$)")
    ax.semilogy(df_gp["x_mfp"], df_gp["Broad_Beam_T_Bi2O3"], "-", color=NAVY, lw=2.2, label=r"Broad-Beam: 70/10/20 Bi$_2$O$_3$ (High $Z_{\mathrm{eq}}$)")
    ax.semilogy(df_gp["x_mfp"], df_gp["Narrow_Beam_T"], "--", color="black", lw=1.8, label=r"Narrow-Beam Beer–Lambert ($B=1$)")
    ax.set_xlabel(r"Optical Penetration Depth, $\mu\cdot x$ (mfp)")
    ax.set_ylabel(r"Dose Transmission Factor, $B(E,\mu x)\cdot e^{-\mu x}$")
    ax.set_xlim(0.0, 6.0)
    ax.set_ylim(1e-3, 1.2)
    ax.legend(frameon=True, loc="lower left")
    fig.tight_layout()
    fig.savefig(out_dir / "Figure_6_Broad_Beam_Buildup.png", dpi=300)
    plt.close(fig)

    # Figure 7: Multi-objective Pareto scatter (21 valid formulations per system)
    fig, ax = plt.subplots(figsize=(6.5, 4.4))
    ax.scatter(
        df_bi["rho_c"], df_bi["Inv_HVL_0662"], s=55, c=NAVY,
        edgecolors="black", linewidths=0.6, marker="o", label=r"HDPE/B$_4$C/Bi$_2$O$_3$",
    )
    ax.scatter(
        df_wo["rho_c"], df_wo["Inv_HVL_0662"], s=55, c=GREEN,
        edgecolors="black", linewidths=0.6, marker="^", label=r"HDPE/B$_4$C/WO$_3$",
    )
    ax.set_xlabel(r"Composite Bulk Density, $\rho_c$ (g/cm$^3$)")
    ax.set_ylabel(r"Gamma Shielding Efficiency, $1/\mathrm{HVL}$ at 0.662 MeV (cm$^{-1}$)")
    ax.set_xlim(0.8, 3.2)
    ax.set_ylim(0.10, 0.50)
    ax.legend(frameon=True, loc="upper left")
    fig.tight_layout()
    fig.savefig(out_dir / "Figure_7_Pareto_Design_Space.png", dpi=300)
    plt.close(fig)


# =============================================================================
# 5. Main Execution
# =============================================================================
def main() -> None:
    out_dir = Path("outputs")
    out_dir.mkdir(exist_ok=True)

    df_val, val_stats = run_validation()
    df_bi, df_wo, df_combined = build_screening_datasets()
    df_gp = build_gp_buildup_table()

    # Export reproducible CSV tables
    df_val.drop(columns=["Bulk_Benchmark"]).to_csv(out_dir / "Table_3_Validation.csv", index=False)
    df_combined.to_csv(out_dir / "Table_4_Screening_Dataset_42_Formulations.csv", index=False)
    df_bi.to_csv(out_dir / "Bi2O3_Full_Metrics.csv", index=False)
    df_wo.to_csv(out_dir / "WO3_Full_Metrics.csv", index=False)
    df_gp.to_csv(out_dir / "GP_Buildup_0662MeV.csv", index=False)

    # Render Figures 1-7
    generate_figures(df_bi, df_wo, df_gp, out_dir) 

    # Console verification summary
    print("=" * 72)
    print("DUAL-RADIATION SHIELDING SCREENING — VERIFICATION SUMMARY")
    print("=" * 72)
    print(f"Valid formulations evaluated : {len(df_bi)} Bi2O3 + {len(df_wo)} WO3 = {len(df_bi) + len(df_wo)} total")
    print(
        f"Validation (7 bulk points) : MAPE = {val_stats['MAPE_bulk_pct']:.2f}%, "
        f"R^2 = {val_stats['R2_bulk']:.3f}"
    )
    print(f"Validation (all 9 points) : MAPE = {val_stats['MAPE_all_pct']:.2f}%")
    print("-" * 72)
    for name, df in [("70/10/20 Bi2O3", df_bi), ("70/10/20 WO3", df_wo)]:
        r = df[df["Vol_Label"] == "70/10/20"].iloc[0]
        print(
            f"{name:15s} | rho={r['rho_c']:.4f} g/cm3 | "
            f"HVL(0.662)={r['HVL_0662']:.2f} cm | Areal={r['Areal_0662']:.2f} g/cm2 | "
            f"Sigma_R={r['Sigma_R']:.4f} cm-1 | Ec_HT={r['Ec_HT']:.2f} GPa | Ec_HS-={r['Ec_HS_lo']:.2f} GPa"
        )
    print("-" * 72)
    for mfp in (4.0, 6.0):
        row = df_gp[np.isclose(df_gp["x_mfp"], mfp)].iloc[0]
        print(
            f"Buildup @ {mfp:.0f} mfp | Narrow={row['Narrow_Beam_T']*100:.2f}% | "
            f"Neat HDPE={row['Broad_Beam_T_HDPE']*100:.2f}% ({row['B_Neat_HDPE']:.2f}x) | "
            f"70/10/20 Bi2O3={row['Broad_Beam_T_Bi2O3']*100:.2f}% ({row['B_70_10_20_Bi2O3']:.2f}x)"
        )
    print("=" * 72)
    print(f"All CSV tables and Figures 1-7 saved to: {out_dir.resolve()}")


if __name__ == "__main__":
    main()

