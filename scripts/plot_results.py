#!/usr/bin/env python3
"""
Make PNG plots from the CSV files in results/.

    python3 scripts/plot_results.py --results results --plots plots

Skips any CSV that doesn't exist. Needs numpy and matplotlib.
"""
import argparse
import os

import matplotlib
import matplotlib.ticker

matplotlib.use("Agg")  # no display needed
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

# Okabe-Ito colour-blind-safe palette
C_BLUE, C_ORANGE, C_GREEN, C_RED, C_GREY = (
    "#0072B2", "#E69F00", "#009E73", "#D55E00", "#555555")


def load(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def summary_value(path, name):
    """Return (numerical, analytic) for one row of a summary CSV."""
    with open(path) as f:
        next(f)
        for line in f:
            parts = line.rstrip("\n").split(",")
            if parts[0] == name:
                return float(parts[1]), float(parts[2])
    raise KeyError(name)


def style(ax):
    ax.grid(True, color="#dddddd", linewidth=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def plot_equilibrium(results, plots):
    prof = os.path.join(results, "equilibrium_profile.csv")
    summ = os.path.join(results, "equilibrium_summary.csv")
    if not os.path.exists(prof):
        return
    d = load(prof)
    x = d["x_um"]
    xj = x[np.argmin(np.abs(d["net_doping_cm3"]))]  # junction node
    W, _ = summary_value(summ, "W_vs_exact") if os.path.exists(summ) else (None, None)
    xp, _ = summary_value(summ, "xp_vs_corrected") if os.path.exists(summ) else (None, None)

    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    ax = ax.ravel()

    def mark(a):
        a.axvline(xj, color=C_GREY, lw=0.8, ls=":")
        if W is not None:
            a.axvspan(xj - xp, xj - xp + W, color="#f2f2f2", zorder=0)

    a = ax[0]
    a.plot(x, d["psi_V"], color=C_BLUE)
    a.set(xlabel="x [µm]", ylabel="ψ [V]", title="Electrostatic potential")
    mark(a); style(a)

    a = ax[1]
    a.plot(x, d["E_V_per_cm"] / 1e3, color=C_RED)
    a.set(xlabel="x [µm]", ylabel="E [kV/cm]", title="Electric field")
    mark(a); style(a)

    a = ax[2]
    a.semilogy(x, d["n_cm3"], color=C_BLUE, label="n")
    a.semilogy(x, d["p_cm3"], color=C_RED, label="p")
    # Draw the doping as the abrupt step it is (the CSV's junction-node value
    # is the box average, which is 0 for a symmetric junction).
    nd = np.abs(d["net_doping_cm3"])
    dop = np.where(x < xj, nd[0], nd[-1])
    a.semilogy(x, dop, color=C_GREY, ls="--", lw=0.9, label="Na | Nd")
    a.set(xlabel="x [µm]", ylabel="density [cm⁻³]", title="Carrier densities")
    a.legend(frameon=False)
    mark(a); style(a)

    a = ax[3]
    a.plot(x, d["Ec_eV"], color=C_BLUE, label="Ec")
    a.plot(x, d["Ev_eV"], color=C_RED, label="Ev")
    a.plot(x, d["Ei_eV"], color=C_GREY, ls="--", lw=0.9, label="Ei")
    a.plot(x, d["EFn_eV"], color=C_GREEN, lw=1.2, label="EF")
    a.set(xlabel="x [µm]", ylabel="energy [eV]",
          title="Band diagram (equilibrium, EF = 0)")
    a.legend(frameon=False, ncol=2, loc="lower left")
    mark(a); style(a)

    fig.suptitle("PN junction in equilibrium (shaded: charge-equivalent "
                 "depletion region)", fontsize=11)
    fig.tight_layout()
    out = os.path.join(plots, "equilibrium.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out)


def plot_refinement(results, plots):
    path = os.path.join(results, "mesh_refinement.csv")
    if not os.path.exists(path):
        return
    d = load(path)
    h = 1.0 / d["pts_per_LD"]                      # h / LD
    err = np.abs(d["relerr_Emax_vs_exact"])

    fig, a = plt.subplots(figsize=(6, 4.5))
    a.loglog(h, err, "o-", color=C_BLUE, label="|Emax − Emax,exact| / Emax,exact")
    ref = 3.0 * err[2] * (h / h[2]) ** 2          # offset so it stays visible
    a.loglog(h, ref, "--", color=C_GREY, lw=0.9, label="slope 2 (offset ×3)")
    a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.set(xlabel="mesh spacing h / L_D", ylabel="relative error",
          title="Mesh refinement: second-order convergence")
    a.legend(frameon=False)
    style(a)
    fig.tight_layout()
    out = os.path.join(plots, "mesh_refinement.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out)


def plot_iv(results, plots):
    off = os.path.join(results, "iv_srh_off.csv")
    on = os.path.join(results, "iv_srh_on.csv")
    if not (os.path.exists(off) and os.path.exists(on)):
        return
    a_off, a_on = load(off), load(on)

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))

    a = ax[0]
    a.semilogy(a_on["V_V"], np.abs(a_on["J_A_per_cm2"]), color=C_RED,
               label="simulation, SRH on")
    a.semilogy(a_off["V_V"], np.abs(a_off["J_A_per_cm2"]), color=C_BLUE,
               label="simulation, SRH off")
    sb = np.abs(a_off["J_shortbase_A_per_cm2"])
    a.semilogy(a_off["V_V"], np.where(sb > 0, sb, np.nan), "--", color="k",
               lw=0.9, label="short-base formula")
    a.set(xlabel="V [V]", ylabel="|J| [A/cm²]", title="I–V characteristic",
          ylim=(1e-12, 1e3))   # J -> 0 at V = 0 would stretch the axis
    a.legend(frameon=False)
    style(a)

    a = ax[1]
    V = a_off["V_V"]
    err = np.abs(a_off["relerr_vs_shortbase"])
    m = np.abs(V) >= 0.05
    a.semilogy(V[m], err[m], color=C_BLUE, label="|J/J_shortbase − 1|, SRH off")
    a.semilogy(V[m], a_off["injection_level"][m], ":", color=C_GREY,
               label="injection level n′/N")
    nz = np.abs(V) >= 0.005          # J/J is undefined at V = 0
    a.semilogy(V[nz], a_off["J_nonuniformity"][nz], color=C_GREEN, lw=0.9,
               label="max |J(x) − J| / |J|")
    a.set(xlabel="V [V]", ylabel="relative size",
          title="Errors: vs formula and current constancy")
    a.set_ylim(1e-15, 10)
    a.legend(frameon=False, fontsize=8, loc="upper left")
    style(a)

    a = ax[2]
    for arr, c, lab in ((a_on, C_RED, "SRH on"), (a_off, C_BLUE, "SRH off")):
        f = arr["V_V"] > 0.04
        a.plot(arr["V_V"][f], arr["ideality"][f], color=c, label=lab)
    Vt = 0.025852
    Vf = np.linspace(0.04, 0.7, 200)
    a.plot(Vf, 1 - np.exp(-Vf / Vt), ":", color="k", lw=0.9,
           label="ideal diode: 1 − e^(−V/Vt)")
    a.axhline(2, color=C_GREY, lw=0.6, ls=":")
    a.set(xlabel="V [V]", ylabel="n_id = (1/Vt) dV/d ln J",
          title="Ideality factor (forward)", ylim=(0.8, 2.2))
    a.legend(frameon=False)
    style(a)

    fig.tight_layout()
    out = os.path.join(plots, "iv.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out)


def plot_cv(results, plots):
    path = os.path.join(results, "cv.csv")
    if not os.path.exists(path):
        return
    d = load(path)
    V = d["V_V"]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.4))

    a = ax[0]
    a.plot(V, d["C_F_per_cm2"] * 1e9, "o", ms=3.5, color=C_BLUE,
           label="simulation  q d(∫n dx)/dV")
    a.plot(V, d["C_eps_over_Wdep_F_per_cm2"] * 1e9, color="k", lw=0.9,
           label="ε / W_dep(V),  Vbi − V − 2Vt")
    a.set(xlabel="V [V]", ylabel="C [nF/cm²]", title="Depletion capacitance")
    a.legend(frameon=False)
    style(a)

    a = ax[1]
    a.semilogy(V, np.abs(d["relerr_vs_eps_over_Wdep"]), "o-", ms=3,
               color=C_BLUE, label="vs ε / W_dep")
    a.semilogy(V, np.abs(d["relerr_vs_eps_over_Wnum"]), "s-", ms=3,
               color=C_ORANGE, label="vs ε / W_num")
    a.set(xlabel="V [V]", ylabel="|relative error|",
          title="C–V error")
    a.legend(frameon=False)
    style(a)

    a = ax[2]
    a.plot(V, d["inv_C2_cm4_per_F2"] / 1e15, "o", ms=3.5, color=C_BLUE)
    k = np.polyfit(V, d["inv_C2_cm4_per_F2"], 1)
    Vx = np.linspace(V.min(), -k[1] / k[0], 50)
    a.plot(Vx, np.polyval(k, Vx) / 1e15, "--", color=C_GREY, lw=0.9,
           label=f"linear fit, intercept {-k[1] / k[0]:.3f} V")
    a.set(xlabel="V [V]", ylabel="1/C² [10¹⁵ cm⁴/F²]",
          title="Mott–Schottky plot")
    a.legend(frameon=False)
    style(a)

    fig.tight_layout()
    out = os.path.join(plots, "cv.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out)


def plot_bias_profiles(results, plots):
    cases = [("+0.500", "forward, V = +0.5 V"), ("-2.000", "reverse, V = −2 V")]
    files = [(os.path.join(results, f"bias_{v}V_profile.csv"),
              os.path.join(results, f"bias_{v}V_currents.csv"), t)
             for v, t in cases]
    if not all(os.path.exists(p) and os.path.exists(c) for p, c, _ in files):
        return
    fig, ax = plt.subplots(3, 2, figsize=(12, 11))
    for col, (pf, cf, title) in enumerate(files):
        d, c = load(pf), load(cf)
        x = d["x_um"]

        a = ax[0, col]
        a.plot(x, d["Ec_eV"], color=C_BLUE, label="Ec")
        a.plot(x, d["Ev_eV"], color=C_RED, label="Ev")
        a.plot(x, d["EFn_eV"], "--", color=C_GREEN, label="EFn")
        a.plot(x, d["EFp_eV"], "--", color=C_ORANGE, label="EFp")
        a.set(xlabel="x [µm]", ylabel="energy [eV]",
              title=f"Band diagram, {title}")
        a.legend(frameon=False, ncol=2, fontsize=8, loc="lower left")
        style(a)

        a = ax[1, col]
        a.semilogy(x, d["n_cm3"], color=C_BLUE, label="n")
        a.semilogy(x, d["p_cm3"], color=C_RED, label="p")
        a.set(xlabel="x [µm]", ylabel="density [cm⁻³]",
              title="Carrier densities")
        a.legend(frameon=False)
        style(a)

        a = ax[2, col]
        J = c["J_A_per_cm2"]
        a.plot(c["x_um"], c["Jn_A_per_cm2"], color=C_BLUE, label="Jn")
        a.plot(c["x_um"], c["Jp_A_per_cm2"], color=C_RED, label="Jp")
        a.plot(c["x_um"], J, color="k", lw=1.4, label="J = Jn + Jp")
        a.set(xlabel="x [µm]", ylabel="J [A/cm²]",
              title="Current components (total is constant)")
        a.legend(frameon=False)
        style(a)

    fig.tight_layout()
    out = os.path.join(plots, "bias_profiles.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out)


def plot_ni(results, plots):
    path = os.path.join(results, "ni_T.csv")
    if not os.path.exists(path):
        return
    d = load(path)
    T = d["T_K"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    a = ax[0]
    a.semilogy(1000.0 / T, d["ni_cm3"], color=C_BLUE, lw=2)
    a.semilogy([1000.0 / 300.0], [1e10], "o", ms=8, color=C_BLUE,
               mec="white", mew=2)
    a.annotate("anchor: ni(300 K) = 1e10 cm⁻³", (1000 / 300, 1e10),
               xytext=(12, 10), textcoords="offset points")
    for Ty in (200, 400, 500, 700):
        a.annotate(f"{Ty} K", (1000 / Ty, np.interp(Ty, T, d["ni_cm3"])),
                   xytext=(6, -12), textcoords="offset points",
                   color=C_GREY, fontsize=8)
    a.set(xlabel="1000 / T [1/K]", ylabel="ni [cm⁻³]",
          title="Intrinsic density (Arrhenius plot)")
    style(a)
    a = ax[1]
    a.plot(T, d["Eg_eV"], color=C_BLUE, lw=2)
    a.set(xlabel="T [K]", ylabel="Eg [eV]",
          title="Band gap, Varshni: 1.170 − 4.73e-4 T²/(T + 636)")
    style(a)
    fig.tight_layout()
    out = os.path.join(plots, "ni_T.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out)


ERR_SERIES = [
    # column expression, label, colour, marker
    ("Emax", "Emax vs exact first integral", C_BLUE, "o"),
    ("Jsb", "Js vs short-base formula", C_ORANGE, "s"),
    ("Jgn", "Js vs Gummel-number form", C_GREEN, "^"),
    ("Cr", "C vs ε/W in reverse bias", C_RED, "D"),
    ("MS", "Neff from Mott–Schottky", "k", "v"),
]


def study_errors(d):
    return {
        "Emax": np.abs(d["relerr_Emax_exact"]),
        "Jsb": np.abs(d["relerr_Js"]),
        "Jgn": np.abs(d["relerr_Js_gummel"]),
        "Cr": np.abs(d["relerr_Cr"]),
        "MS": np.abs(d["relerr_Neff"]),
        "Wcorr": np.abs(d["relerr_W_corr"]),
        "C0": d["C0_F_per_cm2"] / d["C0_epsW_F_per_cm2"] - 1.0,
    }


def plot_study_temperature(results, plots):
    path = os.path.join(results, "study_temperature.csv")
    if not os.path.exists(path):
        return
    d = load(path)
    T = d["T_K"]
    e = study_errors(d)
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))

    a = ax[0]
    a.plot(T, d["Vbi_exact_V"], color="k", lw=0.9, label="exact Vt[asinh+asinh]")
    a.plot(T, d["Vbi_V"], "o", ms=5, color=C_BLUE, label="simulation Vbi")
    a.plot(T, d["Vbi_minus_2Vt_V"], color=C_GREY, lw=0.9, ls="--",
           label="Vbi − 2Vt")
    a.plot(T, d["Vint_MS_V"], "s", ms=5, color=C_ORANGE,
           label="Mott–Schottky intercept")
    a.set(xlabel="T [K]", ylabel="voltage [V]",
          title="Built-in voltage, Na = Nd = 1e16")
    a.legend(frameon=False)
    style(a)

    a = ax[1]
    a.semilogy(1000.0 / T, np.abs(d["Js_shortbase_A_per_cm2"]), color="k",
               lw=0.9, label="short-base formula")
    a.semilogy(1000.0 / T, np.abs(d["Js_A_per_cm2"]), "o", ms=5,
               color=C_BLUE, label="simulation, SRH off, −0.5 V")
    a.set(xlabel="1000 / T [1/K]", ylabel="|Js| [A/cm²]",
          title="Saturation current ∝ T⁴ exp(−Ea/kT)")
    a.legend(frameon=False)
    style(a)

    a = ax[2]
    for key, lab, col, mk in ERR_SERIES:
        a.semilogy(T, np.maximum(e[key], 1e-12), marker=mk, ms=5, lw=1.2,
                   color=col, label=lab)
    a.semilogy(T, e["Wcorr"], ls="--", color=C_GREY, lw=1.2,
               label="W vs Vbi−2Vt formula (formula error)")
    a.semilogy(T, np.abs(e["C0"]), ls=":", color=C_GREY, lw=1.6,
               label="C(0 V) vs ε/W (diffusion capacitance)")
    a.axhline(1e-3, color=C_GREY, lw=0.6)
    a.set(xlabel="T [K]", ylabel="|relative difference|",
          title="Checks vs temperature", ylim=(1e-8, 1))
    a.legend(frameon=False, fontsize=7.5, loc="upper left")
    style(a)
    fig.tight_layout()
    out = os.path.join(plots, "study_temperature.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out)


def plot_study_doping(results, plots):
    ps = os.path.join(results, "study_doping_symmetric.csv")
    po = os.path.join(results, "study_doping_onesided.csv")
    if not (os.path.exists(ps) and os.path.exists(po)):
        return
    s, o = load(ps), load(po)
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))

    a = ax[0]
    a.semilogx(s["Nd_cm3"], s["Vbi_V"], "o-", ms=5, color=C_BLUE,
               label="symmetric Na = Nd")
    a.semilogx(o["Nd_cm3"], o["Vbi_V"], "s-", ms=5, color=C_ORANGE,
               label="one-sided, Na = 1e18")
    a.set(xlabel="Nd [cm⁻³]", ylabel="Vbi [V]", title="Built-in voltage")
    a.legend(frameon=False)
    style(a)

    a = ax[1]
    a.loglog(s["Nd_cm3"], s["W_um"], "o", ms=5, color=C_BLUE,
             label="symmetric, simulation")
    a.loglog(s["Nd_cm3"], s["W_corr_um"], color=C_BLUE, lw=0.9)
    a.loglog(o["Nd_cm3"], o["W_um"], "s", ms=5, color=C_ORANGE,
             label="one-sided, simulation (charge-equivalent)")
    a.loglog(o["Nd_cm3"], o["W_corr_um"], color=C_ORANGE, lw=0.9)
    a.plot([], [], color="k", lw=0.9, label="formula, Vbi − 2Vt")
    a.set(xlabel="Nd [cm⁻³]", ylabel="W [µm]",
          title="Width: hole spill-over in the one-sided junction")
    a.legend(frameon=False, fontsize=8)
    style(a)

    a = ax[2]
    es, eo = study_errors(s), study_errors(o)
    for key, lab, col, mk in ERR_SERIES:
        a.loglog(s["Nd_cm3"], np.maximum(es[key], 1e-12), marker=mk, ms=5,
                 lw=1.2, color=col, label=lab + " (sym.)")
        a.loglog(o["Nd_cm3"], np.maximum(eo[key], 1e-12), marker=mk, ms=5,
                 lw=1.2, ls="--", color=col, mfc="white")
    a.plot([], [], color=C_GREY, ls="--", marker="o", mfc="white",
           label="dashed, open: one-sided")
    a.axhline(1e-3, color=C_GREY, lw=0.6)
    a.set(xlabel="Nd [cm⁻³]", ylabel="|relative difference|",
          title="Checks vs doping", ylim=(1e-8, 10))
    a.legend(frameon=False, fontsize=7.5, loc="upper right")
    style(a)
    fig.tight_layout()
    out = os.path.join(plots, "study_doping.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out)


def plot_iv_T(results, plots):
    pi = os.path.join(results, "iv_vs_T.csv")
    pf = os.path.join(results, "forward_voltage_vs_T.csv")
    if not (os.path.exists(pi) and os.path.exists(pf)):
        return
    d, f = load(pi), load(pf)
    temps = np.unique(d["T_K"])
    cmap = plt.get_cmap("Blues")
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
    a = ax[0]
    for i, T in enumerate(temps):
        col = cmap(0.35 + 0.65 * i / max(len(temps) - 1, 1))
        for srh, ls in ((0, "-"), (1, "--")):
            m = (d["T_K"] == T) & (d["srh"] == srh) & (np.abs(d["V_V"]) > 1e-9)
            V, J = d["V_V"][m], np.abs(d["J_A_per_cm2"][m])
            a.semilogy(V, J, ls=ls, color=col, lw=1.4,
                       label=f"{T:.0f} K" if srh == 0 else None)
    a.plot([], [], "k-", label="SRH off")
    a.plot([], [], "k--", label="SRH on")
    a.axhline(1e-3, color=C_GREY, lw=0.6)
    a.set(xlabel="V [V]", ylabel="|J| [A/cm²]", ylim=(1e-16, 1e2),
          title="I–V vs temperature (Na = Nd = 1e16)")
    a.legend(frameon=False, fontsize=8, ncol=2)
    style(a)

    a = ax[1]
    a.plot(f["T_K"], f["V_shortbase_V"], color="k", lw=0.9,
           label="short-base formula")
    a.plot(f["T_K"], f["V_sim_V"], "o", ms=6, color=C_BLUE,
           label="simulation, SRH off")
    k = np.argmin(np.abs(f["T_K"] - 300))
    a.annotate(f"dV/dT = {f['dVdT_sim_mV_per_K'][k]:.2f} mV/K at 300 K\n"
               f"closed form {f['dVdT_closedform_mV_per_K'][k]:.2f} mV/K",
               (f["T_K"][k], f["V_sim_V"][k]), xytext=(15, 15),
               textcoords="offset points")
    a.set(xlabel="T [K]", ylabel="V at J = 1e-3 A/cm² [V]",
          title="Forward voltage vs temperature")
    a.legend(frameon=False)
    style(a)
    fig.tight_layout()
    out = os.path.join(plots, "iv_vs_T.png")
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print("wrote", out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="results")
    ap.add_argument("--plots", default="plots")
    args = ap.parse_args()
    os.makedirs(args.plots, exist_ok=True)
    plot_equilibrium(args.results, args.plots)
    plot_refinement(args.results, args.plots)
    plot_iv(args.results, args.plots)
    plot_cv(args.results, args.plots)
    plot_bias_profiles(args.results, args.plots)
    plot_ni(args.results, args.plots)
    plot_study_temperature(args.results, args.plots)
    plot_study_doping(args.results, args.plots)
    plot_iv_T(args.results, args.plots)


if __name__ == "__main__":
    main()
