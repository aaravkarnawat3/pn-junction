/* main.c -- command line driver. Run with no arguments for the options. */
#include "analysis.h"
#include "constants.h"
#include "diode.h"
#include "equilibrium.h"
#include "gummel.h"
#include "material.h"
#include "output.h"
#include "params.h"
#include "study.h"
#include "sweep.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void join(char *buf, size_t n, const char *dir, const char *file)
{
    snprintf(buf, n, "%s/%s", dir, file);
}

static void print_summary(const Device *d, const Scaling *s,
                          const NewtonReport *rep, const EqAnalysis *A)
{
    const double um = CM_PER_UM;
    printf("Equilibrium solution\n");
    printf("  Debye length LD          %10.4f nm\n", s->LD * 1e7);
    printf("  nodes                    %10d   (h_max = %.4f nm = LD/%.1f)\n",
           d->N, d->h[0] * s->LD * 1e7, 1.0 / d->h[0]);
    printf("  Newton iterations        %10d   (|dpsi| = %.2e Vt, |res| = %.2e N0)\n",
           rep->iterations, rep->update_norm, rep->residual_norm);
    printf("\n  %-26s %14s %14s %12s\n", "quantity", "numerical", "analytic",
           "rel. error");
    printf("  %-26s %14.8f %14.8f %12.3e\n", "Vbi [V]", A->Vbi, A->Vbi_an,
           (A->Vbi - A->Vbi_an) / A->Vbi_an);
    printf("  %-26s %14.8f %14.8f %12.3e\n", "psi(xj) [V] vs exact",
           A->psij, A->psij_exact, (A->psij - A->psij_exact) /
           (fabs(A->psij_exact) > 0.0 ? fabs(A->psij_exact) : 1.0));
    printf("  %-26s %14.2f %14.2f %12.3e\n", "Emax [V/cm] vs exact",
           A->Emax, A->Emax_exact, (A->Emax - A->Emax_exact) / A->Emax_exact);
    printf("  %-26s %14.8f %14.8f %12.3e\n", "W [um] vs exact",
           A->W / um, A->W_exact / um, (A->W - A->W_exact) / A->W_exact);
    printf("  %-26s %14.8f %14.8f %12.3e\n", "W [um] vs depl. approx.",
           A->W / um, A->W_dep / um, (A->W - A->W_dep) / A->W_dep);
    printf("  %-26s %14.8f %14.8f %12.3e\n", "W [um] vs Vbi-2Vt",
           A->W / um, A->W_corr / um, (A->W - A->W_corr) / A->W_corr);
    printf("  %-26s %14.2f %14.2f %12.3e\n", "Emax [V/cm] vs depl.",
           A->Emax, A->Emax_dep, (A->Emax - A->Emax_dep) / A->Emax_dep);
    printf("  %-26s %14.2f %14.2f %12.3e\n", "Emax [V/cm] vs Vbi-2Vt",
           A->Emax, A->Emax_corr, (A->Emax - A->Emax_corr) / A->Emax_corr);
    printf("  %-26s %14.6e   (relative to Qn: %.2e)\n", "Qn + Qp [cm^-2]",
           A->Qn + A->Qp, fabs(A->Qn + A->Qp) / A->Qn);
    printf("  %-26s %14.6e %14.6e\n", "E at contacts [V/cm]",
           A->E_left, A->E_right);
    printf("  %-26s %14.3e\n", "max |np/ni^2 - 1|", A->np_err);
    printf("  band bending Vp = %.2f Vt, Vn = %.2f Vt  (Vbi-2Vt formula "
           "needs both >> 1)\n", A->Vp_over_Vt, A->Vn_over_Vt);
}

static int cmd_equilibrium(const Params *par, const char *outdir)
{
    Scaling s; Device d = {0}; NewtonReport rep; EqAnalysis A;
    if (equilibrium_solve(par, &s, &d, &rep) != 0) { device_free(&d); return 1; }
    analysis_equilibrium(&d, par, &s, &A);
    print_summary(&d, &s, &rep, &A);

    char path[1024];
    output_ensure_dir(outdir);
    join(path, sizeof path, outdir, "equilibrium_profile.csv");
    int rc = output_profile_csv(path, &d, par, &s);
    printf("\n  wrote %s\n", path);
    join(path, sizeof path, outdir, "equilibrium_summary.csv");
    rc |= output_equilibrium_summary_csv(path, &d, par, &s, &rep, &A);
    printf("  wrote %s\n", path);
    device_free(&d);
    return rc ? 1 : 0;
}

/* Mesh refinement study (2.5 .. 80 points per LD).
 * order = log2(|f(h) - f(h/2)| / |f(h/2) - f(h/4)|), should be about 2. */
static int cmd_refine(const Params *base, const char *outdir)
{
    static const double ppd[] = {2.5, 5.0, 10.0, 20.0, 40.0, 80.0};
    enum { NR = sizeof ppd / sizeof ppd[0] };
    double W[NR], Em[NR], ps[NR], Eex = NAN;
    int nodes[NR], iters[NR];

    for (int k = 0; k < NR; ++k) {
        Params par = *base;
        par.pts_per_LD = ppd[k];
        Scaling s; Device d = {0}; NewtonReport rep; EqAnalysis A;
        if (equilibrium_solve(&par, &s, &d, &rep) != 0) {
            device_free(&d); return 1;
        }
        analysis_equilibrium(&d, &par, &s, &A);
        W[k] = A.W; Em[k] = A.Emax; Eex = A.Emax_exact;
        ps[k] = analysis_psi_at(&d, &s, par.Lp + 0.1 * CM_PER_UM);
        nodes[k] = d.N; iters[k] = rep.iterations;
        device_free(&d);
    }

    char path[1024];
    output_ensure_dir(outdir);
    join(path, sizeof path, outdir, "mesh_refinement.csv");
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); return 1; }
    fprintf(f, "pts_per_LD,nodes,newton_iters,W_um,Emax_V_per_cm,"
               "psi_at_xj_plus_0.1um_V,relchange_W,relchange_Emax,"
               "abschange_psi_V,order_W,order_Emax,Emax_exact_V_per_cm,"
               "relerr_Emax_vs_exact\n");
    printf("Mesh refinement (change = value minus value on next finer mesh)\n");
    printf("  %6s %7s %5s %14s %14s %14s %10s %9s %12s\n", "ppd", "nodes",
           "iter", "W [um]", "Emax [V/cm]", "psi(xj+.1um)", "dW/W",
           "order(W)", "Emax err");
    for (int k = 0; k < NR; ++k) {
        double dW = NAN, dE = NAN, dp = NAN, oW = NAN, oE = NAN;
        if (k + 1 < NR) {
            dW = (W[k] - W[k + 1]) / W[k + 1];
            dE = (Em[k] - Em[k + 1]) / Em[k + 1];
            dp = ps[k] - ps[k + 1];
        }
        if (k + 2 < NR) {
            oW = log2(fabs(W[k] - W[k + 1]) / fabs(W[k + 1] - W[k + 2]));
            oE = log2(fabs(Em[k] - Em[k + 1]) / fabs(Em[k + 1] - Em[k + 2]));
        }
        const double eE = (Em[k] - Eex) / Eex;
        fprintf(f, "%g,%d,%d,%.12e,%.12e,%.12e,%.6e,%.6e,%.6e,%.4f,%.4f,"
                   "%.12e,%.6e\n",
                ppd[k], nodes[k], iters[k], W[k] / CM_PER_UM, Em[k], ps[k],
                dW, dE, dp, oW, oE, Eex, eE);
        printf("  %6g %7d %5d %14.10f %14.4f %14.10f %10.2e %9.3f %12.3e\n",
               ppd[k], nodes[k], iters[k], W[k] / CM_PER_UM, Em[k], ps[k],
               dW, oW, eE);
    }
    fclose(f);
    printf("\n  wrote %s\n", path);
    return 0;
}

/* Solve at a single bias (ramping from equilibrium) and write the profile
 * plus the face-by-face currents. */
static int cmd_bias(const Params *par, const char *outdir)
{
    Scaling s; Device d = {0}; NewtonReport nr; GummelReport gr;
    if (equilibrium_solve(par, &s, &d, &nr) != 0) { device_free(&d); return 1; }
    if (gummel_ramp(&d, par, &s, par->V, &gr) != 0) { device_free(&d); return 1; }
    Currents c;
    diode_currents(&d, par, &s, &c);
    printf("Bias V = %.4f V  (SRH %s, %d steps, %d Gummel iterations at the "
           "last step)\n", par->V, par->srh_on ? "on" : "off", gr.steps,
           gr.iterations);
    printf("  terminal current J      % .6e A/cm^2\n", c.J);
    printf("    electron part (p contact) % .6e\n", c.Jn_pc);
    printf("    hole part     (p contact) % .6e\n", c.Jp_pc);
    printf("  max |J(x) - J| / |J|     %.3e\n", c.nonuniform);
    printf("  q * integral R dx       % .6e A/cm^2\n", c.Rint);
    if (!par->srh_on)
        printf("  short-base formula      % .6e A/cm^2  (rel. diff %.3e)\n",
               diode_short_base(par, &s, par->V),
               c.J / diode_short_base(par, &s, par->V) - 1.0);

    char path[1024];
    output_ensure_dir(outdir);
    snprintf(path, sizeof path, "%s/bias_%+.3fV_profile.csv", outdir, par->V);
    int rc = output_profile_csv(path, &d, par, &s);
    printf("  wrote %s\n", path);
    snprintf(path, sizeof path, "%s/bias_%+.3fV_currents.csv", outdir, par->V);
    rc |= output_current_profile_csv(path, &d, par, &s);
    printf("  wrote %s\n", path);
    device_free(&d);
    return rc ? 1 : 0;
}

static int cmd_iv(Params par, const char *outdir)
{
    if (isnan(par.Vmin)) par.Vmin = -2.0;
    if (isnan(par.Vmax)) par.Vmax = 0.7;
    Scaling s; scaling_init(&s, &par);
    IVPoint *P; int n;
    if (sweep_iv(&par, &P, &n) != 0) return 1;

    printf("I-V sweep %.2f .. %.2f V, step %.3f V, SRH %s\n", par.Vmin,
           par.Vmax, par.dV, par.srh_on ? "on" : "off");
    printf("  %7s %14s %14s %11s %10s %9s %6s\n", "V [V]", "J [A/cm^2]",
           "short-base", "rel. diff", "J(x) sprd", "inject.", "Gummel");
    for (int k = 0; k < n; ++k) {
        /* print every 0.1 V */
        const double r = P[k].V / 0.1;
        if (fabs(r - round(r)) > 1e-6) continue;
        const double rel = (P[k].J_sb != 0.0) ? P[k].J / P[k].J_sb - 1.0 : NAN;
        printf("  %7.3f % 14.6e % 14.6e % 11.3e %10.2e %9.1e %6d\n", P[k].V,
               P[k].J, P[k].J_sb, rel, P[k].nonuniform,
               P[k].injection, P[k].gummel_iters);
    }
    char path[1024];
    output_ensure_dir(outdir);
    snprintf(path, sizeof path, "%s/iv_srh_%s.csv", outdir,
             par.srh_on ? "on" : "off");
    const int rc = output_iv_csv(path, P, n, s.Vt);
    printf("  wrote %s\n", path);
    free(P);
    return rc ? 1 : 0;
}

static int cmd_cv(Params par, const char *outdir)
{
    if (isnan(par.Vmin)) par.Vmin = -5.0;
    if (isnan(par.Vmax)) par.Vmax = 0.0;
    Scaling s; scaling_init(&s, &par);
    CVPoint *P; int n;
    if (sweep_cv(&par, 0.1, &P, &n) != 0) return 1;

    printf("C-V sweep %.2f .. %.2f V (C = q d(int n dx)/dV, +-%.0f mV), SRH %s\n",
           par.Vmax, par.Vmin, par.dV_cv * 1e3, par.srh_on ? "on" : "off");
    printf("  %7s %14s %14s %11s %14s %11s\n", "V [V]", "C [nF/cm^2]",
           "eps/W_dep", "rel. diff", "eps/W_num", "rel. diff");
    for (int k = 0; k < n; ++k) {
        const double r = P[k].V / 0.5;
        if (fabs(r - round(r)) > 1e-6) continue;
        const double Cd = s.eps / P[k].W_dep, Cw = s.eps / P[k].W_num;
        printf("  %7.2f %14.6f %14.6f % 11.3e %14.6f % 11.3e\n", P[k].V,
               P[k].C * 1e9, Cd * 1e9, P[k].C / Cd - 1.0, Cw * 1e9,
               P[k].C / Cw - 1.0);
    }
    char path[1024];
    output_ensure_dir(outdir);
    snprintf(path, sizeof path, "%s/cv.csv", outdir);
    const int rc = output_cv_csv(path, P, n, s.eps);
    printf("  wrote %s\n", path);
    free(P);
    return rc ? 1 : 0;
}

/* ---------------------------- Stage 3 ---------------------------- */

/* Table of the ni(T) model. */
static int cmd_ni(const Params *par, const char *outdir)
{
    char path[1024];
    output_ensure_dir(outdir);
    snprintf(path, sizeof path, "%s/ni_T.csv", outdir);
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); return 1; }
    fprintf(f, "T_K,Eg_eV,dEg_dT_eV_per_K,ni_cm3,kT_eV\n");
    printf("ni(T) model anchored at ni(300 K) = %.3e cm^-3\n", par->ni300);
    printf("  %6s %10s %14s\n", "T [K]", "Eg [eV]", "ni [cm^-3]");
    for (int T = 150; T <= 700; T += 10) {
        const double kT = K_B * T / Q_E;
        fprintf(f, "%d,%.8f,%.8e,%.8e,%.8f\n", T, si_Eg(T), si_dEg_dT(T),
                si_ni(T, par->ni300), kT);
        if (T % 50 == 0)
            printf("  %6d %10.5f %14.4e\n", T, si_Eg(T), si_ni(T, par->ni300));
    }
    fclose(f);
    printf("  wrote %s\n", path);
    return 0;
}

static void print_rows(const StudyRow *r, int n)
{
    printf("  %5s %8s %8s %10s %8s %8s %8s %6s %6s %8s %8s %8s %8s %8s\n",
           "T[K]", "Na", "Nd", "ni", "Vbi[V]", "Emax", "W/Wcorr", "Vp/Vt",
           "Vn/Vt", "Js-sb", "Js-gn", "C0/epsW", "Cr/epsW", "Neff-MS");
    for (int k = 0; k < n; ++k) {
        const StudyRow *q = &r[k];
        printf("  %5.0f %8.1e %8.1e %10.3e %8.5f %8.1e %8.1e %6.2f %6.2f "
               "%8.1e %8.1e %8.1e %8.1e %8.1e\n",
               q->T, q->Na, q->Nd, q->ni, q->Vbi,
               q->Emax / q->Emax_exact - 1.0, q->W / q->W_corr - 1.0,
               q->Vp_Vt, q->Vn_Vt,
               q->Js / q->Js_sb - 1.0, q->Js / q->Js_gn - 1.0,
               q->C0 / q->C0_epsW - 1.0, q->Cr / q->Cr_epsW - 1.0,
               q->Neff_ms / q->Neff - 1.0);
    }
    printf("  (relative errors: Emax vs exact first integral, W vs 2Vt-corrected"
           " depletion formula,\n   Js vs short-base formula (sb) and vs the"
           " Gummel-number form (gn), C vs eps/W_num\n   at 0 V and at the most"
           " reverse fit bias, Neff from the Mott-Schottky slope)\n");
}

/* Same device at T = 200 .. 500 K. */
static int cmd_study_T(const Params *par, const char *outdir)
{
    enum { NT = 13 };
    StudyRow r[NT];
    printf("Temperature study, Na = %.1e, Nd = %.1e cm^-3\n", par->Na, par->Nd);
    for (int k = 0; k < NT; ++k) {
        Params q = *par;
        params_set_temperature(&q, 200.0 + 25.0 * k);
        if (study_point(&q, &r[k]) != 0) return 1;
    }
    print_rows(r, NT);
    char path[1024];
    output_ensure_dir(outdir);
    snprintf(path, sizeof path, "%s/study_temperature.csv", outdir);
    const int rc = study_write_csv(path, r, NT);
    printf("  wrote %s\n", path);
    return rc ? 1 : 0;
}

/* Symmetric doping 1e15..1e18, and one-sided p+ (Na = 1e18) n. */
static int cmd_study_doping(const Params *par, const char *outdir)
{
    static const double Nsym[] = {1e15, 3e15, 1e16, 3e16, 1e17, 3e17, 1e18};
    static const double Nd1[]  = {1e15, 3e15, 1e16, 3e16, 1e17};
    enum { NS = 7, N1 = 5 };
    StudyRow rs[NS], r1[N1];
    char path[1024];
    output_ensure_dir(outdir);

    printf("Doping study at T = %.0f K: symmetric Na = Nd\n", par->T);
    for (int k = 0; k < NS; ++k) {
        Params q = *par; q.Na = Nsym[k]; q.Nd = Nsym[k];
        if (study_point(&q, &rs[k]) != 0) return 1;
    }
    print_rows(rs, NS);
    snprintf(path, sizeof path, "%s/study_doping_symmetric.csv", outdir);
    int rc = study_write_csv(path, rs, NS);
    printf("  wrote %s\n\n", path);

    printf("Doping study at T = %.0f K: one-sided, Na = 1e18\n", par->T);
    for (int k = 0; k < N1; ++k) {
        Params q = *par; q.Na = 1e18; q.Nd = Nd1[k];
        if (study_point(&q, &r1[k]) != 0) return 1;
    }
    print_rows(r1, N1);
    snprintf(path, sizeof path, "%s/study_doping_onesided.csv", outdir);
    rc |= study_write_csv(path, r1, N1);
    printf("  wrote %s\n", path);
    return rc ? 1 : 0;
}

/* I-V at several temperatures, and the forward voltage at fixed current. */
static int cmd_iv_T(const Params *par, const char *outdir)
{
    enum { NT = 7 };
    const double Jref = 1e-3;                       /* A/cm^2 */
    double Tl[NT], Vsim[NT], Vsb[NT], Ea[NT];
    char path[1024];
    output_ensure_dir(outdir);
    snprintf(path, sizeof path, "%s/iv_vs_T.csv", outdir);
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); return 1; }
    fprintf(f, "T_K,srh,V_V,J_A_per_cm2\n");

    printf("I-V vs temperature; forward voltage at J = %.0e A/cm^2 (SRH off)\n",
           Jref);
    for (int k = 0; k < NT; ++k) {
        Params q = *par;
        params_set_temperature(&q, 250.0 + 25.0 * k);
        Scaling s; scaling_init(&s, &q);
        const double Vbi = s.Vt * log(q.Na * q.Nd / (q.ni * q.ni));
        q.Vmin = -0.5;
        q.Vmax = fmin(0.6, floor((Vbi - 4.0 * s.Vt) * 100.0) / 100.0);
        Tl[k] = q.T;
        Vsim[k] = NAN;
        for (int srh = 0; srh <= 1; ++srh) {
            q.srh_on = srh;
            IVPoint *P; int n;
            if (sweep_iv(&q, &P, &n) != 0) { fclose(f); return 1; }
            for (int i = 0; i < n; ++i)
                fprintf(f, "%.0f,%d,%.4f,%.12e\n", q.T, srh, P[i].V, P[i].J);
            if (!srh)   /* log-linear interpolation of ln J between points */
                for (int i = 1; i < n; ++i)
                    if (P[i - 1].J > 0.0 && P[i - 1].J < Jref && P[i].J >= Jref) {
                        const double t = log(Jref / P[i - 1].J)
                                       / log(P[i].J / P[i - 1].J);
                        Vsim[k] = P[i - 1].V + t * (P[i].V - P[i - 1].V);
                    }
            free(P);
        }
        q.srh_on = 0;
        Vsb[k] = diode_short_base_voltage(&q, &s, Jref);
        Ea[k] = si_Eg(q.T) - q.T * si_dEg_dT(q.T);
    }
    fclose(f);
    printf("  wrote %s\n", path);

    /* dV/dT by central differences, and the closed form
     *   dV/dT = (V - Ea/q)/T - 4 k/q,  Ea = Eg - T dEg/dT
     * from Js ~ T^4 exp(-Ea/kT) (ni^2 ~ T^3, D = mu kT/q ~ T). */
    snprintf(path, sizeof path, "%s/forward_voltage_vs_T.csv", outdir);
    f = fopen(path, "w");
    if (!f) { perror(path); return 1; }
    fprintf(f, "T_K,V_sim_V,V_shortbase_V,dVdT_sim_mV_per_K,"
               "dVdT_shortbase_mV_per_K,dVdT_closedform_mV_per_K\n");
    printf("  %6s %10s %10s %12s %12s %12s\n", "T [K]", "V_sim", "V_formula",
           "dV/dT sim", "formula", "closed form");
    for (int k = 0; k < NT; ++k) {
        double ds = NAN, db = NAN;
        if (k > 0 && k < NT - 1) {
            ds = (Vsim[k + 1] - Vsim[k - 1]) / (Tl[k + 1] - Tl[k - 1]) * 1e3;
            db = (Vsb[k + 1] - Vsb[k - 1]) / (Tl[k + 1] - Tl[k - 1]) * 1e3;
        }
        const double dc = ((Vsim[k] - Ea[k]) / Tl[k] - 4.0 * K_B / Q_E) * 1e3;
        fprintf(f, "%.0f,%.8f,%.8f,%.6f,%.6f,%.6f\n", Tl[k], Vsim[k], Vsb[k],
                ds, db, dc);
        printf("  %6.0f %10.5f %10.5f %12.4f %12.4f %12.4f\n", Tl[k], Vsim[k],
               Vsb[k], ds, db, dc);
    }
    fclose(f);
    printf("  (mV/K)\n  wrote %s\n", path);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 2 || strcmp(argv[1], "--help") == 0 ||
        strcmp(argv[1], "-h") == 0) {
        params_usage(argv[0]);
        return argc < 2 ? 1 : 0;
    }

    Params par;
    params_default(&par);
    const char *outdir = "results";
    if (params_parse(&par, argc, argv, 2, &outdir) != 0) {
        params_usage(argv[0]);
        return 1;
    }

    if (strcmp(argv[1], "equilibrium") == 0) return cmd_equilibrium(&par, outdir);
    if (strcmp(argv[1], "refine") == 0)      return cmd_refine(&par, outdir);
    if (strcmp(argv[1], "bias") == 0)        return cmd_bias(&par, outdir);
    if (strcmp(argv[1], "iv") == 0)          return cmd_iv(par, outdir);
    if (strcmp(argv[1], "cv") == 0)          return cmd_cv(par, outdir);
    if (strcmp(argv[1], "ni") == 0)          return cmd_ni(&par, outdir);
    if (strcmp(argv[1], "study-T") == 0)     return cmd_study_T(&par, outdir);
    if (strcmp(argv[1], "study-doping") == 0) return cmd_study_doping(&par, outdir);
    if (strcmp(argv[1], "iv-T") == 0)        return cmd_iv_T(&par, outdir);

    fprintf(stderr, "error: unknown command '%s'\n", argv[1]);
    params_usage(argv[0]);
    return 1;
}
