/*
 * output.c -- CSV writers.
 *
 * Band diagram: Ei = -psi (relative to EF = 0), Ec/Ev = Ei +- Eg/2.
 * Eg is only used for drawing. EFn = -phin, EFp = -(Va + phip).
 */
#define _POSIX_C_SOURCE 200809L
#include "output.h"
#include "constants.h"
#include "continuity.h"

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <sys/types.h>

void output_ensure_dir(const char *dir)
{
    if (mkdir(dir, 0755) != 0 && errno != EEXIST)
        perror(dir);
}

int output_profile_csv(const char *path, const Device *d, const Params *par,
                       const Scaling *s)
{
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); return -1; }

    double *E = malloc((size_t)d->N * sizeof(double));
    if (!E) { fclose(f); return -1; }
    analysis_field(d, par, s, E);

    fprintf(f, "x_um,psi_V,E_V_per_cm,n_cm3,p_cm3,net_doping_cm3,"
               "rho_C_per_cm3,Ec_eV,Ei_eV,Ev_eV,EFn_eV,EFp_eV\n");
    for (int i = 0; i < d->N; ++i) {
        const double x_um = d->x[i] * s->LD / CM_PER_UM;
        const double psi  = d->psi[i] * s->Vt;
        const double n    = d->n[i] * s->N0;
        const double p    = d->p[i] * s->N0;
        const double C    = d->C[i] * s->N0;
        const double rho  = Q_E * (p - n + C);
        const double Ei   = -psi;
        fprintf(f, "%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,%.10e,"
                   "%.10e,%.10e,%.10e,%.10e,%.10e\n",
                x_um, psi, E[i] * s->E0, n, p, C, rho,
                Ei + 0.5 * par->Eg, Ei, Ei - 0.5 * par->Eg,
                -d->phin[i] * s->Vt, -(d->Va + d->phip[i]) * s->Vt);
    }
    free(E);
    fclose(f);
    return 0;
}

static void row(FILE *f, const char *name, double num, double ref,
                const char *unit, const char *note)
{
    const double rel = (ref != 0.0 && isfinite(ref))
                     ? (num - ref) / fabs(ref) : NAN;
    fprintf(f, "%s,%.12e,%.12e,%.6e,%s,%s\n", name, num, ref, rel, unit, note);
}

int output_equilibrium_summary_csv(const char *path, const Device *d,
                                   const Params *par, const Scaling *s,
                                   const NewtonReport *rep,
                                   const EqAnalysis *A)
{
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); return -1; }

    const double um = CM_PER_UM;
    const double hmax = (d->h[0] > d->h[d->N - 2] ? d->h[0] : d->h[d->N - 2]);

    fprintf(f, "quantity,numerical,analytic,rel_error,unit,note\n");
    row(f, "Vbi", A->Vbi, A->Vbi_an, "V",
        "psi(L)-psi(0) vs Vt*ln(NaNd/ni^2)");
    row(f, "psi_junction", A->psij, A->psij_exact, "V",
        "psi(xj) vs exact first integral of Poisson");
    row(f, "Emax_vs_exact", A->Emax, A->Emax_exact, "V/cm",
        "peak field vs exact first integral of Poisson");
    row(f, "W_vs_exact", A->W / um, A->W_exact / um, "um",
        "charge-equivalent W vs eps*Emax_exact/q*(1/Na+1/Nd)");
    row(f, "W_vs_depletion_approx", A->W / um, A->W_dep / um, "um",
        "charge-equivalent W vs sqrt(2eps*Vbi/q*(1/Na+1/Nd))");
    row(f, "W_vs_corrected", A->W / um, A->W_corr / um, "um",
        "charge-equivalent W vs same formula with Vbi-2Vt");
    row(f, "xp_vs_corrected", A->xp / um,
        A->W_corr * par->Nd / (par->Na + par->Nd) / um, "um",
        "p-side width vs W_corr*Nd/(Na+Nd)");
    row(f, "xn_vs_corrected", A->xn / um,
        A->W_corr * par->Na / (par->Na + par->Nd) / um, "um",
        "n-side width vs W_corr*Na/(Na+Nd)");
    row(f, "Emax_vs_depletion_approx", A->Emax, A->Emax_dep, "V/cm",
        "peak field vs sqrt(2qVbi*Neff/eps)");
    row(f, "Emax_vs_corrected", A->Emax, A->Emax_corr, "V/cm",
        "peak field vs same formula with Vbi-2Vt");
    row(f, "charge_balance_Qn_plus_Qp", A->Qn + A->Qp, 0.0, "cm^-2",
        "should be ~0 (global neutrality)");
    row(f, "E_left_contact", A->E_left, 0.0, "V/cm", "should be ~0");
    row(f, "E_right_contact", A->E_right, 0.0, "V/cm", "should be ~0");
    row(f, "max_np_over_ni2_minus_1", A->np_err, 0.0, "-",
        "mass-action law in equilibrium");
    row(f, "Vp_over_Vt", A->Vp_over_Vt, NAN, "-",
        "p-side band bending/Vt (exact); >>1 needed for Vbi-2Vt formula");
    row(f, "Vn_over_Vt", A->Vn_over_Vt, NAN, "-",
        "n-side band bending/Vt (exact); >>1 needed for Vbi-2Vt formula");
    row(f, "Debye_length", s->LD / um, NAN, "um", "LD of heavier side");
    row(f, "h_max", hmax * s->LD / um, NAN, "um", "largest mesh spacing");
    row(f, "nodes", d->N, NAN, "-", "");
    row(f, "newton_iterations", rep->iterations, NAN, "-", "");
    row(f, "newton_final_update", rep->update_norm, NAN, "Vt", "");
    row(f, "newton_final_residual", rep->residual_norm, NAN, "N0", "");

    fclose(f);
    return 0;
}

int output_current_profile_csv(const char *path, const Device *d,
                               const Params *par, const Scaling *s)
{
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); return -1; }
    const int M = d->N - 1;
    double *Jn = malloc((size_t)M * sizeof(double));
    double *Jp = malloc((size_t)M * sizeof(double));
    if (!Jn || !Jp) { free(Jn); free(Jp); fclose(f); return -1; }
    continuity_face_currents(d, par, s, Jn, Jp);

    fprintf(f, "x_um,Jn_A_per_cm2,Jp_A_per_cm2,J_A_per_cm2,R_cm3_per_s\n");
    for (int k = 0; k < M; ++k) {
        const double xm = 0.5 * (d->x[k] + d->x[k + 1]) * s->LD / CM_PER_UM;
        const double R = 0.5 * (srh_rate(d, par, s, k) + srh_rate(d, par, s, k + 1));
        fprintf(f, "%.10e,%.12e,%.12e,%.12e,%.10e\n", xm, Jn[k] * s->J0,
                Jp[k] * s->J0, (Jn[k] + Jp[k]) * s->J0, R * s->R0);
    }
    free(Jn); free(Jp);
    fclose(f);
    return 0;
}

int output_iv_csv(const char *path, const IVPoint *P, int n, double Vt)
{
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); return -1; }
    fprintf(f, "V_V,J_A_per_cm2,Jn_pcontact_A_per_cm2,Jp_pcontact_A_per_cm2,"
               "J_shortbase_A_per_cm2,relerr_vs_shortbase,J_nonuniformity,"
               "qRint_A_per_cm2,ideality,injection_level,gummel_iters\n");
    for (int k = 0; k < n; ++k) {
        double nid = NAN;
        if (k > 0 && k < n - 1 && P[k - 1].J * P[k + 1].J > 0.0)
            nid = (P[k + 1].V - P[k - 1].V)
                / (Vt * log(P[k + 1].J / P[k - 1].J));
        const double rel = (P[k].J_sb != 0.0) ? P[k].J / P[k].J_sb - 1.0 : NAN;
        fprintf(f, "%.6f,%.12e,%.12e,%.12e,%.12e,%.6e,%.6e,%.12e,%.6f,%.6e,%d\n",
                P[k].V, P[k].J, P[k].Jn, P[k].Jp, P[k].J_sb, rel,
                P[k].nonuniform, P[k].Rint, nid, P[k].injection,
                P[k].gummel_iters);
    }
    fclose(f);
    return 0;
}

int output_cv_csv(const char *path, const CVPoint *P, int n, double eps)
{
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); return -1; }
    fprintf(f, "V_V,Qn_C_per_cm2,C_F_per_cm2,C_eps_over_Wdep_F_per_cm2,"
               "relerr_vs_eps_over_Wdep,W_num_um,C_eps_over_Wnum_F_per_cm2,"
               "relerr_vs_eps_over_Wnum,W_dep_um,inv_C2_cm4_per_F2,"
               "C_holes_F_per_cm2,C_dep_minus_dQn_dV_F_per_cm2\n");
    for (int k = 0; k < n; ++k) {
        const double Cd = eps / P[k].W_dep, Cw = eps / P[k].W_num;
        fprintf(f, "%.6f,%.12e,%.12e,%.12e,%.6e,%.10f,%.12e,%.6e,%.10f,%.10e,"
                   "%.12e,%.12e\n",
                P[k].V, P[k].Qn, P[k].C, Cd, P[k].C / Cd - 1.0,
                P[k].W_num / CM_PER_UM, Cw, P[k].C / Cw - 1.0,
                P[k].W_dep / CM_PER_UM, 1.0 / (P[k].C * P[k].C),
                P[k].C_p, P[k].C_dep);
    }
    fclose(f);
    return 0;
}
