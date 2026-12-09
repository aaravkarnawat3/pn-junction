/*
 * study.c -- one-device characterisation for the doping and temperature
 * studies: equilibrium, Js at -0.5 V (SRH off), C at 0 V and reverse bias,
 * and a Mott-Schottky doping fit, each next to its analytic value.
 *
 * Notes:
 *  - first integral with the junction carriers kept:
 *      F/Vt = Neff (u - 2) + p_j + n_j,  u = (Vbi - V)/Vt
 *    the depletion formula only keeps the first term. In a p+n junction
 *    p_j ~ 0.36 Na, holes spill over into the n side.
 *  - C_dep = -dQn/dV = (eps/W)[1 - exp(-Vp/Vt) - exp(-Vn/Vt)], which is
 *    not the terminal C once carriers spill over.
 *  - at V = 0 the terminal C also has diffusion capacitance
 *      C_diff = (q ni^2/Vt)[Wp/(2Na) + Wn/(2Nd)]
 *    (11% at 500 K), so C = eps/W is checked in reverse bias instead.
 *  - Mott-Schottky: 1/C^2 = 2 (Vbi - V - 2Vt)/(q eps Neff), so a line fit
 *    gives Neff.
 */
#include "study.h"
#include "analysis.h"
#include "constants.h"
#include "device.h"
#include "diode.h"
#include "equilibrium.h"
#include "gummel.h"
#include "scaling.h"
#include "sweep.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* Contact margin, in local Debye lengths (see FIT RANGE above). */
#define MARGIN_LD 10.0

static double debye(const Scaling *s, double N)
{
    return sqrt(s->eps * s->Vt / (Q_E * N));
}

/* Distance from each predicted depletion edge to its contact at bias V,
 * in local Debye lengths (2Vt-corrected depletion formula for the edges). */
static void contact_margin(const Params *par, const Scaling *s, double V,
                           double *mp, double *mn)
{
    const double W = diode_W_dep(par, s, V);
    const double xp = W * par->Nd / (par->Na + par->Nd);
    const double xn = W * par->Na / (par->Na + par->Nd);
    *mp = (par->Lp - xp) / debye(s, par->Na);
    *mn = (par->Ln - xn) / debye(s, par->Nd);
}

/* Most negative bias (>= -3 V, step 0.1 V) with both depletion edges still
 * at least MARGIN_LD local Debye lengths from their contacts; +1 if even
 * V = 0 violates the margin. */
static double fit_vmin(const Params *par, const Scaling *s)
{
    double mp, mn;
    contact_margin(par, s, 0.0, &mp, &mn);
    if (mp < MARGIN_LD || mn < MARGIN_LD) return 1.0;
    double Vmin = 0.0;
    for (int k = 1; k <= 30; ++k) {
        const double V = -0.1 * k;
        contact_margin(par, s, V, &mp, &mn);
        if (mp < MARGIN_LD || mn < MARGIN_LD) break;
        Vmin = V;
    }
    return Vmin;
}

int study_point(const Params *par_in, StudyRow *r)
{
    Params par = *par_in;
    Scaling s; Device d = {0}; NewtonReport nr; EqAnalysis A;

    if (equilibrium_solve(&par, &s, &d, &nr) != 0) { device_free(&d); return -1; }
    analysis_equilibrium(&d, &par, &s, &A);

    r->T = par.T; r->Na = par.Na; r->Nd = par.Nd; r->ni = par.ni;
    r->Eg = par.Eg; r->Vt = s.Vt; r->nodes = d.N;
    contact_margin(&par, &s, 0.0, &r->neutral_p_LD, &r->neutral_n_LD);

    r->Vbi = A.Vbi;
    r->Vbi_exact = s.Vt * (asinh(par.Nd / (2.0 * par.ni))
                         + asinh(par.Na / (2.0 * par.ni)));
    r->Vbi_ln = A.Vbi_an;
    r->W = A.W; r->W_exact = A.W_exact; r->W_corr = A.W_corr;
    r->Emax = A.Emax; r->Emax_exact = A.Emax_exact;
    r->Vp_Vt = A.Vp_over_Vt; r->Vn_Vt = A.Vn_over_Vt;

    /* ---- reverse saturation current, SRH off ---- */
    {
        Params q = par; q.srh_on = 0;
        GummelReport gr; Currents c;
        r->V_js = -0.5;
        if (gummel_ramp(&d, &q, &s, r->V_js, &gr) != 0) { device_free(&d); return -1; }
        diode_currents(&d, &q, &s, &c);
        r->Js = c.J;
        r->Js_nonuni = c.nonuniform;
        r->Js_sb = diode_short_base(&q, &s, r->V_js);
        /* Gummel-number form: the short-base formula with the true carrier
         * integrals in place of Na Wp and Nd Wn (see header). */
        double Ntot, Ptot;
        diode_carrier_totals(&d, &s, &Ntot, &Ptot);
        r->Js_gn = Q_E * par.ni * par.ni * expm1(r->V_js / s.Vt)
                 * (par.mu_n * s.Vt / Ptot + par.mu_p * s.Vt / Ntot);
        contact_margin(&par, &s, r->V_js, &r->margin_js_p, &r->margin_js_n);
    }
    device_free(&d);

    /* ---- C-V and Mott-Schottky fit ---- */
    r->Neff = par.Na * par.Nd / (par.Na + par.Nd);
    r->Vfit_min = fit_vmin(&par, &s);
    {
        /* zero bias, always; then the fit range if the geometry allows */
        const int fit = r->Vfit_min <= -0.2 + 1e-9;
        Params q = par; q.Vmax = 0.0;
        q.Vmin = fit ? r->Vfit_min : -0.1;
        CVPoint *P; int n;
        if (sweep_cv(&q, 0.1, &P, &n) != 0) return -1;
        r->C0 = P[0].C;
        r->C0_dep = P[0].C_dep;
        r->C0_epsW = s.eps / P[0].W_num;
        r->C0_factor = 1.0 - exp(-r->Vp_Vt) - exp(-r->Vn_Vt);
        {   /* short-base diffusion capacitance at V = 0 */
            const double W = diode_W_dep(&par, &s, 0.0);
            const double xp = W * par.Nd / (par.Na + par.Nd);
            const double xn = W * par.Na / (par.Na + par.Nd);
            r->C0_diff = Q_E * par.ni * par.ni / s.Vt
                       * (0.5 * (par.Lp - xp) / par.Na
                        + 0.5 * (par.Ln - xn) / par.Nd);
        }
        r->Vc = P[n - 1].V;
        r->Cr = P[n - 1].C;
        r->Cr_epsW = s.eps / P[n - 1].W_num;
        r->Cr_holes = P[n - 1].C_p;
        r->n_fit = 0;
        r->Neff_ms = r->Vint_ms = NAN;
        if (fit) {
            /* least squares  y = a + b V,  y = 1/C^2 */
            double sx = 0, sy = 0, sxx = 0, sxy = 0;
            for (int k = 0; k < n; ++k) {
                const double x = P[k].V, y = 1.0 / (P[k].C * P[k].C);
                sx += x; sy += y; sxx += x * x; sxy += x * y;
            }
            const double b = (n * sxy - sx * sy) / (n * sxx - sx * sx);
            const double a = (sy - b * sx) / n;
            r->Neff_ms = -2.0 / (Q_E * s.eps * b);
            r->Vint_ms = -a / b;
            r->n_fit = n;
        }
        free(P);
    }
    return 0;
}

int study_write_csv(const char *path, const StudyRow *r, int n)
{
    FILE *f = fopen(path, "w");
    if (!f) { perror(path); return -1; }
    fprintf(f, "T_K,Na_cm3,Nd_cm3,ni_cm3,Eg_eV,Vt_V,nodes,"
               "neutral_p_LD,neutral_n_LD,"
               "Vbi_V,Vbi_exact_V,Vbi_ln_V,relerr_Vbi_exact,relerr_Vbi_ln,"
               "W_um,W_exact_um,W_corr_um,relerr_W_exact,relerr_W_corr,"
               "Emax_V_per_cm,Emax_exact_V_per_cm,relerr_Emax_exact,"
               "Vp_over_Vt,Vn_over_Vt,"
               "V_js_V,Js_A_per_cm2,Js_shortbase_A_per_cm2,relerr_Js,"
               "Js_gummel_A_per_cm2,relerr_Js_gummel,margin_js_p_LD,margin_js_n_LD,"
               "Js_nonuniformity,"
               "C0_F_per_cm2,C0_dep_F_per_cm2,C0_epsW_F_per_cm2,C0_diff_F_per_cm2,"
               "C0_factor,relerr_C0dep_corrected,"
               "Vc_V,Cr_F_per_cm2,Cr_epsW_F_per_cm2,relerr_Cr,relerr_Cr_holes,"
               "Neff_cm3,Neff_MS_cm3,relerr_Neff,Vint_MS_V,Vbi_minus_2Vt_V,"
               "Vfit_min_V,n_fit\n");
    for (int k = 0; k < n; ++k) {
        const StudyRow *q = &r[k];
        fprintf(f, "%.2f,%.6e,%.6e,%.10e,%.6f,%.8f,%d,%.4f,%.4f,"
                   "%.10f,%.10f,%.10f,%.6e,%.6e,"
                   "%.10f,%.10f,%.10f,%.6e,%.6e,"
                   "%.6f,%.6f,%.6e,%.4f,%.4f,"
                   "%.3f,%.10e,%.10e,%.6e,%.10e,%.6e,%.4f,%.4f,%.6e,"
                   "%.10e,%.10e,%.10e,%.10e,%.10f,%.6e,"
                   "%.2f,%.10e,%.10e,%.6e,%.6e,"
                   "%.10e,%.10e,%.6e,%.8f,%.8f,%.2f,%d\n",
                q->T, q->Na, q->Nd, q->ni, q->Eg, q->Vt, q->nodes,
                q->neutral_p_LD, q->neutral_n_LD,
                q->Vbi, q->Vbi_exact, q->Vbi_ln,
                q->Vbi / q->Vbi_exact - 1.0, q->Vbi / q->Vbi_ln - 1.0,
                q->W / CM_PER_UM, q->W_exact / CM_PER_UM, q->W_corr / CM_PER_UM,
                q->W / q->W_exact - 1.0, q->W / q->W_corr - 1.0,
                q->Emax, q->Emax_exact, q->Emax / q->Emax_exact - 1.0,
                q->Vp_Vt, q->Vn_Vt,
                q->V_js, q->Js, q->Js_sb, q->Js / q->Js_sb - 1.0,
                q->Js_gn, q->Js / q->Js_gn - 1.0, q->margin_js_p, q->margin_js_n,
                q->Js_nonuni,
                q->C0, q->C0_dep, q->C0_epsW, q->C0_diff,
                q->C0_factor, q->C0_dep / (q->C0_epsW * q->C0_factor) - 1.0,
                q->Vc, q->Cr, q->Cr_epsW, q->Cr / q->Cr_epsW - 1.0,
                q->Cr_holes / q->Cr - 1.0,
                q->Neff, q->Neff_ms, q->Neff_ms / q->Neff - 1.0, q->Vint_ms,
                q->Vbi_ln - 2.0 * q->Vt, q->Vfit_min, q->n_fit);
    }
    fclose(f);
    return 0;
}
