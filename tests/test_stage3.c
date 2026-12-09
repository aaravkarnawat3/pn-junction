/*
 * test_stage3.c -- tests for the doping and temperature studies.
 *
 *  - material model: ni(300) = ni300, Varshni values, derivatives vs
 *    finite differences, ni(T) increasing
 *  - every device actually uses Vt(T) and ni(T)
 *  - exact references: Vbi 1e-9, Emax/W 1e-3, Js (Gummel number) 1e-3,
 *    C from electrons vs holes 1e-4 (only if the edges are >= 10 LD
 *    from the contacts)
 *  - approximate formulas only where they should hold (both sides bend
 *    >= 5 Vt): short-base 3%, C vs eps/W 1e-3, Mott-Schottky Neff 1%
 *  - W vs the 2Vt formula: 1e-3 only where the junction carrier term
 *    delta <= 1e-4. Where it's bigger, check W_exact/W_corr - 1 =
 *    sqrt(1 + 2 delta) - 1 to 5% instead (failed at 450 K before this)
 *  - forward voltage at 1e-3 A/cm^2 and dV/dT near 300 K
 *  - mesh order at the two extreme devices
 */
#include "analysis.h"
#include "constants.h"
#include "device.h"
#include "diode.h"
#include "equilibrium.h"
#include "gummel.h"
#include "material.h"
#include "params.h"
#include "scaling.h"
#include "study.h"
#include "testlib.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

/* ------------------------------------------------------------------ */
static void test_material(void)
{
    printf("\n[material model: Eg(T), ni(T)]\n");
    check_rel("ni(300 K) = ni300", si_ni(300.0, 1e10), 1e10, 1e-12);
    check_abs("Eg(0 K) [eV]", si_Eg(0.0), 1.170, 1e-12);
    check_rel("Eg(300 K) [eV] (hand value 1.124519231)", si_Eg(300.0),
              1.124519231, 1e-9);

    const double h = 1e-3;
    check_rel("dEg/dT(300 K) vs finite difference", si_dEg_dT(300.0),
              (si_Eg(300.0 + h) - si_Eg(300.0 - h)) / (2.0 * h), 1e-6);

    /* Arrhenius slope in beta = 1/kT [1/eV] */
    const double k = K_B / Q_E, T0 = 300.0;
    const double b0 = 1.0 / (k * T0), db = 1e-4 * b0;
    const double Tp = 1.0 / (k * (b0 + db)), Tm = 1.0 / (k * (b0 - db));
    const double yp = log(si_ni(Tp, 1e10) * pow(Tp, -1.5));
    const double ym = log(si_ni(Tm, 1e10) * pow(Tm, -1.5));
    const double Ea = si_Eg(T0) - T0 * si_dEg_dT(T0);
    check_rel("d ln(ni T^-1.5)/d(1/kT) = -(Eg - T Eg')/2",
              (yp - ym) / (2.0 * db), -0.5 * Ea, 1e-6);

    int mono = 1;
    for (int T = 151; T <= 700; ++T)
        if (!(si_ni(T, 1e10) > si_ni(T - 1, 1e10))) mono = 0;
    check_true("ni(T) strictly increasing on 150..700 K", mono);
}

/* ------------------------------------------------------------------ */
typedef struct { double err; int at; } Worst;

static void worst(Worst *w, double e, int k)
{
    if (!(fabs(e) <= w->err)) { w->err = fabs(e); w->at = k; }
}

static double delta_pred(const StudyRow *q)
{
    const double Neff = q->Na * q->Nd / (q->Na + q->Nd);
    const double pj = q->Na * exp(-q->Vp_Vt), nj = q->Nd * exp(-q->Vn_Vt);
    return (pj + nj) / (2.0 * Neff * (q->Vbi_ln / q->Vt - 2.0));
}

static void label(char *buf, size_t n, const char *what, const char *set,
                  const StudyRow *r, int k)
{
    if (k < 0) { snprintf(buf, n, "%s [%s, zero in all]", what, set); return; }
    snprintf(buf, n, "%s [%s, worst T=%.0f Nd=%.0e]", what, set, r[k].T,
             r[k].Nd);
}

static void study_checks(const char *set, const StudyRow *r, int n)
{
    Worst vbi = {0, -1}, em = {0, -1}, w = {0, -1}, nu = {0, -1},
          gn = {0, -1}, ch = {0, -1}, sb = {0, -1}, cr = {0, -1},
          ms = {0, -1}, wc = {0, -1}, wd = {0, -1};
    int n_formula = 0, n_wc = 0, n_wd = 0;
    for (int k = 0; k < n; ++k) {
        const StudyRow *q = &r[k];
        worst(&vbi, q->Vbi / q->Vbi_exact - 1.0, k);
        worst(&em, q->Emax / q->Emax_exact - 1.0, k);
        worst(&w, q->W / q->W_exact - 1.0, k);
        worst(&nu, q->Js_nonuni, k);
        worst(&gn, q->Js / q->Js_gn - 1.0, k);
        if (q->n_fit > 0)   /* margin >= 10 LD holds at every bias used */
            worst(&ch, q->Cr_holes / q->Cr - 1.0, k);
        if (fmin(q->Vp_Vt, q->Vn_Vt) >= 5.0) {
            ++n_formula;
            worst(&sb, q->Js / q->Js_sb - 1.0, k);
            worst(&cr, q->Cr / q->Cr_epsW - 1.0, k);
            if (q->n_fit > 0) worst(&ms, q->Neff_ms / q->Neff - 1.0, k);
            else              worst(&ms, NAN, k);
        }
        const double d = delta_pred(q);
        if (d <= 1e-4) { ++n_wc; worst(&wc, q->W / q->W_corr - 1.0, k); }
        if (d > 1e-3 && fmin(q->Vp_Vt, q->Vn_Vt) >= 2.0) {
            /* the first-order expansion needs small junction densities */
            const double pred = sqrt(1.0 + 2.0 * d) - 1.0;
            ++n_wd;
            worst(&wd, (q->W_exact / q->W_corr - 1.0) / pred - 1.0, k);
        }
    }
    char b[160];
    printf("\n[%s: %d devices; %d satisfy min(Vp,Vn)/Vt >= 5]\n", set, n,
           n_formula);
    label(b, sizeof b, "Vbi vs exact asinh form", set, r, vbi.at);
    check_abs(b, vbi.err, 0.0, 1e-9);
    label(b, sizeof b, "Emax vs exact first integral", set, r, em.at);
    check_abs(b, em.err, 0.0, 1e-3);
    label(b, sizeof b, "W vs exact first integral", set, r, w.at);
    check_abs(b, w.err, 0.0, 1e-3);
    label(b, sizeof b, "current non-uniformity at -0.5 V", set, r, nu.at);
    check_abs(b, nu.err, 0.0, 1e-8);
    label(b, sizeof b, "Js vs Gummel-number form", set, r, gn.at);
    check_abs(b, gn.err, 0.0, 1e-3);
    label(b, sizeof b, "C from holes vs C from electrons", set, r, ch.at);
    check_abs(b, ch.err, 0.0, 1e-4);
    if (n_formula > 0) {
        label(b, sizeof b, "Js vs short-base formula", set, r, sb.at);
        check_abs(b, sb.err, 0.0, 3e-2);
        label(b, sizeof b, "C(Vc) vs eps/W_num(Vc)", set, r, cr.at);
        check_abs(b, cr.err, 0.0, 1e-3);
        label(b, sizeof b, "Neff from Mott-Schottky", set, r, ms.at);
        check_abs(b, ms.err, 0.0, 1e-2);
    }
    if (n_wc > 0) {
        label(b, sizeof b, "W vs Vbi-2Vt formula (delta<=1e-4)", set, r, wc.at);
        check_abs(b, wc.err, 0.0, 1e-3);
    }
    if (n_wd > 0) {
        label(b, sizeof b, "W/Wcorr-1 vs sqrt(1+2delta)-1 (rel)", set, r, wd.at);
        check_abs(b, wd.err, 0.0, 5e-2);
    }
}

static int run_set(const char *set, const double *T, const double *Na,
                   const double *Nd, int n)
{
    StudyRow r[16];
    Worst wv = {0, -1}, wn = {0, -1};
    for (int k = 0; k < n; ++k) {
        Params p;
        params_default(&p);
        p.Na = Na[k]; p.Nd = Nd[k];
        params_set_temperature(&p, T[k]);
        if (study_point(&p, &r[k]) != 0) {
            check_true("study_point converged", 0);
            return -1;
        }
        /* wiring: the device really is at temperature T */
        worst(&wv, r[k].Vt / (K_B * T[k] / Q_E) - 1.0, k);
        worst(&wn, r[k].ni / si_ni(T[k], 1e10) - 1.0, k);
    }
    study_checks(set, r, n);
    char b[160];
    label(b, sizeof b, "Vt used = kT/q", set, r, wv.at);
    check_abs(b, wv.err, 0.0, 1e-12);
    label(b, sizeof b, "ni used = ni(T) model", set, r, wn.at);
    check_abs(b, wn.err, 0.0, 1e-12);
    return 0;
}

static void test_studies(void)
{
    {
        const double T[]  = {200, 250, 300, 350, 400, 425, 450, 475, 500};
        const double Na[] = {1e16, 1e16, 1e16, 1e16, 1e16, 1e16, 1e16, 1e16, 1e16};
        run_set("temperature", T, Na, Na, 9);
    }
    {
        const double T[]  = {300, 300, 300, 300};
        const double N[]  = {1e15, 3e15, 1e16, 1e18};
        run_set("symmetric doping", T, N, N, 4);
    }
    {
        const double T[]  = {300, 300, 300, 300};
        const double Na[] = {1e18, 1e18, 1e18, 1e18};
        const double Nd[] = {1e15, 3e15, 1e16, 1e17};
        run_set("one-sided doping", T, Na, Nd, 4);
    }
}

/* ------------------------------------------------------------------ */
static void test_forward_voltage(void)
{
    printf("\n[forward voltage at 1e-3 A/cm^2, SRH off]\n");
    const double Jref = 1e-3;
    double Vf[3];
    for (int k = 0; k < 3; ++k) {
        Params p; params_default(&p);
        p.srh_on = 0;
        params_set_temperature(&p, 275.0 + 25.0 * k);
        Scaling s; Device d = {0}; NewtonReport nr; GummelReport gr;
        Currents c;
        if (equilibrium_solve(&p, &s, &d, &nr) != 0) {
            check_true("equilibrium", 0); device_free(&d); return;
        }
        Vf[k] = diode_short_base_voltage(&p, &s, Jref);
        if (gummel_ramp(&d, &p, &s, Vf[k], &gr) != 0) {
            check_true("gummel_ramp", 0); device_free(&d); return;
        }
        diode_currents(&d, &p, &s, &c);
        char b[96];
        snprintf(b, sizeof b, "J at formula's V_f (%.5f V), T = %.0f K",
                 Vf[k], p.T);
        check_rel(b, c.J, Jref, 3e-2);
        device_free(&d);
    }
    const double k = K_B / Q_E;
    const double Ea = si_Eg(300.0) - 300.0 * si_dEg_dT(300.0);
    check_rel("dV/dT [V/K] formula vs closed form, 300 K",
              (Vf[2] - Vf[0]) / 50.0, (Vf[1] - Ea) / 300.0 - 4.0 * k, 5e-3);
}

/* ------------------------------------------------------------------ */
static double emax_err(double T, double Na, double Nd, double ppd)
{
    Params p; params_default(&p);
    p.Na = Na; p.Nd = Nd; p.pts_per_LD = ppd;
    params_set_temperature(&p, T);
    Scaling s; Device d = {0}; NewtonReport nr; EqAnalysis A;
    if (equilibrium_solve(&p, &s, &d, &nr) != 0) { device_free(&d); return NAN; }
    analysis_equilibrium(&d, &p, &s, &A);
    device_free(&d);
    return fabs(A.Emax / A.Emax_exact - 1.0);
}

static void test_mesh(void)
{
    printf("\n[mesh refinement at the extreme devices]\n");
    const double a10 = emax_err(500, 1e16, 1e16, 10), a20 = emax_err(500, 1e16, 1e16, 20),
                 a40 = emax_err(500, 1e16, 1e16, 40);
    check_range("order, Emax, 500 K symmetric (ppd 10->20)", log2(a10 / a20), 1.8, 2.2);
    check_range("order, Emax, 500 K symmetric (ppd 20->40)", log2(a20 / a40), 1.8, 2.2);
    const double b10 = emax_err(300, 1e18, 1e15, 10), b20 = emax_err(300, 1e18, 1e15, 20);
    check_range("order, Emax, Na=1e18 Nd=1e15 (ppd 10->20)", log2(b10 / b20), 1.8, 2.2);
}

int main(void)
{
    printf("Stage 3 tests: material model, doping and temperature studies\n");
    test_material();
    test_studies();
    test_forward_voltage();
    test_mesh();
    return tl_summary();
}
