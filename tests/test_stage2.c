/*
 * test_stage2.c -- tests for the Gummel / drift-diffusion solver.
 *
 * Tolerances:
 *  - Bernoulli: 1e-14
 *  - V = 0 through Gummel vs Stage 1: 1e-9 Vt
 *  - current uniformity, bias step independence: 1e-8
 *  - short-base diode (SRH off): 3%, set before running it
 *  - mesh order 2 +- 0.2 on ppd 10..80 (ppd 5 doesn't resolve the SRH
 *    peak with SRH on, order came out 2.55)
 *  - C-V vs eps/W: 1e-3
 *  - SG on a coarse mesh (h = LD/2): 1%. Central differences fail this.
 *  - reverse current with SRH on should be > 99% generation
 */
#include "constants.h"
#include "continuity.h"
#include "device.h"
#include "diode.h"
#include "equilibrium.h"
#include "gummel.h"
#include "params.h"
#include "scaling.h"
#include "sweep.h"
#include "testlib.h"

#include <math.h>
#include <stdlib.h>

/* Solve at bias V from equilibrium; fills c.  Returns 0 on success. */
static int solve_at(const Params *par, double V, Currents *c,
                    Scaling *s_out, Device *d_out)
{
    Scaling s; Device d = {0}; NewtonReport nr; GummelReport gr;
    if (equilibrium_solve(par, &s, &d, &nr) != 0) { device_free(&d); return -1; }
    if (gummel_ramp(&d, par, &s, V, &gr) != 0) { device_free(&d); return -1; }
    diode_currents(&d, par, &s, c);
    if (s_out) *s_out = s;
    if (d_out) *d_out = d; else device_free(&d);
    return 0;
}

/* ------------------------------------------------------------------ */
static void test_bernoulli(void)
{
    printf("\nBernoulli function B(x) = x/(e^x - 1)\n");
    check_rel("B(0) = 1", bernoulli(0.0), 1.0, 1e-15);
    /* B(-x) = B(x) + x exactly; test across the small-x switch-over and
     * for large |x| where expm1 saturates. */
    const double xs[] = {1e-12, 1e-9, 1e-5, 0.3, 2.0, 15.0, 80.0, 700.0};
    double worst = 0.0;
    for (int k = 0; k < 8; ++k) {
        const double x = xs[k];
        const double e = fabs(bernoulli(-x) - (bernoulli(x) + x))
                       / fabs(bernoulli(-x));
        if (e > worst) worst = e;
    }
    check_abs("max rel. error of B(-x) - B(x) - x", worst, 0.0, 1e-14);
    /* Continuity across the 1e-10 switch: series vs quotient. */
    check_rel("B(1e-10 - tiny) vs B(1e-10 + tiny)",
              bernoulli(0.999999e-10), bernoulli(1.000001e-10), 1e-14);
    check_abs("B(800) = 0 (no overflow)", bernoulli(800.0), 0.0, 1e-300);
    check_rel("B(-800) = 800", bernoulli(-800.0), 800.0, 1e-14);
}

/* ------------------------------------------------------------------ */
static void test_equilibrium_consistency(void)
{
    printf("\nGummel at V = 0 reproduces Stage 1\n");
    Params par; params_default(&par);
    Scaling s; Device d0 = {0}, d1 = {0}; NewtonReport nr; Currents c;
    if (equilibrium_solve(&par, &s, &d0, &nr) != 0) { check_true("eq", 0); return; }
    if (solve_at(&par, 0.0, &c, &s, &d1) != 0) { check_true("gummel", 0); return; }
    double dmax = 0.0;
    for (int i = 0; i < d0.N; ++i)
        if (fabs(d0.psi[i] - d1.psi[i]) > dmax) dmax = fabs(d0.psi[i] - d1.psi[i]);
    check_abs("max |psi_gummel - psi_stage1| [Vt]", dmax, 0.0, 1e-9);
    /* The only scale for "zero current" is the saturation current. */
    const double Js = fabs(diode_short_base(&par, &s, -1.0));
    check_abs("|J(V=0)| / J_s", fabs(c.J) / Js, 0.0, 1e-8);
    device_free(&d0); device_free(&d1);
}

/* ------------------------------------------------------------------ */
static void test_current_continuity(void)
{
    printf("\nTotal current constant across the device\n");
    const double Vs[] = {-2.0, -0.5, 0.2, 0.5, 0.65};
    for (int srh = 0; srh <= 1; ++srh) {
        for (int k = 0; k < 5; ++k) {
            Params par; params_default(&par);
            par.srh_on = srh;
            Currents c;
            char name[96];
            snprintf(name, sizeof name, "max|J(x)-J|/|J|, SRH %s, V = %+.2f V",
                     srh ? "on " : "off", Vs[k]);
            if (solve_at(&par, Vs[k], &c, NULL, NULL) != 0) {
                check_true(name, 0); continue;
            }
            check_abs(name, c.nonuniform, 0.0, 1e-8);
        }
    }
    {
        Params par; params_default(&par); par.srh_on = 0;
        Currents c;
        solve_at(&par, 0.3, &c, NULL, NULL);
        check_true("SRH off: integral of R is exactly 0", c.Rint == 0.0);
    }
}

/* ------------------------------------------------------------------ */
static void test_short_base(void)
{
    printf("\nShort-base diode equation, SRH off\n");
    Params par; params_default(&par);
    par.srh_on = 0; par.Vmin = -2.0; par.Vmax = 0.5;
    IVPoint *P; int n;
    if (sweep_iv(&par, &P, &n) != 0) { check_true("sweep_iv", 0); return; }
    double worst = 0.0, Vworst = 0.0, worst_nu = 0.0;
    int used = 0;
    for (int k = 0; k < n; ++k) {
        if (fabs(P[k].V) < 0.05) continue;   /* J -> 0: ratio meaningless */
        const double e = fabs(P[k].J / P[k].J_sb - 1.0);
        if (e > worst) { worst = e; Vworst = P[k].V; }
        if (P[k].nonuniform > worst_nu) worst_nu = P[k].nonuniform;
        ++used;
    }
    printf("        (%d bias points in [-2, -0.05] U [0.05, 0.5] V; worst at "
           "V = %+.2f V)\n", used, Vworst);
    check_abs("max |J/J_shortbase - 1|  (low injection)", worst, 0.0, 0.03);
    check_abs("max current non-uniformity over the sweep", worst_nu, 0.0, 1e-8);
    free(P);
}

/* ------------------------------------------------------------------ */
static void test_mesh_refinement_current(int srh)
{
    printf("\nMesh refinement of J at V = 0.3 V, SRH %s\n", srh ? "on" : "off");
    const double ppd[] = {10.0, 20.0, 40.0, 80.0};
    double J[4], Jsb = NAN;
    for (int k = 0; k < 4; ++k) {
        Params par; params_default(&par);
        par.srh_on = srh; par.pts_per_LD = ppd[k];
        Currents c; Scaling s;
        if (solve_at(&par, 0.3, &c, &s, NULL) != 0) { check_true("solve", 0); return; }
        J[k] = c.J;
        Jsb = diode_short_base(&par, &s, 0.3);
    }
    check_range("observed order (ppd 10,20,40)",
                log2(fabs(J[0] - J[1]) / fabs(J[1] - J[2])), 1.8, 2.2);
    check_range("observed order (ppd 20,40,80)",
                log2(fabs(J[1] - J[2]) / fabs(J[2] - J[3])), 1.8, 2.2);
    check_rel("J at ppd=10 vs ppd=80", J[0], J[3], 1e-3);
    if (!srh) {
        /* Richardson extrapolation removes the O(h^2) mesh error and leaves
         * the difference between the model and the formula itself. */
        const double Jx = J[3] + (J[3] - J[2]) / 3.0;
        printf("        info: Richardson-extrapolated J vs short-base: "
               "%.2e (model vs formula, no mesh error)\n", Jx / Jsb - 1.0);
    }
}

/* ------------------------------------------------------------------ */
static void test_step_independence(void)
{
    printf("\nResult independent of the bias step\n");
    Params a; params_default(&a); a.dV = 0.01;
    Params b; params_default(&b); b.dV = 0.1;
    Currents ca, cb;
    if (solve_at(&a, 0.4, &ca, NULL, NULL) != 0 ||
        solve_at(&b, 0.4, &cb, NULL, NULL) != 0) {
        check_true("solve", 0); return;
    }
    check_rel("J(0.4 V): dV = 0.01 V vs dV = 0.1 V", ca.J, cb.J, 1e-8);
}

/* ------------------------------------------------------------------ */
static void test_sg_coarse_mesh(void)
{
    printf("\nScharfetter-Gummel robustness on a coarse mesh (V = -5 V)\n");
    Params fine;   params_default(&fine);   fine.srh_on = 0;
    Params coarse = fine; coarse.pts_per_LD = 2.0;      /* h = LD/2 */
    Currents cf, cc;
    if (solve_at(&fine, -5.0, &cf, NULL, NULL) != 0) { check_true("fine", 0); return; }
    const int rc = solve_at(&coarse, -5.0, &cc, NULL, NULL);
    check_true("converges at h = LD/2, V = -5 V", rc == 0);
    if (rc == 0) check_rel("J(h = LD/2) vs J(h = LD/10)", cc.J, cf.J, 1e-2);
}

/* ------------------------------------------------------------------ */
static void test_generation(void)
{
    printf("\nSRH on, reverse bias: generation-dominated current\n");
    Params par; params_default(&par); par.srh_on = 1;
    Currents c; Scaling s;
    if (solve_at(&par, -2.0, &c, &s, NULL) != 0) { check_true("solve", 0); return; }
    check_range("q*int(R dx) / J at -2 V", c.Rint / c.J, 0.99, 1.0 + 1e-8);
    printf("        info: J = %.4e A/cm^2; textbook -q ni W/(tau_n+tau_p) = "
           "%.4e (assumes the WHOLE of W generates; see README)\n",
           c.J, diode_generation(&par, &s, -2.0));
}

/* ------------------------------------------------------------------ */
static void test_cv(void)
{
    printf("\nC-V against eps/W\n");
    Params par; params_default(&par); par.Vmin = -5.0; par.Vmax = 0.0;
    Scaling s; scaling_init(&s, &par);
    CVPoint *P; int n;
    if (sweep_cv(&par, 0.5, &P, &n) != 0) { check_true("sweep_cv", 0); return; }
    double wd = 0.0, ww = 0.0;
    for (int k = 0; k < n; ++k) {
        const double e1 = fabs(P[k].C * P[k].W_dep / s.eps - 1.0);
        const double e2 = fabs(P[k].C * P[k].W_num / s.eps - 1.0);
        if (e1 > wd) wd = e1;
        if (e2 > ww) ww = e2;
    }
    printf("        (%d bias points from 0 to -5 V)\n", n);
    check_abs("max |C / (eps/W_dep(V)) - 1|", wd, 0.0, 1e-3);
    check_abs("max |C / (eps/W_num(V)) - 1|", ww, 0.0, 1e-3);
    free(P);

    /* Mesh independence of C at -1 V. */
    double C[2];
    const double ppd[2] = {10.0, 40.0};
    for (int k = 0; k < 2; ++k) {
        Params q = par; q.pts_per_LD = ppd[k]; q.Vmin = -1.0; q.Vmax = -1.0;
        CVPoint *Q; int m;
        if (sweep_cv(&q, 1.0, &Q, &m) != 0) { check_true("sweep_cv", 0); return; }
        C[k] = Q[0].C;
        free(Q);
    }
    check_rel("C(-1 V) at ppd=10 vs ppd=40", C[0], C[1], 1e-3);
}

int main(void)
{
    printf("Stage 2 tests: drift-diffusion, I-V, C-V\n");
    test_bernoulli();
    test_equilibrium_consistency();
    test_current_continuity();
    test_short_base();
    test_mesh_refinement_current(0);
    test_mesh_refinement_current(1);
    test_step_independence();
    test_sg_coarse_mesh();
    test_generation();
    test_cv();
    return tl_summary();
}
