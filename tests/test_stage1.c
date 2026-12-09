/*
 * test_stage1.c -- tests for the equilibrium solver.
 *
 * Tolerances:
 *  - exact identities (n p = ni^2, charge, Thomas): ~1e-12
 *  - Vbi (asinh vs ln): 1e-9
 *  - discretisation (second order, h = LD/10): 1e-3
 *  - order of accuracy: 2 +- 0.2
 */
#include "analysis.h"
#include "constants.h"
#include "device.h"
#include "equilibrium.h"
#include "params.h"
#include "poisson.h"
#include "scaling.h"
#include "testlib.h"
#include "tridiag.h"

#include <math.h>
#include <stdlib.h>

/* ------------------------------------------------------------------ */
static void test_thomas(void)
{
    printf("\nThomas algorithm\n");

    /* 1. Known solution: build d = A x_true, solve, compare. */
    enum { N = 200 };
    double a[N], b[N], c[N], d[N], x[N], w[N], xt[N];
    unsigned seed = 12345u;
    for (int i = 0; i < N; ++i) {
        seed = seed * 1103515245u + 12345u;               /* simple LCG */
        const double r = (double)(seed >> 8) / (double)(1u << 24); /* [0,1) */
        a[i] = (i > 0)     ? -1.0 + 0.5 * r : 0.0;
        c[i] = (i < N - 1) ? -1.0 - 0.3 * r : 0.0;
        b[i] = fabs(a[i]) + fabs(c[i]) + 0.1 + r;          /* dominant */
        xt[i] = sin(0.1 * i) + 2.0 * r;
    }
    for (int i = 0; i < N; ++i) {
        d[i] = b[i] * xt[i];
        if (i > 0)     d[i] += a[i] * xt[i - 1];
        if (i < N - 1) d[i] += c[i] * xt[i + 1];
    }
    const int rc = thomas_solve(N, a, b, c, d, x, w);
    double emax = 0.0, xmax = 0.0;
    for (int i = 0; i < N; ++i) {
        if (fabs(x[i] - xt[i]) > emax) emax = fabs(x[i] - xt[i]);
        if (fabs(xt[i]) > xmax) xmax = fabs(xt[i]);
    }
    check_true("thomas_solve returns 0 on a dominant system", rc == 0);
    check_abs("max |x - x_true| / max|x_true|", emax / xmax, 0.0, 1e-12);

    /* 2. A zero pivot must be reported, not silently divided by. */
    double a2[2] = {0, 1}, b2[2] = {0, 1}, c2[2] = {1, 0}, d2[2] = {1, 1};
    double x2[2], w2[2];
    check_true("zero pivot is detected (returns -1)",
               thomas_solve(2, a2, b2, c2, d2, x2, w2) == -1);
}

/* ------------------------------------------------------------------ */
static void test_mesh_and_doping(void)
{
    printf("\nMesh and doping\n");
    Params par; params_default(&par);
    Scaling s; scaling_init(&s, &par);
    Device d = {0};
    if (device_build(&d, &par, &s) != 0) { check_true("device_build", 0); return; }

    double hmax = 0.0;
    for (int i = 0; i < d.N - 1; ++i) if (d.h[i] > hmax) hmax = d.h[i];
    check_range("h_max / LD  (must be <= 1/ppd = 0.1)", hmax, 0.0, 0.1);
    check_rel("junction node position [um]",
              d.x[d.j] * s.LD / CM_PER_UM, par.Lp / CM_PER_UM, 1e-12);
    check_rel("device length [um]", d.x[d.N - 1] * s.LD / CM_PER_UM,
              (par.Lp + par.Ln) / CM_PER_UM, 1e-12);

    /* Box integration of the doping must reproduce the exact total
     * dopant charge  Nd*Ln - Na*Lp  (here 0 by symmetry, so use the
     * acceptor and donor totals separately via an asymmetric device). */
    device_free(&d);
    par.Na = 3e16; par.Nd = 1e16; par.Lp = 1.3 * CM_PER_UM;
    scaling_init(&s, &par);
    if (device_build(&d, &par, &s) != 0) { check_true("device_build", 0); return; }
    double sum = 0.0;
    for (int i = 0; i < d.N; ++i) sum += device_box(&d, i) * d.C[i];
    const double exact = (par.Nd * par.Ln - par.Na * par.Lp) / (s.N0 * s.LD);
    check_rel("box-integrated doping = Nd*Ln - Na*Lp", sum, exact, 1e-12);
    device_free(&d);
}

/* ------------------------------------------------------------------ */
static void test_equilibrium_default(void)
{
    printf("\nEquilibrium, default device (Na = Nd = 1e16, 2 um + 2 um)\n");
    Params par; params_default(&par);
    Scaling s; Device d = {0}; NewtonReport rep; EqAnalysis A;
    const int rc = equilibrium_solve(&par, &s, &d, &rep);
    check_true("Newton converged", rc == 0 && rep.converged);
    if (rc != 0) { device_free(&d); return; }
    printf("        (%d Newton iterations)\n", rep.iterations);

    /* Independent recomputation of the residual from the final psi. */
    double *res = malloc((size_t)d.N * sizeof(double));
    const double rmax = poisson_residual(&d, &s, res);
    free(res);
    check_abs("recomputed max |residual| [N0]", rmax, 0.0, par.newton_tol_res);

    analysis_equilibrium(&d, &par, &s, &A);

    check_rel("Vbi = Vt ln(NaNd/ni^2)", A.Vbi, A.Vbi_an, 1e-9);
    check_abs("max |np/ni^2 - 1|", A.np_err, 0.0, 1e-12);
    check_abs("charge balance |Qn+Qp|/Qn", fabs(A.Qn + A.Qp) / A.Qn, 0.0, 1e-9);
    check_abs("|E| at contacts / Emax",
              fmax(fabs(A.E_left), fabs(A.E_right)) / A.Emax, 0.0, 1e-9);

    /* Neutral region far from the junction: n = Nd, p = ni^2/Nd. */
    {
        const int i = d.N - 1 - (d.N - 1 - d.j) / 4;   /* 1.5 um into n */
        check_rel("n in neutral n region = Nd", d.n[i] * s.N0, par.Nd, 1e-9);
        check_rel("p in neutral n region = ni^2/Nd", d.p[i] * s.N0,
                  par.ni * par.ni / par.Nd, 1e-9);
    }

    check_abs("psi(xj) vs exact [V] (0 by symmetry)", A.psij, A.psij_exact,
              1e-3 * s.Vt);
    check_rel("Emax vs exact first integral", A.Emax, A.Emax_exact, 1e-3);
    check_rel("W vs exact first integral [um]", A.W / CM_PER_UM,
              A.W_exact / CM_PER_UM, 1e-3);
    /* For a symmetric junction with Vp = Vn = 13.8 Vt the corrected
     * depletion formula differs from the exact one by O(exp(-13.8)) only,
     * so the same 0.1 % discretisation target applies. */
    check_range("Vp/Vt and Vn/Vt >> 1 (min of the two)",
                fmin(A.Vp_over_Vt, A.Vn_over_Vt), 5.0, 1e9);
    check_rel("W vs depl. approx. with Vbi - 2Vt [um]", A.W / CM_PER_UM,
              A.W_corr / CM_PER_UM, 1e-3);
    check_rel("Emax vs depletion approx. with Vbi - 2Vt", A.Emax, A.Emax_corr,
              1e-3);
    /* The UNcorrected formula must be off by the predicted physical amount
     * 1 - sqrt(1 - 2Vt/Vbi) (~3.7 %), to within the same 0.1 %. */
    check_abs("W/W_dep - 1 vs predicted -(1-sqrt(1-2Vt/Vbi))",
              A.W / A.W_dep - 1.0,
              -(1.0 - sqrt(1.0 - 2.0 * s.Vt / A.Vbi_an)), 1e-3);
    device_free(&d);
}

/* ------------------------------------------------------------------ */
static void test_equilibrium_one_sided(void)
{
    printf("\nEquilibrium, one-sided junction (Na = 1e17, Nd = 1e15)\n");
    Params par; params_default(&par);
    par.Na = 1e17; par.Nd = 1e15;
    Scaling s; Device d = {0}; NewtonReport rep; EqAnalysis A;
    const int rc = equilibrium_solve(&par, &s, &d, &rep);
    check_true("Newton converged", rc == 0 && rep.converged);
    if (rc != 0) { device_free(&d); return; }
    printf("        (%d Newton iterations)\n", rep.iterations);
    analysis_equilibrium(&d, &par, &s, &A);

    check_rel("Vbi = Vt ln(NaNd/ni^2)", A.Vbi, A.Vbi_an, 1e-9);
    check_abs("psi(xj) vs exact [V]", A.psij, A.psij_exact, 1e-3 * s.Vt);
    check_rel("Emax vs exact first integral", A.Emax, A.Emax_exact, 1e-3);
    /* Not a pass/fail on the depletion formula: its assumption Vp >> Vt
     * is violated here (Vp ~ 1.25 Vt).  We only record the numbers. */
    printf("        info: Vp = %.2f Vt, Vn = %.2f Vt; W = %.4f um, "
           "depletion formula (Vbi-2Vt) = %.4f um  -> formula not valid\n",
           A.Vp_over_Vt, A.Vn_over_Vt, A.W / CM_PER_UM, A.W_corr / CM_PER_UM);
    device_free(&d);
}

/* ------------------------------------------------------------------ */
static void refinement_case(const char *label, double Na, double Nd)
{
    printf("\nMesh refinement, %s\n", label);
    const double ppd[] = {5.0, 10.0, 20.0, 40.0};
    double Em[4], W[4], Eex = NAN;
    for (int k = 0; k < 4; ++k) {
        Params par; params_default(&par);
        par.Na = Na; par.Nd = Nd; par.pts_per_LD = ppd[k];
        Scaling s; Device d = {0}; NewtonReport rep; EqAnalysis A;
        if (equilibrium_solve(&par, &s, &d, &rep) != 0) {
            check_true("solve", 0); device_free(&d); return;
        }
        analysis_equilibrium(&d, &par, &s, &A);
        Em[k] = A.Emax; W[k] = A.W; Eex = A.Emax_exact;
        device_free(&d);
    }
    const double e5 = fabs(Em[0] - Eex), e10 = fabs(Em[1] - Eex),
                 e20 = fabs(Em[2] - Eex);
    check_range("observed order, Emax error (ppd 5 -> 10)", log2(e5 / e10),
                1.8, 2.2);
    check_range("observed order, Emax error (ppd 10 -> 20)", log2(e10 / e20),
                1.8, 2.2);
    check_rel("W [um] at ppd=10 vs ppd=40", W[1] / CM_PER_UM,
              W[3] / CM_PER_UM, 1e-3);
    check_rel("Emax at ppd=10 vs ppd=40", Em[1], Em[3], 1e-3);
}

int main(void)
{
    printf("Stage 1 tests: equilibrium PN junction\n");
    test_thomas();
    test_mesh_and_doping();
    test_equilibrium_default();
    test_equilibrium_one_sided();
    refinement_case("default device", 1e16, 1e16);
    refinement_case("one-sided device", 1e17, 1e15);
    return tl_summary();
}
