/*
 * continuity.c -- Scharfetter-Gummel discretisation + Newton for phin, phip.
 *
 * SG flux between node i and i+1 (D = psi_{i+1} - psi_i):
 *   Jn = (mu_n/h) [n_{i+1} B(D) - n_i B(-D)],   B(x) = x/(e^x - 1)
 * Written with the quasi-Fermi potentials this is
 *   Jn =  (mu_n/h) B(-D) n_i expm1(phin_i - phin_{i+1})
 *   Jp = -(mu_p/h) B(D)  p_i expm1(phip_{i+1} - phip_i)
 * Same thing, but no cancellation in the majority region (the n/p form
 * loses more than the whole reverse current to rounding).
 *
 * Box method: F_i = J_{i+1/2} - J_{i-1/2} -+ box_i R_i = 0, solved by Newton
 * with a tridiagonal Jacobian.
 */
#include "continuity.h"
#include "tridiag.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

double bernoulli(double x)
{
    /* For |x| < 1e-10 the quotient x/expm1(x) is 0/0-like; the Taylor
     * series 1 - x/2 + x^2/12 is exact to double precision there. */
    if (fabs(x) < 1.0e-10) return 1.0 - 0.5 * x;
    /* expm1 is accurate for small x; for x > ~709 it overflows to +inf and
     * the quotient is correctly 0; for x << 0 it tends to -1 and B -> -x. */
    return x / expm1(x);
}

/* SRH denominator and its pieces, scaled.  tau~ = tau / t0. */
static void srh_parts(const Device *d, const Params *par, const Scaling *s,
                      int i, double *R, double *dRdn, double *dRdp)
{
    if (!par->srh_on) { *R = 0.0; *dRdn = 0.0; *dRdp = 0.0; return; }
    const double tn = par->tau_n / s->t0, tp = par->tau_p / s->t0;
    const double n = d->n[i], p = d->p[i], ni = s->nis;
    const double num = n * p - ni * ni;
    const double den = tp * (n + ni) + tn * (p + ni);
    *R    = num / den;
    *dRdn = (p * den - num * tp) / (den * den);
    *dRdp = (n * den - num * tn) / (den * den);
}

double srh_rate(const Device *d, const Params *par, const Scaling *s, int i)
{
    double R, a, b;
    srh_parts(d, par, s, i, &R, &a, &b);
    return R;
}

void continuity_face_currents(const Device *d, const Params *par,
                              const Scaling *s, double *Jn, double *Jp)
{
    const double mun = par->mu_n / s->mu0, mup = par->mu_p / s->mu0;
    for (int i = 0; i < d->N - 1; ++i) {
        const double D = d->psi[i + 1] - d->psi[i];
        const double h = d->h[i];
        Jn[i] = mun / h * bernoulli(-D) * d->n[i]
              * expm1(d->phin[i] - d->phin[i + 1]);
        Jp[i] = -mup / h * bernoulli(D) * d->p[i]
              * expm1(d->phip[i + 1] - d->phip[i]);
    }
}

/* Newton solve for one carrier. sgn = +1 electrons, -1 holes.
 * phi is d->phin or d->phip, c is d->n or d->p. */
static int solve_carrier(Device *d, const Params *par, const Scaling *s,
                         int sgn, double *phi, double *c, double mu)
{
    const int N = d->N;
    double *A  = malloc((size_t)N * sizeof(double));
    double *Bd = malloc((size_t)N * sizeof(double));
    double *Cu = malloc((size_t)N * sizeof(double));
    double *F  = malloc((size_t)N * sizeof(double));
    double *dx = malloc((size_t)N * sizeof(double));
    double *wk = malloc((size_t)N * sizeof(double));
    int result = -1;
    if (!A || !Bd || !Cu || !F || !dx || !wk) {
        fprintf(stderr, "error: out of memory in continuity solve\n");
        goto done;
    }

    for (int it = 1; it <= par->newton_max_iter; ++it) {
        device_update_carriers(d, s);

        /* Dirichlet rows at the contacts: no change. */
        A[0] = 0.0; Bd[0] = 1.0; Cu[0] = 0.0; F[0] = 0.0;
        A[N-1] = 0.0; Bd[N-1] = 1.0; Cu[N-1] = 0.0; F[N-1] = 0.0;
        for (int i = 1; i < N - 1; ++i) { A[i] = 0.0; Bd[i] = 0.0; Cu[i] = 0.0; F[i] = 0.0; }

        /* Loop over faces: each face flux enters two node equations. */
        for (int k = 0; k < N - 1; ++k) {
            const double D = sgn * (d->psi[k + 1] - d->psi[k]);
            const double g = mu / d->h[k];
            const double a = g * bernoulli(-D) * c[k];       /*  dJ/dphi_k   */
            const double b = g * bernoulli(D) * c[k + 1];    /* -dJ/dphi_k+1 */
            const double J = sgn * g * bernoulli(-D) * c[k]
                           * expm1(sgn * (phi[k] - phi[k + 1]));
            /* node k (face is on its right):   +J */
            if (k > 0)     { F[k] += J;     Bd[k] += a;     Cu[k] -= b; }
            /* node k+1 (face is on its left):  -J */
            if (k + 1 < N - 1) { F[k + 1] -= J; A[k + 1] -= a; Bd[k + 1] += b; }
        }
        /* Recombination:  electrons F -= box R,  holes F += box R. */
        for (int i = 1; i < N - 1; ++i) {
            double R, dRdn, dRdp;
            srh_parts(d, par, s, i, &R, &dRdn, &dRdp);
            const double box = device_box(d, i);
            if (sgn > 0) {                   /* dn/dphin = -n  */
                F[i]  -= box * R;
                Bd[i] += box * dRdn * d->n[i];
            } else {                         /* dp/dphip = +p  */
                F[i]  += box * R;
                Bd[i] += box * dRdp * d->p[i];
            }
        }
        for (int i = 0; i < N; ++i) F[i] = -F[i];   /* J d = -F */

        if (thomas_solve(N, A, Bd, Cu, F, dx, wk) != 0) {
            fprintf(stderr, "error: singular continuity matrix\n");
            goto done;
        }
        double dmax = 0.0;
        for (int i = 0; i < N; ++i)
            if (fabs(dx[i]) > dmax) dmax = fabs(dx[i]);
        if (!isfinite(dmax)) {
            fprintf(stderr, "error: non-finite continuity update\n");
            goto done;
        }
        const double damp = (dmax > par->newton_max_step)
                          ? par->newton_max_step / dmax : 1.0;
        for (int i = 0; i < N; ++i) phi[i] += damp * dx[i];

        if (damp == 1.0 && dmax < par->newton_tol_update) {
            device_update_carriers(d, s);
            result = it;
            goto done;
        }
    }
    fprintf(stderr, "warning: %s continuity Newton did not converge\n",
            sgn > 0 ? "electron" : "hole");

done:
    free(A); free(Bd); free(Cu); free(F); free(dx); free(wk);
    return result;
}

int continuity_solve_electrons(Device *d, const Params *par, const Scaling *s)
{
    return solve_carrier(d, par, s, +1, d->phin, d->n, par->mu_n / s->mu0);
}

int continuity_solve_holes(Device *d, const Params *par, const Scaling *s)
{
    return solve_carrier(d, par, s, -1, d->phip, d->p, par->mu_p / s->mu0);
}
