/*
 * gummel.c -- Gummel iteration and bias ramping.
 *
 * Ohmic contact boundary conditions with Va on the p contact:
 *   left:  psi = psiL_eq + Va,  phin = Va,  phip_rel = 0
 *   right: psi = psiR_eq,       phin = 0,   phip_rel = -Va
 */
#include "gummel.h"
#include "continuity.h"
#include "poisson.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void gummel_set_bias(Device *d, const Scaling *s, double Va_volts)
{
    const int N = d->N;
    const double Va = Va_volts / s->Vt;

    /* Interior phip is stored relative to Va.  Keep the ABSOLUTE hole
     * quasi-Fermi potential unchanged when Va changes, so the starting
     * guess is the previous solution, not a shifted one. */
    const double shift = Va - d->Va;
    for (int i = 1; i < N - 1; ++i) d->phip[i] -= shift;

    d->Va = Va;
    d->psi[0]      = device_neutral_psi(d->C[0], s->nis) + Va;
    d->psi[N - 1]  = device_neutral_psi(d->C[N - 1], s->nis);
    d->phin[0]     = Va;
    d->phin[N - 1] = 0.0;
    d->phip[0]     = 0.0;
    d->phip[N - 1] = -Va;
    device_update_carriers(d, s);
}

static double max_abs_diff(const double *a, const double *b, int n)
{
    double m = 0.0;
    for (int i = 0; i < n; ++i)
        if (fabs(a[i] - b[i]) > m) m = fabs(a[i] - b[i]);
    return m;
}

int gummel_solve(Device *d, const Params *par, const Scaling *s,
                 double Va_volts, GummelReport *rep)
{
    const int N = d->N;
    const size_t bytes = (size_t)N * sizeof(double);
    double *psi0 = malloc(bytes), *phn0 = malloc(bytes), *php0 = malloc(bytes);
    int status = -1;

    rep->iterations = 0;
    rep->converged = 0;
    rep->last_change = INFINITY;
    if (!psi0 || !phn0 || !php0) {
        fprintf(stderr, "error: out of memory in gummel_solve\n");
        goto done;
    }

    gummel_set_bias(d, s, Va_volts);

    /* Poisson's own verbose output would drown the Gummel log. */
    Params pq = *par;
    pq.verbose = 0;

    for (int it = 1; it <= par->gummel_max_iter; ++it) {
        memcpy(psi0, d->psi, bytes);
        memcpy(phn0, d->phin, bytes);
        memcpy(php0, d->phip, bytes);

        NewtonReport nr;
        if (poisson_solve(d, &pq, s, &nr) != 0) goto done;
        if (continuity_solve_electrons(d, &pq, s) < 0) goto done;
        if (continuity_solve_holes(d, &pq, s) < 0) goto done;

        const double dpsi = max_abs_diff(d->psi, psi0, N);
        const double dphn = max_abs_diff(d->phin, phn0, N);
        const double dphp = max_abs_diff(d->phip, php0, N);
        const double change = fmax(dpsi, fmax(dphn, dphp));

        rep->iterations = it;
        rep->last_change = change;
        if (par->verbose)
            printf("    Gummel %4d  dpsi %.3e  dphin %.3e  dphip %.3e [Vt]\n",
                   it, dpsi, dphn, dphp);
        if (change < par->gummel_tol) {
            rep->converged = 1;
            status = 0;
            goto done;
        }
    }
    fprintf(stderr, "warning: Gummel did not converge at V = %g V "
            "(last change %.3e Vt)\n", Va_volts, rep->last_change);

done:
    free(psi0); free(phn0); free(php0);
    return status;
}

int gummel_ramp(Device *d, const Params *par, const Scaling *s,
                double Va_volts, GummelReport *rep)
{
    const double V0 = d->Va * s->Vt;
    const double span = Va_volts - V0;
    int nsteps = (int)ceil(fabs(span) / par->dV - 1e-9);
    if (nsteps < 1) nsteps = 1;
    for (int k = 1; k <= nsteps; ++k) {
        /* computed from k (not accumulated) so the last step lands exactly
         * on Va_volts */
        const double V = (k == nsteps) ? Va_volts : V0 + span * k / nsteps;
        if (gummel_solve(d, par, s, V, rep) != 0) return -1;
    }
    rep->steps = nsteps;
    return 0;
}
