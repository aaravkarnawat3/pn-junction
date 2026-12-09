/*
 * poisson.c -- box method discretisation of Poisson + Newton.
 *
 *   F_i = (psi_{i+1} - psi_i)/h_i - (psi_i - psi_{i-1})/h_{i-1}
 *         + box_i (p_i - n_i + C_i) = 0
 *
 * Jacobian is tridiagonal and diagonally dominant (the n + p term), so
 * Thomas works without pivoting. Steps larger than newton_max_step are
 * scaled down (damping). Stop when both the update and the residual
 * (F_i / box_i) are below their tolerances.
 */
#include "poisson.h"
#include "tridiag.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

void poisson_equilibrium_guess(Device *d, const Scaling *s)
{
    d->Va = 0.0;
    for (int i = 0; i < d->N; ++i) {
        d->phin[i] = 0.0;
        d->phip[i] = 0.0;
        /* Local charge neutrality: correct far from the junction, and
         * at the contacts it IS the boundary condition. */
        d->psi[i] = device_neutral_psi(d->C[i], s->nis);
    }
    /* The contacts must use the pure doping of their region, which they
     * do (C[0] = -Na/N0, C[N-1] = Nd/N0); only the junction node's C is
     * averaged. */
    device_update_carriers(d, s);
}

double poisson_residual(const Device *d, const Scaling *s, double *res)
{
    (void)s;
    double rmax = 0.0;
    res[0] = 0.0;
    res[d->N - 1] = 0.0;
    for (int i = 1; i < d->N - 1; ++i) {
        const double hl = d->h[i - 1], hr = d->h[i];
        const double box = 0.5 * (hl + hr);
        const double F = (d->psi[i + 1] - d->psi[i]) / hr
                       - (d->psi[i] - d->psi[i - 1]) / hl
                       + box * (d->p[i] - d->n[i] + d->C[i]);
        res[i] = F / box;
        if (fabs(res[i]) > rmax) rmax = fabs(res[i]);
    }
    return rmax;
}

int poisson_solve(Device *d, const Params *par, const Scaling *s,
                  NewtonReport *rep)
{
    const int N = d->N;
    double *a  = malloc((size_t)N * sizeof(double));
    double *b  = malloc((size_t)N * sizeof(double));
    double *c  = malloc((size_t)N * sizeof(double));
    double *f  = malloc((size_t)N * sizeof(double));
    double *dx = malloc((size_t)N * sizeof(double));
    double *wk = malloc((size_t)N * sizeof(double));
    int status = -1;

    rep->iterations = 0;
    rep->converged = 0;
    rep->update_norm = INFINITY;
    rep->residual_norm = INFINITY;

    if (!a || !b || !c || !f || !dx || !wk) {
        fprintf(stderr, "error: out of memory in poisson_solve\n");
        goto done;
    }

    device_update_carriers(d, s);

    if (par->verbose)
        printf("  Newton  iter   max|dpsi| [Vt]   max|res| [N0]   damping\n");

    for (int it = 1; it <= par->newton_max_iter; ++it) {
        /* Dirichlet rows: delta = 0 at the contacts. */
        a[0] = 0.0; b[0] = 1.0; c[0] = 0.0; f[0] = 0.0;
        a[N-1] = 0.0; b[N-1] = 1.0; c[N-1] = 0.0; f[N-1] = 0.0;

        for (int i = 1; i < N - 1; ++i) {
            const double hl = d->h[i - 1], hr = d->h[i];
            const double box = 0.5 * (hl + hr);
            const double F = (d->psi[i + 1] - d->psi[i]) / hr
                           - (d->psi[i] - d->psi[i - 1]) / hl
                           + box * (d->p[i] - d->n[i] + d->C[i]);
            a[i] = 1.0 / hl;
            c[i] = 1.0 / hr;
            b[i] = -1.0 / hl - 1.0 / hr - box * (d->n[i] + d->p[i]);
            f[i] = -F;               /* right-hand side of J delta = -F */
        }

        if (thomas_solve(N, a, b, c, f, dx, wk) != 0) {
            fprintf(stderr, "error: singular Newton matrix at iter %d\n", it);
            goto done;
        }

        double dmax = 0.0;
        for (int i = 0; i < N; ++i)
            if (fabs(dx[i]) > dmax) dmax = fabs(dx[i]);

        double damp = 1.0;
        if (dmax > par->newton_max_step) damp = par->newton_max_step / dmax;

        for (int i = 0; i < N; ++i) d->psi[i] += damp * dx[i];
        device_update_carriers(d, s);

        /* Residual of the UPDATED potential (f is reused as scratch). */
        const double rmax = poisson_residual(d, s, f);

        rep->iterations = it;
        rep->update_norm = damp * dmax;
        rep->residual_norm = rmax;

        if (par->verbose)
            printf("          %4d   %13.6e   %13.6e   %7.4f\n",
                   it, damp * dmax, rmax, damp);

        if (!isfinite(rmax)) {
            fprintf(stderr, "error: Newton produced non-finite values\n");
            goto done;
        }
        if (damp == 1.0 && dmax < par->newton_tol_update &&
            rmax < par->newton_tol_res) {
            rep->converged = 1;
            status = 0;
            goto done;
        }
    }
    fprintf(stderr, "warning: Newton did not converge in %d iterations "
            "(|dpsi| = %.3e, |res| = %.3e)\n", par->newton_max_iter,
            rep->update_norm, rep->residual_norm);

done:
    free(a); free(b); free(c); free(f); free(dx); free(wk);
    return status;
}
