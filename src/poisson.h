/*
 * poisson.h -- nonlinear Poisson solved with damped Newton.
 * phin/phip are held fixed, contact values of psi are taken from d->psi.
 */
#ifndef PN_POISSON_H
#define PN_POISSON_H

#include "device.h"
#include "params.h"
#include "scaling.h"

typedef struct {
    int    iterations;   /* Newton iterations taken                    */
    int    converged;    /* 1 if both tolerances were met              */
    double update_norm;  /* max |delta psi| of the last step   [Vt]    */
    double residual_norm;/* max |F_i| / box_i after last step  [N0]    */
} NewtonReport;

/*
 * Run Newton from the current d->psi.  On return d->psi, d->n, d->p hold
 * the solution.  Returns 0 if converged, -1 otherwise.
 */
int poisson_solve(Device *d, const Params *par, const Scaling *s,
                  NewtonReport *rep);

/* Residual F_i / box_i at every node (0 at the contacts).
 * Returns the max over the interior. Used by the tests. */
double poisson_residual(const Device *d, const Scaling *s, double *res);

/* Set psi to the equilibrium contact values and a charge-neutral initial
 * guess in the interior; set Va = phin = phip = 0. */
void poisson_equilibrium_guess(Device *d, const Scaling *s);

#endif /* PN_POISSON_H */
