/* gummel.h -- Gummel iteration (Poisson -> electrons -> holes, repeat). */
#ifndef PN_GUMMEL_H
#define PN_GUMMEL_H

#include "device.h"
#include "params.h"
#include "scaling.h"

typedef struct {
    int    iterations;  /* Gummel (outer) iterations at the final bias   */
    int    converged;   /* 1 if gummel_tol was met                       */
    double last_change; /* max change of psi/phin/phip in last pass [Vt] */
    int    steps;       /* bias steps taken by gummel_ramp               */
} GummelReport;

/* Apply bias Va (VOLTS) to the p contact (n contact grounded): set the
 * Dirichlet values of psi, phin, phip at both contacts. */
void gummel_set_bias(Device *d, const Scaling *s, double Va_volts);

/* Solve at bias Va (volts), starting from the current state of d.
 * Returns 0 on convergence. */
int gummel_solve(Device *d, const Params *par, const Scaling *s,
                 double Va_volts, GummelReport *rep);

/* Move from the device's present bias to Va_volts in steps no larger than
 * par->dV, solving at every step (continuation).  Returns 0 on success. */
int gummel_ramp(Device *d, const Params *par, const Scaling *s,
                double Va_volts, GummelReport *rep);

#endif /* PN_GUMMEL_H */
