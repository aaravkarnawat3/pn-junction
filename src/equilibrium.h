/* equilibrium.h -- set up and solve the V = 0 problem. */
#ifndef PN_EQUILIBRIUM_H
#define PN_EQUILIBRIUM_H

#include "device.h"
#include "params.h"
#include "poisson.h"
#include "scaling.h"

/* Build scaling + device, solve nonlinear Poisson with phin = phip = 0.
 * On success returns 0 and the caller owns *d (free with device_free). */
int equilibrium_solve(const Params *par, Scaling *s, Device *d,
                      NewtonReport *rep);

#endif /* PN_EQUILIBRIUM_H */
