/*
 * continuity.h -- electron/hole continuity equations, Scharfetter-Gummel
 * fluxes, solved for phin and phip with Newton.
 */
#ifndef PN_CONTINUITY_H
#define PN_CONTINUITY_H

#include "device.h"
#include "params.h"
#include "scaling.h"

/* Bernoulli function B(x) = x / (exp(x) - 1), with B(0) = 1. */
double bernoulli(double x);

/* SRH net recombination at node i (scaled).  Traps at the intrinsic level,
 * so n1 = p1 = ni:   R = (n p - ni^2) / (tau_p (n + ni) + tau_n (p + ni)).
 * Returns 0 when SRH is off. */
double srh_rate(const Device *d, const Params *par, const Scaling *s, int i);

/* SG current densities (scaled) on the N-1 faces between nodes:
 * Jn[i], Jp[i] flow from node i to node i+1 (positive = +x direction). */
void continuity_face_currents(const Device *d, const Params *par,
                              const Scaling *s, double *Jn, double *Jp);

/* Solve the electron (resp. hole) equation for phin (resp. phip) with psi
 * and the other carrier fixed; contact values are taken from d.  Updates
 * d->phin / d->n (resp. d->phip / d->p).  Returns the number of Newton
 * iterations, or -1 on failure. */
int continuity_solve_electrons(Device *d, const Params *par, const Scaling *s);
int continuity_solve_holes(Device *d, const Params *par, const Scaling *s);

#endif /* PN_CONTINUITY_H */
