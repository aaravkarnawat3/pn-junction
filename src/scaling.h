/*
 * scaling.h -- scaling to dimensionless units.
 * psi/Vt, n/N0 with N0 = max(Na,Nd), x/LD with LD = Debye length of N0.
 * Poisson becomes  psi'' = -(p - n + C)  with no constants left.
 */
#ifndef PN_SCALING_H
#define PN_SCALING_H

#include "params.h"

typedef struct {
    double Vt;   /* thermal voltage kT/q             [V]      */
    double N0;   /* density scale                    [cm^-3]  */
    double LD;   /* length scale (Debye length)      [cm]     */
    double eps;  /* permittivity eps_r * eps0        [F/cm]   */
    double nis;  /* scaled intrinsic density ni/N0   [-]      */
    double E0;   /* field scale Vt/LD                [V/cm]   */
    double mu0;  /* mobility scale max(mu_n, mu_p)   [cm^2/Vs]*/
    double J0;   /* current density scale            [A/cm^2] */
    double R0;   /* recombination rate scale         [cm^-3/s]*/
    double t0;   /* time scale                       [s]      */
} Scaling;

void scaling_init(Scaling *s, const Params *p);

#endif /* PN_SCALING_H */
