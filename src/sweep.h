/* sweep.h -- I-V and C-V sweeps. */
#ifndef PN_SWEEP_H
#define PN_SWEEP_H

#include "params.h"

typedef struct {
    double V;          /* applied bias                               [V]      */
    double J;          /* terminal current density                   [A/cm^2] */
    double Jn, Jp;     /* electron / hole parts at the p contact     [A/cm^2] */
    double nonuniform; /* max |J(x) - J| / |J|                       [-]      */
    double Rint;       /* q * integral R dx                          [A/cm^2] */
    double J_sb;       /* short-base formula (SRH-off reference)     [A/cm^2] */
    double injection;  /* (ni^2/Nmin) e^(V/Vt) / Nmin: low injection << 1    */
    int    gummel_iters;
} IVPoint;

typedef struct {
    double V;          /* reverse (or zero) bias                     [V]      */
    double Qn;         /* net charge on the n side, q * Qn           [C/cm^2] */
    double C;          /* terminal C = q d(int n dx)/dV              [F/cm^2] */
    double C_p;        /* same from holes, q d(int p dx)/dV (check)  [F/cm^2] */
    double C_dep;      /* -q dQn/dV, Stage 2 definition              [F/cm^2] */
    double W_num;      /* charge-equivalent width from simulation    [cm]     */
    double W_dep;      /* depletion approx. with Vbi - V - 2Vt       [cm]     */
} CVPoint;

/* Sweep from Vmin to Vmax in steps of par->dV (ramping from equilibrium
 * to Vmin first).  *pts is malloc'ed; caller frees.  Returns 0 on success. */
int sweep_iv(const Params *par, IVPoint **pts, int *npts);

/* Sweep from Vmax (normally 0) down to Vmin in steps of `spacing` volts;
 * at each point C = -q [Qn(V+dV_cv) - Qn(V-dV_cv)] / (2 dV_cv). */
int sweep_cv(const Params *par, double spacing, CVPoint **pts, int *npts);

#endif /* PN_SWEEP_H */
