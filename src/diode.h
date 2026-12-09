/* diode.h -- currents, charges and analytic diode formulas under bias. */
#ifndef PN_DIODE_H
#define PN_DIODE_H

#include "device.h"
#include "params.h"
#include "scaling.h"

typedef struct {
    double J;          /* terminal current density, at the p contact [A/cm^2] */
    double Jn_pc;      /* electron part of it, at the p contact      [A/cm^2] */
    double Jp_pc;      /* hole part of it, at the p contact          [A/cm^2] */
    double nonuniform; /* max_faces |J(x) - J| / |J|                 [-]      */
    double Rint;       /* q * integral of R dx                       [A/cm^2] */
} Currents;

/* Face currents Jn + Jp, their spread, and the recombination integral. */
void diode_currents(const Device *d, const Params *par, const Scaling *s,
                    Currents *c);

/* Net space charge (per q) on the p side and the n side [cm^-2].  Same
 * box integration as analysis.c (junction node split in half). */
void diode_charges(const Device *d, const Params *par, const Scaling *s,
                   double *Qp, double *Qn);

/* Total int n dx and int p dx in the device [cm^-2]. */
void diode_carrier_totals(const Device *d, const Scaling *s,
                          double *Ntot, double *Ptot);

/* Depletion width with the 2Vt correction,
 * W = sqrt(2 eps (Vbi - V - 2Vt)/q (1/Na + 1/Nd)). NAN if Vbi - V - 2Vt <= 0. [cm] */
double diode_W_dep(const Params *par, const Scaling *s, double V);

/* Short-base diode (SRH off, low injection) [A/cm^2]:
 *   J = q ni^2 (exp(V/Vt) - 1) [Dn/(Na Wp) + Dp/(Nd Wn)] */
double diode_short_base(const Params *par, const Scaling *s, double V);

/* Forward voltage where the short-base formula gives J (bisection, 0..1.2 V). */
double diode_short_base_voltage(const Params *par, const Scaling *s, double J);

/* Generation current in reverse bias, J = -q ni W / (tau_n + tau_p) [A/cm^2]. */
double diode_generation(const Params *par, const Scaling *s, double V);

#endif /* PN_DIODE_H */
