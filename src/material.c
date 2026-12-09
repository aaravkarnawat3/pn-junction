/* material.c -- silicon Eg(T) and ni(T), see material.h. */
#include "material.h"
#include "constants.h"

#include <math.h>

double si_Eg(double T)
{
    return SI_EG0 - SI_ALPHA * T * T / (T + SI_BETA);
}

double si_dEg_dT(double T)
{
    /* d/dT [T^2/(T+b)] = T (T + 2b) / (T + b)^2 */
    return -SI_ALPHA * T * (T + 2.0 * SI_BETA) / ((T + SI_BETA) * (T + SI_BETA));
}

double si_ni(double T, double ni300)
{
    const double k_eV = K_B / Q_E;                 /* Boltzmann in eV/K */
    const double e300 = si_Eg(300.0) / (2.0 * k_eV * 300.0);
    const double eT   = si_Eg(T) / (2.0 * k_eV * T);
    return ni300 * pow(T / 300.0, 1.5) * exp(e300 - eT);
}
