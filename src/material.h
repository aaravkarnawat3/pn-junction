/*
 * material.h -- Eg(T) (Varshni) and ni(T) for silicon.
 * ni(T) is anchored to ni300 at 300 K, only the T dependence comes from
 * ni ~ T^1.5 exp(-Eg/2kT).
 */
#ifndef PN_MATERIAL_H
#define PN_MATERIAL_H

#define SI_EG0   1.170     /* band gap at 0 K               [eV]   */
#define SI_ALPHA 4.73e-4   /* Varshni alpha                 [eV/K] */
#define SI_BETA  636.0     /* Varshni beta                  [K]    */

double si_Eg(double T);                 /* [eV]      */
double si_dEg_dT(double T);             /* [eV/K]    */
double si_ni(double T, double ni300);   /* [cm^-3]   */

#endif /* PN_MATERIAL_H */
