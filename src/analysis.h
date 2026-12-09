/*
 * analysis.h -- field, charge, depletion width and the analytic
 * reference values. Physical units.
 */
#ifndef PN_ANALYSIS_H
#define PN_ANALYSIS_H

#include "device.h"
#include "params.h"
#include "scaling.h"

typedef struct {
    /* --- numerical results --- */
    double Vbi;      /* psi(right contact) - psi(left contact)     [V]     */
    double Qp;       /* net charge/q on p side (negative)          [cm^-2] */
    double Qn;       /* net charge/q on n side (positive)          [cm^-2] */
    double xp;       /* charge-equivalent depletion edge, p side   [cm]    */
    double xn;       /* charge-equivalent depletion edge, n side   [cm]    */
    double W;        /* xp + xn                                    [cm]    */
    double Emax;     /* |E| at the junction (peak field)           [V/cm]  */
    double E_left;   /* E at left contact  (should be ~0)          [V/cm]  */
    double E_right;  /* E at right contact (should be ~0)          [V/cm]  */
    double np_err;   /* max |n p / ni^2 - 1|                       [-]     */

    /* --- analytic references --- */
    double Vbi_an;   /* Vt ln(Na Nd / ni^2)                        [V]     */
    double W_dep;    /* depletion approximation with Vbi           [cm]    */
    double W_corr;   /* depletion approximation with Vbi - 2 Vt    [cm]    */
    double Emax_dep; /* peak field, depletion approx., Vbi         [V/cm]  */
    double Emax_corr;/* peak field, depletion approx., Vbi - 2 Vt  [V/cm]  */

    /* --- exact first integral of Poisson (see analysis.c) --- */
    double psij;      /* numerical psi at the junction node        [V]     */
    double psij_exact;/* exact psi at the junction                 [V]     */
    double Emax_exact;/* exact peak field                          [V/cm]  */
    double W_exact;   /* eps*Emax_exact/q*(1/Na+1/Nd), charge-equiv.[cm]   */
    double Vp_over_Vt;/* band bending on the p side, in units of Vt [-]    */
    double Vn_over_Vt;/* band bending on the n side, in units of Vt [-]    */
} EqAnalysis;

/* Field at each node (scaled, length N): field at the left face plus the
 * charge in the left half of the box. Gets the peak at the junction right. */
void analysis_field(const Device *d, const Params *par,
                    const Scaling *s, double *E);

/* Scaled charge density in the left / right half of box i. */
double analysis_rho_left(const Device *d, const Params *par,
                         const Scaling *s, int i);
double analysis_rho_right(const Device *d, const Params *par,
                          const Scaling *s, int i);

/* Fill all fields of A from a converged equilibrium solution. */
void analysis_equilibrium(const Device *d, const Params *par,
                          const Scaling *s, EqAnalysis *A);

/* psi at physical position x_cm, by linear interpolation [V]. */
double analysis_psi_at(const Device *d, const Scaling *s, double x_cm);

#endif /* PN_ANALYSIS_H */
