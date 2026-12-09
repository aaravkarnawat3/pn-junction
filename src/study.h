/* study.h -- characterise one device (doping, T) for the Stage 3 studies. */
#ifndef PN_STUDY_H
#define PN_STUDY_H

#include "params.h"

typedef struct {
    /* inputs */
    double T, Na, Nd, ni, Eg, Vt;
    int    nodes;

    /* geometry check: distance from each depletion edge (2Vt-corrected
     * formula) to its contact at V = 0, in local Debye lengths LD(Na) on
     * the p side and LD(Nd) on the n side */
    double neutral_p_LD, neutral_n_LD;

    /* equilibrium */
    double Vbi;          /* numerical psi(L) - psi(0)                [V]  */
    double Vbi_exact;    /* Vt [asinh(Nd/2ni) + asinh(Na/2ni)]       [V]  */
    double Vbi_ln;       /* Vt ln(Na Nd / ni^2)                      [V]  */
    double W, W_exact, W_corr;       /* charge-equivalent width     [cm] */
    double Emax, Emax_exact;         /*                             [V/cm]*/
    double Vp_Vt, Vn_Vt;             /* band bending per side / Vt        */

    /* reverse saturation current, SRH off, at V = V_js */
    double V_js;         /*                                          [V]  */
    double Js, Js_sb;    /* simulation / short-base formula     [A/cm^2]  */
    double Js_gn;        /* Gummel-number form with simulated int n, int p */
    double margin_js_p, margin_js_n; /* contact margins at V_js [LD]     */
    double Js_nonuni;    /* current non-uniformity                   [-]  */

    /* capacitance */
    double C0;           /* terminal C at V = 0                 [F/cm^2]  */
    double C0_dep;       /* Stage 2 definition -q dQn/dV at V = 0         */
    double C0_epsW;      /* eps / W_num(0)                                */
    double C0_diff;      /* short-base diffusion capacitance at V = 0     */
    double C0_factor;    /* 1 - exp(-Vp/Vt) - exp(-Vn/Vt): predicted
                            C0_dep / (eps/W_num), see study.c             */
    double Vc;           /* reverse bias of the C = eps/W check      [V]  */
    double Cr, Cr_epsW;  /* terminal C and eps/W_num at Vc      [F/cm^2]  */
    double Cr_holes;     /* C from the hole count at Vc (consistency)     */
    double Neff;         /* true Na Nd / (Na + Nd)               [cm^-3]  */
    double Neff_ms;      /* from the Mott-Schottky slope         [cm^-3]  */
    double Vint_ms;      /* Mott-Schottky intercept                  [V]  */
    double Vfit_min;     /* most negative bias used in the fit       [V]
                            (+1 if the geometry allows no fit)            */
    int    n_fit;        /* points in the fit (0: no fit, Neff_ms = NaN)  */
} StudyRow;

/* Fill r for the device described by par.  Returns 0 on success. */
int study_point(const Params *par, StudyRow *r);

/* Write a list of rows as CSV. */
int study_write_csv(const char *path, const StudyRow *r, int n);

#endif /* PN_STUDY_H */
