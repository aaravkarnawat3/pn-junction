/* params.h -- all the inputs (physical units) and solver settings. */
#ifndef PN_PARAMS_H
#define PN_PARAMS_H

typedef struct {
    /* ---- device ---- */
    double T;        /* lattice temperature                     [K]      */
    double Na;       /* acceptor density, p side (x < xj)       [cm^-3]  */
    double Nd;       /* donor density,    n side (x > xj)       [cm^-3]  */
    double ni;       /* intrinsic carrier density at T          [cm^-3]  */
    double ni300;    /* anchor of the ni(T) model: ni at 300 K  [cm^-3]  */
    int    ni_from_model; /* 1: ni = si_ni(T, ni300); 0: fixed by --ni   */
    int    Eg_from_model; /* 1: Eg = si_Eg(T);         0: fixed by --Eg   */
    double Lp;       /* length of the p region                  [cm]     */
    double Ln;       /* length of the n region                  [cm]     */
    double eps_r;    /* relative permittivity                   [-]      */
    double Eg;       /* band gap; used ONLY to draw Ec and Ev    [eV]     */

    /* ---- transport (Stage 2) ---- */
    double mu_n;     /* electron mobility (constant)            [cm^2/Vs]*/
    double mu_p;     /* hole mobility (constant)                [cm^2/Vs]*/
    int    srh_on;   /* 1: SRH recombination on, 0: off                   */
    double tau_n;    /* SRH electron lifetime                   [s]      */
    double tau_p;    /* SRH hole lifetime                       [s]      */

    /* ---- bias ---- */
    double V;        /* single bias for the "bias" command      [V]      */
    double Vmin;     /* sweep start (NAN = command default)     [V]      */
    double Vmax;     /* sweep end   (NAN = command default)     [V]      */
    double dV;       /* largest bias step while ramping         [V]      */
    double dV_cv;    /* +- step for the numerical dQ/dV         [V]      */

    /* ---- mesh ---- */
    double pts_per_LD;   /* mesh points per (smallest) Debye length      */

    /* ---- Newton solver for nonlinear Poisson ---- */
    int    newton_max_iter;  /* give up after this many iterations      */
    double newton_tol_update;/* stop when max|delta psi| < this  [Vt]   */
    double newton_tol_res;   /* ... and max|residual| < this  [N0]      */
    double newton_max_step;  /* largest allowed max|delta psi|   [Vt]   */

    /* ---- Gummel iteration (Stage 2) ---- */
    int    gummel_max_iter;  /* give up after this many outer iterations*/
    double gummel_tol;       /* stop when max change of psi, phin, phip
                                over one outer iteration < this  [Vt]  */

    int verbose;             /* print Newton iteration history          */
} Params;

/* Fill p with the specification defaults. */
void params_default(Params *p);

/* Set the temperature; also update ni and Eg from the silicon model
 * (material.h) unless they were fixed explicitly. */
void params_set_temperature(Params *p, double T);

/*
 * Parse "--name value" pairs from argv[first..argc-1] into p.
 * Unknown options are an error.  "--out DIR" is returned through *outdir
 * (left unchanged if absent).  Returns 0 on success, -1 on error.
 */
int params_parse(Params *p, int argc, char **argv, int first,
                 const char **outdir);

/* Print the option list (used by --help and on parse errors). */
void params_usage(const char *prog);

/* Sanity checks (positive lengths, dopings, ...). Returns 0 if valid. */
int params_validate(const Params *p);

#endif /* PN_PARAMS_H */
