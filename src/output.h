/* output.h -- CSV writers (physical units, unit in every column name). */
#ifndef PN_OUTPUT_H
#define PN_OUTPUT_H

#include "analysis.h"
#include "device.h"
#include "params.h"
#include "poisson.h"
#include "scaling.h"
#include "sweep.h"

/* Node-by-node profile: position, potential, field, carriers, charge,
 * band edges and quasi-Fermi levels.  Returns 0 on success. */
int output_profile_csv(const char *path, const Device *d, const Params *par,
                       const Scaling *s);

/* One row per validated quantity: numerical, analytic, relative error. */
int output_equilibrium_summary_csv(const char *path, const Device *d,
                                   const Params *par, const Scaling *s,
                                   const NewtonReport *rep,
                                   const EqAnalysis *A);

/* Face-by-face currents: x at the face midpoint, Jn, Jp, Jn + Jp, and the
 * SRH rate interpolated to the face. */
int output_current_profile_csv(const char *path, const Device *d,
                               const Params *par, const Scaling *s);

/* I-V table.  Adds the relative error against the short-base formula and
 * the local ideality factor  n_id = (1/Vt) dV / d ln|J|  (central
 * difference between neighbouring points). */
int output_iv_csv(const char *path, const IVPoint *P, int n, double Vt);

/* C-V table: C against eps/W_dep and eps/W_num, and 1/C^2. */
int output_cv_csv(const char *path, const CVPoint *P, int n, double eps);

/* Make directory `dir` if it does not exist (POSIX mkdir; on failure the
 * subsequent fopen reports the real error).  */
void output_ensure_dir(const char *dir);

#endif /* PN_OUTPUT_H */
