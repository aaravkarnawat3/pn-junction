/*
 * analysis.c -- field, space charge, depletion width, reference formulas.
 *
 * Depletion width uses the charge-equivalent definition
 *   xn = Qn / Nd,  xp = Qp / Na
 *
 * References:
 *  1. depletion approximation:  W = sqrt(2 eps Vbi/q (1/Na + 1/Nd))
 *  2. first integral of Poisson (exact in equilibrium). From the p contact
 *       (eps/2q) E^2 = Vt (p - pL) + Vt (n - nL) + Na (psi - psiL)
 *     and the same from the n contact. Setting them equal at the junction
 *     gives psij and Emax.
 *
 * If both sides bend by many Vt, (2) reduces to (1) with Vbi -> Vbi - 2Vt.
 * For one-sided junctions that isn't true, so Vp/Vt and Vn/Vt are printed.
 */
#include "analysis.h"
#include "constants.h"

#include <math.h>
#include <stdlib.h>

/* Net doping (scaled) seen by the left / right half of box i.  Only the
 * junction node differs: its left half is p-type, its right half n-type. */
static double doping_left(const Device *d, const Params *par,
                          const Scaling *s, int i)
{
    return (i == d->j) ? -par->Na / s->N0 : d->C[i];
}
static double doping_right(const Device *d, const Params *par,
                           const Scaling *s, int i)
{
    return (i == d->j) ? par->Nd / s->N0 : d->C[i];
}

double analysis_rho_left(const Device *d, const Params *par,
                         const Scaling *s, int i)
{
    return d->p[i] - d->n[i] + doping_left(d, par, s, i);
}
double analysis_rho_right(const Device *d, const Params *par,
                          const Scaling *s, int i)
{
    return d->p[i] - d->n[i] + doping_right(d, par, s, i);
}

void analysis_field(const Device *d, const Params *par,
                    const Scaling *s, double *E)
{
    const int N = d->N;
    for (int i = 1; i < N; ++i) {
        /* field on the face between nodes i-1 and i (exact discrete flux) */
        const double Eface = -(d->psi[i] - d->psi[i - 1]) / d->h[i - 1];
        /* plus the charge in the left half of box i:  dE/dx = rho */
        E[i] = Eface + 0.5 * d->h[i - 1] * analysis_rho_left(d, par, s, i);
    }
    /* Left contact has no left half-box: step back from the first face. */
    const double Eface0 = -(d->psi[1] - d->psi[0]) / d->h[0];
    E[0] = Eface0 - 0.5 * d->h[0] * analysis_rho_right(d, par, s, 0);
}

double analysis_psi_at(const Device *d, const Scaling *s, double x_cm)
{
    const double xs = x_cm / s->LD;
    if (xs <= d->x[0])        return d->psi[0] * s->Vt;
    if (xs >= d->x[d->N - 1]) return d->psi[d->N - 1] * s->Vt;
    int lo = 0, hi = d->N - 1;           /* bisection for the interval */
    while (hi - lo > 1) {
        const int mid = (lo + hi) / 2;
        if (d->x[mid] <= xs) lo = mid; else hi = mid;
    }
    const double t = (xs - d->x[lo]) / (d->x[hi] - d->x[lo]);
    return ((1.0 - t) * d->psi[lo] + t * d->psi[hi]) * s->Vt;
}

void analysis_equilibrium(const Device *d, const Params *par,
                          const Scaling *s, EqAnalysis *A)
{
    const int N = d->N, j = d->j;
    const double Qscale = s->N0 * s->LD;     /* scaled charge -> cm^-2 */

    /* ---- built-in voltage ---- */
    A->Vbi = (d->psi[N - 1] - d->psi[0]) * s->Vt;

    /* ---- space charge on each side (box integration) ---- */
    double qp = 0.0, qn = 0.0;
    for (int i = 0; i < j; ++i)
        qp += device_box(d, i) * (d->p[i] - d->n[i] + d->C[i]);
    qp += 0.5 * d->h[j - 1] * analysis_rho_left(d, par, s, j);
    qn += 0.5 * d->h[j] * analysis_rho_right(d, par, s, j);
    for (int i = j + 1; i < N; ++i)
        qn += device_box(d, i) * (d->p[i] - d->n[i] + d->C[i]);

    A->Qp = qp * Qscale;
    A->Qn = qn * Qscale;
    A->xp = -A->Qp / par->Na;
    A->xn =  A->Qn / par->Nd;
    A->W  = A->xp + A->xn;

    /* ---- field ---- */
    double *E = malloc((size_t)N * sizeof(double));
    if (E) {
        analysis_field(d, par, s, E);
        A->Emax    = fabs(E[j]) * s->E0;
        A->E_left  = E[0] * s->E0;
        A->E_right = E[N - 1] * s->E0;
        free(E);
    } else {
        A->Emax = A->E_left = A->E_right = NAN;
    }

    /* ---- mass-action law check ---- */
    A->np_err = 0.0;
    for (int i = 0; i < N; ++i) {
        const double r = fabs(d->n[i] * d->p[i] / (s->nis * s->nis) - 1.0);
        if (r > A->np_err) A->np_err = r;
    }

    /* ---- analytic references ---- */
    const double Vt = s->Vt;
    const double inv = 1.0 / par->Na + 1.0 / par->Nd;
    const double Neff = 1.0 / inv;           /* Na Nd / (Na + Nd) */
    A->Vbi_an   = Vt * log(par->Na * par->Nd / (par->ni * par->ni));
    A->W_dep    = sqrt(2.0 * s->eps * A->Vbi_an / Q_E * inv);
    A->W_corr   = sqrt(2.0 * s->eps * (A->Vbi_an - 2.0 * Vt) / Q_E * inv);
    A->Emax_dep = sqrt(2.0 * Q_E * A->Vbi_an * Neff / s->eps);
    A->Emax_corr= sqrt(2.0 * Q_E * (A->Vbi_an - 2.0 * Vt) * Neff / s->eps);

    /* ---- exact first integral (scaled units: Vt = 1, N0 = 1, LD = 1) ---- */
    {
        const double na = par->Na / s->N0, nd = par->Nd / s->N0;
        const double nis = s->nis;
        const double psiL = device_neutral_psi(-na, nis);
        const double psiR = device_neutral_psi( nd, nis);
        const double pL = nis * exp(-psiL), nL = nis * exp(psiL);
        const double pR = nis * exp(-psiR), nR = nis * exp(psiR);
        const double psij = (na * psiL + nd * psiR + (pL + nL) - (pR + nR))
                          / (na + nd);
        const double pj = nis * exp(-psij), nj = nis * exp(psij);
        /* E^2/2 from the p side; (pj - pL) and (psij - psiL) nearly cancel
         * only in extreme cases, and all terms here are O(1). */
        const double half_E2 = (pj - pL) + (nj - nL) + na * (psij - psiL);
        A->psij_exact = psij * Vt;
        A->Emax_exact = sqrt(2.0 * half_E2) * s->E0;
        A->W_exact    = s->eps * A->Emax_exact / Q_E * inv;
        A->Vp_over_Vt = psij - psiL;
        A->Vn_over_Vt = psiR - psij;
    }
    A->psij = d->psi[j] * Vt;
}
