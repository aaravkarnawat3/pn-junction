/*
 * diode.c -- currents, space charge and analytic references under bias.
 *
 * Total current should be the same on every face, so the spread of Jn + Jp
 * is a check on Gummel convergence.
 *
 * Short-base diode (SRH off): minority carriers go linearly from the
 * depletion edge to the contact, so
 *   Jn = q Dn (ni^2/Na)(exp(V/Vt) - 1) / Wp,   Wp = Lp - xp(V)
 * (same for holes). Expect a few % agreement since the edge isn't sharp.
 */
#include "diode.h"
#include "constants.h"
#include "continuity.h"

#include <math.h>
#include <stdlib.h>

void diode_currents(const Device *d, const Params *par, const Scaling *s,
                    Currents *c)
{
    const int N = d->N;
    double *Jn = malloc((size_t)(N - 1) * sizeof(double));
    double *Jp = malloc((size_t)(N - 1) * sizeof(double));
    if (!Jn || !Jp) {
        free(Jn); free(Jp);
        c->J = c->Jn_pc = c->Jp_pc = c->nonuniform = c->Rint = NAN;
        return;
    }
    continuity_face_currents(d, par, s, Jn, Jp);

    const double J = Jn[0] + Jp[0];
    double dev = 0.0;
    for (int k = 0; k < N - 1; ++k) {
        const double e = fabs(Jn[k] + Jp[k] - J);
        if (e > dev) dev = e;
    }
    double Rint = 0.0;
    for (int i = 1; i < N - 1; ++i)
        Rint += device_box(d, i) * srh_rate(d, par, s, i);

    c->J          = J * s->J0;
    c->Jn_pc      = Jn[0] * s->J0;
    c->Jp_pc      = Jp[0] * s->J0;
    c->nonuniform = (J != 0.0) ? dev / fabs(J) : NAN;
    c->Rint       = Rint * s->J0;      /* q R0 LD = J0 */
    free(Jn); free(Jp);
}

void diode_charges(const Device *d, const Params *par, const Scaling *s,
                   double *Qp, double *Qn)
{
    const int N = d->N, j = d->j;
    double qp = 0.0, qn = 0.0;
    for (int i = 0; i < j; ++i)
        qp += device_box(d, i) * (d->p[i] - d->n[i] + d->C[i]);
    qp += 0.5 * d->h[j - 1] * (d->p[j] - d->n[j] - par->Na / s->N0);
    qn += 0.5 * d->h[j]     * (d->p[j] - d->n[j] + par->Nd / s->N0);
    for (int i = j + 1; i < N; ++i)
        qn += device_box(d, i) * (d->p[i] - d->n[i] + d->C[i]);
    *Qp = qp * s->N0 * s->LD;
    *Qn = qn * s->N0 * s->LD;
}

void diode_carrier_totals(const Device *d, const Scaling *s,
                          double *Ntot, double *Ptot)
{
    double sn = 0.0, sp = 0.0;
    for (int i = 0; i < d->N; ++i) {
        const double b = device_box(d, i);
        sn += b * d->n[i];
        sp += b * d->p[i];
    }
    *Ntot = sn * s->N0 * s->LD;
    *Ptot = sp * s->N0 * s->LD;
}

static double vbi(const Params *par, const Scaling *s)
{
    return s->Vt * log(par->Na * par->Nd / (par->ni * par->ni));
}

double diode_W_dep(const Params *par, const Scaling *s, double V)
{
    const double u = vbi(par, s) - V - 2.0 * s->Vt;
    if (u <= 0.0) return NAN;
    return sqrt(2.0 * s->eps * u / Q_E * (1.0 / par->Na + 1.0 / par->Nd));
}

double diode_short_base(const Params *par, const Scaling *s, double V)
{
    const double W = diode_W_dep(par, s, V);
    const double xp = W * par->Nd / (par->Na + par->Nd);
    const double xn = W * par->Na / (par->Na + par->Nd);
    const double Wp = par->Lp - xp, Wn = par->Ln - xn;
    const double Dn = par->mu_n * s->Vt, Dp = par->mu_p * s->Vt;
    return Q_E * par->ni * par->ni * expm1(V / s->Vt)
         * (Dn / (par->Na * Wp) + Dp / (par->Nd * Wn));
}

double diode_short_base_voltage(const Params *par, const Scaling *s, double J)
{
    double lo = 0.0, hi = 1.2;
    for (int it = 0; it < 200; ++it) {
        const double mid = 0.5 * (lo + hi);
        const double Jm = diode_short_base(par, s, mid);
        if (!isfinite(Jm) || Jm > J) hi = mid; else lo = mid;
    }
    return 0.5 * (lo + hi);
}

double diode_generation(const Params *par, const Scaling *s, double V)
{
    return -Q_E * par->ni * diode_W_dep(par, s, V) / (par->tau_n + par->tau_p);
}
