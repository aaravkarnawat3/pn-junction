/* device.c -- mesh, doping, carrier densities. */
#include "device.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int device_build(Device *d, const Params *par, const Scaling *s)
{
    /* Largest allowed spacing, in scaled units (LD = 1). */
    const double hmax = 1.0 / par->pts_per_LD;

    /* Region lengths in scaled units. */
    const double lp = par->Lp / s->LD;
    const double ln = par->Ln / s->LD;

    /* Number of intervals per side: enough that h <= hmax. */
    const int ip = (int)ceil(lp / hmax);
    const int in = (int)ceil(ln / hmax);
    const double hp = lp / ip;
    const double hn = ln / in;

    d->N  = ip + in + 1;
    d->j  = ip;
    d->Va = 0.0;

    d->x    = calloc((size_t)d->N,     sizeof(double));
    d->h    = calloc((size_t)d->N - 1, sizeof(double));
    d->C    = calloc((size_t)d->N,     sizeof(double));
    d->psi  = calloc((size_t)d->N,     sizeof(double));
    d->phin = calloc((size_t)d->N,     sizeof(double));
    d->phip = calloc((size_t)d->N,     sizeof(double));
    d->n    = calloc((size_t)d->N,     sizeof(double));
    d->p    = calloc((size_t)d->N,     sizeof(double));
    if (!d->x || !d->h || !d->C || !d->psi || !d->phin || !d->phip ||
        !d->n || !d->p) {
        fprintf(stderr, "error: out of memory (N = %d)\n", d->N);
        device_free(d);
        return -1;
    }

    /* Positions.  Computed from the index (not by accumulating h) so that
     * the junction lands exactly at lp and the end exactly at lp + ln. */
    for (int i = 0; i <= ip; ++i)      d->x[i] = i * hp;
    for (int k = 1; k <= in; ++k)      d->x[ip + k] = lp + k * hn;
    for (int i = 0; i < d->N - 1; ++i) d->h[i] = d->x[i + 1] - d->x[i];

    /* Doping, scaled by N0.  Abrupt junction: -Na left of xj, +Nd right. */
    const double Ca = -par->Na / s->N0;
    const double Cd =  par->Nd / s->N0;
    for (int i = 0; i < d->N; ++i)
        d->C[i] = (i < d->j) ? Ca : Cd;

    /* The junction node's box is half in p (width hp/2), half in n (hn/2).
     * The box method integrates the doping over the box, so the node gets
     * the average.  This conserves total dopant charge exactly. */
    d->C[d->j] = (0.5 * hp * Ca + 0.5 * hn * Cd) / (0.5 * hp + 0.5 * hn);

    return 0;
}

void device_free(Device *d)
{
    free(d->x);    free(d->h);    free(d->C);
    free(d->psi);  free(d->phin); free(d->phip);
    free(d->n);    free(d->p);
    d->x = d->h = d->C = d->psi = d->phin = d->phip = d->n = d->p = NULL;
    d->N = 0;
}

double device_box(const Device *d, int i)
{
    double w = 0.0;
    if (i > 0)        w += 0.5 * d->h[i - 1];
    if (i < d->N - 1) w += 0.5 * d->h[i];
    return w;
}

void device_update_carriers(Device *d, const Scaling *s)
{
    for (int i = 0; i < d->N; ++i) {
        d->n[i] = s->nis * exp(d->psi[i] - d->phin[i]);
        d->p[i] = s->nis * exp(d->Va + d->phip[i] - d->psi[i]);
    }
}

double device_neutral_psi(double C, double nis)
{
    /* asinh is numerically safe here; the "textbook" form
     * ln(C/2nis + sqrt((C/2nis)^2 + 1)) loses all digits for C << 0. */
    return asinh(C / (2.0 * nis));
}
