/*
 * sweep.c -- I-V and C-V sweeps.
 *
 * Every sweep starts from equilibrium and steps by at most par->dV so the
 * solver always has a good starting point.
 *
 * Capacitance: C = q d(int n dx)/dV (= q d(int p dx)/dV), central
 * difference. This is what a meter would measure. C_dep = -q dQn/dV is
 * also kept to compare with (see study.c for why they differ).
 */
#include "sweep.h"
#include "constants.h"
#include "device.h"
#include "diode.h"
#include "equilibrium.h"
#include "gummel.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int sweep_iv(const Params *par, IVPoint **pts, int *npts)
{
    Scaling s; Device d = {0}; NewtonReport nr; GummelReport gr;
    *pts = NULL; *npts = 0;
    if (equilibrium_solve(par, &s, &d, &nr) != 0) { device_free(&d); return -1; }

    const double Vmin = par->Vmin, Vmax = par->Vmax;
    int K = (int)lround((Vmax - Vmin) / par->dV);
    if (K < 1) K = 1;
    IVPoint *P = calloc((size_t)K + 1, sizeof(IVPoint));
    if (!P) { device_free(&d); return -1; }

    if (gummel_ramp(&d, par, &s, Vmin, &gr) != 0) goto fail;

    const double Nmin = fmin(par->Na, par->Nd);
    for (int k = 0; k <= K; ++k) {
        const double V = Vmin + (Vmax - Vmin) * k / K;
        if (gummel_ramp(&d, par, &s, V, &gr) != 0) goto fail;
        Currents c;
        diode_currents(&d, par, &s, &c);
        P[k].V = V;
        P[k].J = c.J;
        P[k].Jn = c.Jn_pc;
        P[k].Jp = c.Jp_pc;
        P[k].nonuniform = c.nonuniform;
        P[k].Rint = c.Rint;
        P[k].J_sb = diode_short_base(par, &s, V);
        P[k].injection = par->ni * par->ni / Nmin * exp(V / s.Vt) / Nmin;
        P[k].gummel_iters = gr.iterations;
    }
    device_free(&d);
    *pts = P; *npts = K + 1;
    return 0;
fail:
    free(P); device_free(&d);
    return -1;
}

/* Copy the solution state (not the mesh) from src to dst. */
static void copy_state(Device *dst, const Device *src)
{
    const size_t b = (size_t)src->N * sizeof(double);
    dst->Va = src->Va;
    memcpy(dst->psi, src->psi, b);
    memcpy(dst->phin, src->phin, b);
    memcpy(dst->phip, src->phip, b);
    memcpy(dst->n, src->n, b);
    memcpy(dst->p, src->p, b);
}

/* Solve at V starting from `base` (in work).  Returns the n-side space
 * charge Qn and the total electron and hole numbers [cm^-2]. */
typedef struct { double Qn, Ntot, Ptot; } Charges;

static void charges_of(const Device *d, const Params *par, const Scaling *s,
                       Charges *c)
{
    double Qp;
    diode_charges(d, par, s, &Qp, &c->Qn);
    diode_carrier_totals(d, s, &c->Ntot, &c->Ptot);
}

static int charge_at(const Device *base, Device *work, const Params *par,
                     const Scaling *s, double V, Charges *c)
{
    GummelReport gr;
    copy_state(work, base);
    if (gummel_ramp(work, par, s, V, &gr) != 0) return -1;
    charges_of(work, par, s, c);
    return 0;
}

int sweep_cv(const Params *par, double spacing, CVPoint **pts, int *npts)
{
    Scaling s; Device d = {0}, w = {0}; NewtonReport nr; GummelReport gr;
    *pts = NULL; *npts = 0;
    if (equilibrium_solve(par, &s, &d, &nr) != 0) { device_free(&d); return -1; }
    if (device_build(&w, par, &s) != 0) { device_free(&d); return -1; }

    const double Vtop = par->Vmax, Vbot = par->Vmin;
    int K = (int)lround((Vtop - Vbot) / spacing);
    if (K < 1) K = 1;
    CVPoint *P = calloc((size_t)K + 1, sizeof(CVPoint));
    if (!P) goto fail;

    const double dv = par->dV_cv;
    for (int k = 0; k <= K; ++k) {
        const double V = Vtop - (Vtop - Vbot) * k / K;
        if (gummel_ramp(&d, par, &s, V, &gr) != 0) goto fail;
        double Qp, Qn;
        Charges cp, cm;
        diode_charges(&d, par, &s, &Qp, &Qn);
        if (charge_at(&d, &w, par, &s, V + dv, &cp) != 0) goto fail;
        if (charge_at(&d, &w, par, &s, V - dv, &cm) != 0) goto fail;

        P[k].V = V;
        P[k].Qn = Q_E * Qn;
        P[k].C   = Q_E * (cp.Ntot - cm.Ntot) / (2.0 * dv);
        P[k].C_p = Q_E * (cp.Ptot - cm.Ptot) / (2.0 * dv);
        P[k].C_dep = -Q_E * (cp.Qn - cm.Qn) / (2.0 * dv);
        P[k].W_num = Qn / par->Nd + (-Qp) / par->Na;
        P[k].W_dep = diode_W_dep(par, &s, V);
    }
    device_free(&d); device_free(&w);
    *pts = P; *npts = K + 1;
    return 0;
fail:
    free(P); device_free(&d); device_free(&w);
    return -1;
}
