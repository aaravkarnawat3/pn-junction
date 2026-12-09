/* scaling.c -- scale factors, see scaling.h. */
#include "scaling.h"
#include "constants.h"

#include <math.h>

void scaling_init(Scaling *s, const Params *p)
{
    s->Vt  = K_B * p->T / Q_E;
    s->N0  = (p->Na > p->Nd) ? p->Na : p->Nd;
    s->eps = p->eps_r * EPS0;
    s->LD  = sqrt(s->eps * s->Vt / (Q_E * s->N0));
    s->nis = p->ni / s->N0;
    s->E0  = s->Vt / s->LD;
    s->mu0 = (p->mu_n > p->mu_p) ? p->mu_n : p->mu_p;
    s->J0  = Q_E * s->Vt * s->mu0 * s->N0 / s->LD;
    s->R0  = s->Vt * s->mu0 * s->N0 / (s->LD * s->LD);
    s->t0  = s->LD * s->LD / (s->Vt * s->mu0);
}
