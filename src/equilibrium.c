/*
 * equilibrium.c -- thermal equilibrium. phin = phip = 0, only psi is unknown.
 * Contacts: psi = asinh(C / 2ni) (neutral, in equilibrium).
 */
#include "equilibrium.h"

#include <stdio.h>

int equilibrium_solve(const Params *par, Scaling *s, Device *d,
                      NewtonReport *rep)
{
    scaling_init(s, par);
    if (device_build(d, par, s) != 0) return -1;
    poisson_equilibrium_guess(d, s);
    if (poisson_solve(d, par, s, rep) != 0) {
        fprintf(stderr, "error: equilibrium Poisson solve failed\n");
        return -1;
    }
    return 0;
}
