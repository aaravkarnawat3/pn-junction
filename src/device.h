/*
 * device.h -- mesh, doping and solution arrays (all scaled).
 *
 * p region is 0 < x < xj, n region xj < x < L. There is a node exactly on
 * the junction (index j). Va is applied to the left (p) contact, the right
 * contact is ground.
 *
 * n = nis exp(psi - phin),  p = nis exp(Va + phip - psi)
 * phin is measured from the n contact and phip from the p contact, so each
 * one is close to 0 where that carrier is the majority (keeps precision).
 */
#ifndef PN_DEVICE_H
#define PN_DEVICE_H

#include "params.h"
#include "scaling.h"

typedef struct {
    int     N;      /* number of nodes                                 */
    int     j;      /* index of the junction node                      */
    double  Va;     /* applied bias on the p contact (scaled, in Vt)   */
    double *x;      /* node positions (scaled), x[0] = 0               */
    double *h;      /* h[i] = x[i+1] - x[i], length N-1                */
    double *C;      /* net doping (Nd - Na)/N0, control-volume average */
    double *psi;    /* potential                                       */
    double *phin;   /* electron quasi-Fermi potential                  */
    double *phip;   /* hole quasi-Fermi potential                      */
    double *n;      /* electron density                                */
    double *p;      /* hole density                                    */
} Device;

/* Build mesh and doping; allocate all arrays.  Returns 0 on success. */
int  device_build(Device *d, const Params *par, const Scaling *s);
void device_free(Device *d);

/* Control-volume ("box") width of node i: (h[i-1] + h[i]) / 2,
 * with only one half at the two end nodes. */
double device_box(const Device *d, int i);

/* Recompute n and p from psi, phin, phip, Va (Boltzmann). */
void device_update_carriers(Device *d, const Scaling *s);

/* Contact potential of an ohmic contact with net doping C (scaled):
 * the psi that makes the semiconductor neutral and in equilibrium,
 * p - n + C = 0 with n p = nis^2   ->   psi = asinh(C / (2 nis)). */
double device_neutral_psi(double C, double nis);

#endif /* PN_DEVICE_H */
