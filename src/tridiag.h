/*
 * tridiag.h -- Thomas algorithm for tridiagonal systems (no pivoting,
 * so the matrix needs to be diagonally dominant).
 */
#ifndef PN_TRIDIAG_H
#define PN_TRIDIAG_H

/* a, b, c = diagonals, d = rhs, work = scratch (length n).
 * Returns -1 if a pivot is zero. */
int thomas_solve(int n, const double *a, const double *b, const double *c,
                 const double *d, double *x, double *work);

#endif /* PN_TRIDIAG_H */
