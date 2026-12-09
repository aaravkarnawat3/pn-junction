/*
 * tridiag.c -- Thomas algorithm.
 * Forward sweep stores cp in work and dp in x, then back substitution.
 */
#include "tridiag.h"

#include <math.h>

int thomas_solve(int n, const double *a, const double *b, const double *c,
                 const double *d, double *x, double *work)
{
    double *cp = work;
    double *dp = x;

    if (n < 1) return -1;

    double m = b[0];
    if (m == 0.0) return -1;
    cp[0] = (n > 1) ? c[0] / m : 0.0;
    dp[0] = d[0] / m;

    for (int i = 1; i < n; ++i) {
        m = b[i] - a[i] * cp[i - 1];
        if (m == 0.0 || !isfinite(m)) return -1;
        cp[i] = (i < n - 1) ? c[i] / m : 0.0;
        dp[i] = (d[i] - a[i] * dp[i - 1]) / m;
    }

    /* x[n-1] = dp[n-1] already, because dp aliases x */
    for (int i = n - 2; i >= 0; --i)
        x[i] = dp[i] - cp[i] * x[i + 1];

    return 0;
}
