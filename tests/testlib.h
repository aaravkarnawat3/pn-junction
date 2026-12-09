/*
 * testlib.h -- small test helpers. Each check prints the value,
 * the reference, the error and the tolerance.
 */
#ifndef PN_TESTLIB_H
#define PN_TESTLIB_H

#include <math.h>
#include <stdio.h>

static int tl_pass = 0, tl_fail = 0;

static void tl_report(int ok, const char *name, double num, double ref,
                      double err, double tol, const char *kind)
{
    printf("  [%s] %-46s num=% .10e ref=% .10e %s=%.3e tol=%.1e\n",
           ok ? "PASS" : "FAIL", name, num, ref, kind, err, tol);
    if (ok) ++tl_pass; else ++tl_fail;
}

/* |num - ref| / |ref| <= tol */
static void check_rel(const char *name, double num, double ref, double tol)
{
    const double err = fabs(num - ref) / fabs(ref);
    tl_report(err <= tol && isfinite(err), name, num, ref, err, tol, "rel");
}

/* |num - ref| <= tol */
static void check_abs(const char *name, double num, double ref, double tol)
{
    const double err = fabs(num - ref);
    tl_report(err <= tol && isfinite(err), name, num, ref, err, tol, "abs");
}

/* lo <= num <= hi */
static void check_range(const char *name, double num, double lo, double hi)
{
    const int ok = (num >= lo && num <= hi);
    printf("  [%s] %-46s value=% .6e  allowed [%g, %g]\n",
           ok ? "PASS" : "FAIL", name, num, lo, hi);
    if (ok) ++tl_pass; else ++tl_fail;
}

static void check_true(const char *name, int cond)
{
    printf("  [%s] %s\n", cond ? "PASS" : "FAIL", name);
    if (cond) ++tl_pass; else ++tl_fail;
}

static int tl_summary(void)
{
    printf("\n%d passed, %d failed\n", tl_pass, tl_fail);
    return tl_fail == 0 ? 0 : 1;
}

#endif /* PN_TESTLIB_H */
