/* params.c -- defaults, command line parsing and validation. */
#include "params.h"
#include "constants.h"
#include "material.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void params_default(Params *p)
{
    p->Na    = 1.0e16;
    p->Nd    = 1.0e16;
    p->ni300 = 1.0e10;
    p->ni_from_model = 1;
    p->Eg_from_model = 1;
    p->Lp    = 2.0 * CM_PER_UM;
    p->Ln    = 2.0 * CM_PER_UM;
    p->eps_r = EPS_R_SI;
    params_set_temperature(p, 300.0);   /* sets T, ni = 1e10, Eg */

    p->mu_n   = 1350.0;
    p->mu_p   = 480.0;
    p->srh_on = 1;
    p->tau_n  = 1.0e-7;   /* assumption: not given in the specification */
    p->tau_p  = 1.0e-7;

    p->V     = 0.0;
    p->Vmin  = NAN;
    p->Vmax  = NAN;
    p->dV    = 0.01;
    p->dV_cv = 0.005;

    p->pts_per_LD = 10.0;

    p->newton_max_iter   = 200;
    p->newton_tol_update = 1.0e-10;
    p->newton_tol_res    = 1.0e-10;
    p->newton_max_step   = 1.0;

    p->gummel_max_iter = 2000;
    p->gummel_tol      = 1.0e-10;

    p->verbose = 0;
}

void params_set_temperature(Params *p, double T)
{
    p->T = T;
    if (p->ni_from_model) p->ni = si_ni(T, p->ni300);
    if (p->Eg_from_model) p->Eg = si_Eg(T);
}

void params_usage(const char *prog)
{
    fprintf(stderr,
        "usage: %s <command> [options]\n"
        "commands:\n"
        "  equilibrium   solve V = 0, write profile + summary CSV\n"
        "  refine        repeat equilibrium on finer and finer meshes\n"
        "  bias          solve at one bias --V, write profile + currents\n"
        "  iv            I-V sweep Vmin..Vmax (default -2..0.7 V)\n"
        "  cv            C-V sweep Vmin..Vmax (default -5..0 V)\n"
        "  ni            table of the ni(T) and Eg(T) model\n"
        "  study-T       device characterised at 200..500 K\n"
        "  study-doping  symmetric and one-sided doping series\n"
        "  iv-T          I-V curves and forward voltage vs temperature\n"
        "options (physical units; lengths in um):\n"
        "  --T K            temperature                 (300)\n"
        "  --Na cm^-3       acceptor doping, p side     (1e16)\n"
        "  --Nd cm^-3       donor doping, n side        (1e16)\n"
        "  --ni cm^-3       fix ni (disables ni(T) model)\n"
        "  --ni300 cm^-3    ni(T) model anchor at 300 K (1e10)\n"
        "  --Lp um          p-region length             (2)\n"
        "  --Ln um          n-region length             (2)\n"
        "  --Eg eV          fix Eg for band plot        (Eg(T))\n"
        "  --ppd x          mesh points per Debye len.  (10)\n"
        "  --mun cm^2/Vs    electron mobility           (1350)\n"
        "  --mup cm^2/Vs    hole mobility               (480)\n"
        "  --srh 0|1        SRH recombination off/on    (1)\n"
        "  --taun s         SRH electron lifetime       (1e-7)\n"
        "  --taup s         SRH hole lifetime           (1e-7)\n"
        "  --V volt         bias for 'bias' command     (0)\n"
        "  --Vmin volt      sweep start\n"
        "  --Vmax volt      sweep end\n"
        "  --dV volt        max bias step when ramping  (0.01)\n"
        "  --out DIR        output directory            (results)\n"
        "  --verbose        print Newton history\n",
        prog);
}

/* Read a double from s; reject trailing garbage like "1e16x". */
static int read_double(const char *name, const char *s, double *out)
{
    char *end = NULL;
    double v = strtod(s, &end);
    if (end == s || *end != '\0') {
        fprintf(stderr, "error: %s expects a number, got '%s'\n", name, s);
        return -1;
    }
    *out = v;
    return 0;
}

int params_parse(Params *p, int argc, char **argv, int first,
                 const char **outdir)
{
    for (int i = first; i < argc; ++i) {
        const char *a = argv[i];

        if (strcmp(a, "--verbose") == 0) { p->verbose = 1; continue; }

        /* every other option takes one value */
        if (i + 1 >= argc) {
            fprintf(stderr, "error: option '%s' needs a value\n", a);
            return -1;
        }
        const char *v = argv[++i];
        double d = 0.0;

        if (strcmp(a, "--out") == 0) { *outdir = v; continue; }

        if (read_double(a, v, &d) != 0) return -1;

        if      (strcmp(a, "--T")   == 0) p->T  = d;
        else if (strcmp(a, "--Na")  == 0) p->Na = d;
        else if (strcmp(a, "--Nd")  == 0) p->Nd = d;
        else if (strcmp(a, "--ni")  == 0) { p->ni = d; p->ni_from_model = 0; }
        else if (strcmp(a, "--ni300") == 0) p->ni300 = d;
        else if (strcmp(a, "--Lp")  == 0) p->Lp = d * CM_PER_UM;
        else if (strcmp(a, "--Ln")  == 0) p->Ln = d * CM_PER_UM;
        else if (strcmp(a, "--Eg")  == 0) { p->Eg = d; p->Eg_from_model = 0; }
        else if (strcmp(a, "--ppd") == 0) p->pts_per_LD = d;
        else if (strcmp(a, "--mun") == 0) p->mu_n = d;
        else if (strcmp(a, "--mup") == 0) p->mu_p = d;
        else if (strcmp(a, "--srh") == 0) p->srh_on = (d != 0.0);
        else if (strcmp(a, "--taun") == 0) p->tau_n = d;
        else if (strcmp(a, "--taup") == 0) p->tau_p = d;
        else if (strcmp(a, "--V")    == 0) p->V = d;
        else if (strcmp(a, "--Vmin") == 0) p->Vmin = d;
        else if (strcmp(a, "--Vmax") == 0) p->Vmax = d;
        else if (strcmp(a, "--dV")   == 0) p->dV = d;
        else {
            fprintf(stderr, "error: unknown option '%s'\n", a);
            return -1;
        }
    }
    /* T may have been given after (or without) --ni300: recompute the
     * model-derived quantities once all options are known. */
    params_set_temperature(p, p->T);
    return params_validate(p);
}

int params_validate(const Params *p)
{
    int ok = 1;
    if (!(p->T  > 0.0)) { fprintf(stderr, "error: T must be > 0\n");  ok = 0; }
    if (!(p->Na > 0.0)) { fprintf(stderr, "error: Na must be > 0\n"); ok = 0; }
    if (!(p->Nd > 0.0)) { fprintf(stderr, "error: Nd must be > 0\n"); ok = 0; }
    if (!(p->ni > 0.0)) { fprintf(stderr, "error: ni must be > 0\n"); ok = 0; }
    if (!(p->ni300 > 0.0)) { fprintf(stderr, "error: ni300 must be > 0\n"); ok = 0; }
    if (!(p->T >= 150.0 && p->T <= 700.0))
        fprintf(stderr, "warning: T = %g K is outside 150-700 K; full ionization "
                "and the Varshni fit become questionable\n", p->T);
    if (!(p->Lp > 0.0)) { fprintf(stderr, "error: Lp must be > 0\n"); ok = 0; }
    if (!(p->Ln > 0.0)) { fprintf(stderr, "error: Ln must be > 0\n"); ok = 0; }
    if (!(p->mu_n > 0.0) || !(p->mu_p > 0.0)) {
        fprintf(stderr, "error: mobilities must be > 0\n"); ok = 0;
    }
    if (!(p->tau_n > 0.0) || !(p->tau_p > 0.0)) {
        fprintf(stderr, "error: lifetimes must be > 0\n"); ok = 0;
    }
    if (!(p->dV > 0.0)) { fprintf(stderr, "error: dV must be > 0\n"); ok = 0; }
    if (!(p->pts_per_LD >= 1.0)) {
        fprintf(stderr, "error: ppd must be >= 1 (mesh must resolve L_D)\n");
        ok = 0;
    }
    return ok ? 0 : -1;
}
