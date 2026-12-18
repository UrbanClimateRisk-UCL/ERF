#include <erf_suews.h>
#include <stdio.h>

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    char err[1024];
    void *ctx = erf_suews_create(argv[1], 1, 300, err, sizeof err);
    if (!ctx) {
        fprintf(stderr, "%s\n", err);
        return 1;
    }
    ErfSuewsForcing f = {2012, 1, 0, 5, 3, 75, 8, 1013, 0, 0, 320};
    for (; f.minute <= 15; f.minute += 5) {
        ErfSuewsFlux x;
        if (erf_suews_step(ctx, &f, &x, err, sizeof err)) {
            fprintf(stderr, "%s\n", err);
            erf_suews_destroy(ctx);
            return 1;
        }
        printf("00:%02d QH=%.12g QE=%.12g QN=%.12g Evap=%.12g Ts=%.12g\n",
               f.minute, x.qh, x.qe, x.qn, x.evap_mm, x.tsurf_c);
    }
    erf_suews_destroy(ctx);
    return 0;
}
