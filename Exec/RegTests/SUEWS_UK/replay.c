// One real ABI context per process. Input is the CSV written by prepare.py.
#include <erf_suews.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv)
{
    if (argc != 3) {
        fprintf(stderr, "Usage: replay SITE CONFIG < forcing.csv > fluxes.csv\n");
        return EXIT_FAILURE;
    }
    char line[2048], error[2048] = {0};
    const char *header = "time_utc,year,doy,hour,minute,wind_ms,rh_pct,tair_c,"
                         "pressure_hpa,rain_mm,sw_down,lw_down,";
    if (!fgets(line, sizeof line, stdin) || strncmp(line, header, strlen(header))) {
        fprintf(stderr, "Invalid forcing header\n");
        return EXIT_FAILURE;
    }
    void *ctx = erf_suews_create(argv[2], 1, 300, error, sizeof error);
    if (!ctx) {
        fprintf(stderr, "create: %s\n", error);
        return EXIT_FAILURE;
    }
    puts("time_utc,site,qh,qe,qs,qn,qf,evap_mm,runoff_mm,tsurf_c,albedo,z0m,zdm,ustar,lw_up,sw_up");
    int status = EXIT_FAILURE;
    int row = 0;
    while (fgets(line, sizeof line, stdin)) {
        ++row;
        char stamp[21];
        ErfSuewsForcing f;
        ErfSuewsFlux x;
        int end = 0;
        if (sscanf(line, "%20[^,],%d,%d,%d,%d,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%n",
                   stamp, &f.year, &f.doy, &f.hour, &f.minute,
                   &f.wind_ms, &f.rh_pct, &f.tair_c, &f.pressure_hpa,
                   &f.rain_mm, &f.sw_down, &f.lw_down, &end) != 12 || !end) {
            fprintf(stderr, "Malformed forcing at row %d\n", row);
            goto done;
        }
        if (erf_suews_step(ctx, &f, &x, error, sizeof error) != 0) {
            fprintf(stderr, "%s %s: %s\n", argv[1], stamp, error);
            goto done;
        }
        printf("%s,%s,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,"
               "%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
               stamp, argv[1], x.qh, x.qe, x.qs, x.qn, x.qf, x.evap_mm,
               x.runoff_mm, x.tsurf_c, x.albedo, x.z0m, x.zdm, x.ustar, x.lw_up, x.sw_up);
    }
    if (row == 2304 && !ferror(stdin) && fflush(stdout) == 0 && !ferror(stdout)) {
        status = EXIT_SUCCESS;
    } else {
        fprintf(stderr, "Expected 2304 complete intervals, read %d\n", row);
    }
done:
    erf_suews_destroy(ctx);
    return status;
}
