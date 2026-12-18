#ifndef ERF_SUEWS_API_H
#define ERF_SUEWS_API_H
#include <stddef.h>
#ifdef __cplusplus
extern "C" {
#endif
typedef struct {
    int year, doy, hour, minute; /* local standard time, end of interval */
    double wind_ms, rh_pct, tair_c, pressure_hpa, rain_mm, sw_down, lw_down;
} ErfSuewsForcing;
typedef struct {
    double qh, qe, qs, qn, qf; /* W/m2 */
    double evap_mm, runoff_mm, tsurf_c, albedo, z0m, zdm, ustar, lw_up, sw_up;
} ErfSuewsFlux;
/* Version the layout, including both exchange records. Metadata is read-only. */
#define ERF_SUEWS_ABI 1
typedef struct {
    double height_m, utc_offset_hours;
} ErfSuewsMetadata;
int erf_suews_abi_version(void);
/* Optional. Set once per process before creating any handles. Default 1.
 * Repeating the same setting is harmless. Order calls on each handle. */
#define ERF_SUEWS_HAS_WORKERS 1
int erf_suews_set_workers(int n, char *err, size_t cap);
int erf_suews_metadata(void *ctx, ErfSuewsMetadata *out, char *err, size_t cap);
void *erf_suews_create(const char *yaml_path, int grid_id, int dt_seconds, char *err, size_t cap);
/* Open independent columns in one call. Provide count paths, ids and
 * writable handle slots. No handles are published on failure. The error
 * index uses the same convention as erf_suews_step_batch. */
#define ERF_SUEWS_HAS_BATCH_CREATE 1
int erf_suews_create_batch(size_t count, const char *const *yaml_paths, const int *grid_ids,
                           int dt_seconds, void **handles, size_t *failed, char *err, size_t cap);
int erf_suews_step(void *ctx, const ErfSuewsForcing *in, ErfSuewsFlux *out, char *err, size_t cap);
/* Optional extension. Inputs, outputs and handles are disjoint arrays of
 * count entries. Handles must be live and distinct. failed is required and
 * set to count on success or a non-column error, else the zero-based index.
 * Handle checks precede all updates. A step error commits only the preceding
 * columns, exactly like a scalar loop that stops at the first error. */
#define ERF_SUEWS_HAS_BATCH 1
int erf_suews_step_batch(size_t count, void *const *handles, const ErfSuewsForcing *in,
                         ErfSuewsFlux *out, size_t *failed, char *err, size_t cap);
int erf_suews_save(void *ctx, const char *path, char *err, size_t cap);
int erf_suews_load(void *ctx, const char *path, char *err, size_t cap);
void erf_suews_destroy(void *ctx);
#ifdef __cplusplus
}
#endif
#endif
