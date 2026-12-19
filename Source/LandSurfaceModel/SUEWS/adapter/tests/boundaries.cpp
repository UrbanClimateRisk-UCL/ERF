// Negative cases and ABI lifecycle. Run in the disposable target directory.
#include <erf_suews.h>
#include <cassert>
#include <climits>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <iterator>
#include <string>
#include <thread>

#ifdef NDEBUG
#error "Boundary checks require assertions"
#endif

static std::string read(const char *path)
{
    std::ifstream f(path);
    assert(f);
    return {std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>()};
}

static std::string replace(std::string text, const std::string &from, const std::string &to)
{
    return text.replace(text.find(from), from.size(), to);
}

// Resolve the full handle list before any column can advance. A physical
// failure in the middle must match a scalar loop stopped at that index.
template<int count>
static void batch_test()
{
    char err[512] = {};
    void* handles[count]{};
    void* control[count]{};
    const char* paths[count]{};
    int grids[count]{};
    for (int i = 0; i < count; ++i) {
        paths[i] = "two.yml";
        grids[i] = i%2 + 1;
        control[i] = erf_suews_create(paths[i], grids[i], 300, err, sizeof err);
        assert(control[i]);
    }
    size_t failed = 1;
    assert(!erf_suews_create_batch(0, nullptr, nullptr, 300, nullptr, &failed, err, sizeof err));
    assert(!failed && !*err);
    assert(erf_suews_create_batch(count, paths, grids, 300, handles, nullptr, err, sizeof err));
    assert(erf_suews_create_batch(count, nullptr, grids, 300, handles, &failed, err, sizeof err));
    assert(failed == count && *err);
    assert(erf_suews_create_batch(count, paths, nullptr, 300, handles, &failed, err, sizeof err));
    assert(erf_suews_create_batch(count, paths, grids, 300, nullptr, &failed, err, sizeof err));
    assert(erf_suews_create_batch(size_t(-1), paths, grids, 300, handles, &failed, err, sizeof err));
    auto create = [&]() { return erf_suews_create_batch(count, paths, grids, 300, handles,
                                                        &failed, err, sizeof err); };
    paths[2] = nullptr;
    assert(create() && failed == 2 && *err);
    paths[2] = "absent.yml";
    grids[1] = 99;
    assert(create() && failed == 1 && std::strstr(err, "gridiv 99"));
    for (auto h : handles) { assert(!h); }
    grids[1] = 2;
    assert(create() && failed == 2 && std::strstr(err, "absent.yml"));
    for (auto h : handles) { assert(!h); }
    paths[2] = "two.yml";
    assert(!create() && failed == count && !*err);
    for (auto h : handles) { assert(h); }
    ErfSuewsForcing in[count]{};
    ErfSuewsFlux out[count]{};
    assert(!erf_suews_step_batch(0, nullptr, nullptr, nullptr, &failed, err, sizeof err));
    assert(!failed && !*err);
    assert(erf_suews_step_batch(count, handles, in, out, nullptr, err, sizeof err) && *err);
    assert(erf_suews_step_batch(count, nullptr, in, out, &failed, err, sizeof err) && failed == count);
    assert(erf_suews_step_batch(count, handles, nullptr, out, &failed, err, sizeof err) && *err);
    assert(erf_suews_step_batch(count, handles, in, nullptr, &failed, err, sizeof err) && *err);
    assert(erf_suews_step_batch(size_t(-1), handles, in, out, &failed, err, sizeof err) && *err);
    auto step = [&]() { return erf_suews_step_batch(count, handles, in, out, &failed, err, sizeof err); };
    for (int n = 1; n <= 4; ++n) {
        for (int i = 0; i < count; ++i) {
            in[i] = {2012, 10, 12, 5*n, 2.+i, 70., 8.+i, 1013., n==2 ? 0.1*i : 0., 320., 330.};
        }
        if (n == 1) {
            auto last = handles[2];
            handles[2] = handles[0];
            assert(step() && failed == 2 && *err);
            handles[2] = nullptr;
            assert(step() && failed == 2 && *err);
            handles[2] = last;
        }
        if (n == 3) {
            constexpr int bad = count/2;
            in[bad].rh_pct = -1;
            for (int i = bad; i < count; ++i) { out[i].qh = -12345; }
            assert(step() && failed == bad && *err);
            for (int i = bad; i < count; ++i) { assert(out[i].qh == -12345); }
            in[bad].rh_pct = 70.;
            assert(!erf_suews_step_batch(count-bad, handles+bad, in+bad, out+bad,
                                         &failed, err, sizeof err));
            assert(failed == count-bad && !*err);
        } else {
            assert(!step() && failed == count && !*err);
        }
        for (int i = 0; i < count; ++i) {
            ErfSuewsFlux ref{};
            assert(!erf_suews_step(control[i], &in[i], &ref, err, sizeof err));
            static_assert(sizeof ref == 14*sizeof(double));
            assert(!std::memcmp(out+i, &ref, sizeof ref));
            assert(!erf_suews_save(handles[i], "batch.json", err, sizeof err));
            assert(!erf_suews_save(control[i], "scalar.json", err, sizeof err));
            assert(read("batch.json") == read("scalar.json"));
        }
    }
    for (auto h : handles) { erf_suews_destroy(h); }
    for (auto h : control) { erf_suews_destroy(h); }
    std::cout << "PASS batch and scalar results, state and partial failure\n";
}

int main(int argc, char** argv)
{
    char err[512] = {};
    assert(argc <= 2);
    const int workers = argc == 2 ? std::stoi(argv[1]) : 1;
    assert(erf_suews_set_workers(0, err, sizeof err) && *err);
    assert(erf_suews_set_workers(-1, err, sizeof err) && *err);
    assert(erf_suews_set_workers(INT_MAX, err, sizeof err) && *err);
    if (argc == 2) { assert(!erf_suews_set_workers(workers, err, sizeof err)); }
    char tiny[3] = {'x', 'x', 'x'};
    assert(!erf_suews_create(nullptr, 1, 300, tiny, 2));
    assert(tiny[0] != 0 && tiny[1] == 0 && tiny[2] == 'x');
    assert(!erf_suews_create("", 1, 300, tiny, 1));
    assert(tiny[0] == 0 && tiny[2] == 'x');
    assert(!erf_suews_create("missing.yml", 1, 300, nullptr, 0));
    assert(!erf_suews_create("kcl.yml", 1, 60, err, sizeof err) && *err);
    assert(!erf_suews_create("kcl.yml", 42, 300, err, sizeof err) && *err);
    const auto doc = read("kcl.yml");
    const auto site = doc.substr(doc.find("- name: KCL"));
    for (const std::string &bad : {std::string("sites: ["), doc + site,
                                  replace(doc, "tstep: 300", "tstep: 600"),
                                  replace(doc, "local_standard_time", "utc"),
                                  replace(doc, "gridiv: 1", "gridiv: 1.2"),
                                  replace(doc, "value: 0.43\n", "value: -1\n"),
                                  replace(doc, "nlayer:\n        value: 3", "nlayer: 90000000")}) {
        std::ofstream("bad.yml") << bad;
        assert(!erf_suews_create("bad.yml", 1, 300, err, sizeof err) && *err);
    }

    // A different roughness in site two makes an accidental sites[0] selection visible.
    std::ofstream("two.yml") << doc << replace(replace(site, "gridiv: 1", "gridiv: 2"),
                                                "z0m_in:\n      value: 1.9",
                                                "z0m_in:\n      value: 2.1");
    // Repeated configuration is safe. Pool resizing after use must fail.
    assert(!erf_suews_set_workers(workers, err, sizeof err) && !*err);
    assert(erf_suews_set_workers(workers > 1 ? 1 : 2, err, sizeof err) && *err);
    batch_test<3>();
    if (workers > 1) { batch_test<35>(); }
    std::cout << "PASS worker limits, workers = " << workers << '\n';
    void *ctx = erf_suews_create("two.yml", 2, 300, err, sizeof err);
    assert(ctx && !*err);
    assert(erf_suews_abi_version() == ERF_SUEWS_ABI);
    ErfSuewsMetadata meta{};
    assert(erf_suews_metadata(ctx, nullptr, err, sizeof err) && *err);
    assert(erf_suews_metadata(nullptr, &meta, err, sizeof err) && *err);
    assert(!erf_suews_metadata(ctx, &meta, err, sizeof err) && !*err);
    assert(meta.height_m == 40 && meta.utc_offset_hours == 0);
    const ErfSuewsForcing start = {2012, 366, 23, 55, 3, 75, 8, 1013, 0, 0, 320};
    ErfSuewsFlux out = {};
    assert(erf_suews_step(ctx, nullptr, &out, err, sizeof err) && *err);
    assert(erf_suews_step(ctx, &start, nullptr, err, sizeof err) && *err);
    assert(erf_suews_step(nullptr, &start, &out, err, sizeof err) && *err);
    assert(erf_suews_save(ctx, nullptr, err, sizeof err) && *err);
    assert(erf_suews_save(ctx, "missing/path.json", err, sizeof err) && *err);
    assert(erf_suews_load(ctx, "missing.json", err, sizeof err) && *err);
    assert(!erf_suews_save(ctx, "cold.json", err, sizeof err) && !*err);
    auto reject = [&](const ErfSuewsForcing &f) {
        const auto previous = out;
        assert(erf_suews_step(ctx, &f, &out, err, sizeof err) && *err);
        assert(!std::memcmp(&previous, &out, sizeof out));
    };
    auto f = start;
    f.year = 2011; reject(f);
    f = start; f.minute = 56; reject(f);
    f = start; f.hour = 24; reject(f);
    f = start; f.wind_ms = NAN; reject(f);
    f = start; f.rh_pct = 110; reject(f);
    f = start; f.tair_c = INFINITY; reject(f);
    f = start; f.pressure_hpa = 101.3; reject(f);
    f = start; f.rain_mm = -0.1; reject(f);
    f = start; f.sw_down = -1; reject(f);
    f = start; f.lw_down = -999; reject(f);
    assert(!erf_suews_step(ctx, &start, &out, err, sizeof err) && !*err);
    assert(out.z0m == 2.1);
    reject(start);
    assert(!erf_suews_save(ctx, "good.json", err, sizeof err));
    const auto saved = read("good.json");
    std::ofstream("bad.json") << replace(saved, "\"grid_id\":2", "\"grid_id\":1");
    assert(erf_suews_load(ctx, "bad.json", err, sizeof err) && *err);
    std::ofstream("bad.json") << saved.substr(0, saved.size() / 2);
    assert(erf_suews_load(ctx, "bad.json", err, sizeof err) && *err);
    assert(!erf_suews_save(ctx, "current.json", err, sizeof err));
    assert(saved == read("current.json"));
    f = start; f.year = 2013; f.doy = 1; f.hour = 0; f.minute = 5;
    reject(f);
    f.minute = 0;
    assert(!erf_suews_step(ctx, &f, &out, nullptr, 0));
    assert(!erf_suews_load(ctx, "cold.json", err, sizeof err));
    assert(!erf_suews_step(ctx, &start, &out, err, sizeof err));
    assert(!erf_suews_save(ctx, "current.json", err, sizeof err));
    assert(saved == read("current.json"));
    erf_suews_destroy(ctx);
    erf_suews_destroy(ctx);
    erf_suews_destroy(nullptr);
    reject(start);
    std::ofstream("changed.yml") << read("two.yml") << "\n";
    for (const int grid : {1, 2}) {
        // Reject a different grid with identical YAML, and the same grid with different YAML.
        auto other = erf_suews_create(grid == 1 ? "two.yml" : "changed.yml", grid, 300, err, sizeof err);
        assert(other && other != ctx);
        assert(erf_suews_load(other, "good.json", err, sizeof err) && *err);
        erf_suews_destroy(other);
    }
    auto concurrent = [&start](int grid, double z0m) {
        char error[512] = {};
        auto c = erf_suews_create("two.yml", grid, 300, error, sizeof error);
        assert(c);
        ErfSuewsFlux result;
        assert(!erf_suews_step(c, &start, &result, error, sizeof error));
        assert(result.z0m == z0m);
        erf_suews_destroy(c);
    };
    std::thread a(concurrent, 1, 1.9);
    std::thread b(concurrent, 2, 2.1);
    a.join();
    b.join();
    std::cout << "PASS invalid inputs, concurrent sites, cold restart, rollback and year boundary\n";
}
