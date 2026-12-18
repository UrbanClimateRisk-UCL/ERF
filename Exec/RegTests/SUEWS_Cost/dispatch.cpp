// Compare scalar and batch dispatch with two sets of independent handles.
// Both use the same worker pool and sequence of wet and dry steps.
#include <erf_suews.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using Clock = std::chrono::steady_clock;
using Context = std::unique_ptr<void, decltype(&erf_suews_destroy)>;

static void measure (const char* yaml, int n)
{
    char error[1024]{};
    std::vector<Context> columns;
    std::vector<void*> handles;
    for (int i = 0; i < 2*n; ++i) {
        auto p = erf_suews_create(yaml, 1, 300, error, sizeof error);
        if (!p) { throw std::runtime_error(error); }
        columns.emplace_back(p, erf_suews_destroy);
        if (i >= n) { handles.push_back(p); }
    }
    std::vector<ErfSuewsForcing> in(n);
    std::vector<ErfSuewsFlux> a(n), b(n);
    std::vector<double> scalar, batch, ratio;
    for (int step = 1; step <= 36; ++step) {
        for (int i = 0; i < n; ++i) {
            in[i] = {2012, 1, 5*step/60, 5*step%60, 3.0+0.01*(i%10), 75., 8., 1013.,
                     step == 9 ? 0.2 : 0., 0., 320.};
        }
        // Alternate the order to avoid consistently warming caches for one path.
        double us[2]{};
        for (int pass = 0; pass < 2; ++pass) {
            const int id = (step+pass)%2;
            const auto start = Clock::now();
            if (id == 0) {
                for (int i = 0; i < n; ++i) {
                    if (erf_suews_step(columns[i].get(), &in[i], &a[i], error, sizeof error)) {
                        throw std::runtime_error(error);
                    }
                }
            } else {
                size_t failed = 0;
                if (erf_suews_step_batch(n, handles.data(), in.data(), b.data(),
                                         &failed, error, sizeof error)) {
                    throw std::runtime_error(error);
                }
            }
            us[id] = std::chrono::duration<double, std::micro>(Clock::now() - start).count();
        }
        static_assert(sizeof(ErfSuewsFlux) == 14*sizeof(double));
        if (std::memcmp(a.data(), b.data(), n*sizeof(a[0])) || !std::isfinite(a.front().qh)) {
            throw std::runtime_error("SUEWS batch differs from scalar execution");
        }
        if (step > 5) {
            scalar.push_back(us[0]);
            batch.push_back(us[1]);
            ratio.push_back(us[0]/us[1]);
        }
    }
    auto median = [](std::vector<double>& x) {
        std::sort(x.begin(), x.end());
        return x.at(x.size()/2);
    };
    std::printf("%d,%.3f,%.3f,%.4f,%d\n", n, median(scalar), median(batch),
                median(ratio), n*36*14);
}

int main (int argc, char** argv)
try {
    if (argc < 2 || argc > 3) { throw std::runtime_error("usage: dispatch grid1.yml [workers]"); }
    const int workers = argc == 3 ? std::stoi(argv[2]) : 1;
    char err[512]{};
    if (erf_suews_set_workers(workers, err, sizeof err)) {
        throw std::runtime_error(err);
    }
    std::fprintf(stderr, "SUEWS workers: %d\n", workers);
    std::puts("columns,scalar_us,batch_us,median_paired_speedup,values_compared");
    for (int n : {1, 16, 64, 256, 864}) { measure(argv[1], n); }
    return 0;
} catch (std::exception const& e) {
    std::fprintf(stderr, "SUEWS dispatch measurement failed: %s\n", e.what());
    return 1;
}
