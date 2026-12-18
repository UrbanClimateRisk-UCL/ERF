// Measure a serial batch of independent SUEWS columns. Optional copies
// measure the ABI payload only, without ERF packing or GPU kernels.
#include <erf_suews.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <memory>
#include <stdexcept>
#include <vector>
#ifdef MEASURE_TRANSFERS
#include <cuda_runtime_api.h>
#endif

using Clock = std::chrono::steady_clock;
using Column = std::unique_ptr<void, decltype(&erf_suews_destroy)>;

static double elapsed_us(Clock::time_point start)
{
    return std::chrono::duration<double, std::micro>(Clock::now() - start).count();
}

static double median(std::vector<double> samples)
{
    std::sort(samples.begin(), samples.end());
    return samples.at(samples.size()/2);
}

#ifdef MEASURE_TRANSFERS
static void check(cudaError_t status)
{
    if (status != cudaSuccess) { throw std::runtime_error(cudaGetErrorString(status)); }
}

// Time an entire incoming forcing batch followed by the outgoing flux batch.
// Synchronise both directions to capture any asynchronous host staging.
static double copies_us(std::vector<ErfSuewsForcing>& in, const std::vector<ErfSuewsFlux>& out)
{
    const auto isize = in.size()*sizeof(in[0]);
    const auto osize = out.size()*sizeof(out[0]);
    void* device = nullptr;
    check(cudaMalloc(&device, isize + osize));
    std::unique_ptr<void, decltype(&cudaFree)> memory(device, cudaFree);
    auto* flux = static_cast<char*>(device) + isize;
    check(cudaMemcpy(device, in.data(), isize, cudaMemcpyHostToDevice));
    check(cudaDeviceSynchronize());
    std::vector<double> samples;
    for (int repeat = 0; repeat < 105; ++repeat) {
        auto start = Clock::now();
        check(cudaMemcpy(in.data(), device, isize, cudaMemcpyDeviceToHost));
        check(cudaMemcpy(flux, out.data(), osize, cudaMemcpyHostToDevice));
        check(cudaDeviceSynchronize());
        const auto us = elapsed_us(start);
        if (repeat >= 4) { samples.push_back(us); }
    }
    return median(samples);
}
#endif

static void run(const char* yaml, int n)
{
    char error[2048] = {};
    std::vector<Column> columns;
    std::vector<ErfSuewsForcing> in(n);
    std::vector<ErfSuewsFlux> out(n);
    std::vector<double> samples;
    columns.reserve(n);
    auto start = Clock::now();
    for (int i = 0; i < n; ++i) {
        columns.emplace_back(erf_suews_create(yaml, 1, 300, error, sizeof(error)), erf_suews_destroy);
        if (!columns.back()) { throw std::runtime_error(error); }
    }
    const auto init = elapsed_us(start);
    double checksum = 0;
    for (int step = 1; step <= 36; ++step) {
        const int minutes = 5*step;
        for (int i = 0; i < n; ++i) {
            in[i] = {2012, 1, minutes/60, minutes%60, 3.0+0.01*(i%10), 75., 8., 1013.,
                     step == 9 ? 0.2 : 0., 0., 320.};
        }
        start = Clock::now();
        for (int i = 0; i < n; ++i) {
            if (erf_suews_step(columns[i].get(), &in[i], &out[i], error, sizeof(error))) {
                throw std::runtime_error(error);
            }
        }
        const auto us = elapsed_us(start);
        if (step > 5) { samples.push_back(us); }
        for (auto const& f : out) { checksum += f.qh + f.qe; }
    }
    if (!std::isfinite(checksum) || checksum == 0.) { throw std::runtime_error("invalid flux sum"); }
    const auto batch = median(samples);
    std::printf("%d,%.3f,%.3f,%.3f,%.9g", n, init, batch, batch/n, checksum);
#ifdef MEASURE_TRANSFERS
    std::printf(",%.3f", copies_us(in, out));
#endif
    std::puts("");
}

int main(int argc, char** argv)
try {
    if (argc != 2) { throw std::runtime_error("provide one resolved YAML for grid 1, dt=300 s"); }
    std::printf("columns,init_us,batch_us,us_per_column,flux_sum");
#ifdef MEASURE_TRANSFERS
    std::printf(",copy_pair_us");
#endif
    std::puts("");
    for (int n : {1, 16, 64, 256}) { run(argv[1], n); }
    return 0;
} catch (std::exception const& e) {
    std::fprintf(stderr, "SUEWS measurement failed: %s\n", e.what());
    return 1;
}
