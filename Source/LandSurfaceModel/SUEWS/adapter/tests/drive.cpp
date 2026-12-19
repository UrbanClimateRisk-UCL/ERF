// A native, process-restartable C ABI client. Each input row contains the
// column index followed by one forcing record. Emit 17 digits for round trips.
#include <erf_suews.h>
#include <iomanip>
#include <iostream>
#include <memory>
#include <string>
#include <vector>

int main(int argc, char **argv)
{
    // YAML, column count, save prefix, load prefix or "-", optional --batch [workers].
    const bool batch = (argc == 6 || argc == 7) && std::string(argv[5]) == "--batch";
    if (argc != 5 && !batch) return 2;
    using Column = std::unique_ptr<void, decltype(&erf_suews_destroy)>;
    std::vector<Column> columns;
    char err[1024];
    if (argc == 7 && erf_suews_set_workers(std::stoi(argv[6]), err, sizeof err)) {
        std::cerr << err << '\n';
        return 1;
    }
    const auto file = [](const char *prefix, int i) {
        return std::string(prefix) + std::to_string(i) + ".json";
    };
    const int n = std::stoi(argv[2]);
    if (n < 1) return 2;
    columns.reserve(n);
    if (batch) {
        std::vector<const char*> paths(n, argv[1]);
        std::vector<int> ids(n, 1);
        std::vector<void*> contexts(n);
        size_t failed;
        if (erf_suews_create_batch(n, paths.data(), ids.data(), 300, contexts.data(),
                                   &failed, err, sizeof err)) {
            std::cerr << "create column " << failed << " " << err << '\n';
            return 1;
        }
        for (auto p : contexts) columns.emplace_back(p, erf_suews_destroy);
    } else {
        for (int i = 0; i < n; ++i) {
            auto p = erf_suews_create(argv[1], 1, 300, err, sizeof err);
            if (!p) {
                std::cerr << err << '\n';
                return 1;
            }
            columns.emplace_back(p, erf_suews_destroy);
        }
    }
    for (int i = 0; i < n; ++i) {
        if (std::string(argv[4]) != "-" &&
            erf_suews_load(columns[i].get(), file(argv[4], i).c_str(), err, sizeof err)) {
            std::cerr << err << '\n';
            return 1;
        }
    }

    std::cout << std::setprecision(17);
    const auto emit = [](int i, const ErfSuewsFlux& x) {
        std::cout << i << ' ' << x.qh << ' ' << x.qe << ' ' << x.qs << ' ' << x.qn
                  << ' ' << x.qf << ' ' << x.evap_mm << ' ' << x.runoff_mm << ' ' << x.tsurf_c
                  << ' ' << x.albedo << ' ' << x.z0m << ' ' << x.zdm << ' ' << x.ustar
                  << ' ' << x.lw_up << ' ' << x.sw_up << '\n';
    };
    std::vector<void*> handles;
    std::vector<int> order;
    std::vector<ErfSuewsForcing> rows;
    std::vector<ErfSuewsFlux> results(columns.size());
    int i;
    while (std::cin >> i) {
        ErfSuewsForcing f;
        if (!(std::cin >> f.year >> f.doy >> f.hour >> f.minute >> f.wind_ms >> f.rh_pct
                      >> f.tair_c >> f.pressure_hpa >> f.rain_mm >> f.sw_down >> f.lw_down)) return 2;
        if (batch) {
            handles.push_back(columns.at(i).get());
            order.push_back(i);
            rows.push_back(f);
            if (rows.size() < columns.size()) continue;
            size_t failed;
            if (erf_suews_step_batch(rows.size(), handles.data(), rows.data(), results.data(),
                                     &failed, err, sizeof err)) {
                std::cerr << "batch entry " << failed << " " << err << '\n';
                return 1;
            }
            for (size_t k = 0; k < rows.size(); ++k) emit(order[k], results[k]);
            rows.clear();
            order.clear();
            handles.clear();
        } else {
            ErfSuewsFlux x;
            if (erf_suews_step(columns.at(i).get(), &f, &x, err, sizeof err)) {
                std::cerr << "column " << i << " day " << f.doy << " " << f.hour << ":"
                          << f.minute << " " << err << '\n';
                return 1;
            }
            emit(i, x);
        }
    }
    if (!std::cin.eof() || !rows.empty()) return 2;
    for (std::size_t j = 0; j < columns.size(); ++j) {
        if (erf_suews_save(columns[j].get(), file(argv[3], j).c_str(), err, sizeof err)) {
            std::cerr << err << '\n';
            return 1;
        }
    }
    return 0;
}
