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
    if (argc != 5) return 2; // YAML, column count, save prefix, load prefix or "-"
    using Column = std::unique_ptr<void, decltype(&erf_suews_destroy)>;
    std::vector<Column> columns;
    char err[1024];
    const auto file = [](const char *prefix, int i) {
        return std::string(prefix) + std::to_string(i) + ".json";
    };
    for (int i = 0; i < std::stoi(argv[2]); ++i) {
        columns.emplace_back(erf_suews_create(argv[1], 1, 300, err, sizeof err), erf_suews_destroy);
        if (!columns.back() ||
            (std::string(argv[4]) != "-" &&
             erf_suews_load(columns.back().get(), file(argv[4], i).c_str(), err, sizeof err))) {
            std::cerr << err << '\n';
            return 1;
        }
    }

    std::cout << std::setprecision(17);
    int i;
    while (std::cin >> i) {
        ErfSuewsForcing f;
        if (!(std::cin >> f.year >> f.doy >> f.hour >> f.minute >> f.wind_ms >> f.rh_pct
                      >> f.tair_c >> f.pressure_hpa >> f.rain_mm >> f.sw_down >> f.lw_down)) return 2;
        ErfSuewsFlux x;
        if (erf_suews_step(columns.at(i).get(), &f, &x, err, sizeof err)) {
            std::cerr << "column " << i << " day " << f.doy << " " << f.hour << ":"
                      << f.minute << " " << err << '\n';
            return 1;
        }
        std::cout << i << ' ' << x.qh << ' ' << x.qe << ' ' << x.qs << ' ' << x.qn
                  << ' ' << x.qf << ' ' << x.evap_mm << ' ' << x.runoff_mm << ' ' << x.tsurf_c
                  << ' ' << x.albedo << ' ' << x.z0m << ' ' << x.zdm << ' ' << x.ustar
                  << ' ' << x.lw_up << ' ' << x.sw_up << '\n';
    }
    if (!std::cin.eof()) return 2;
    for (std::size_t j = 0; j < columns.size(); ++j) {
        if (erf_suews_save(columns[j].get(), file(argv[3], j).c_str(), err, sizeof err)) {
            std::cerr << err << '\n';
            return 1;
        }
    }
    return 0;
}
