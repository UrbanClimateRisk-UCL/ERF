#include <array>
#include <filesystem>
#include <fstream>
#include <string>
#include <utility>

#include <AMReX_FArrayBox.H>
#include <AMReX_Gpu.H>
#include <gtest/gtest.h>

#include "ERF_ReadFromERFBdy.H"
#include "ERF_WriteERFBdy.H"

namespace
{

class ScopedTestDirectory
{
public:
    explicit ScopedTestDirectory (std::filesystem::path path)
        : m_path(std::move(path))
    {
        std::filesystem::remove_all(m_path);
        std::filesystem::create_directories(m_path / "Time_000000");
    }

    ~ScopedTestDirectory () { std::filesystem::remove_all(m_path); }

    const std::filesystem::path& path () const { return m_path; }

private:
    std::filesystem::path m_path;
};

void write_boundary_fab (const std::filesystem::path& filename, amrex::Real value)
{
    const amrex::Box bx(amrex::IntVect(-1, 0, 0), amrex::IntVect(0, 1, 1));
    amrex::FArrayBox fab(bx, 1, amrex::The_Pinned_Arena());
    fab.template setVal<amrex::RunOn::Host>(value);
    std::ofstream ofs(filename, std::ios::out | std::ios::binary);
    fab.writeOn(ofs);
}

// NVCC cannot compile an extended device lambda in GoogleTest's private TestBody.
void sample_boundary_values (amrex::Real* observed,
                             amrex::Array4<const amrex::Real> xlo,
                             amrex::Array4<const amrex::Real> xhi,
                             amrex::Array4<const amrex::Real> ylo,
                             amrex::Array4<const amrex::Real> yhi)
{
    amrex::ParallelFor(1, [=] AMREX_GPU_DEVICE (int) noexcept {
        observed[0] = xlo(-1, 0, 0);
        observed[1] = xhi(-1, 0, 0);
        observed[2] = ylo(-1, 0, 0);
        observed[3] = yhi(-1, 0, 0);
    });
}

} // namespace

TEST(ReadERFBdy, SelectsBoundaryWindowAtSimulationStart)
{
    const auto initial = erfbdy_time_bracket(1342742400.0, 1342569600.0,
                                              1343077200.0, 10800.0, 48);
    EXPECT_EQ(initial.first, 16);
    EXPECT_EQ(initial.second, 17);

    const auto endpoint = erfbdy_time_bracket(1343077200.0, 1342569600.0,
                                               1343077200.0, 10800.0, 48);
    EXPECT_EQ(endpoint.first, 47);
    EXPECT_EQ(endpoint.second, 47);
}

TEST(ReadERFBdy, KeepsPersistentBoundaryDataDeviceAccessible)
{
    ScopedTestDirectory test_dir(
        std::filesystem::current_path() / "erf-erfbdy-read-device-test");
    const auto time_dir = test_dir.path() / "Time_000000";

    write_boundary_fab(time_dir / "BdyData_xlo_var0", amrex::Real(1.0));
    write_boundary_fab(time_dir / "BdyData_xhi_var0", amrex::Real(2.0));
    write_boundary_fab(time_dir / "BdyData_ylo_var0", amrex::Real(3.0));
    write_boundary_fab(time_dir / "BdyData_yhi_var0", amrex::Real(4.0));

    amrex::Vector<amrex::Vector<amrex::FArrayBox>> xlo(1), xhi(1), ylo(1), yhi(1);
    read_from_erfbdy(0, test_dir.path().string(), xlo, xhi, ylo, yhi, 1, 1);

    EXPECT_EQ(xlo[0][0].arena(), amrex::The_Arena());
    EXPECT_EQ(xhi[0][0].arena(), amrex::The_Arena());
    EXPECT_EQ(ylo[0][0].arena(), amrex::The_Arena());
    EXPECT_EQ(yhi[0][0].arena(), amrex::The_Arena());

    amrex::Gpu::DeviceVector<amrex::Real> observed_device(4);
    sample_boundary_values(observed_device.data(),
                           xlo[0][0].const_array(), xhi[0][0].const_array(),
                           ylo[0][0].const_array(), yhi[0][0].const_array());

    std::array<amrex::Real, 4> observed_host{};
    amrex::Gpu::copy(amrex::Gpu::deviceToHost,
                     observed_device.begin(), observed_device.end(),
                     observed_host.begin());
    EXPECT_EQ(observed_host[0], amrex::Real(1.0));
    EXPECT_EQ(observed_host[1], amrex::Real(2.0));
    EXPECT_EQ(observed_host[2], amrex::Real(3.0));
    EXPECT_EQ(observed_host[3], amrex::Real(4.0));
}

// Motivation: InitERFBdyFile must write the physical-velocity marker and
// read_times_from_erfbdy must distinguish marked caches from unmarked legacy
// caches so WRFInput never silently ingests map-factor-scaled (U/m, V/m) data
// while legacy Metgrid caches (already physical) remain readable.
TEST(ReadERFBdy, ValidatesPhysicalVelocityHeaderMarker)
{
    ScopedTestDirectory marked_dir(
        std::filesystem::current_path() / "erf-erfbdy-marked-header-test");
    const amrex::Vector<double> times{1000.0, 4600.0};
    const amrex::Box dom(amrex::IntVect(0, 0, 0), amrex::IntVect(3, 3, 2));
    InitERFBdyFile(marked_dir.path().string(), 2, times, dom, 8, 5);

    EXPECT_TRUE(erfbdy_header_has_physical_velocity_marker(marked_dir.path().string()));

    int ntimes = 0, nvars = 0, real_width = 0;
    amrex::Vector<double> read_times;
    double t_start = 0.0, t_final = 0.0;
    const double dt = read_times_from_erfbdy(
        marked_dir.path().string(), ntimes, nvars, real_width,
        read_times, t_start, t_final, /*require_physical_velocity_marker=*/true);
    EXPECT_EQ(ntimes, 2);
    EXPECT_EQ(nvars, 8);
    EXPECT_EQ(real_width, 5);
    EXPECT_DOUBLE_EQ(dt, 3600.0);
    EXPECT_DOUBLE_EQ(t_start, 1000.0);
    EXPECT_DOUBLE_EQ(t_final, 4600.0);

    ScopedTestDirectory legacy_dir(
        std::filesystem::current_path() / "erf-erfbdy-legacy-header-test");
    {
        std::ofstream hdr(legacy_dir.path() / "Header", std::ofstream::out | std::ofstream::trunc);
        hdr << "ERFBdy file for ERF\n"
            << "2\n8\n5\n"
            << "1000 4600\n"
            << "0 0 0\n3 3 2\n";
    }
    EXPECT_FALSE(erfbdy_header_has_physical_velocity_marker(legacy_dir.path().string()));
    const double dt_legacy = read_times_from_erfbdy(
        legacy_dir.path().string(), ntimes, nvars, real_width,
        read_times, t_start, t_final, /*require_physical_velocity_marker=*/false);
    EXPECT_DOUBLE_EQ(dt_legacy, 3600.0);
}
