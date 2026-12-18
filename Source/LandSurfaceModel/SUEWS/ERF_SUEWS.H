#ifndef ERF_SUEWS_H
#define ERF_SUEWS_H

#include <ERF_NullSurf.H>
#include <erf_suews.h>
#include <array>
#include <ctime>
#include <map>
#include <memory>

// One adapter context per horizontal cell, independent of AMReX box order.
class SuewsSurface final : public NullSurf {
public:
    SuewsSurface ();
    void Define (SolverChoice&) override;
    void Init (const int&, const amrex::MultiFab&, const amrex::Geometry&,
               const amrex::Geometry&, amrex::Vector<amrex::BCRec>&,
               amrex::IntVect&, const amrex::Real&,
               amrex::Vector<amrex::Vector<std::string>>&) override;
    void Advance_With_State (const int&, amrex::MultiFab&, amrex::MultiFab&,
                             amrex::MultiFab&, amrex::MultiFab*, amrex::MultiFab*,
                             const SurfacePrecipAccumulationSources&, const amrex::Real&,
                             const amrex::Real&, const int&, const bool,
                             const amrex::MultiFab*) override;

    int Lsm_Data_Size () override { return Count; }
    amrex::MultiFab* Lsm_Data_Ptr (const int& n) override { return &fields.at(n); }
    std::string Lsm_DataName (const int& n) override { return names.at(n); }
    int Lsm_DataIndex (std::string name) override;
    const LandSurfaceExchange* Lsm_Exchange () const override { return &completed; }
    std::optional<AppliedLandFluxes> Lsm_Applied_Fluxes () const override;
    amrex::Geometry Lsm_Geom () override { return surface; }
    int Get_LSM_Step () const override { return steps; }
    void Set_LSM_Step (int n) override { steps = n; }
    std::string Lsm_Restart_Name () const override { return "suews_restart"; }
    void Write_Lsm_Restart (const std::string&) const override;
    void Read_Lsm_Restart (const std::string&, int) override;

private:
    // ERF writes these fields with the atmospheric checkpoint. Include partial
    // interval sums so even an exchange interrupted mid-window is reproducible.
    enum Field { Tskin, Albedo, SW, LW, SumSW, SumLW, RainBase,
                 QH, Evap, Ustar, HeatAdded, WaterAdded, Count };
    static const std::array<std::string, Count> names;
    std::array<amrex::MultiFab, Count> fields;
    // Do not expose rolling sums as completed exchanges. The last two
    // components store the most recent ERF-step conservative fluxes.
    LandSurfaceExchange completed;
    amrex::MultiFab applied_theta, applied_vapour;
    bool applied = false;
    amrex::Geometry surface;
    using Column = std::pair<int,int>;
    using Context = std::unique_ptr<void, decltype(&erf_suews_destroy)>;
    std::map<Column, Context> columns;
    amrex::MultiFab drag;
    amrex::Vector<amrex::Real> prescribed_sw, prescribed_lw, prescribed_rain;
    std::string yaml;
    std::time_t epoch{};
    int grid_id{}, steps{}, stride{}, offset{};
    double dt{}, dz{}, cp{}, height{};
    bool feedback{}, radiation{}, diagnostics{};

    void apply_fluxes (amrex::MultiFab&, amrex::MultiFab&, amrex::MultiFab&);
    void exchange (const amrex::MultiFab&, const amrex::MultiFab&, const amrex::MultiFab&,
                   const SurfacePrecipAccumulationSource&);
    std::string restart_header (int version) const;
};

#endif
