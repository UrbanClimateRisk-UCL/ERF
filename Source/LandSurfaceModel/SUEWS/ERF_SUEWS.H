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
    // nvcc names the nested kernel functors in its host registration code.
    // Only their containing type is declared here. Storage remains private.
    struct Batch;

    SuewsSurface ();
    ~SuewsSurface () override;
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

    void Lsm_Validate_LandMask (const amrex::iMultiFab*) const override;
    int Lsm_Data_Size () override { return Count; }
    amrex::MultiFab* Lsm_Data_Ptr (const int& n) override { return &fields.at(n); }
    std::string Lsm_DataName (const int& n) override { return names.at(n); }
    int Lsm_DataIndex (std::string name) override;
    const LandSurfaceExchange* Lsm_Exchange () const override { return &completed; }
    std::optional<AppliedLandFluxes> Lsm_Applied_Fluxes () const override;
    amrex::Geometry Lsm_Geom () override { return surface; }
    bool Get_Update_Status () override
    {
        return stride > 0 && steps > 0 && steps % stride == 0;
    }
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
    // One checkpoint allocation, three disjoint views. Only named exchange
    // components are public. Keep the two last-step fluxes separate.
    amrex::MultiFab snapshot;
    LandSurfaceExchange completed;
    amrex::MultiFab applied_theta, applied_vapour;
    bool applied = false;
    amrex::Geometry surface;
    using Column = std::pair<int,int>;
    using Context = std::unique_ptr<void, decltype(&erf_suews_destroy)>;
    struct ColumnState {
        int grid_id;
        Context context;
    };
    std::map<Column, ColumnState> columns;
    std::unique_ptr<Batch> batch;
    amrex::MultiFab drag;
    // Derived from ERF's static nodal heights on first advance, including after restart.
    amrex::MultiFab terrain;
    amrex::Vector<amrex::Real> prescribed_sw, prescribed_lw, prescribed_rain;
    std::string yaml, grid_file;
    std::time_t epoch{};
    int grid_id{}, steps{}, stride{}, offset{};
    int radiation_stride = 1;
    double dt{}, dz{}, cp{}, height{};
    bool feedback{}, radiation{}, diagnostics{}, metgrid{};

    void init_terrain (const amrex::MultiFab&, const amrex::MultiFab&);
    void apply_fluxes (amrex::MultiFab&, amrex::MultiFab&, amrex::MultiFab&);
    void exchange (const amrex::MultiFab&, const amrex::MultiFab&, const amrex::MultiFab&,
                   const SurfacePrecipAccumulationSource&);
    std::string restart_header (int version) const;
};

#endif
