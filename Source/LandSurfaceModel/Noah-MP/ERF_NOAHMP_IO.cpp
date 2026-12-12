/*
 * Driver-owned I/O for the ERF Noah-MP interface: the per-step land plotfile
 * and checkpoint/restart of the full Noah-MP prognostic state (plus the precip
 * snapshots).
 */

#include <algorithm>
#include <fstream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <AMReX_VisMF.H>
#include <AMReX_Utility.H>

#include <ERF_NOAHMP.H>

using namespace amrex;

// See ERF_NOAHMP.H.
void
NOAHMP::with_land_comm (const std::function<void(NoahmpIO_type&)>& fn) const
{
    auto& blocks = const_cast<NoahmpIO_vector&>(noahmpio_vect);
#ifdef AMREX_USE_MPI
    const int color = blocks.empty() ? MPI_UNDEFINED : 1;
    MPI_Comm land_comm = MPI_COMM_NULL;
    MPI_Comm_split(ParallelDescriptor::Communicator(), color,
                   ParallelDescriptor::MyProc(), &land_comm);
    if (land_comm == MPI_COMM_NULL) return; // land-free rank
    const int land_comm_f = static_cast<int>(MPI_Comm_c2f(land_comm));
    for (NoahmpIO_type& noahmpio : blocks) {
        const int saved = noahmpio.comm;
        noahmpio.comm   = land_comm_f;
        fn(noahmpio);
        noahmpio.comm   = saved;
    }
    MPI_Comm_free(&land_comm);
#else
    for (NoahmpIO_type& noahmpio : blocks) {
        fn(noahmpio);
    }
#endif
}

// Per-step NetCDF land output; cadence owned by the caller. Fans out over the local
// boxes.
void
NOAHMP::Plot_Landfile (const int& nstep)
{
    with_land_comm([nstep](NoahmpIO_type& noahmpio) { noahmpio.WriteLand(nstep); });
}

// Write/read the full NoahMP prognostic state to/from a NetCDF restart dir so a
// restart reproduces a cold-start trajectory bitwise (#3255).
void
NOAHMP::Write_Lsm_Restart (const std::string& dir) const
{
    // NetCDF (land-owning ranks) and VisMF below (full communicator) are separate
    // collective scopes; a land-free early `return` here would skip the VisMF call.
    with_land_comm([&dir](NoahmpIO_type& noahmpio) { noahmpio.WriteRestart(dir); });

    // Also save the precip snapshots so the next land call after restart differences
    // against the same baseline (no precip dropped or double-counted). If a checkpoint
    // is written after restart before the next land call, persist the staged
    // m_precip_accum_restored snapshot so the pending baseline is never lost.
    std::vector<int> written_slots;
    for (int s(0); s < NoahmpPrecipSlot::NumSlots; ++s) {
        const MultiFab* snap = nullptr;
        if (m_lev < int(m_precip_accum_prev.size()) && m_precip_accum_prev[m_lev][s]) {
            snap = m_precip_accum_prev[m_lev][s].get();
        } else if (m_precip_accum_restored[s]) {
            snap = m_precip_accum_restored[s].get();
        }
        if (snap != nullptr) {
            amrex::VisMF::Write(*snap, m_precip_snapshot_name(dir, m_lev, s));
            written_slots.push_back(s);
        }
    }
    if (amrex::ParallelDescriptor::IOProcessor()) {
        const std::string manifest_path = dir + "/precip_slots_lev" + std::to_string(m_lev) + ".txt";
        std::ofstream mf_manifest(manifest_path, std::ofstream::out | std::ofstream::trunc);
        mf_manifest << written_slots.size();
        for (int s : written_slots) { mf_manifest << " " << s; }
        mf_manifest << "\n";
        mf_manifest.flush();
        if (!mf_manifest.good()) {
            amrex::Abort("NOAHMP::Write_Lsm_Restart: failed to write precip slot manifest " + manifest_path);
        }
    }
}

void
NOAHMP::Read_Lsm_Restart (const std::string& dir, bool strict)
{
    // Same collective-scope split as Write_Lsm_Restart. Forward strict policy
    // across the ABI so Fortran ReadRestart enforces/relaxes optional & urban checks.
    with_land_comm([&dir, strict](NoahmpIO_type& noahmpio) {
        noahmpio.STRICT_RESTART = strict ? 1 : 0;
        noahmpio.ReadRestart(dir);
    });

    // Read precip-slot manifest if present so strict restarts can fail closed on
    // any missing, duplicate, or truncated precipitation snapshot file.
    const std::string manifest_path = dir + "/precip_slots_lev" + std::to_string(m_lev) + ".txt";
    std::vector<int> expected_slots;
    if (amrex::FileExists(manifest_path)) {
        amrex::Vector<char> buf;
        amrex::ParallelDescriptor::ReadAndBcastFile(manifest_path, buf);
        std::istringstream iss(std::string(buf.dataPtr()));
        int nslots = -1;
        if (!(iss >> nslots) || nslots < 0 || nslots > NoahmpPrecipSlot::NumSlots) {
            if (strict) {
                amrex::Abort("NOAHMP::Read_Lsm_Restart: corrupt precip slot manifest " + manifest_path);
            }
        } else {
            for (int i = 0; i < nslots; ++i) {
                int s = -1;
                if (!(iss >> s) || s < 0 || s >= NoahmpPrecipSlot::NumSlots) {
                    if (strict) {
                        amrex::Abort("NOAHMP::Read_Lsm_Restart: truncated precip slot manifest " + manifest_path);
                    }
                    break;
                }
                if (std::find(expected_slots.begin(), expected_slots.end(), s) != expected_slots.end()) {
                    if (strict) {
                        amrex::Abort("NOAHMP::Read_Lsm_Restart: duplicate slot ID in precip manifest " + manifest_path);
                    }
                    continue;
                }
                expected_slots.push_back(s);
            }
        }
    } else if (strict) {
        amrex::Abort("NOAHMP::Read_Lsm_Restart: missing required precip slot manifest " + manifest_path);
    }

    // Read saved precip snapshots into a staging store; the first Advance copies them
    // into the live snapshots. Legacy checkpoints lack the files -> Advance cold-seeds.
    for (int s(0); s < NoahmpPrecipSlot::NumSlots; ++s) {
        const std::string name = m_precip_snapshot_name(dir, m_lev, s);
        if (amrex::FileExists(name + "_H")) {
            auto mf = std::make_unique<amrex::MultiFab>();
            amrex::VisMF::Read(*mf, name);
            m_precip_accum_restored[s] = std::move(mf);
        } else if (strict &&
                   std::find(expected_slots.begin(), expected_slots.end(), s) != expected_slots.end()) {
            amrex::Abort("NOAHMP::Read_Lsm_Restart: missing required precip snapshot " + name + "_H");
        }
    }
}
