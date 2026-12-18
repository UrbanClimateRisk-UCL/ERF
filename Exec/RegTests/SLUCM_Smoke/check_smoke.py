#!/usr/bin/env python3
"""Check the SLUCM urban run against the bulk-urban control.

Reads the Noah-MP land NetCDF output (``lnd<step>/Level_0.nc``) written by
``NoahmpWriteLandMod.F90`` from both run directories laid down by
``run_smoke.sh`` and checks that

1. both runs produced the full set of land samples and every field is finite;
2. ``FRC_URB2D`` survives the whole path -- wrfinput -> ERF -> Noah-MP -- and
   the urban diagnostics appear only when ``SF_URBAN_PHYSICS = 1``;
3. the SLUCM tile closes its own surface energy budget,
   ``RN_URB = SH_URB + LH_URB - G_URB`` (``urban()`` defines
   ``G = -FLXG*697.7*60``, hence the minus sign);
4. Noah-MP's bulk budget still closes on the rural cells,
   ``RN = SH + LH + G + CANHS``, in both runs;
5. the urban cells respond to the urban tile -- surface temperature, ground
   flux, sensible heat, momentum stress and roughness all move away from the
   control;
6. that response stays localised on the urban cells -- rural roughness is
   bit-identical, and the rural flux response stays far below the urban one.

Exit status is 0 only if every assertion holds.

Two things are worth knowing before reading a residual out of this file.

*The blend does not cover the radiation diagnostics.*  ``NoahmpUrbanDriverMain``
overwrites ``HFX``/``LH``/``GRDFLX``/``TSK``/``EMISS``/``ALBEDO``/``TAU_*``
with tile-weighted values but leaves ``FSAXY``/``FIRAXY``/``SAGXY``/``SAVXY`` as
the *rural tile's*.  So ``FSAXY - FIRAXY`` is not the blended cell's net
radiation and combining it with the blended fluxes on an urban cell leaves a
residual of order ``FRC * (RN_rural - RN_urban)`` -- around 5% of RN in this
case -- which says nothing about whether SLUCM conserves energy.  That is why
check 3 uses ``RN_URB2D`` and friends, which are ``urban()``'s own budget terms.

*Index convention.*  The Fortran writer declares its variables ``(/nx, ny/)``
and the netCDF Fortran API reverses dimension order, so on disk -- and
therefore in numpy -- these arrays are ``[j, i]``.  The wrfinput fields are
written ``("Time", "south_north", "west_east")``, i.e. ``[0, j, i]``.  Both are
indexed the same way and no transpose is needed.
"""

from __future__ import annotations

import argparse
import glob
import os
import re
import sys

import numpy as np
from netCDF4 import Dataset

# Fields checked for finiteness in every sample of both runs.
FINITE_FIELDS = [
    "TSK", "HFX", "LH", "GRDFLX", "FIRAXY", "FSAXY", "SAGXY", "SAVXY",
    "EMISS", "TAU_EW", "TAU_NS", "Z0", "ZNT", "TSLB", "SMOIS", "TRADXY",
]

# Diagnostics that exist only under SF_URBAN_PHYSICS > 0.
URBAN_DIAGS = ["SH_URB2D", "LH_URB2D", "G_URB2D", "RN_URB2D", "TS_URB2D",
               "UST_URB2D", "FRC_URB2D", "UTYPE_URB2D", "TH2_URB2D", "Q2_URB2D"]

# Land-output fields that exist only with the urban NbS on (TREEOPTION = 1),
# and the matching 2-D plot names.
NBS_DIAGS = ["TT_URB2D", "TVG_URB2D", "ET_TREE_URB2D", "ET_VG_URB2D"]
NBS_PLOT2D = {
    "noahmp_urban_tree_temperature": "TT_URB2D",
    "noahmp_urban_vegetated_ground_temperature": "TVG_URB2D",
    "noahmp_urban_tree_evapotranspiration": "ET_TREE_URB2D",
    "noahmp_urban_vegetated_ground_evapotranspiration": "ET_VG_URB2D",
}

# (field, minimum |urban - control| required on urban cells, units)
# Thresholds sit far above round-off and far below "the physics blew up": the
# point is to catch a silently inert urban tile, not to pin numbers that a
# legitimate physics change would move.
URBAN_RESPONSE = [
    ("TSK",    1.0e-3, "K"),
    ("GRDFLX", 1.0e-1, "W m^-2"),
    ("HFX",    1.0e-1, "W m^-2"),
    ("TAU_EW", 1.0e-4, "Pa"),
    ("ZNT",    1.0e-4, "m"),
]

# Fields the locality check is run on.  LH is deliberately absent: the SLUCM
# tile returns LH_URB = 0 on a dry canyon and the bulk-urban control returns
# LH = 0 outright, so the urban-cell change in LH is only the 1 - FRC rural
# remnant (~20 W m^-2 here) -- the same order as the rural cells' own
# atmospheric response.  It carries no locality signal in a dry case, and
# asserting on it would just be asserting on the moisture state of the fixture.
LOCALITY_FIELDS = ["TSK", "HFX", "GRDFLX", "TAU_EW", "TAU_NS", "ZNT"]

# Absolute tolerances, W m^-2.  Both budgets are evaluated in single precision
# (the land file is NF90_FLOAT) on terms of order 1000, so ~1e-1 is the
# representation floor, not a slack allowance.
TILE_CLOSURE_TOL = 1.0
BULK_CLOSURE_TOL = 1.0

# How much larger the urban-cell response must be than the rural-cell response.
# The rural response is real physics (see check 6), so this is a contrast
# requirement, not a tolerance. At the first post-init firing (step 300, ~0.3 dx
# advection), every field stays sharply concentrated on the urban block (>= 3x).
# By step 1800 (~1.8 dx westerly advection at the true 50 m first-level forcing
# height), the momentum wake spreads into adjacent downwind rural cells, so the
# late-time contrast floor is 2x while ZNT must stay bit-identically 0 off urban.
LOCALITY_RATIO_EARLY = 3.0
LOCALITY_RATIO_LATE = 2.0

# Expected land output step sequence for inputs_slucm (max_step=1800, plot_int_1=300).
EXPECTED_STEPS = [0, 300, 600, 900, 1200, 1500, 1800]
EARLY_STEP = 300
LATE_STEP = 1800


def land_samples(rundir: str) -> list[tuple[int, str]]:
    """Return [(step, path)] for every lnd<step>/Level_0.nc, ordered by step."""
    out = []
    for d in glob.glob(os.path.join(rundir, "lnd*")):
        m = re.match(r"lnd(\d+)$", os.path.basename(d))
        f = os.path.join(d, "Level_0.nc")
        if m and os.path.isfile(f):
            out.append((int(m.group(1)), f))
    return sorted(out)


def read(path: str, names=None) -> dict:
    with Dataset(path) as nc:
        keys = list(nc.variables) if names is None else \
            [n for n in names if n in nc.variables]
        return {n: np.array(nc.variables[n][:], dtype=np.float64) for n in keys}


def variables(path: str) -> list[str]:
    with Dataset(path) as nc:
        return list(nc.variables)


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--work", required=True,
                   help="directory laid down by run_smoke.sh")
    p.add_argument("--allow-no-plt2d", action="store_true",
                   help="explicitly skip 2-D NetCDF temperature_2m/q2m blending checks")
    p.add_argument("--allow-no-ah", action="store_true",
                   help="explicitly skip urban_ah coupled AHOPTION=1/ALHOPTION=0 checks")
    p.add_argument("--nbs", action="store_true",
                   help="also check the urban_nbs run (run_smoke.sh --nbs)")
    args = p.parse_args(argv)

    urban_dir = os.path.join(args.work, "urban")
    urban_ah_dir = os.path.join(args.work, "urban_ah")
    rural_dir = os.path.join(args.work, "rural")
    wrfinput = os.path.join(args.work, "wrfinput_urban_d01")

    failures: list[str] = []

    with Dataset(wrfinput) as nc:
        if "FRC_URB2D" not in nc.variables:
            print("FAIL: the wrfinput carries no FRC_URB2D")
            return 1
        frc_in = np.array(nc.variables["FRC_URB2D"][0, :, :], dtype=np.float64)
    mask = frc_in > 0.0
    n_urb, n_rur = int(mask.sum()), int((~mask).sum())
    print(f"urban cells: {n_urb} (FRC_URB2D = {frc_in[mask].max():.3f}), rural cells: {n_rur}")
    if n_urb == 0 or n_rur == 0:
        print("FAIL: the domain must contain both urban and rural cells")
        return 1

    su, sr = land_samples(urban_dir), land_samples(rural_dir)
    print(f"land samples: urban {[s for s, _ in su]}, control {[s for s, _ in sr]}")
    if not su or not sr:
        print("FAIL: one of the runs produced no land output at all")
        return 1
    if [s for s, _ in su] != [s for s, _ in sr]:
        failures.append("the two runs wrote land output at different steps")
    if [s for s, _ in su] != EXPECTED_STEPS:
        failures.append(f"urban run wrote land output at steps {[s for s, _ in su]}, "
                        f"expected {EXPECTED_STEPS}")
    if [s for s, _ in sr] != EXPECTED_STEPS:
        failures.append(f"control run wrote land output at steps {[s for s, _ in sr]}, "
                        f"expected {EXPECTED_STEPS}")
    su_by_step = dict(su)
    sr_by_step = dict(sr)

    # ---- 1. finiteness -----------------------------------------------------
    for tag, samples in (("urban", su), ("control", sr)):
        for step, path in samples:
            for name, arr in read(path, FINITE_FIELDS).items():
                if not np.all(np.isfinite(arr)):
                    bad = int((~np.isfinite(arr)).sum())
                    failures.append(f"{tag} step {step}: {name} has {bad} non-finite values")

    last_u, last_r = su[-1][1], sr[-1][1]

    # ---- 2. the urban tile is switched on, and only in the urban run -------
    have_u = variables(last_u)
    missing = [v for v in URBAN_DIAGS if v not in have_u]
    if missing:
        failures.append(f"urban run land output lacks {', '.join(missing)}; "
                        f"either SF_URBAN_PHYSICS never reached Noah-MP or the "
                        f"writer's guard is wrong")
    leaked = [v for v in URBAN_DIAGS if v in variables(last_r)]
    if leaked:
        failures.append(f"control run wrote urban diagnostics ({', '.join(leaked)}) "
                        f"despite SF_URBAN_PHYSICS = 0")

    if not missing:
        du = read(last_u)
        frc_out = du["FRC_URB2D"]
        dfrc = float(np.abs(frc_out - frc_in).max())
        print(f"FRC_URB2D wrfinput -> Noah-MP: max |difference| {dfrc:.3g}")
        if dfrc > 1.0e-6:
            failures.append(f"FRC_URB2D reaching Noah-MP differs from the wrfinput "
                            f"by up to {dfrc:g}")
        utypes = np.unique(du["UTYPE_URB2D"][mask])
        print(f"urban type on urban cells: {utypes.astype(int).tolist()}")

        # Verify TH2_URB2D and Q2_URB2D are physical (not -9999 sentinels) on urban cells.
        th2_u = du["TH2_URB2D"][mask]
        q2_u = du["Q2_URB2D"][mask]
        if not (np.all(np.isfinite(th2_u)) and np.all((th2_u > 200.0) & (th2_u < 360.0))):
            failures.append(f"TH2_URB2D out of physical range on urban cells: "
                            f"[{float(th2_u.min()):g}, {float(th2_u.max()):g}]")
        if not (np.all(np.isfinite(q2_u)) and np.all((q2_u >= 0.0) & (q2_u < 0.1))):
            failures.append(f"Q2_URB2D out of physical range on urban cells: "
                            f"[{float(q2_u.min()):g}, {float(q2_u.max()):g}]")
        print(f"TH2_URB2D urban range: [{float(th2_u.min()):.2f}, {float(th2_u.max()):.2f}] K, "
              f"Q2_URB2D range: [{float(q2_u.min()):.5f}, {float(q2_u.max()):.5f}] kg/kg")

        # Verify ERF's 2-D NetCDF temperature_2m, water_vapor_mixing_ratio_2m,
        # urb_frac, and coupled LSM z0 (required unless opted out via --allow-no-plt2d).
        plt2d_last = os.path.join(urban_dir, f"plt2d{su[-1][0]:05d}_d01.nc")
        plt2d_last_r = os.path.join(rural_dir, f"plt2d{sr[-1][0]:05d}_d01.nc")
        if not args.allow_no_plt2d:
            if not os.path.isfile(plt2d_last):
                failures.append(f"expected 2-D NetCDF plotfile {plt2d_last} is missing")
            else:
                with Dataset(plt2d_last) as pnc:
                    fveg = du["FVEGXY"]
                    if "temperature_2m" not in pnc.variables:
                        failures.append(f"{plt2d_last} lacks temperature_2m")
                    else:
                        t2_erf = np.array(pnc.variables["temperature_2m"][:], dtype=np.float64)
                        if t2_erf.ndim == 3:
                            t2_erf = t2_erf[0, :, :]
                        t2_rur = fveg * du["T2MVXY"] + (1.0 - fveg) * du["T2MBXY"]
                        t2_exp = (1.0 - frc_out) * t2_rur + frc_out * du["TH2_URB2D"]
                        if not (np.all(np.isfinite(t2_erf[mask])) and np.all(np.isfinite(t2_exp[mask]))):
                            failures.append("non-finite values in ERF temperature_2m urban comparison")
                        else:
                            dt2_err = float(np.abs(t2_erf[mask] - t2_exp[mask]).max())
                            print(f"ERF temperature_2m vs (1-f)*T2_rur + f*TH2_URB2D on urban cells: "
                                  f"max |err| {dt2_err:.3g} K")
                            if not np.isfinite(dt2_err) or dt2_err > 1.0e-3:
                                failures.append(f"ERF temperature_2m does not match urban-blended 2 m "
                                                f"temperature (max |err| = {dt2_err:g} K)")

                    if "water_vapor_mixing_ratio_2m" not in pnc.variables:
                        failures.append(f"{plt2d_last} lacks water_vapor_mixing_ratio_2m")
                    else:
                        q2_erf = np.array(pnc.variables["water_vapor_mixing_ratio_2m"][:], dtype=np.float64)
                        if q2_erf.ndim == 3:
                            q2_erf = q2_erf[0, :, :]
                        q2_rur = fveg * du["Q2MVXY"] + (1.0 - fveg) * du["Q2MBXY"]
                        # SLUCM Q2_URB2D is specific humidity; ERF converts to mixing ratio q/(1-q).
                        q2_urb_mr = du["Q2_URB2D"] / (1.0 - du["Q2_URB2D"])
                        q2_exp = (1.0 - frc_out) * q2_rur + frc_out * q2_urb_mr
                        if not (np.all(np.isfinite(q2_erf[mask])) and np.all(np.isfinite(q2_exp[mask]))):
                            failures.append("non-finite values in ERF water_vapor_mixing_ratio_2m urban comparison")
                        else:
                            dq2_err = float(np.abs(q2_erf[mask] - q2_exp[mask]).max())
                            print(f"ERF q2m vs (1-f)*q2_rur + f*q2_urb/(1-q2_urb) on urban cells: "
                                  f"max |err| {dq2_err:.3g} kg/kg")
                            if not np.isfinite(dq2_err) or dq2_err > 1.0e-5:
                                failures.append(f"ERF water_vapor_mixing_ratio_2m does not match urban-blended "
                                                f"2 m mixing ratio (max |err| = {dq2_err:g} kg/kg)")

                    if "urb_frac" not in pnc.variables:
                        failures.append(f"{plt2d_last} lacks urb_frac")
                    else:
                        uf_erf = np.array(pnc.variables["urb_frac"][:], dtype=np.float64)
                        if uf_erf.ndim == 3:
                            uf_erf = uf_erf[0, :, :]
                        duf_err = float(np.abs(uf_erf - frc_out).max())
                        print(f"ERF plt2d urb_frac vs Noah-MP FRC_URB2D: max |err| {duf_err:.3g}")
                        if not np.isfinite(duf_err) or duf_err > 1.0e-6:
                            failures.append(f"ERF plt2d urb_frac differs from Noah-MP FRC_URB2D "
                                            f"(max |err| = {duf_err:g})")

                    if "z0" not in pnc.variables:
                        failures.append(f"{plt2d_last} lacks z0")
                    elif not os.path.isfile(plt2d_last_r):
                        failures.append(f"expected control 2-D NetCDF plotfile {plt2d_last_r} is missing")
                    else:
                        z0_u = np.array(pnc.variables["z0"][:], dtype=np.float64)
                        if z0_u.ndim == 3:
                            z0_u = z0_u[0, :, :]
                        with Dataset(plt2d_last_r) as pnc_r:
                            if "z0" not in pnc_r.variables:
                                failures.append(f"{plt2d_last_r} lacks z0")
                                z0_r = None
                            else:
                                z0_r = np.array(pnc_r.variables["z0"][:], dtype=np.float64)
                                if z0_r.ndim == 3:
                                    z0_r = z0_r[0, :, :]
                        if z0_r is not None:
                            # ERF refreshes SurfaceLayer::z_0 via get_lsm_z0 BEFORE the
                            # atmospheric step, while Noah-MP advances and writes lnd<N>
                            # AFTER the atmospheric step. At a firing step su[-1][0],
                            # plt2d z0 therefore holds the ZNT produced by the preceding
                            # Noah-MP firing su[-2] (the last firing before SurfaceLayer
                            # ran on this step).
                            if len(su) < 2 or len(sr) < 2:
                                failures.append("need at least 2 land samples to align plt2d z0 with preceding ZNT")
                            else:
                                znt_u = read(su[-2][1], ["ZNT"])["ZNT"]
                                znt_r = read(sr[-2][1], ["ZNT"])["ZNT"]
                                if not (np.all(np.isfinite(z0_u)) and np.all(np.isfinite(z0_r))):
                                    failures.append("non-finite values in ERF plt2d z0")
                                else:
                                    err_z0_u = float(np.abs(z0_u - znt_u).max())
                                    err_z0_r = float(np.abs(z0_r - znt_r).max())
                                    dz0_urb = float(np.abs(z0_u - z0_r)[mask].max())
                                    dz0_rur = float(np.abs(z0_u - z0_r)[~mask].max())
                                    print(f"ERF plt2d z0 (step {su[-1][0]}) vs preceding Noah-MP ZNT (step {su[-2][0]}): "
                                          f"urban max |err| {err_z0_u:.3g} m, control max |err| {err_z0_r:.3g} m; "
                                          f"|z0_u - z0_r| urban {dz0_urb:.4g} m, rural {dz0_rur:.3g} m")
                                    if err_z0_u > 1.0e-5 or err_z0_r > 1.0e-5:
                                        failures.append(f"ERF plt2d z0 does not track preceding Noah-MP ZNT "
                                                        f"(urban err={err_z0_u:g} m, control err={err_z0_r:g} m)")
                                    if dz0_urb <= 1.0e-4:
                                        failures.append(f"ERF plt2d z0 did not respond to SLUCM on urban cells "
                                                        f"(max |diff| = {dz0_urb:g} m)")
                                    if dz0_rur != 0.0:
                                        failures.append(f"ERF plt2d z0 changed on rural cells "
                                                        f"(max |diff| = {dz0_rur:g} m)")

        # ---- 3. the SLUCM tile closes its own budget -----------------------
        rn, sh, lh, g = (du["RN_URB2D"], du["SH_URB2D"],
                         du["LH_URB2D"], du["G_URB2D"])
        resid = np.abs(rn - (sh + lh - g))[mask]
        if not np.all(np.isfinite(resid)):
            failures.append("non-finite values in SLUCM tile energy budget residual")
            rmax = float("nan")
        else:
            rmax = float(resid.max())
        print(f"\nSLUCM tile energy budget at step {su[-1][0]} "
              f"(RN_URB = SH_URB + LH_URB - G_URB):")
        print(f"  |RN_URB| max                  {float(np.abs(rn[mask]).max()):12.4f} W m^-2")
        print(f"  SH_URB  range                 [{float(sh[mask].min()):.2f}, {float(sh[mask].max()):.2f}] W m^-2")
        print(f"  LH_URB  range                 [{float(lh[mask].min()):.2f}, {float(lh[mask].max()):.2f}] W m^-2")
        print(f"  G_URB   range                 [{float(g[mask].min()):.2f}, {float(g[mask].max()):.2f}] W m^-2")
        print(f"  max residual                  {rmax:12.6f} W m^-2   "
              f"{'ok' if (np.isfinite(rmax) and rmax <= TILE_CLOSURE_TOL) else 'FAIL'}")
        if not np.isfinite(rmax) or rmax > TILE_CLOSURE_TOL:
            failures.append(f"the SLUCM tile does not conserve energy: max residual "
                            f"{rmax:g} W m^-2 > {TILE_CLOSURE_TOL:g}")

    # ---- 4. Noah-MP's bulk budget still closes on the rural cells ----------
    print("\nNoah-MP bulk budget on rural cells (RN = SH + LH + G + CANHS):")
    for tag, path in (("urban run", last_u), ("control ", last_r)):
        e = read(path, ["FSAXY", "FIRAXY", "HFX", "LH", "GRDFLX", "CANHSXY"])
        if len(e) < 6:
            failures.append(f"{tag}: land output lacks the bulk-budget fields")
            continue
        resid = (e["FSAXY"] - e["FIRAXY"]) - (e["HFX"] + e["LH"] + e["GRDFLX"] + e["CANHSXY"])
        rmax = float(np.abs(resid[~mask]).max())
        print(f"  {tag} max residual         {rmax:12.6f} W m^-2   "
              f"{'ok' if rmax <= BULK_CLOSURE_TOL else 'FAIL'}")
        if rmax > BULK_CLOSURE_TOL:
            failures.append(f"{tag}: Noah-MP's own budget does not close on the rural "
                            f"cells (max residual {rmax:g} W m^-2); the urban work has "
                            f"broken something outside the urban tile")

    # ---- 5. urban cells respond -------------------------------------------
    print(f"\nurban response at step {su[-1][0]} (max |urban - control|):")
    du = read(last_u, [f for f, _, _ in URBAN_RESPONSE])
    dr = read(last_r, [f for f, _, _ in URBAN_RESPONSE])
    for name, thresh, unit in URBAN_RESPONSE:
        if name not in du or name not in dr:
            failures.append(f"{name} absent from the land output")
            continue
        diff = np.abs(du[name] - dr[name])
        mx_u, mx_r = float(diff[mask].max()), float(diff[~mask].max())
        ok = mx_u > thresh
        print(f"  {name:8s} urban {mx_u:12.6g} {unit:9s} rural {mx_r:12.6g}   "
              f"{'ok' if ok else f'FAIL (<= {thresh:g})'}")
        if not ok:
            failures.append(f"{name} does not respond to SF_URBAN_PHYSICS = 1 "
                            f"(max |diff| on urban cells {mx_u:g} <= {thresh:g})")

    # ---- 6. the urban signal stays where the urban cells are ---------------
    # Rural cells are *not* expected to be bit-identical between the two runs.
    # The urban block heats the air above it, that air advects, the pressure
    # field couples the whole domain within one acoustic substep, and RRTMGP
    # sees a different surface albedo -- so the rural surface fluxes respond
    # too.  Requiring identity there would be requiring wrong physics.
    #
    # What can be asserted is locality of two different strengths:
    #
    #   * ZNT is a pure per-column surface property with no atmospheric input,
    #     so a rural cell's roughness must be bit-identical.  Any change there
    #     is the urban tile writing outside its own cells.
    #   * the flux and temperature responses must remain concentrated on the
    #     urban cells, by a wide margin.  A blend that had leaked its weights
    #     would flatten that contrast.
    for tag, step_num, ratio_min in (
        ("early (first post-init sample)", EARLY_STEP, LOCALITY_RATIO_EARLY),
        ("late (final sample)", LATE_STEP, LOCALITY_RATIO_LATE),
    ):
        if step_num not in su_by_step or step_num not in sr_by_step:
            failures.append(f"locality check ({tag}): required step {step_num} missing from land output")
            continue
        print(f"\nlocality at step {step_num} [{tag}] (max |urban - control|, urban vs rural cells):")
        lu = read(su_by_step[step_num], LOCALITY_FIELDS)
        lr = read(sr_by_step[step_num], LOCALITY_FIELDS)
        for name in LOCALITY_FIELDS:
            if name not in lu or name not in lr:
                continue
            diff = np.abs(lu[name] - lr[name])
            mx_u, mx_r = float(diff[mask].max()), float(diff[~mask].max())
            if name == "ZNT":
                ok = mx_r == 0.0
                note = "must be exactly 0 off the urban cells"
            else:
                ok = mx_r <= mx_u / ratio_min
                note = f"rural must be <= urban / {ratio_min:g}"
            ratio = (mx_u / mx_r) if mx_r > 0 else float("inf")
            print(f"  {name:8s} urban {mx_u:12.6g}  rural {mx_r:12.6g}  ratio {ratio:9.3g}   "
                  f"{'ok' if ok else 'FAIL'}")
            if not ok:
                failures.append(f"{name} (step {step_num}): the urban signal is not localised ({note}; "
                                f"urban {mx_u:g}, rural {mx_r:g})")

    # ---- 7. Coupled dry-canyon AHOPTION = 1 / ALHOPTION = 0 check ---------
    # Note: exact single-call forced AH/ALH isolation on a wet canyon is pinned
    # in Noah-MP's test_urban_column (ah_isolation). Here we verify the coupled
    # ERF dry-canyon response at the second Noah-MP firing (step 300), where a
    # dry urban canyon has LH_URB = 0 and HFX scales by FRC_URB2D * dSH_URB.
    if not args.allow_no_ah:
        if not os.path.isdir(urban_ah_dir):
            failures.append(f"expected urban_ah directory {urban_ah_dir} is missing")
        else:
            sah = land_samples(urban_ah_dir)
            if [s for s, _ in sah] != [s for s, _ in su]:
                failures.append(
                    f"urban_ah wrote land output at steps {[s for s, _ in sah]}, "
                    f"expected {[s for s, _ in su]} to match urban"
                )
            else:
                for step, path in sah:
                    for name, arr in read(path, FINITE_FIELDS).items():
                        if not np.all(np.isfinite(arr)):
                            bad = int((~np.isfinite(arr)).sum())
                            failures.append(f"urban_ah step {step}: {name} has {bad} non-finite values")
                sah_by_step = dict(sah)
                ah_step = EARLY_STEP
                if ah_step not in su_by_step or ah_step not in sah_by_step:
                    failures.append(f"AHOPTION=1 check: required step {ah_step} missing from land output")
                else:
                    du1 = read(su_by_step[ah_step])
                    dah1 = read(sah_by_step[ah_step])
                    dsh = dah1["SH_URB2D"][mask] - du1["SH_URB2D"][mask]
                    dlh = dah1["LH_URB2D"][mask] - du1["LH_URB2D"][mask]
                    dhfx = dah1["HFX"][mask] - du1["HFX"][mask]
                    expected_dhfx = frc_in[mask] * dsh
                    if not (np.all(np.isfinite(dsh)) and np.all(np.isfinite(dlh)) and
                            np.all(np.isfinite(dhfx)) and np.all(np.isfinite(expected_dhfx))):
                        failures.append("non-finite values in AHOPTION=1 / ALHOPTION=0 comparison")
                    else:
                        dhfx_err = float(np.abs(dhfx - expected_dhfx).max())
                        dlh_max = float(np.abs(dlh).max())
                        dsh_min = float(dsh.min())
                        print(f"\nCoupled dry-canyon AHOPTION=1 / ALHOPTION=0 check at step {ah_step}:")
                        print(f"  dSH_URB min                   {dsh_min:12.4f} W m^-2")
                        print(f"  |dLH_URB| max                 {dlh_max:12.6f} W m^-2")
                        print(f"  |dHFX - FRC*dSH_URB| max      {dhfx_err:12.6f} W m^-2")
                        if dsh_min <= 10.0:
                            failures.append(f"AHOPTION=1 did not add anthropogenic sensible heat "
                                            f"(min dSH_URB = {dsh_min:g} W m^-2)")
                        if dlh_max > 1.0e-3:
                            failures.append(f"AHOPTION=1 leaked into LH_URB despite ALHOPTION=0 "
                                            f"(max |dLH_URB| = {dlh_max:g} W m^-2)")
                        # Step 300 is the second Noah-MP firing (step 1 fired at t=0), so by step 300
                        # the 300 s atmospheric response slightly shifts the rural tile's HFX_rural
                        # by O(0.5 W m^-2). A 2 W m^-2 tolerance allows that feedback while still
                        # catching a wrong FRC_URB2D fallback (which would be off by >20 W m^-2).
                        if dhfx_err > 2.0:
                            failures.append(f"dHFX does not match FRC_URB2D * dSH_URB "
                                            f"(max |err| = {dhfx_err:g} W m^-2)")

    # ---- 8. urban nature-based solutions (urban_nbs run, --nbs) -----------
    if args.nbs:
        check_nbs(args.work, su_by_step, last_u, mask, failures)

    print()
    if failures:
        for f in failures:
            print(f"FAIL: {f}")
        return 1
    print("PASS: SLUCM runs inside ERF, conserves energy on the urban tile, keeps "
          "its response localised there, and leaves Noah-MP's rural budget intact.")
    return 0


def check_nbs(work: str, su_by_step: dict, last_u: str, mask, failures: list[str]) -> None:
    """The urban_nbs run: trees, vegetated ground and green roofs switched on.

    Checks that the run completes with finite fields, that the NbS diagnostics
    appear only when TREEOPTION = 1, that on urban cells the tree and
    vegetated-ground temperatures are physical and the evapotranspiration is
    non-zero, that the four 2-D plot fields carry the same values as the land
    file on urban cells and the undefined sentinel elsewhere, and that the NbS
    actually change the urban tile relative to the NbS-off urban run.
    """
    nbs_dir = os.path.join(work, "urban_nbs")
    if not os.path.isdir(nbs_dir):
        failures.append(f"expected urban_nbs directory {nbs_dir} is missing")
        return
    sn = land_samples(nbs_dir)
    if [s for s, _ in sn] != EXPECTED_STEPS:
        failures.append(f"urban_nbs wrote land output at steps {[s for s, _ in sn]}, "
                        f"expected {EXPECTED_STEPS}")
        return
    for step, path in sn:
        absent = [v for v in NBS_DIAGS if v not in variables(path)]
        if absent:
            failures.append(f"urban_nbs step {step}: land output lacks {', '.join(absent)}")
        for name, arr in read(path, FINITE_FIELDS + URBAN_DIAGS + NBS_DIAGS).items():
            if not np.all(np.isfinite(arr)):
                bad = int((~np.isfinite(arr)).sum())
                failures.append(f"urban_nbs step {step}: {name} has {bad} non-finite values")

    leaked = [v for v in NBS_DIAGS if v in variables(last_u)]
    if leaked:
        failures.append(f"NbS-off urban run wrote {', '.join(leaked)} despite TREEOPTION = 0")
    last_n = sn[-1][1]
    have_n = variables(last_n)
    missing = [v for v in NBS_DIAGS if v not in have_n]
    if missing:
        failures.append(f"urban_nbs land output lacks {', '.join(missing)}")
        return

    dn = read(last_n)
    du = read(last_u)
    tt, tvg = dn["TT_URB2D"][mask], dn["TVG_URB2D"][mask]
    ett, etv = dn["ET_TREE_URB2D"][mask], dn["ET_VG_URB2D"][mask]
    print(f"\nUrban NbS (urban_nbs, step {sn[-1][0]}), urban cells:")
    print(f"  TT_URB2D      {tt.min():9.3f} .. {tt.max():9.3f} K")
    print(f"  TVG_URB2D     {tvg.min():9.3f} .. {tvg.max():9.3f} K")
    print(f"  ET_TREE_URB2D {ett.min():11.4e} .. {ett.max():11.4e} kg m^-2 s^-1")
    print(f"  ET_VG_URB2D   {etv.min():11.4e} .. {etv.max():11.4e} kg m^-2 s^-1")
    for name, arr in (("TT_URB2D", tt), ("TVG_URB2D", tvg)):
        if not (np.all(arr > 250.0) and np.all(arr < 350.0)):
            failures.append(f"urban_nbs {name} outside 250-350 K on urban cells")
    for name, arr in (("ET_TREE_URB2D", ett), ("ET_VG_URB2D", etv)):
        if not np.any(arr != 0.0):
            failures.append(f"urban_nbs {name} is zero on every urban cell")
        if np.any(np.abs(arr) > 1.0e-3):
            failures.append(f"urban_nbs {name} exceeds 1e-3 kg m^-2 s^-1 (3.6 mm/h)")

    # the NbS must actually move the urban tile
    dts = float(np.abs(dn["TS_URB2D"][mask] - du["TS_URB2D"][mask]).max())
    dlh = float(np.abs(dn["LH_URB2D"][mask] - du["LH_URB2D"][mask]).max())
    print(f"  NbS vs NbS-off urban run: max |dTS_URB| {dts:.4g} K, max |dLH_URB| {dlh:.4g} W m^-2")
    if dlh <= 1.0:
        failures.append(f"urban NbS do not change the urban latent heat flux (max |dLH_URB| = {dlh:g})")

    plt = os.path.join(nbs_dir, f"plt2d{sn[-1][0]:05d}_d01.nc")
    if not os.path.isfile(plt):
        failures.append(f"expected NbS 2-D plotfile {plt} is missing")
        return
    with Dataset(plt) as pnc:
        for pname, lname in NBS_PLOT2D.items():
            if pname not in pnc.variables:
                failures.append(f"{plt} lacks {pname}")
                continue
            v = np.squeeze(np.array(pnc.variables[pname][:], dtype=np.float64))
            if v.shape != mask.shape:
                failures.append(f"{plt} {pname} has shape {v.shape}, expected {mask.shape}")
                continue
            ref = dn[lname]
            err = float(np.abs(v[mask] - ref[mask]).max() / max(1.0e-30, np.abs(ref[mask]).max()))
            rural = v[~mask]
            print(f"  plt2d {pname}: max rel |plot - land| on urban cells {err:.3g}; "
                  f"rural range {rural.min():.4g} .. {rural.max():.4g}")
            # the land file is NF90_FLOAT, the plotfile double: compare at float precision
            if not err <= 1.0e-6:   # NaN-safe: a NaN error must fail
                failures.append(f"plt2d {pname} differs from land {lname} on urban cells (rel {err:g})")
            # the 2-D writer maps Noah-MP's undefined sentinel to -999
            if not np.all(rural == -999.0):
                failures.append(f"plt2d {pname} is defined on rural cells "
                                f"(range {rural.min():g} .. {rural.max():g}); expected -999 there")


if __name__ == "__main__":
    sys.exit(main())
