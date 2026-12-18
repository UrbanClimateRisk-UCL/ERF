"""Regional post-processing checks without WPS, downloads or a model executable."""
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from netCDF4 import Dataset
import numpy as np

from contrast import pair
from london import INTERIOR, NX, NY
from product import AVERAGE, Collector, define, HEIGHTS, POINT, PROFILE, TOTAL


class LondonAnalysis(unittest.TestCase):
    def test_totals_means_points_and_fitted_heights(self):
        j, i = np.indices((NY, NX))
        ground = 10. + 2*j + i
        agl = np.array([65., 215., 450., 850., 1250., 2500.])[:, None, None]
        with TemporaryDirectory() as tmp:
            source = Path(tmp) / "sites.nc"
            product = Path(tmp) / "analysis.nc"
            with Dataset(source, "w") as sites, Dataset(product, "w") as out:
                sites.createDimension("y", NY)
                sites.createDimension("x", NX)
                sites.createVariable("elevation", "f8", ("y", "x"))[:] = ground + 3
                define(out, sites, "mapped", True, "tower")
                collect = Collector(out)
                collect("surface", 0, {"z_surf": ground})
                collect("atmos", 0, {})
                for n in range(1, 13):
                    row = {k: np.full_like(ground, n) for k in (*AVERAGE, *TOTAL, *POINT)}
                    row["suews_qh_applied"] -= 1
                    row["t_sfc"] += 288
                    collect("surface", n, row)
                    if n % 6 == 0:
                        air = {k: agl + i + n for k in PROFILE}
                        collect("atmos", n//6, dict(air, z_phys=agl + ground))

            with Dataset(product) as f:
                eq = np.testing.assert_array_equal
                eq(f["interior"][:], INTERIOR)
                eq(f["z_surf"][:], ground)
                eq(f["elevation"][:], ground + 3)
                eq(f["time"][:], [1800, 3600])
                eq(f["time_bounds"][:], [[0, 1800], [1800, 3600]])
                eq(f["suews_qh"][:, 0, 0], [3.5, 9.5])
                eq(f["suews_qh_applied"][:, 0, 0], [2.5, 8.5])
                eq(f["suews_water_added"][:, 0, 0], [21., 57.])
                eq(f["suews_rain_mm"][:, 0, 0], [21., 57.])
                eq(f["suews_tair_c"][:, 0, 0], [6., 12.])
                eq(f["suews_tsurf_c"][:, 0, 0], [6., 12.])
                eq(f["t_sfc"][:, 0, 0], [294., 300.])
                self.assertEqual(f["t_sfc"].units, "K")
                for k in ("temp", "qc", "qp", "z_velocity"):
                    eq(f[k][1, :, 12, 17], np.array(HEIGHTS) + 17 + 12)

    def test_passive_exchange_between_atmospheric_outputs(self):
        # The first five minutes have no previous land flux. A forcing
        # mismatch at ten minutes must still fail the passive comparison.
        zero = np.zeros((NY, NX))
        agl = np.arange(70., 2400., 140.)[:, None, None] + zero
        error = False

        def sample(path, step, surface):
            if not surface:
                return dict({k: agl for k in PROFILE}, z_phys=agl)
            fields = {k: zero for k in (*AVERAGE, *POINT, "suews_rain_mm", "suews_feedback",
                                        "lat_m", "lon_m", "z_surf", "suews_grid_id")}
            fields["mapfac"] = 1 + zero
            fields["suews_exchange_time"] = 10*step + zero
            if path.name == "mapped-false":
                fields["suews_qh"] = 2 + zero
                if error and step == 60:
                    fields["suews_pressure_hpa"] = .125 + zero
            return fields

        with TemporaryDirectory() as tmp, patch("contrast.snapshot", sample):
            path = Path(tmp)
            pair(path, False, 30, 0, "interior_mean")
            with (path / "mapped_vs_interior_mean_passive.csv").open() as handle:
                rows = {r["name"]: r for r in csv.DictReader(handle)}
            self.assertAlmostEqual(float(rows["suews_qh"]["delta"]), 2.)
            self.assertEqual(float(rows["T80_K"]["rms"]), 0.)
            error = True
            with self.assertRaisesRegex(AssertionError, "60 suews_pressure_hpa"):
                pair(path, False, 30, 0, "interior_mean")


if __name__ == "__main__":
    unittest.main()
