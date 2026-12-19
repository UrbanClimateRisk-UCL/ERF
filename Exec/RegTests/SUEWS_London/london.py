"""Fixed grid, analysis mask and surface variants for this example."""
from datetime import datetime

import numpy as np

START = datetime(2012, 8, 15)
NX, NY = 36, 24
DX = 1000
WIDTH = 4
INTERIOR = np.zeros((NY, NX), dtype=bool)
INTERIOR[WIDTH:-WIDTH, WIDTH:-WIDTH] = True
VARIANTS = ("mapped", "mean", "cover", "heat", "patch",
            "interior_mean", "interior_cover", "interior_heat")
