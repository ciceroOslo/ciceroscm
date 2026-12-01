"""A full run with the numpy thermal model matches the numba kernel."""

import numpy as np
from helpers import build_cscm, run_cscm


def test_use_numba_false_matches_kernel(test_data_dir):
    res = [
        run_cscm(build_cscm(test_data_dir, use_numba=u)).results for u in (True, False)
    ]
    for key in ("dT_glob", "RIB_glob", "OHCTOT", "dT_glob_sea", "OHC700"):
        np.testing.assert_array_equal(res[0][key], res[1][key])
