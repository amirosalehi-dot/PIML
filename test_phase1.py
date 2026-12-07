import unittest

import numpy as np

from baseline import debye
from phase1 import complex_permittivity, matched_ranges, valid_rows
from phase1_fit import BOUNDS, fit_trace, band_mask


class PhaseOneTests(unittest.TestCase):
    def test_loss_sign_and_flags(self):
        x = np.array([[1e5, 9999, 9999], [1e9, 2., -.1], [2e9, 2., .2],
                      [3e9, -1e6, -1e6], [0., 2., .2]])
        np.testing.assert_array_equal(valid_rows(x), [False, True, True, False, False])
        np.testing.assert_array_equal(complex_permittivity(x[1:3]), [2+.1j, 2-.2j])

    def test_protocol_band_and_isolated_frequency(self):
        x = np.array([[1e5, 2., .2], [2e8, 2., .2], [1e9, 2., .2], [20e9, 2., .2]])
        np.testing.assert_array_equal(band_mask(x, "primary"), [False, False, True, True])
        np.testing.assert_array_equal(band_mask(x, "plus_100_kHz"), [True, False, True, True])

    def test_ranges_use_common_frequencies_in_hz(self):
        a = np.array([[1e8, 7., .1], [1e9, 2., .2], [2e9, 3., .1]])
        b = np.array([[1e9, 2.5, .4], [3e9, 4., .0]])
        frequencies, ranges = matched_ranges([a, b])
        np.testing.assert_array_equal(frequencies, [1e9])
        np.testing.assert_allclose(ranges, [[.5, .2]])

    def test_profile_and_multistart_find_known_tau(self):
        f = np.geomspace(1e9, 20e9, 31)
        p = [2.1, .7, -10.6]
        best, _, _, fits, prof = fit_trace(f, debye(f, p), BOUNDS)
        np.testing.assert_allclose(best.x, p, atol=1e-8)
        self.assertEqual(len(fits), 10)
        self.assertAlmostEqual(prof[np.argmin(prof[:, 1]), 0], p[2])
