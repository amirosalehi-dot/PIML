import unittest

import numpy as np

from phase2_forward import BAND_HZ, N_FREQUENCIES, cases


class SyntheticCaseTests(unittest.TestCase):
    def test_edge_and_off_band_cases_only_cover_one_flank(self):
        grid = np.geomspace(*BAND_HZ, N_FREQUENCIES)
        synthetic_cases = cases()
        self.assertEqual(len({case.case_id for case in synthetic_cases}), 16)
        for case in synthetic_cases:
            with self.subTest(case=case.case_id):
                sampled_max = grid[np.argmin(case.dipolar_spectrum(grid).imag)]
                if case.target_peak_hz <= BAND_HZ[0]:
                    self.assertEqual(sampled_max, BAND_HZ[0])
                elif case.target_peak_hz >= BAND_HZ[-1]:
                    self.assertEqual(sampled_max, BAND_HZ[-1])
                else:
                    self.assertAlmostEqual(sampled_max, 316.2277660168379)

    def test_conductivity_masks_the_sampled_dipolar_peak(self):
        grid = np.geomspace(*BAND_HZ, N_FREQUENCIES)
        case = next(case for case in cases() if case.case_id == "hn_inside_band_dc")
        dipolar = case.dipolar_spectrum(grid)
        total = case.total_spectrum(grid)
        self.assertEqual(grid[np.argmin(total.imag)], BAND_HZ[0])
        self.assertNotEqual(np.argmin(total.imag), np.argmin(dipolar.imag))
        np.testing.assert_array_equal(total.real, dipolar.real)

    def test_total_response_uses_the_stored_conductivity(self):
        from forward_models import EPSILON_0_F_M

        conductive = next(case for case in cases() if case.sigma_dc_s_m > 0)
        dry = cases()[0]
        f = np.array([1., 10., 100.])
        np.testing.assert_array_equal(dry.total_spectrum(f), dry.dipolar_spectrum(f))
        np.testing.assert_allclose(
            (conductive.dipolar_spectrum(f) - conductive.total_spectrum(f)).imag,
            conductive.sigma_dc_s_m / (2 * np.pi * EPSILON_0_F_M * f),
        )
        self.assertEqual(conductive.dipolar_spectrum(0), 2.75)
        with self.assertRaises(ValueError):
            conductive.total_spectrum(0)
