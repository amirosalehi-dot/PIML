import unittest

import numpy as np
from scipy.optimize import minimize_scalar

from forward_models import EPSILON_0_F_M, dipolar_peak_hz, peak_time_ratio, relative_permittivity


class ForwardModelTests(unittest.TestCase):
    def test_static_and_high_frequency_limits_and_loss_sign(self):
        tau = 1e-3
        frequency = np.array([0, 1, 100, 1e6, 1e16])
        for alpha, beta in ((1, 1), (.7, 1), (.68, .47)):
            with self.subTest(alpha=alpha, beta=beta):
                z = relative_permittivity(frequency, 2, .4, tau, alpha=alpha, beta=beta)
                self.assertEqual(z.shape, frequency.shape)
                self.assertEqual(z[0], 2.4)
                self.assertAlmostEqual(z[-1].real, 2, places=4)
                self.assertTrue(np.all(z[1:].imag < 0))
                self.assertTrue(np.all(np.diff(z.real) < 0))

    def test_debye_known_frequency_in_hz(self):
        tau = 1e-3
        f_hz = 1 / (2 * np.pi * tau)
        value = relative_permittivity(f_hz, 2, .4, tau)
        self.assertAlmostEqual(value.real, 2.2)
        self.assertAlmostEqual(-value.imag, .2)
        self.assertAlmostEqual(dipolar_peak_hz(tau), 159.15494309189535)

    def test_cole_cole_midpoint_and_hn_limits(self):
        tau, alpha = 1e-3, .7
        f_hz = 1 / (2 * np.pi * tau)
        value = relative_permittivity(f_hz, 2, .4, tau, alpha=alpha)
        self.assertAlmostEqual(value.real, 2.2)
        self.assertAlmostEqual(-value.imag, .2 * np.tan(np.pi * alpha / 4))
        self.assertAlmostEqual(peak_time_ratio(alpha, 1), 1)

    def test_alpha_one_asymmetric_limit(self):
        tau, beta = 1e-3, .47
        self.assertAlmostEqual(
            dipolar_peak_hz(tau, beta=beta),
            np.tan(np.pi / (2 * (1 + beta))) / (2 * np.pi * tau),
        )

    def test_hn_peak_by_numerical_maximization(self):
        tau = 1e-3
        for alpha, beta in ((1, 1), (.7, 1), (.68, .47)):
            with self.subTest(alpha=alpha, beta=beta):
                result = minimize_scalar(
                    lambda log_f: relative_permittivity(
                        10**log_f, 2, .4, tau, alpha=alpha, beta=beta,
                    ).imag,
                    bounds=(-2, 8), method="bounded",
                )
                self.assertTrue(result.success)
                self.assertAlmostEqual(
                    10**result.x / dipolar_peak_hz(tau, alpha=alpha, beta=beta), 1, places=5,
                )

    def test_conductivity_changes_only_loss_with_inverse_frequency(self):
        f = np.array([1., 10.])
        sigma = 2 * np.pi * EPSILON_0_F_M
        dry = relative_permittivity(f, 2, .4, 1e-3)
        conducting = relative_permittivity(f, 2, .4, 1e-3, sigma_dc_s_m=sigma)
        np.testing.assert_array_equal(conducting.real, dry.real)
        np.testing.assert_allclose(-(conducting - dry).imag, [1, .1])

    def test_zero_strength_is_constant_without_conductivity(self):
        np.testing.assert_array_equal(
            relative_permittivity([0, 10, 1000], 2, 0, 1e-3, alpha=.68, beta=.47),
            [2, 2, 2],
        )

    def test_invalid_frequencies_and_shapes(self):
        for f in (-1, np.inf, 1j):
            with self.subTest(f=f), self.assertRaises(ValueError):
                relative_permittivity(f, 2, .4, 1e-3)
        with self.assertRaises(ValueError):
            relative_permittivity([0, 10], 2, .4, 1e-3, sigma_dc_s_m=1e-10)
        with self.assertRaises(ValueError):
            relative_permittivity(10, 2, .4, 1e-3, beta=0)
        with self.assertRaises(ValueError):
            dipolar_peak_hz(0)
