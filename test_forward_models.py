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

    def test_extreme_products_preserve_finite_hn_response(self):
        z = relative_permittivity(1e7, 2., .4, 1e308, alpha=.5, beta=.5)
        self.assertTrue(np.isfinite(z))
        self.assertLess(z.imag, 0)
        # Its high-frequency power-law limit is already exact to float precision here.
        expected_loss = .4 * np.exp(-.25 * (np.log(2 * np.pi) + np.log(1e7) + np.log(1e308)))
        np.testing.assert_allclose(-z.imag, expected_loss * np.sin(np.pi / 8), rtol=1e-13)
        z = relative_permittivity(1e-305, 2, .4, 1e-305, alpha=.001, beta=.5)
        self.assertLess(z.imag, 0)

    def test_peak_with_unrepresentable_ratio_or_frequency(self):
        with self.assertRaises(OverflowError):
            dipolar_peak_hz(1, alpha=.001, beta=.1)
        # The ratio underflows, but the product with a large tau would compensate.
        with self.assertRaises(OverflowError):
            peak_time_ratio(.002, .15)
        self.assertTrue(np.isfinite(dipolar_peak_hz(1e300, alpha=.002, beta=.15)))
        self.assertGreater(dipolar_peak_hz(1e308), 0)

    def test_unrepresentable_conductive_loss_is_reported(self):
        with self.assertRaises(OverflowError):
            relative_permittivity(1e-308, 2, .4, 1e-3, sigma_dc_s_m=1)
        z = relative_permittivity(1e-308, 2, .4, 1e-305, sigma_dc_s_m=1e-310)
        self.assertAlmostEqual(-z.imag / (1e-2 / (2 * np.pi * EPSILON_0_F_M)), 1)

    def test_float32_frequency_promotes_to_float64_kernel(self):
        self.assertEqual(relative_permittivity(np.array([1, 10], dtype=np.float32), 2, .4, 1e-3).dtype,
                         np.dtype(np.complex128))

    def test_against_independent_real_polar_reference(self):
        rng = np.random.default_rng(42)
        f = np.geomspace(.1, 1e7, 121)
        omega = 2 * np.pi * f
        for _ in range(160):
            einf = rng.uniform(1, 4)
            strength = rng.uniform(.01, 2)
            tau = 10 ** rng.uniform(-9, 1)
            alpha, beta = rng.uniform(.15, 1, size=2)
            sigma = 10 ** rng.uniform(-14, -8)
            x = (omega * tau) ** alpha
            re = 1 + x * np.cos(np.pi * alpha / 2)
            im = x * np.sin(np.pi * alpha / 2)
            amplitude = strength / np.hypot(re, im) ** beta
            angle = beta * np.arctan2(im, re)
            expected = (einf + amplitude * np.cos(angle)
                        - 1j * (amplitude * np.sin(angle) + sigma / (omega * EPSILON_0_F_M)))
            actual = relative_permittivity(f, einf, strength, tau,
                                           alpha=alpha, beta=beta, sigma_dc_s_m=sigma)
            np.testing.assert_allclose(actual, expected, rtol=5e-15, atol=1e-16)
