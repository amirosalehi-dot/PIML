import unittest

import numpy as np
from scipy.optimize import minimize_scalar

from ppc_audit import peak_ratio, predict


class PPCAuditTests(unittest.TestCase):
    def test_debye_and_cole_cole_limits(self):
        f = np.geomspace(1, 1e5, 100)
        debye = predict("debye", f, (2.4, .3, 2))
        hn = predict("hn", f, (2.4, .3, 2, 1, 1))
        np.testing.assert_allclose(hn, debye, rtol=1e-12)
        np.testing.assert_allclose(
            predict("hn", f, (2.4, .3, 2, .6, 1)),
            predict("cole_cole", f, (2.4, .3, 2, .6)),
        )

    def test_asymmetrical_peak_uses_positive_loss_convention(self):
        parameters = (2.4, .3, 2, .68, .47)
        fit = minimize_scalar(
            lambda log_f: predict("hn", 10 ** log_f, parameters).imag,
            bounds=(0, 4), method="bounded",
        )
        self.assertTrue(fit.success)
        self.assertAlmostEqual(fit.x, 2, places=5)
        self.assertAlmostEqual(peak_ratio(.68, .47), .3652183, places=6)
