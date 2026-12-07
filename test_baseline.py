import unittest
from baseline import np, debye, fit
class TestDebye(unittest.TestCase):
    def test_peak(self):
        self.assertAlmostEqual(debye(1/(2*np.pi*1e-5),[2,4,-5]),4-2j)
    def test_static(self):
        self.assertEqual(debye(0,[2,4,-5]),6)
    def test_inverse(self):
        f=np.geomspace(100,1e8,31)
        p=[2.5,4,-5.4]
        np.testing.assert_allclose(fit(f,debye(f,p)).x,p,atol=1e-6)
