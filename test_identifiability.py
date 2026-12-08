import unittest
import numpy as np

from identifiability import (
    ACTIVE, fit_spectrum, finite_difference, information, jacobian, profile_region,
    spectrum, svd_metrics, whitening,
)
from phase3_design import covariance, contributions, frequency_grid


class IdentifiabilityTests(unittest.TestCase):
    def setUp(self):
        self.f=np.geomspace(1,1e5,13)
        self.p=np.array([2.4,-.45,-3.,.7,.5,-11.])

    def test_independent_jacobian_columns(self):
        for model in ACTIVE:
            p=self.p.copy()
            for i in (3,4):
                if i not in ACTIVE[model]:
                    p[i]=1.
            for step in (1e-4,1e-5,1e-6):
                with self.subTest(model=model,step=step):
                    analytic=jacobian(self.f,p,model)
                    numerical=finite_difference(self.f,p,model,step)
                    self.assertLess(np.linalg.norm(analytic-numerical)/np.linalg.norm(analytic),1e-6)

    def test_fisher_and_nuisance_scaling(self):
        j=jacobian(self.f,self.p,"HN+DC")
        c=covariance(self.f,.002,"cross_component")
        _,white=whitening(c)
        np.testing.assert_allclose(white(j).T@white(j),j.T@np.linalg.solve(c,j))
        stats=information(white(j),ACTIVE["HN+DC"])
        self.assertLess(stats["marginal_target_info"],stats["conditional_target_info"])
        scales=np.array([2,3,1,4,5,6])
        self.assertAlmostEqual(svd_metrics(white(j)*scales,2)[4]/stats["marginal_target_info"],1.)

    def test_rank_and_profile_shapes(self):
        j=np.array([[1.,1.],[0.,0.],[1.,1.]])
        _,rank,condition,_,marginal,_=svd_metrics(j,1)
        self.assertEqual(rank,1)
        self.assertTrue(np.isinf(condition))
        self.assertLess(marginal,1e-28)
        grid=np.arange(-3.,4.)
        self.assertEqual(profile_region(grid,grid**2)[2],"closed")
        self.assertEqual(profile_region(grid,np.zeros(7))[2],"open")
        self.assertEqual(profile_region(grid,np.array([3,0,8,9,8,0,3]))[3],2)
        self.assertEqual(profile_region(grid,np.r_[np.zeros(6),np.inf])[2],"failed")

    def test_debye_fit_recovers_known_case(self):
        p=self.p.copy()
        p[3:5]=1
        y=spectrum(self.f,p,"Debye")
        fit=fit_spectrum(self.f,y,"Debye",lambda x:x)
        np.testing.assert_allclose(p[:3],fit.params[:3],atol=1e-6)
        shifted=fit_spectrum(self.f,y,"Debye",lambda x:x,fixed=(2,-2.5),anchor=fit.params)
        self.assertGreater(shifted.cost,fit.cost)

    def test_noise_and_paired_discrepancy(self):
        f=frequency_grid(2.5,5,9,"jittered_log",np.random.default_rng(9))
        self.assertTrue(np.all(np.diff(f)>0))
        c=covariance(f,.003,"ar085")
        lower,_=whitening(c)
        z=lower@np.random.default_rng(42).normal(size=(2*len(f),20000))
        np.testing.assert_allclose(np.cov(z),c,atol=4e-7)
        base,d,b=contributions(f,self.p,"HN","instrument_step")
        np.testing.assert_array_equal(d,0)
        self.assertTrue(np.any(b.imag<0))
        self.assertTrue(np.all(np.isfinite(base)))

    def test_preregistered_design_replays_and_keeps_group_ids(self):
        import json
        from pathlib import Path
        from phase3_design import primary_design

        cfg = json.loads(Path("configs/phase3.json").read_text())
        a = list(primary_design(cfg, cfg["pilot_seed"], 2, "pilot"))
        b = list(primary_design(cfg, cfg["pilot_seed"], 2, "pilot"))
        self.assertEqual(len({row[0]["system_id"] for row in a}), 4)
        for (desc_a, f_a, p_a, seed_a, _), (desc_b, f_b, p_b, seed_b, _) in zip(a, b, strict=True):
            self.assertEqual(desc_a, desc_b)
            np.testing.assert_array_equal(f_a, f_b)
            np.testing.assert_array_equal(p_a, p_b)
            np.testing.assert_array_equal(seed_a.generate_state(4), seed_b.generate_state(4))
