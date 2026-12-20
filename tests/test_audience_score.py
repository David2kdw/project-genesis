import csv
import unittest

import numpy as np

from experiments.audience_score import (prescribed,score_cells,errors,distribution,
                                        law,QUANTILES,cases,OUT)


class Scores(unittest.TestCase):
    def test_preparation(self):
        cfg,cells = cases()
        self.assertEqual(sum(c.n*2 for c in cells),976896)
        self.assertEqual(sum(c.n*2*c.checks[-1] for c in cells),1135898624)
        for c in cells:
            if not c.offset:
                continue
            q = c.start()
            w = (q-q.mean())/c.K
            self.assertEqual(sum(q),sum(c.model.initial(c.K)))
            pred = c.obs_prediction(1,"ticket")
            self.assertAlmostEqual(c.model.b*c.model.delta*c.model.constants()["J_ticket"]*
                                   np.sqrt(c.K)*w.dot(w),pred["alt_mean"])
            self.assertLess(abs(abs(pred["alt_mean"])-cfg["prepare_strength"]),.001)

    def test_archive(self):
        p = prescribed()
        for c in cases()[1]:
            for t,key,f in score_cells(c):
                ref = p.pop((c.name(),t,key))
                for k,v in f.items():
                    self.assertTrue(np.isclose(float(ref[k]),v,rtol=1.e-9,atol=1.e-13))
        self.assertFalse(p)

    def test_distribution_and_se(self):
        c = cases()[1][0]
        f = c.obs_prediction(c.aggregate[2],"ticket")
        mu,v,cdf,q = law(c,"ticket",f,"alt")
        np.testing.assert_allclose([cdf(x) for x in q],QUANTILES,atol=2.e-10)
        d = distribution(c,"ticket",q,f,"alt")
        self.assertAlmostEqual(mu,d["mean_prediction"])
        self.assertAlmostEqual(v,d["variance_prediction"])
        a = np.array([[0,1,1,1],[1,1,1,1]])
        s = errors(a,.87)
        self.assertEqual(s["value"],.875)
        self.assertEqual(s["mcse"],.125)
        self.assertIsNone(errors(a-a,0.)["z"])

    def test_decisions(self):
        path = OUT/"decisions.npz"
        if not path.exists():
            self.skipTest("run H2 scoring first")
        with np.load(path,allow_pickle=False) as data:
            v,t = data["bits"],data["offsets"]
        with (OUT/"scores.csv").open(encoding="utf8") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(len(rows)+1,len(t))
        self.assertEqual(len(v),t[-1])
        for r,i,j in zip(rows,t,t[1:]):
            n = int(r["replicates"])
            call = np.unpackbits(v[i:j],bitorder="little").reshape(2,n)
            call[0] = 1-call[0]
            z = errors(call,float(r["forecast"]))
            for key in ("value","mcse","outside"):
                self.assertAlmostEqual(z[key],float(r[key]),places=8)
