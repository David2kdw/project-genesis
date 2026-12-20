import itertools
import math
import unittest

import numpy as np

from experiments.flight_shape import counts,matrices
from experiments.flight_summary import level
from experiments.flights import eligible
from experiments.paths import (
    DIST,HOME,START,Track,Unusable,aligned,arclength,length,
    local,scores,separation,SITES,
)
from experiments.pigeons import PATH,Release,manifest,filenames,verify,ZipFile


class PathChecks(unittest.TestCase):
    def test_coordinates(self):
        # Vincenty's small-distance limit should agree with the local plane.
        radius = 6371008.8
        dphi,dlambda = np.deg2rad(SITES[1]-SITES[0])
        lat = np.deg2rad(SITES.mean(axis=0)[0])
        self.assertLess(abs(np.hypot(dphi,np.cos(lat)*dlambda)*radius-DIST),.002*DIST)
        np.testing.assert_allclose(local(SITES.mean(axis=0)),0.,atol=1.e-6)

    def test_aggregation_sign_and_symmetry(self):
        mid = (START+HOME)/2
        r = np.array([2000.,0.])
        a,b,c = (np.array([START,mid+offset,HOME]) for offset in (r,-r,3*r))
        x = np.stack([a,b])
        self.assertGreater(scores(x)["center"],scores(x)["individual"])
        # When one route is much longer the arithmetic mean can be higher.
        long = np.array([START,mid+50*r,HOME])
        y = np.stack([a,long])
        self.assertLess(scores(y)["center"],scores(y)["individual"])
        for path in (x,y,np.stack([a,c])):
            self.assertEqual(scores(path),scores(path[::-1]))
            self.assertGreaterEqual(scores(path)["center"]+1.e-14,DIST/np.mean(length(path)))

    def test_interpolation_and_gaps(self):
        times = np.arange(0,3501,5)
        points = np.linspace(START,HOME,len(times))
        a,b = [Track(times+t,points).trim() for t in (0,100)]
        self.assertTrue(0<a.time[0]<a.time[-1]<3500)
        mean,maximum = separation([a,b])
        self.assertAlmostEqual(mean,maximum)
        full = aligned([a,b])
        np.testing.assert_allclose(length(full),DIST)
        self.assertAlmostEqual(scores(full)["center"],1.)
        self.assertAlmostEqual(length(arclength(full[0])),DIST)
        with self.assertRaisesRegex(Unusable,"gap"):
            Track(times[::25],points[::25]).trim()
        with self.assertRaisesRegex(Unusable,"overlap"):
            separation([a,Track(times+6000,points)])

    def test_raw_clock_conventions(self):
        data = b"51,-1,3.601\r51,-1,3.6\r51,-1,3.8\r51,-"
        t = Track.parse(data)
        np.testing.assert_equal(t.time,[18,19])
        with self.assertRaisesRegex(Unusable,"clock"):
            Track.parse(b"51,-1,3.605\n51,-1,3.8\n")
        with self.assertRaisesRegex(Unusable,"order"):
            Track.parse(b"51,-1,7\n51,-1,3.8\n")
        r = {"status":"ok","mean_m":250.,"max_m":250.001}
        self.assertTrue(eligible(r,"mean250"))
        self.assertFalse(eligible(r,"max250"))
        r["status"]="file"
        self.assertFalse(eligible(r,"all"))

    def test_missing_bounds(self):
        x = np.array([[.4,.6],[.8,np.nan],[np.nan,np.nan]])
        d = level(x)
        self.assertAlmostEqual(d["available"],.65)
        self.assertAlmostEqual(d["complete"],.5)
        self.assertAlmostEqual(d["lower"],.3)
        self.assertAlmostEqual(d["upper"],.8)
        self.assertEqual(level(np.array([[np.nan]]))["available"],"")

    def test_permutation(self):
        rng = np.random.default_rng(8724)
        for n in range(2,9):
            a = rng.integers(2,20,size=(n,n))
            lo,hi,k = counts(a)
            sums = np.array([sum(a[i,j] for i,j in enumerate(js))
                             for js in itertools.permutations(range(n))])
            self.assertEqual(lo,np.sum(sums<np.trace(a)))
            self.assertEqual(hi,np.sum(sums<=np.trace(a)))
            self.assertEqual(k,math.factorial(n))
        self.assertEqual(counts(np.ones((10,10))),(0,math.factorial(10),math.factorial(10)))

    def test_distance_definitions(self):
        a = np.array([[0.,0.],[1.,1.],[2.,0.]])
        b = np.array([[0.,0.],[1.,-1.],[2.,0.]])
        args = [(x,length(x),()) for x in (a,b)]
        result = matrices(args,args)
        self.assertEqual(result["length"][0,1],0.)
        self.assertAlmostEqual(result["nearest"][1,0],np.sqrt(2.)/3)
        self.assertAlmostEqual(result["mse"][0,1],4./3)


class MappingChecks(unittest.TestCase):
    def test_release_number(self):
        self.assertEqual(Release("chain",2,5,12,("A","B")).keys()[0],("GEN5","A",12))
        self.assertEqual(Release("solo",3,5,12,("A",)).keys()[0],("SOLO","A",60))

    @unittest.skipUnless(PATH.exists(),"optional flight archive")
    def test_supplied_mapping(self):
        verify()
        with ZipFile(PATH) as z:
            plan = manifest(z)
            self.assertEqual(len(filenames(z,plan)),2175)
        r = {(t.unit,t.block):t for t in plan if t.arm=="chain" and t.trial==12}
        self.assertEqual(r[1,5].subjects,())
        self.assertEqual(r[2,5].subjects[0],r[2,4].subjects[-1])
        self.assertNotEqual(r[3,4].subjects[-1],r[7,4].subjects[-1])

class BundleChecks(unittest.TestCase):
    def test_dependence_and_ties(self):
        from experiments.pooling import analyze,assignment_sd
        arr = np.array([[1.,7.,5.],[5.,7.,4.],[6.,5.,4.]])
        data = [dict(early=i,late=j,dist=arr[i,j]) for i,j in np.ndindex(3,3)]
        one = analyze(data,list(range(3)),"dist",1)
        four = analyze(data,list(range(3)),"dist",4)
        self.assertEqual(one["rank_p"],four["rank_p"])
        self.assertAlmostEqual(one["rank_sd"]*16,four["rank_sd"])
        self.assertNotEqual(one["naive_p"],four["naive_p"])
        values = [sum(arr[i,j] for i,j in enumerate(p)) for p in itertools.permutations(range(3))]
        self.assertAlmostEqual(np.std(values),assignment_sd(arr))
        self.assertEqual(one["mean_p"],np.mean(values<=np.trace(arr)))
