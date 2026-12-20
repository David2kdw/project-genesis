import json
import unittest
from dataclasses import replace

import numpy as np

from genesis.cohorts import Cohorts,recruit,signal
from genesis.finite import CountChain
from genesis.policies import Change,Habitat,Policies
from genesis.records import Rule
from genesis.randomness import stream


class TestCohorts(unittest.TestCase):
    def test_config(self):
        h=Habitat(schedule=(Change(0,3,read="latest"),Change(2,reverse=True),Change(3,read="off")))
        self.assertEqual(h,Habitat.from_dict(json.loads(json.dumps(h.to_dict()))))
        self.assertTrue(h.at(2).reverse)
        self.assertEqual(h.at(2).read,"latest")
        self.assertEqual(h.at(3).read,"off")
        self.assertEqual(h.at(4).read,h.read)
        for fields in [dict(capacity=0),dict(clock="years"),dict(order="sort"),
                       dict(erosion=-.4),dict(record_cost=-1.),dict(strategies=(0.,.5,.5)),
                       dict(bases=("cue",)),dict(founding_x=.31),dict(initial=200),
                       dict(read="other",contexts=1),dict(contexts=True),
                       dict(schedule=(Change(0,3,cue=.3),Change(1,cue=.7)))]:
            with self.assertRaises(ValueError):
                replace(h,**fields)

    def test_signal_tie_and_signed_strategy(self):
        a=np.array([[1,-1,0],[-1,-1,1],[0,0,0],[1,0,0]])
        orient=np.array([1,-1,-1,-1])
        f,v=signal(a,orient,"majority")
        np.testing.assert_array_equal(v,[0,1,0,1])
        np.testing.assert_array_equal(f,[0,1,0,0])
        f,v=signal(a,orient,"sample")
        np.testing.assert_allclose(f,[.5,2/3,.5,0])
        np.testing.assert_array_equal(v,[1,1,0,1])
        h=Habitat(bases=("coin","plus","minus","cue","inverse"),strategies=(-1.,0.,1.))
        p=Policies(h)
        base=p.baseline(orient,.8)
        result=p.action(base,f,v)
        np.testing.assert_allclose(result[:,0],[.5,1/3,.5,1.])
        np.testing.assert_allclose(result[:,2],[.5,2/3,.5,0.])
        np.testing.assert_allclose(result[2],base[2])
        np.testing.assert_allclose(base[0,1::3],[.5,1.,0.,.8,.2])

    def test_transmission(self):
        a=Policies(Habitat(mutation_base=.2,mutation_record=.5,strategies=(-1.,0.,1.)))
        np.testing.assert_allclose(a.mutation.sum(axis=1),1.)
        self.assertAlmostEqual(a.mutation[0,0],.8*.75)
        self.assertAlmostEqual(a.mutation[0,4],.1*.25)
        self.assertAlmostEqual(a.mutation[0,2],0.)
        rng=stream(7254)
        x=np.array([[0.,.57,.43],[1.,0.,0.],[0.,0.,1.],[.4,.35,.25],[0.,0.,0.]])
        n=np.array([100000,100000,100000,100000,0])
        sample=recruit(rng,n,x)
        np.testing.assert_array_equal(sample.sum(axis=1),n)
        np.testing.assert_array_equal(sample[x==0],0)
        self.assertLess(abs(sample-n[:,None]*x).max(),750.)

    def test_exact_step_distribution_with_endogenous_sign(self):
        r=Rule()
        w=70000
        h=Habitat.fixed(r,.6,7,4)
        run=Cohorts(h,8301,w)
        run.records[:,0,0]=-run.env[:,0]
        run.step(measure=False)
        prev=run.counts[:,0].copy()
        observation=run.step(measure=False).values
        good=observation["match_if_read"] if "match_if_read" in observation else None
        self.assertIsNone(good)
        # The second orientation is the next sign state after the first step.
        # Compare the stored mark before that second step using a repeated draw.
        run2=Cohorts(h,8301,w)
        run2.records[:,0,0]=-run2.env[:,0]
        marks=run2.step(measure=False).values["record"]
        aligned=observation["orientation"]==marks
        new_idx=np.where(prev==0,14,np.where(aligned,prev-1,prev-1+7))
        empirical=np.bincount(new_idx,minlength=15)/w
        exact=CountChain(r,7).transition(.6)
        target=np.r_[exact.active[10],exact.death[10]]
        self.assertLess(abs(empirical-target).max(),.006)
        self.assertLess(abs(empirical-target).sum(),.022)

    def test_no_read_and_off(self):
        h=Habitat.fixed(Rule(write="off"),1.,32,16)
        run=Cohorts(h,101,32)
        for _ in range(10):
            frame=run.step().values
            self.assertFalse(frame["valid"].any())
            np.testing.assert_array_equal(frame["record"],0)
            np.testing.assert_array_equal(frame["record_effect"],0.)
            idx=frame["n"]>0
            np.testing.assert_allclose(frame["expected_match"][idx],h.rule.cue)
            np.testing.assert_allclose(frame["cue_gain"][idx],h.rule.spread*(h.rule.cue-.5))

    def test_partial_access(self):
        h=Habitat.fixed(Rule(write="external",error=0.,switch=0.),.8,100,60,
                        schedule=(Change(1,access=.5),))
        run=Cohorts(h,234)
        run.step()
        f=run.step().values
        np.testing.assert_allclose(f["record_use"],.4)
        np.testing.assert_allclose(f["reliance"],.8)
        np.testing.assert_allclose(f["expected_match"],.4+.6*h.rule.cue)
        np.testing.assert_allclose(f["private_use"],.6)
        np.testing.assert_allclose(f["deep_effect"],0.)
        a=Cohorts(replace(h,schedule=(Change(0,30,access=0.),)),512,15)
        b=Cohorts(replace(h,schedule=(),read="off"),512,15)
        for t in range(30):
            x,y=a.step().values,b.step().values
            for key in ("next_n","correct","cue_gain","deep_effect","record_gain","record_use"):
                np.testing.assert_array_equal(x[key],y[key])

    def test_orientation_symmetry(self):
        h=Habitat(schedule=(Change(0,reverse=True),),seed_probability=.3)
        x=Cohorts(h,103,54)
        y=Cohorts(replace(h,schedule=()),103,54)
        for t in range(28):
            a,b=x.step().values,y.step().values
            np.testing.assert_array_equal(x.env,-y.env)
            np.testing.assert_array_equal(x.records,-y.records)
            np.testing.assert_array_equal(x.counts,y.counts)
            for key in ("n","next_n","correct","filled","cue_gain","record_gain","deep_effect"):
                np.testing.assert_allclose(a[key],b[key])

    def test_shared_schedule_after_fork(self):
        h=Habitat(clock="steps",disaster=.07,erosion=.04,seed_probability=.5)
        run=Cohorts(h,55,50)
        for t in range(12):
            run.step()
        no=run.fork("no",schedule=(Change(12,100,read="off"),))
        self.assertFalse(np.shares_memory(run.counts,no.counts))
        np.testing.assert_array_equal(run.records,no.records)
        for _ in range(35):
            a,b=run.step().values,no.step().values
            for key in ("reset","wipe","context","orientation","flipped"):
                np.testing.assert_array_equal(a[key],b[key])
            np.testing.assert_array_equal(b["record_effect"],0.)
            np.testing.assert_array_equal(b["deep_effect"],0.)
            self.assertTrue(np.all((a["n"]<=h.capacity)&(b["next_n"]<=h.capacity)))

    def test_measuring_does_not_affect_dynamics(self):
        h=Habitat(initial=0,seed_probability=.35,seed_count=8,order="cycle")
        a=Cohorts(h,230,10)
        b=Cohorts(h,230,10)
        for t in range(40):
            x=a.step(inspect=2)
            y=b.step(measure=False)
            np.testing.assert_array_equal(x.values["context"],t%4)
            for field in y.values:
                np.testing.assert_array_equal(x.values[field],y.values[field])
            for key in ("records","counts","times","env"):
                np.testing.assert_array_equal(getattr(a,key),getattr(b,key))

    def test_old_traces_survive_reset(self):
        h=Habitat.fixed(Rule(write="external",error=0.,switch=0.,depth=3),1.,100,50,
                        seed_probability=1.,seed_count=10,schedule=(Change(1,reset=True),Change(3,wipe=True)))
        replay=Cohorts(h,32).trace(4)
        json.dumps(replay,allow_nan=False)
        a,b,c,d=replay["frames"]
        self.assertEqual(b["n"],0)
        self.assertTrue(c["seeded"])
        self.assertEqual(c["prior_episode"],1)
        self.assertEqual(c["source_times"],[None,0,None])
        self.assertTrue(c["valid"])
        self.assertAlmostEqual(c["expected_match"],1.)
        self.assertAlmostEqual(c["deep_gain"],(1.-h.rule.cue)*h.rule.spread)
        self.assertEqual(d["retained"],0)
        self.assertEqual(d["record_gain"],0.)

    def test_ledger_conservation_and_ages(self):
        h=Habitat(initial=32,seed_probability=.4,seed_count=6,disaster=.03,erosion=.02,
                  schedule=(Change(13,5,read="other"),))
        data=Cohorts(h,1928,8).trace(75,index=3)
        self.assertEqual(data,json.loads(json.dumps(data)) | {"config":h.to_dict()})
        prior=h.initial
        for row in data["frames"]:
            self.assertEqual(row["before"],prior)
            prior=row["next_n"]
            policies=row["policies"]
            for stat,label in [("n","count"),("next_n","next"),("correct","correct")]:
                self.assertEqual(sum(x[label] for x in policies),row[stat])
            self.assertAlmostEqual(sum(x["intensity"] for x in policies),row["intensity"])
            for sign,t in zip(row["signs"],row["source_times"]):
                if t is None:
                    self.assertEqual(sign,0)
                else:
                    self.assertLess(t,row["t"])
                    self.assertEqual(data["frames"][t]["record"],sign)
                    self.assertEqual(data["frames"][t]["context"],row["source"])


if __name__=="__main__":
    unittest.main()
