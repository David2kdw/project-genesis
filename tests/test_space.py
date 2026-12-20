import json
import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np

from genesis.audit import audit, audit_file, restore
from genesis.geometry import Sites
from genesis.profiles import Profile, bank, bridge
from genesis.space import Dynamics, run_config, simulate


class TestSpace(unittest.TestCase):
    def setUp(self):
        self.locs = Sites([[0,0,0],[6,0,0],[10,0,0]])
        self.d = Dynamics(120,0,.5,.5,8,2,10,1,((0,0),))
        self.profiles = (Profile.from_dict({"duration":10.}),)

    def test_empty(self):
        h = simulate(self.locs,replace(self.d,anchors=()),self.profiles,14)
        self.assertEqual(h.totals()["episodes"],0)
        self.assertEqual(h.snapshot(10)["visible"],0)
        with self.assertRaises(ValueError):
            h.snapshot(150)

    def test_exclusion_and_relic(self):
        anchors = ((0,2),(0,2),(9,2),(10,2),(11,2))
        d = replace(self.d,anchors=anchors,launch_rate=0.)
        h = simulate(self.locs,d,self.profiles,14)
        self.assertEqual([a.outcome for a in h.attempts],
                         ["accepted","busy","busy","refractory","accepted"])
        self.assertEqual(audit(h)["episodes"],2)
        at_end = h.snapshot(10)
        self.assertEqual((at_end["active"],at_end["received_after_end"]),(0,1))
        self.assertEqual(h.snapshot(19,limit=9.99)["received"],0)
        self.assertEqual(h.snapshot(20)["vacant_relic"],1)
        both = h.snapshot(21)
        self.assertEqual((both["relics"],both["received"],both["visible"]),(1,1,1))
        self.assertEqual(h.snapshot(30)["relics"],0)
        self.assertEqual(h.snapshot(31)["relics"],1)
        self.assertEqual(h.snapshot(41)["visible"],0)

    def test_chains(self):
        h = simulate(self.locs,self.d,self.profiles,4)
        self.assertGreater(h.episodes[1].start,h.episodes[0].stop)
        self.assertTrue(any(a.outcome=="flight" for a in h.attempts))
        self.assertEqual(h.totals()["roots"],1)
        self.assertEqual(audit(h)["episodes"],len(h.episodes))
        for e in h.episodes[1:]:
            self.assertGreaterEqual(e.start,2*self.locs.position[e.site,0])
        # Check that a deliberately impossible flight is rejected.
        h.attempts[1].arrival += .5
        with self.assertRaises(ValueError):
            audit(h)

    def test_isolated(self):
        d = replace(self.d,reach=0.)
        h = simulate(self.locs,d,self.profiles,4)
        self.assertEqual(len(h.episodes),1)
        self.assertGreater(h.totals()["outcomes"]["unreachable"],0)
        audit(h)

    def test_prefix(self):
        d = replace(self.d,origin_rate=.05,horizon=60)
        profiles = self.profiles+(Profile.from_dict(
            {"duration":25,"launch":[[2,3],[8,11],[12,22]]}),)
        early = simulate(self.locs,d,profiles,788)
        late = simulate(self.locs,replace(d,horizon=170),profiles,788)
        audit(early)
        audit(late)
        self.assertEqual(early.snapshot(60,details=True),late.snapshot(60,details=True))
        # A longer run stores later launches, so the global attempt indices can differ.
        self.assertEqual([replace(e,via=0) for e in early.episodes],
                         [replace(e,via=0) for e in late.episodes if e.start<=60])
        take = lambda h:sorted((a.depart,a.parent,a.target,a.arrival) for a in h.attempts
                               if a.depart<=60)
        self.assertEqual(take(early),take(late))

    def test_file_and_observer(self):
        config = json.loads(Path("configs/space.json").read_text())
        result = json.loads(json.dumps(run_config(config,5)))
        h = restore(result)
        self.assertEqual(audit_file(result)["episodes"],len(h.episodes))
        other = run_config(dict(config,observer=[1e6,0.,0.]),5)
        self.assertEqual(result["attempts"],other["attempts"])
        self.assertEqual(other["snapshots"][-1]["visible"],0)
        result["snapshots"][-1]["received"] += 1
        with self.assertRaises(ValueError):
            audit_file(result)

    def test_bridge(self):
        active = np.array([[2,2],[1,1],[1,0],[0,0]])
        ones = np.ones_like(active)
        fields = ("cue_gain","record_effect","record_gain","deep_effect")
        data = {"n":active,"next_n":np.array([[1,1],[1,0],[0,0],[0,0]]),
                **{k:ones for k in fields}}
        thresholds = dict.fromkeys(fields,.5)
        a,b = bridge(data,5.,2,thresholds,"PM","all")
        self.assertEqual((a.duration,a.launch,a.emit),(15.,((10.,15.),),((0.,15.),)))
        self.assertEqual((b.duration,b.launch),(10.,()))
        self.assertFalse(a.capped)
        live = {"n":ones,"next_n":ones,**{k:ones for k in fields}}
        p = bridge(live,1.,2,thresholds,"none","PMBD")[0]
        self.assertEqual(p.emit,((2.,4.),))
        self.assertTrue(p.capped)
        with self.assertRaises(ValueError):
            bridge(dict(data,n=ones),5.,2,thresholds,"PM","all")

    def test_from_cohorts(self):
        from genesis.cohorts import Cohorts
        from genesis.policies import Habitat
        cfg = json.loads(Path("configs/evolution.json").read_text())
        model = dict(kind="cohorts",habitat=cfg["habitat"],seed=31,steps=48,count=30,
                     step_years=10,window=cfg["window"],thresholds=cfg["thresholds"])
        profiles = bank(model)
        sim = Cohorts(Habitat.from_dict(cfg["habitat"]),31,30)
        rows = [sim.step().values for _ in range(48)]
        for i,p in enumerate(profiles):
            self.assertEqual(p.duration,10*sum(r["n"][i]>0 for r in rows))
            self.assertEqual(p.capped,rows[-1]["next_n"][i]>0)
            self.assertTrue(all(a>=120 for a,b in p.emit+p.launch))

    def test_invalid(self):
        for fail in (lambda:Profile(10.,((2,8),(7,10)),()),
                     lambda:Profile(10.,(),((2,12),)),
                     lambda:simulate(self.locs,self.d,(),2),
                     lambda:replace(self.d,speed=1.),
                     lambda:replace(self.d,anchors=((-1,0),))):
            with self.assertRaises(ValueError):
                fail()
