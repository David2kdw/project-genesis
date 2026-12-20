import json
import math
import unittest
from dataclasses import replace
from pathlib import Path

import numpy as np

from genesis.chain import Chain, Edge, PathRecord
from genesis.fate import FirstPassage, uniformized
from genesis.randomness import stream

CONFIG = Path(__file__).resolve().parents[1] / "configs/world.json"


def race():
    return Chain({"a": [], "b": [], "loss": []}, [
        Edge("a", "b", .3, "east"),
        Edge("a", "b", .1, "west"),
        Edge("a", "loss", .6, "vanish")], "a")


class NetworkTest(unittest.TestCase):
    def test_trace_example(self):
        c = Chain.load(CONFIG)
        path = c.sample(40., stream(5, "chain"))
        self.assertEqual(path.last, "closed")
        self.assertIsNotNone(path.first(["joint"]))
        self.assertLess(path.first(["commons"]), path.first(["response"]))
        report = c.explain(path)
        self.assertEqual(report["tail"]["no_jump_probability"], 1)
        for event in report["events"]:
            choices = event["choices"]
            self.assertAlmostEqual(sum(x["probability"] for x in choices), 1.)
            i = np.searchsorted(np.cumsum([x["probability"] for x in choices]), event["draw"])
            self.assertEqual(event["cause"], choices[i]["cause"])
        restored = Chain.from_dict(json.loads(json.dumps(report["model"])))
        self.assertEqual(path, restored.sample(40., stream(5, "chain")))

    def test_log_density(self):
        c = race()
        self.assertEqual(c.log_density(PathRecord("a", 3., ())), -3.)
        p = c.sample(100, stream(341))
        e = p.events[0]
        self.assertAlmostEqual(c.log_density(p), math.log(e.rate)-e.t)
        self.assertEqual(c.scale({e.cause: 0}).log_density(p), -math.inf)
        with self.assertRaises(ValueError):
            c.log_density(replace(p, horizon=e.t/2))

    def test_current_and_ever_differ(self):
        c = Chain.load(CONFIG)
        t = 8.
        f = FirstPassage(c, c.marks["conjunction"])
        self.assertGreater(f.by(t), c.probabilities(t)[c.index["joint"]])
        self.assertAlmostEqual(c.probabilities(t)[-1], 1-math.exp(-.08*t))

    def test_invalid(self):
        for e in (Edge("a", "a", 1., "self"), Edge("a", "c", 1., "bad"),
                  Edge("a", "b", 0., "bad"), Edge("a", "b", -1., "bad"),
                  Edge("a", "b", math.inf, "bad"), Edge("a", "b", math.nan, "bad")):
            with self.assertRaises(ValueError):
                Chain({"a": [], "b": []}, [e], "a")
        c = race()
        with self.assertRaises(ValueError):
            c.replace([*c.edges, c.edges[0]])
        with self.assertRaises(ValueError):
            c.scale({"typo": 1})
        with self.assertRaises(ValueError):
            c.stop_at("loss")
        with self.assertRaises(ValueError):
            c.sample(-1., stream(1))
        with self.assertRaises(RuntimeError):
            c.sample(100, stream(1), max_events=0)
        with self.assertRaises(ValueError):
            Chain.from_dict({**c.to_dict(), "typo": 3})
        with self.assertRaises(ValueError):
            stream(-1)

    def test_parallel_channels(self):
        c = race()
        np.testing.assert_allclose(c.Q[0], [-1, .4, .6])
        f = FirstPassage(c, ["b"])
        self.assertAlmostEqual(f.eventual(), .4)
        self.assertAlmostEqual(f.by(1), .4*(1-math.exp(-1)))
        self.assertAlmostEqual(f.passage(1).mean_if_hit, 1.-1./math.expm1(1.))
        self.assertAlmostEqual(f.passage(0, "b").mean_if_hit, 0)
        self.assertIsNone(f.passage(0).mean_if_hit)
        self.assertIsNone(f.passage(1, "loss").mean_if_hit)
        self.assertEqual(f.conditioned().sinks, ("b", "loss"))

    def test_traps(self):
        c = Chain({"a": [], "b": [], "c": [], "d": []},
                  [Edge("a", "b", 2, "reach"), Edge("a", "c", 3, "fail"),
                   Edge("c", "d", 1., "round"), Edge("d", "c", 1., "back")], "a")
        f = FirstPassage(c, ["b"])
        self.assertEqual(f.dead, ("c", "d"))
        self.assertAlmostEqual(f.eventual(), .4)
        np.testing.assert_allclose(f.conditioned().Q[0], [-5., 5., 0., 0.])
        with self.assertRaises(ValueError):
            FirstPassage(c.scale({"reach": 0}), ["b"]).conditioned()

    def test_uniformization(self):
        c = race()
        f = FirstPassage(c, ["b"])
        r = uniformized(f, 2., 60_000, stream(51))
        self.assertLess(abs(np.isfinite(r.hit_time).mean()-f.by(2)), .008)
        np.testing.assert_allclose(np.bincount(r.end)/len(r.end), c.probabilities(2), atol=.008)
        self.assertTrue(np.all(r.predecessor[np.isfinite(r.hit_time)] == 0))
        np.testing.assert_array_equal(uniformized(f, 2, 8, stream(1), start="b").hit_time, 0.)
        with self.assertRaises(RuntimeError):
            uniformized(f, 2, 8, stream(1), max_ticks=0)

    def test_transform(self):
        c = Chain.load(CONFIG)
        f = FirstPassage(c, ["joint"])
        for k in (.01, .4, 1., 1.5, 100.):
            alt = FirstPassage(f.tilt(k), f.target)
            h = 1-f.prob + k*f.prob
            np.testing.assert_allclose(f.chain.Q@h, 0., atol=1e-13)
            np.testing.assert_allclose(alt.prob, k*f.prob/h)
            self.assertAlmostEqual(alt.passage(9).mean_if_hit, f.passage(9).mean_if_hit)
            # Telescoping also holds on censored paths, with the last state as endpoint.
            for i in range(40):
                p = f.chain.sample(12, stream(i))
                delta = alt.chain.log_density(p)-f.chain.log_density(p)
                self.assertAlmostEqual(delta, math.log(h[c.index[p.last]]/h[0]))


if __name__ == "__main__":
    unittest.main()
