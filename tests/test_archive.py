import io
import json
import tempfile
import unittest
from contextlib import redirect_stderr,redirect_stdout
from dataclasses import replace
from pathlib import Path

import numpy as np

from genesis.audit import audit_record
from genesis.cli import main
from genesis.inspect import attempt,lineage,observe
from genesis.space import run_config,simulate_config
from genesis.storage import load_record,save_npz


class SpaceStorage(unittest.TestCase):
    def setUp(self):
        self.cfg = json.loads(Path("configs/space.json").read_text())
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)/"sample.npz"

    def test_full(self):
        h = simulate_config(self.cfg,5)
        save_npz(self.path,h,self.cfg)
        other,data = load_record(self.path)
        self.assertEqual(h.episodes,other.episodes)
        self.assertEqual(h.attempts,other.attempts)
        self.assertEqual(h.profiles,other.profiles)
        self.assertTrue(audit_record(other,data,routes=True,replay=True)["exact_replay"])
        r = attempt(other,17)
        self.assertEqual(r["outcome"],"refractory")
        self.assertGreater(r["eligible_after"],r["arrival"])
        self.assertEqual(sum(t["chosen"] for t in r["choices"]),1)
        self.assertEqual(r["ancestry"][-1]["episode"],r["parent"])
        z = observe(h,3500,self.cfg["observer"],470,site=442)
        self.assertEqual(z["interpretation"],"same_family_successor")
        self.assertEqual(z["trace_from"],65)
        self.assertEqual(z["current"],89)
        data["config"]["disk"]["height"] = 0.
        with self.assertRaisesRegex(ValueError,"replay"):
            audit_record(other,data,replay=True)

    def test_empty(self):
        for anchored in (False,True):
            cfg = self.cfg
            cfg["dynamics"].update(anchors=[[0,0]] if anchored else [],origin_rate=0.,reach=0.)
            h = simulate_config(cfg,7)
            save_npz(self.path,h,cfg)
            h2,info = load_record(self.path)
            self.assertEqual(h2.attempts,h.attempts)
            self.assertTrue(audit_record(h2,info,routes=True,replay=True)["exact_replay"])
            with self.assertRaises(ValueError):
                lineage(h2,100)
            if anchored:
                h2.episodes[0] = replace(h2.episodes[0],parent=0)
                with self.assertRaisesRegex(ValueError,"circular"):
                    lineage(h2,0)

    def test_bad_archive(self):
        np.savez(self.path,header=np.array([1.]))
        with self.assertRaises(ValueError):
            load_record(self.path)
        path = self.path.with_suffix(".json")
        path.write_text(json.dumps(run_config(self.cfg,5,compact=True)))
        with self.assertRaisesRegex(ValueError,"complete"):
            load_record(path)

    def test_cli(self):
        def call(*args):
            out = io.StringIO()
            with redirect_stdout(out):
                main(list(args))
            return json.loads(out.getvalue()) if out.getvalue() else {}
        for ext in (".npz",".json"):
            name = str(self.path.with_suffix(ext))
            call("space","configs/space.json","--out",name)
            q = call("audit",name,"--replay","--routes")
            self.assertEqual(q["episodes"],100)
            self.assertEqual(q["checked_routes"],147)
            self.assertEqual(call("why",name,"--attempt","17")["blocked_by"],12)
            self.assertEqual(call("observe",name,"--site","442")["current"],89)
            z = call("observe",name,"--position","100000","0","0","--unlimited")
            self.assertEqual(z["snapshot"]["visible"],0)
            z = call("observe",name,"--instant","--unlimited")
            self.assertEqual(z["snapshot"]["received"],z["snapshot"]["emitting"])
        with self.assertRaises(SystemExit),redirect_stderr(io.StringIO()):
            call("space","configs/space.json","--compact","--out",str(self.path))


if __name__=="__main__":
    unittest.main()
