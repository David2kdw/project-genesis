"""Reconcile the two fixed search snapshots offline. No remote lookups."""
import collections
import json
import unittest
from urllib.parse import parse_qs, urlsplit

from tools.evidence_followup import SOURCES, load, normalize, request_id


def index(name, key="rank"):
    rows = load(name)
    result = {row[key]: row for row in rows}
    if len(result) != len(rows) or any(None in r or None in r.values() for r in rows):
        raise ValueError(f"duplicate keys or uneven columns in {name}")
    return result


class EvidenceLedger(unittest.TestCase):
    def test_rank_join_and_search(self):
        queries = dict(json.loads((SOURCES / "queries.json").read_text(encoding="utf8")))
        requests = index("retrievals.tsv", "query")
        self.assertEqual(len(requests), 15)
        self.assertEqual(queries.keys(), requests.keys())
        hits, first = index("hits.tsv"), index("screening.tsv")
        expected = set()
        for key, r in requests.items():
            params = parse_qs(urlsplit(r["url"]).query)
            self.assertEqual([queries[key]], params["query.title"])
            self.assertEqual(params["rows"], [r["returned"]])
            self.assertEqual(params["filter"], ["until-pub-date:2026-12-19"])
            self.assertEqual(r["returned"], "12")
            expected.update(f"{key}.{i:02d}" for i in range(1, 13))
        self.assertEqual(expected, hits.keys())
        self.assertEqual(expected, first.keys())
        self.assertEqual(len(set(normalize(r["doi"]) for r in hits.values())), 180)
        for k, row in hits.items():
            self.assertEqual(k, row["primary"])
            self.assertTrue(row["title"] and row["doi"] and first[k]["reason"])
        self.assertEqual(collections.Counter(r["decision"] for r in first.values()),
                         dict(keep=49, open=51, exclude=64, duplicate=16))

    def test_followup_bounded_sample(self):
        hits = index("hits.tsv")
        open_ranks = {k for k, r in index("screening.tsv").items() if r["decision"] == "open"}
        second = index("followup.tsv")
        response = index("followup-requests.tsv")
        self.assertEqual(open_ranks, second.keys())
        self.assertEqual(open_ranks, response.keys())
        self.assertEqual(collections.Counter(r["outcome"] for r in second.values()),
                         dict(open=32, group=2, lead=7, use=10))
        self.assertEqual(sum(int(r["matches"]) for r in response.values()), 49)
        self.assertEqual(sum(int(r["descriptions"]) > 0 for r in response.values()), 20)
        versions = index("versions.tsv", "key")
        for key, r in second.items():
            info = response[key]
            self.assertEqual(info["doi"], hits[key]["doi"])
            self.assertEqual(info["url"], request_id(info["doi"]))
            self.assertRegex(info["sha256"], r"^[0-9a-f]{64}$")
            self.assertTrue(r["note"])
            if r["outcome"] != "open":
                self.assertEqual(info["matches"], "1")
                if r["extent"] == "full-notice":
                    # Original correction checked via PMC, despite no graph description.
                    self.assertEqual(versions[key]["version"].split(".")[0], r["other_id"])
                else:
                    self.assertGreater(int(info["descriptions"]), 0)
            if r["outcome"] == "use":
                self.assertIn(r["extent"], {"abstract", "sections"})
                self.assertTrue(r["other_id"])
            if r["other_id"].startswith("arXiv:"):
                self.assertEqual(r["other_id"], "arXiv:" + versions[key]["version"])

    def test_consulted_version_keys(self):
        versions = index("versions.tsv", "key")
        self.assertEqual(len({v["sha256"] for v in versions.values()}), len(versions))
        notes = "\n".join(p.read_text(encoding="utf8") for p in (SOURCES / "notes").glob("*.md"))
        for k, r in versions.items():
            self.assertRegex(r["sha256"], r"^[0-9a-f]{64}$")
            self.assertIn(r["format"], {"PDF", "JATS", "XML"})
            version = r["version"]
            if version.startswith("PMC"):
                version = version.split(".")[0]
            self.assertTrue(version in notes or k in notes, k)
