"""Regression tests for fail-closed source and build provenance."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from test_source_identity import ROOT, paper


class ManifestGuards(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.manifest = self.root / "tests/kernel_source_manifest.json"
        self.manifest.parent.mkdir()
        self.manifest.write_bytes((ROOT / "tests/kernel_source_manifest.json").read_bytes())
        self.data = json.loads(self.manifest.read_bytes())
        for row in self.data["files"].values():
            path = self.root / row["path"]
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes((ROOT / row["path"]).read_bytes())

    def test_missing_source(self):
        (self.root / "src/classic/section4_nca.h").unlink()
        with self.assertRaisesRegex(ValueError, "Missing/outside"):
            paper.verify(self.root)

    def test_changed_bytes(self):
        for path in ("src/classic/MatchingEngine.h", "src/classic/MonotoneSupport.inc",
                     "src/scaling/ScalingMatching.h", "experiments/driver/clean.cc",
                     "experiments/observed/include/MatchingEngine.h"):
            with self.subTest(path=path):
                target = self.root / path
                original = target.read_bytes()
                target.write_bytes(original + b" ")
                with self.assertRaisesRegex(ValueError, "source mismatch"):
                    paper.verify(self.root)
                target.write_bytes(original)

    def test_fallback_or_changed_manifest(self):
        args = self.data["programs"]["clean-o1"]["arguments"]
        args.remove("-DMBX_NCA_SECTION4_INTEGRATION")
        self.manifest.write_text(json.dumps(self.data), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "manifest changed"):
            paper.verify(self.root)

    def test_empty_row_fix_is_already_in_the_frozen_source(self):
        for key in ("include/MatchingEngine.h", "observed/include/MatchingEngine.h"):
            header = self.root / self.data["files"][key]["path"]
            raw = header.read_bytes()
            self.assertEqual(raw.count(b"mData.data() + mOff[u]"), 2)
            self.assertNotIn(b"&mData[mOff[u]]", raw)


if __name__ == "__main__":
    unittest.main(verbosity=2)
