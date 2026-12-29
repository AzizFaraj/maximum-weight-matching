"""Require the complete December source set, without post-campaign exceptions."""
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "experiments"))
import paper


if __name__ == "__main__":
    data = paper.verify()
    recipes = data["programs"]
    clean = recipes["clean-o1"]
    if len(clean["dependencies"]) != 45 or "-DMBX_NCA_SECTION4_INTEGRATION" not in clean["arguments"]:
        raise SystemExit("Incomplete clean build or wrong NCA selector")
    print(f"{len(data['files'])} frozen paths verified, including all 45 clean dependencies")
