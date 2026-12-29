"""Compare the distribution to the private December tarball without extracting it."""
import argparse
from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import tarfile

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "tests/kernel_source_manifest.json"
ARCHIVE_SHA = "d89c4b75d17a059687211c401d6524a4f5028843d193df999d618fcd6aab863b"
SOURCE_SHA = "9f9c323d8ddb382c248879e6386adec7b3442d51bc7809ab96f7ec5e75c9f27c"
PROGRAMS = (
    "clean-o1", "clean-lifting", "plain-o1", "plain-lifting", "trace-o1",
    "anchor-o1", "count-o1", "profile-o1", "nca-detail-o1", "oracle",
    "nca-unit-optimized-test_bounded_clean",
)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def distribution_path(key, hashes):
    # Byte-identical observed headers share a single physical copy. The build
    # restores the original include trees before invoking the compiler.
    group, name = key.split("/", 1)
    if group == "observed":
        for base in ("include", "compact"):
            original = base + "/" + Path(name).name
            if hashes.get(original) == hashes[key]:
                return distribution_path(original, hashes)
    if group == "include":
        if name in {"Graph.h", "Functional.h", "Types.h", "Utility.h"}:
            return key
        if name in {"BinaryEventHeap.h", "BucketPQ.h", "ScalingMatching.h",
                    "ScalingFastMWPM.h", "ScalingS5Engine.h", "SplitFindmin.h"}:
            return "src/scaling/" + name
        return "src/classic/" + name
    if group == "compact":
        return "src/classic/" + name
    if group == "unit":
        return "tests/" + key
    if key == "src/Graph.cc":
        return key
    return "experiments/" + key


def project_record(build, program):
    deps = build["dependencies"][program]
    files = sorted({path for unit in deps for path in unit["project"]})
    command = build["commands"][program]
    if command[0] != build["compiler"]["path"] or command[-2:] != ["-o", build["binaries"][program]["path"]]:
        raise ValueError("Unexpected build command: " + program)
    # Keep the exact order of the forced headers, switches and translation
    # units, replacing only paths specific to the build machine.
    arguments = []
    for arg in command[1:-2]:
        if arg == "-I" + build["lemon"]["include"]:
            arg = "-I{lemon}"
        elif "/hpc_mwm_complete_o1_20261204/" in arg:
            arg = ("-I" if arg.startswith("-I") else "") + arg.split("/hpc_mwm_complete_o1_20261204/")[1]
        if arg.startswith(("/", "-I/")):
            raise ValueError("Unmapped absolute path in " + program)
        arguments.append(arg)
    return dict(arguments=arguments, dependencies=files, hpc_binary_sha256=build["binaries"][program]["sha256"])


def check_execution(tar, receipt):
    """Tie recipes to executions, not just to every binary the setup job built."""
    programs = Counter()
    timing = 0
    for member in tar:
        if not member.name.startswith("mwm-complete-o1/runtime/runs/task-") or not member.name.endswith("/task.json"):
            continue
        task = json.load(tar.extractfile(member))
        for cell in task["cells"]:
            plan = cell["cell"]
            name = "oracle" if plan["mode"] == "oracle" else plan["mode"] + "-" + plan["backend"]
            if cell["execution"]["command"][0] != receipt["binaries"][name]["path"]:
                raise ValueError("Wrong program for task " + str(task["index"]))
            programs[name] += 1
            if task["group"] == "timing":
                run = cell["parsed"]["run"]
                identity = {"HPC_SOURCE_COMMIT": "commit", "HPC_SOURCE_STATE": "source-state",
                            "HPC_BUILD_CONFIG": "build"}
                if name != "clean-o1" or not cell["validated"] or any(
                    f'-D{macro}="{run[key]}"' not in receipt["commands"][name]
                    for macro, key in identity.items()
                ):
                    raise ValueError("Timing source identity mismatch")
                timing += 1
    if timing != 780 or programs != {
        "clean-o1": 815, "clean-lifting": 3, "trace-o1": 198, "count-o1": 140,
        "anchor-o1": 107, "profile-o1": 321, "nca-detail-o1": 6, "oracle": 165,
    }:
        raise ValueError("Unexpected experiment inventory")


def reference(archive):
    data = archive.read_bytes()
    if sha(data) != ARCHIVE_SHA:
        raise ValueError("Expected the original December results archive")
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as tar:
        def read(path):
            return tar.extractfile("mwm-complete-o1/" + path).read()

        receipt = json.loads(read("runtime/build-info/frozen-build.json"))
        manifest = read("source/source-manifest.json")
        if not receipt["passed"] or sha(manifest) != SOURCE_SHA or receipt["source_manifest_sha256"] != SOURCE_SHA:
            raise ValueError("Build is not bound to the campaign's source manifest")
        check_execution(tar, receipt)
        hashes = json.loads(manifest)["files"]
        programs = {name: project_record(receipt, name) for name in PROGRAMS}
        keys = {name for row in programs.values() for name in row["dependencies"]}
        keys.update({"fixtures/eligible.mtx", "include/GabowFrontierAudit.h"})
        files = {}
        sources = {}
        for key in sorted(keys):
            raw = read("source/" + key)
            if sha(raw) != hashes[key]:
                raise ValueError("Bad archived source: " + key)
            path = distribution_path(key, hashes)
            if sources.setdefault(path, raw) != raw:
                raise ValueError("Conflicting source bytes: " + path)
            files[key] = dict(path=path, sha256=hashes[key])
        compiler = {k: receipt["compiler"][k] for k in ("version", "target", "sha256")}
        return dict(archive_sha256=ARCHIVE_SHA, source_manifest_sha256=SOURCE_SHA,
                    compiler=compiler, files=files, programs=programs), sources


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    data, sources = reference(parser.parse_args().archive)
    if data != json.loads(MANIFEST.read_text(encoding="utf-8")):
        raise SystemExit("Manifest does not match the archived compiler and source receipts")
    for path, raw in sources.items():
        if (ROOT / path).read_bytes() != raw:
            raise SystemExit("Archived bytes differ: " + path)
    print(f"Matched {len(data['files'])} archived paths and {len(data['programs'])} build recipes.")
