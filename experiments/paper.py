"""Verify the December sources, then optionally rebuild a recorded Linux executable."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
MANIFEST_SHA = "20c3e7db2eb10bc13ef7442c940fd8fc39a7a3b6947e4f5e463dbd9b8444663a"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verify(root=ROOT):
    """Pin the public projection of the private receipt, not just the file hashes."""
    raw = (root / "tests/kernel_source_manifest.json").read_bytes()
    if sha(raw) != MANIFEST_SHA:
        raise ValueError("December build manifest changed")
    manifest = json.loads(raw)
    for row in manifest["files"].values():
        path = root / row["path"]
        if not path.is_file() or not path.resolve().is_relative_to(root.resolve()):
            raise ValueError("Missing/outside source: " + row["path"])
        if sha(path.read_bytes()) != row["sha256"]:
            raise ValueError("December source mismatch: " + row["path"])
    return manifest


def build(manifest, name, output, lemon):
    recipe = manifest["programs"][name]
    if sys.platform != "linux":
        raise SystemExit("The archived campaign drivers require Linux.")
    if name == "oracle" and (lemon is None or not (lemon / "lemon/matching.h").is_file()):
        raise SystemExit("Pass --lemon-include pointing to the configured LEMON headers.")
    output = output.resolve()
    output.mkdir(exist_ok=True, parents=True)
    target = output / name
    if target.exists() or target.is_symlink():
        raise SystemExit(f"Use an empty output location; {target} already exists.")
    compiler = os.environ.get("CXX", "g++")
    version = subprocess.check_output([compiler, "-dumpfullversion"], text=True).strip()
    print(f"Local compiler: {compiler} {version}; original: GCC {manifest['compiler']['version']}", flush=True)
    # Recreate exactly the recorded transitive source set, not the developer's
    # include paths. In particular, profiling uses its own observed/include.
    with TemporaryDirectory(prefix="mwm-paper-") as tmp:
        for key in recipe["dependencies"]:
            row = manifest["files"][key]
            dest = Path(tmp) / key
            dest.parent.mkdir(exist_ok=True, parents=True)
            raw = (ROOT / row["path"]).read_bytes()
            if sha(raw) != row["sha256"]:
                raise ValueError("Source changed during build: " + key)
            dest.write_bytes(raw)
        args = ["-I" + str(lemon.resolve()) if arg == "-I{lemon}" else arg
                for arg in recipe["arguments"]]
        subprocess.run([compiler, *args, "-o", str(target)], cwd=tmp, check=True)
    print("Built", target)
    return target


def smoke(target):
    """Exercise the frozen input, CPU and mate guards, not the distribution CLI."""
    graph = ROOT / "experiments/fixtures/eligible.mtx"
    cpu = min(os.sched_getaffinity(0))
    with TemporaryDirectory(prefix="mwm-smoke-") as tmp:
        for engine in ("edmonds", "gabow", "scaling"):
            mates = Path(tmp) / (engine + ".mates")
            env = dict(os.environ, OMP_NUM_THREADS="1", OMP_DYNAMIC="FALSE", OMP_PROC_BIND="FALSE",
                       HPC_INPUT_SUITE="B", HPC_EXPECT_N="4", HPC_EXPECT_M="4",
                       HPC_EXPECT_DIGEST="b0838905ba6751e2", HPC_EXPECT_CPU=str(cpu),
                       HPC_AUDIT_MATES=str(mates))
            cmd = [str(target), engine, str(graph), "general", "file", "1000", "1",
                   "1" if engine == "scaling" else "0", "1"]
            trial = subprocess.run(cmd, cwd=tmp, env=env, check=True, capture_output=True,
                                   text=True, timeout=60, preexec_fn=lambda: os.sched_setaffinity(0, {cpu}))
            result, = [s for s in trial.stdout.splitlines() if s.startswith("RESULT ")]
            fields = dict(pair.split("=", 1) for pair in result.split()[1:])
            if (trial.stderr or fields["status"] != "success" or fields["exact-weight"] != "13"
                    or fields["card"] != "2" or mates.read_text().split() != ["1", "0", "3", "2"]):
                raise RuntimeError("Frozen-driver check failed: " + engine)
            print(engine, "weight=13, matching verified")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", metavar="PROGRAM")
    parser.add_argument("--output", type=Path, default=ROOT / "build-experiments")
    parser.add_argument("--lemon-include", type=Path)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    data = verify()
    print(f"Verified {len(data['files'])} frozen paths.")
    if args.smoke and args.build not in ("clean-o1", "clean-lifting"):
        parser.error("--smoke requires --build clean-o1 or clean-lifting")
    if args.build:
        if args.build not in data["programs"]:
            parser.error("choose from " + ", ".join(data["programs"]))
        target = build(data, args.build, args.output, args.lemon_include)
        if args.smoke:
            smoke(target)


if __name__ == "__main__":
    main()
