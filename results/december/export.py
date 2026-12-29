#!/usr/bin/env python3
"""Rebuild the compact tables from the author's pinned December collection.

No extraction to disk, execution of archived code or solver invocations. The
archive contains private infrastructure details; only publish the output.
"""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import tarfile
from collections import Counter, defaultdict


ARCHIVE_SHA256 = "d89c4b75d17a059687211c401d6524a4f5028843d193df999d618fcd6aab863b"
PREFIX = "mwm-complete-o1/"
EXCEPTIONS = {669: "kron_g500-logn21", 673: "rgg_n_2_23_s0"}
TABLES = {
    "process_summary", "phase_medians", "anchor_overhead", "scaling_inherited_scale",
    "classic_physical_work", "nca_work", "scaling_operation_totals", "exclusive_phases",
}
SAMPLE = "task cell_index graph_id engine trial mode"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def select(row, fields):
    return {k: row[k] for k in fields.split()}


def load(path):
    """Read the exact bytes checked and retain neither graph data nor binaries."""
    data = path.read_bytes()
    require(hashlib.sha256(data).hexdigest() == ARCHIVE_SHA256, "unexpected archive SHA-256")
    tasks, logs, tables = {}, {}, defaultdict(list)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
        for member in archive:
            if not member.isfile() or not member.name.startswith(PREFIX):
                continue
            name = member.name.removeprefix(PREFIX)
            if name == "runtime/graph-bindings.json":
                graphs = json.load(archive.extractfile(member))
            elif name == "analysis/audit.json":
                checks = json.load(archive.extractfile(member))["checks"]
            elif name == "analysis/table-index.json":
                index = json.load(archive.extractfile(member))["tables"]
            elif name.startswith("analysis/") and name.endswith(".tsv"):
                table = name.split("/")[-1].split(".")[0]
                if table in TABLES:
                    reader = io.StringIO(archive.extractfile(member).read().decode("utf-8"))
                    tables[table].extend(csv.DictReader(reader, delimiter="\t"))
            elif name.startswith("runtime/runs/task-"):
                number, filename = name.split("/", 3)[2:]
                task = int(number.removeprefix("task-"))
                if filename == "task.json":
                    receipt = json.load(archive.extractfile(member))
                    require(task == receipt["index"] and task not in tasks, "bad task index")
                    # Per-scale counter snapshots repeat the full operation vocabulary.
                    # Retain the per-scale checkpoints, not the bulky snapshots.
                    for cell in receipt["cells"]:
                        phase = cell.get("parsed", {}).get("scaling_phases")
                        if phase:
                            phase.pop("counters", None)
                    tasks[task] = receipt
                elif task in EXCEPTIONS and filename.endswith(("solver.out", "solver.err")):
                    logs[task, filename] = archive.extractfile(member).read().decode("utf-8")
    require({t["table"]: t["rows"] for t in index if t["table"] in TABLES}
            == {k: len(tables[k]) for k in TABLES}, "incomplete analysis table")
    require(set(tasks) == set(range(1, 781)) and len(graphs) == 115, "missing task or graph")
    failed = [c for c in checks if not c["passed"]]
    require(len(checks) == 1310 and len(failed) == 2
            and all(c["check"] == "fresh-independent-optimum" for c in failed)
            and {c["graph_id"] for c in failed} == set(EXCEPTIONS.values()), "unexpected audit")
    return graphs, tasks, logs, tables


def oracle_exception(task, cell, graph, logs, identity):
    """Recover the raw oracle result without changing the wrapper's failure."""
    index = task["index"]
    require(EXCEPTIONS[index] == graph["graph_id"] and not logs[index, cell["stderr"]]
            and cell["issue"] == "ValueError: independent archived cardinality differs",
            "unexpected oracle failure")
    records = {}
    for line in logs[index, cell["stdout"]].splitlines():
        key, *pairs = line.split()
        require(key not in records, "duplicate oracle output")
        records[key] = dict(pair.split("=", 1) for pair in pairs)
        require(len(records[key]) == len(pairs), "duplicate oracle field")
    run, cpu, memory = records["ORACLE"], records["CPU_AUDIT"], records["MEMORY"]
    expected = dict(identity, formulation="mwm", graph=graph["graph_path"],
                    digest=graph["digest"], n=str(graph["n"]), m=str(graph["m"]))
    require(run == expected, "oracle configuration or input mismatch")
    require(cpu["hostname"] == task["hardware"]["hostname"] and cpu["affinity_count"] == "1"
            and [int(cpu["cpu"])] == task["hardware"]["affinity"], "unexpected oracle CPU")
    require(memory["scope"] == "whole-process" and memory["units"] == "KiB"
            and memory["measurement"] == "getrusage-RUSAGE_SELF" and int(memory["peak_rss"]) > 0,
            "bad oracle RSS")
    result = records["ORACLE_RESULT"]
    require(0 < float(result["wall"]) < math.inf and graph["expected_mwm_card"] is not None
            and int(result["card"]) != graph["expected_mwm_card"],
            "unexpected oracle clock or cardinality")
    return result


def oracle_result(row, task, cell, graph, logs, identity):
    if cell["validated"]:
        result = cell["parsed"]["result"]
    else:
        result = oracle_exception(task, cell, graph, logs, identity)
    objective = row["formulation"]
    size = int(result["card"])
    perfect = 2 * size == graph["n"]
    # Under unrestricted MWM, equality of optimal weight does not imply equality
    # of cardinality. This check does not waive the separate MWPM requirement.
    require(result["status"] == "success" and result["valid"] == result["feasible"] == "1"
            and result["reported-weight"] == result["exact-weight"] == str(graph[f"expected_{objective}_weight"])
            and 0 <= size <= graph["n"] // 2 and result["perfect"] == str(int(perfect))
            and (objective == "mwm" or (objective == "mwpm" and perfect)), "oracle objective mismatch")
    return dict(select(row, "task cell_index graph_id scope formulation exit validated task_status"),
                issue=cell.get("issue", ""), exact_weight=result["exact-weight"],
                reported_weight=result["reported-weight"], cardinality=size,
                **select(result, "valid feasible perfect"))


def processes(tables, tasks, graphs, logs, out):
    # The first valid independent MWM run supplies the frozen build identifier.
    identity = select(tasks[650]["cells"][0]["parsed"]["run"], "schema commit source-state build")
    hosts = {}
    for source in tables["process_summary"]:
        index, position = int(source["task"]), int(source["cell_index"])
        task, graph = tasks[index], graphs[source["graph_id"]]
        cell = task["cells"][position - 1]
        require(cell["cell"] == task["plan"]["cells"][position - 1]
                and cell["cell_index"] == position and cell["cell"]["engine"] == source["engine"]
                and cell["cell"]["graph_id"] == graph["graph_id"]
                and source["exit"] == "0" and cell["execution"]["exit"] == 0
                and source["validated"] == str(cell["validated"])
                and task["passed"] == cell["validated"] == (index not in EXCEPTIONS),
                f"unexpected result: task {index}, cell {position}")
        require(all(lock["file_sha256"] == graph["file_sha256"] for lock in
                    (task["input_lock"], cell["input_before"], cell["input_after"])), "input changed")
        row = select(source, "task cell_index group scope suite graph_id trial engine backend mode "
                     "formulation solver_s peak_rss_KiB full_mate_sha256 common_cap_s process_wall_s "
                     "exit validated status task_status profile_data_eligible")
        host = task["hardware"]["hostname"]
        row["node_group"] = hosts.setdefault(host, f"H{len(hosts) + 1:02d}")
        out["process_summary"].append(row)
        if row["mode"] == "oracle":
            out["oracles"].append(oracle_result(row, task, cell, graph, logs, identity))
            continue
        parsed = cell["parsed"]
        if row["mode"] == "clean":
            result = parsed["result"]
            out["clean_timings"].append(dict(row, cardinality=result["card"],
                                             exact_weight=result["exact-weight"], perfect=result["perfect"]))
        elif row["mode"] == "trace":
            logical = task["comparisons"]["logical"]
            out["diagnostics"].append(dict(select(row, SAMPLE), logical_status=logical["status"],
                                           logical_length=logical["length"], logical_prefix=logical["prefix"],
                                           **parsed["chassis"]))
        elif row["mode"] == "nca-detail":
            compute = parsed["classic_measurement"]["totals"]["compute_ns"]
            out["nca_detail"].append(dict(select(row, SAMPLE), compute_ns=compute, **parsed["nca"]["work"]))
        elif row["mode"] == "count" and row["engine"] == "scaling":
            for entry in parsed["scaling_phases"]["checkpoints"]:
                out["scaling_checkpoints"].append(dict(select(row, SAMPLE),
                    **select(entry, "scale completed edgeScans formations dissolutions augmentations")))


def pivot(rows, modes):
    """One measured-counter row per solve. Disabled instruments have no value."""
    samples = {}
    for row in rows:
        if row["mode"] not in modes or row.get("availability", "measured") != "measured":
            continue
        key = row["task"], row["cell_index"]
        sample = samples.setdefault(key, select(row, SAMPLE))
        require(row["name"] not in sample, "duplicate counter")
        sample[row["name"]] = row["value"]
    return list(samples.values())


def build(graphs, tasks, logs, tables):
    out = defaultdict(list)
    for graph in graphs.values():
        meta = select(graph, "graph_id paper_suite historical_suite scope n m W graph_kind seed "
                      "trials digest file_sha256")
        for field in ("control_category", "weight_model", "vertex_seed"):
            meta[field] = graph.get(field, "")
        out["graphs"].append(meta)
    processes(tables, tasks, graphs, logs, out)
    out["nca_counts"] = pivot(tables["nca_work"], {"count"})
    out["classic_physical_work"] = pivot(tables["classic_physical_work"], {"count"})
    out["scaling_operation_totals"] = pivot(tables["scaling_operation_totals"], {"count", "profile"})
    for name in ("phase_medians", "anchor_overhead", "scaling_inherited_scale"):
        out[name] = tables[name]

    # Keep integer nanoseconds, summing over scales within each trial only.
    samples = {}
    for r in tables["exclusive_phases"]:
        if r["mode"] != "profile":
            continue
        require(r["validated"] == r["profile_data_eligible"] == "True", "invalid profile")
        stage = r["name"] or r["stage"]
        key = r["task"], r["cell_index"], stage
        sample = samples.setdefault(key, dict(select(r, SAMPLE), stage=stage, ns=0))
        sample["ns"] += int(r["ns"])
    out["exclusive_phases"] = list(samples.values())
    require(Counter(r["group"] for r in out["clean_timings"]) ==
            {"timing": 780, "controls": 32, "nca_ablation": 6}, "incomplete timings")
    return out


def serialize(rows):
    # Preserve base fields first; a few counters are only active in profiles.
    fields = list(dict.fromkeys(key for row in rows for key in row))
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    data = stream.getvalue()
    require(not re.search(r"[/\\]|@|\bnode\d+\b|\bs\d{7,}\b", data, re.I),
            "unexpected path, host or account in public output")
    return data.encode("utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output", type=Path, help="directory without previous exports")
    action.add_argument("--check", action="store_true", help="compare to the distributed bytes in place")
    args = parser.parse_args()
    tables = build(*load(args.archive))
    files = {}
    manifest = {"schema": "mwm-december-v1", "archive_sha256": ARCHIVE_SHA256, "files": {}}
    for name, rows in sorted(tables.items()):
        filename = f"{name}.tsv"
        files[filename] = data = serialize(rows)
        manifest["files"][filename] = {"rows": len(rows), "sha256": hashlib.sha256(data).hexdigest()}
    files["manifest.json"] = (json.dumps(manifest, sort_keys=True, indent=2) + "\n").encode("utf-8")
    if args.check:
        root = Path(__file__).resolve().parent
        for filename, data in files.items():
            require((root / filename).read_bytes() == data, f"export mismatch: {filename}")
        print(f"Verified {len(tables)} tables and manifest against the pinned archive.")
        return
    args.output.mkdir(parents=True, exist_ok=True)
    for filename in files:
        dest = args.output / filename
        require(not dest.exists() and not dest.is_symlink(), f"refusing to replace {dest}")
    for filename, data in files.items():
        with (args.output / filename).open("xb") as handle:
            handle.write(data)
    print(f"Exported {len(tables)} tables; raw failures 669, 673 preserved.")


if __name__ == "__main__":
    main()
