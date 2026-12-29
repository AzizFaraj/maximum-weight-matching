"""Check the compact December export and reproduce TABLES.md (Python 3.9+)."""

import argparse
import csv
import hashlib
import io
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import geometric_mean, median


ROOT = Path(__file__).resolve().parent
ARCHIVE_SHA256 = "d89c4b75d17a059687211c401d6524a4f5028843d193df999d618fcd6aab863b"
E, G, S = "edmonds", "gabow", "scaling"
SIX_TRIALS = {"erb17", "erb25", "erb26", "europe_osm", "kmer_V2a", "nlpkkt200"}
ORACLE_EXCEPTIONS = {"669": "kron_g500-logn21", "673": "rgg_n_2_23_s0"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def load_tables():
    manifest = json.loads((ROOT / "manifest.json").read_text(encoding="utf-8"))
    require(manifest["schema"] == "mwm-december-v1" and manifest["archive_sha256"] == ARCHIVE_SHA256,
            "Unexpected archive reference")
    require(set(manifest["files"]) == {p.name for p in ROOT.glob("*.tsv")}, "TSV inventory changed")
    tables = {}
    for name, expected in manifest["files"].items():
        raw = (ROOT / name).read_bytes()
        require(hashlib.sha256(raw).hexdigest() == expected["sha256"], f"Checksum mismatch: {name}")
        rows = list(csv.DictReader(io.StringIO(raw.decode("utf-8")), delimiter="\t"))
        require(len(rows) == expected["rows"], f"Row count mismatch: {name}")
        tables[Path(name).stem] = rows
    return tables


def index(rows, *fields):
    keyed = {tuple(r[k] for k in fields): r for r in rows}
    require(len(keyed) == len(rows), f"Duplicate rows keyed by {fields}")
    return keyed


def check_processes(tables):
    processes = index(tables["process_summary"], "task", "cell_index")
    require(len(processes) == 1755 and {int(t) for t, _ in processes} == set(range(1, 781)),
            "Process or task inventory differs")
    for (task, _), row in processes.items():
        ok = task not in ORACLE_EXCEPTIONS
        require(row["exit"] == "0" and row["validated"] == str(ok)
                and row["task_status"] == ("pass" if ok else "failed"), f"Status mismatch: {task}")
    for row in tables["clean_timings"] + tables["oracles"]:
        receipt = processes[row["task"], row["cell_index"]]
        require(all(row[k] == receipt[k] for k in row.keys() & receipt.keys()),
                f"Process mismatch: task {row['task']}")


def check_oracles(rows, graphs):
    oracles = index(rows, "graph_id", "formulation")
    expected = {(g, "mwm") for g in graphs}
    expected.update((g, "mwpm") for g, c in graphs.items() if c["paper_suite"] == "B")
    require(set(oracles) == expected, "Unexpected oracle coverage")
    # Keep wrapper status distinct from the feasibility and objective checks.
    failures = {}
    for (g, formulation), row in oracles.items():
        card, n = int(row["cardinality"]), int(graphs[g]["n"])
        require(row["exit"] == "0" and row["valid"] == row["feasible"] == "1"
                and row["exact_weight"] == row["reported_weight"]
                and 0 <= 2 * card <= n and row["perfect"] == str(int(2 * card == n)),
                f"Invalid oracle record: {g}")
        if formulation == "mwpm":
            require(row["perfect"] == "1" and row["exact_weight"] == oracles[g, "mwm"]["exact_weight"],
                    f"Suite B optima disagree: {g}")
        if row["validated"] == "False":
            require(row["task_status"] == "failed" and formulation == "mwm"
                    and "archived cardinality differs" in row["issue"], f"Unexpected exception: {g}")
            failures[row["task"]] = g
        else:
            require(row["validated"] == "True" and row["task_status"] == "pass", f"Oracle status: {g}")
    require(failures == ORACLE_EXCEPTIONS, "Original oracle exceptions changed")
    return oracles


def check_timings(rows, graphs, oracles):
    groups = Counter(r["group"] for r in rows)
    require(groups == {"timing": 780, "controls": 32, "nca_ablation": 6}, "Clean run counts differ")
    trials = defaultdict(dict)
    ablation = defaultdict(dict)
    mates = defaultdict(set)
    for r in rows:
        g, e = r["graph_id"], r["engine"]
        trial, t = int(r["trial"]), float(r["solver_s"])
        require(r["scope"] == graphs[g]["scope"] and r["validated"] == "True"
                and r["task_status"] == "pass" and t > 0 and math.isfinite(t)
                and int(r["peak_rss_KiB"]) > 0, f"Invalid timing: {g}")
        # MWM can have several optimal cardinalities, even with positive edge weights.
        formulation = "mwpm" if e == S else "mwm"
        opt = oracles[g, formulation]
        require(r["formulation"] == formulation and r["exact_weight"] == opt["exact_weight"],
                f"Objective mismatch: {g}")
        if e == S:
            require(r["perfect"] == "1" and int(r["cardinality"]) * 2 == int(graphs[g]["n"]),
                    f"Imperfect Scaling result: {g}")
        if e in (E, G):
            mates[g].add(r["full_mate_sha256"])
        if r["group"] == "nca_ablation":
            require(e == G and trial == 1 and r["scope"] == "main-paper", f"Ablation: {g}")
            ablation[g][r["backend"]] = r
        else:
            expected = "timing" if r["scope"] == "main-paper" else "controls"
            require(r["group"] == expected and r["backend"] == "o1", f"Wrong timing group: {g}")
            trials[g, trial][e] = r

    require(len(ablation) == 3 and all(set(pair) == {"o1", "lifting"} for pair in ablation.values()),
            "Expected three paired backend comparisons")
    for pair in list(trials.values()) + list(ablation.values()):
        require(len({(r["task"], r["node_group"]) for r in pair.values()}) == 1,
                "Comparisons must be paired within a task and node")
    require(len(trials) == 315 + 16 and sum(map(len, trials.values())) == 780 + 32,
            "Missing timing trials")
    for g, case in graphs.items():
        n = 1 if case["paper_suite"] == "auxiliary" else 6 if g in SIX_TRIALS else 3
        require(n == int(case["trials"]), f"Trial count: {g}")
        expected = {E, G, S} if case["paper_suite"] == "B" else {E, G}
        for trial in range(1, n + 1):
            require(set(trials[g, trial]) == expected, f"Missing timing cell: {g} trial {trial}")
        require(len(mates[g]) == 1 and len(next(iter(mates[g]))) == 64, f"Classical mate digest: {g}")
    return trials, ablation


def check_profiles(tables, times):
    profiles = defaultdict(dict)
    samples = defaultdict(list)
    index(tables["exclusive_phases"], "graph_id", "engine", "stage", "trial")
    for row in tables["exclusive_phases"]:
        require(row["trial"] in ("1", "2", "3"), "Unexpected phase trial")
        key = row["graph_id"], row["engine"], row["stage"]
        samples[key].append(int(row["ns"]) / 1e9)
    medians = index(tables["phase_medians"], "graph_id", "engine", "stage")
    require(samples.keys() == medians.keys(), "Phase names differ from those in raw trials")
    for (g, e, stage), row in medians.items():
        values = samples[g, e, stage]
        require(len(values) == 3 and min(values) >= 0 and row["complete"] == "True"
                and median(values) == float(row["median_phase_s"]), f"Phase discrepancy: {g}/{e}/{stage}")
        profiles[g, e][stage] = median(values)

    anchors = index(tables["anchor_overhead"], "graph_id", "engine")
    require(anchors.keys() == profiles.keys() and all(
        r["same_allocation"] == r["validated_pair"] == "True" for r in anchors.values()),
        "Missing or invalid trial-one anchor")
    require(Counter(e for g, e in profiles) == {E: 45, G: 45, S: 17}, "Profile coverage")
    shares = defaultdict(list)
    largest = Counter()
    for (g, engine), phases in profiles.items():
        if engine == E:
            gabow = profiles[g, G]
            winner = G if times[g][G] < times[g][E] else E
            shares[winner].append(100 * phases["select_d3"] / sum(phases.values()))
            largest[max(phases, key=lambda stage: gabow[stage] - phases[stage])] += 1
    require(largest == {"tree_teardown": 40, "contract": 5}, "Unexpected largest added phases")
    for winner, target in [(G, (25, 35.83, 79.21)), (E, (20, 0.62, 23.66))]:
        values = shares[winner]
        require((len(values), round(min(values), 2), round(max(values), 2)) == target,
                f"Edmonds selection shares differ: {winner} wins")


def check_nca(tables):
    counts = index(tables["nca_counts"], "graph_id", "engine")
    details = index(tables["nca_detail"], "task", "trial")
    require(len(details) == 6, "NCA trial coverage")
    for task, expected_share in (("645", 2.71), ("646", 3.01)):
        shares = []
        for trial in ("1", "2", "3"):
            row = details[task, trial]
            total = int(row["exclusiveSumNs"])
            compute = int(row["compute_ns"])
            require(row["queryCalls"] == counts[row["graph_id"], G]["queryCalls"]
                    and 0 < int(row["queryNs"]) <= total <= compute, f"NCA work mismatch: {task}")
            shares.append(100 * total / compute)
        require(round(median(shares), 2) == expected_share, f"NCA share differs: {task}")


def analyze(tables):
    graphs = {r["graph_id"]: r for r in tables["graphs"]}
    require(len(graphs) == len(tables["graphs"]) == 115, "Graph inventory differs")
    panels = defaultdict(list)
    for g, case in graphs.items():
        panel = case["historical_suite"] if case["scope"] == "main-paper" else "controls"
        panels[panel].append(g)
    require({p: len(ids) for p, ids in panels.items()} == {"A": 25, "N": 24, "B": 50, "controls": 16},
            "Panel sizes differ")
    check_processes(tables)
    oracles = check_oracles(tables["oracles"], graphs)
    trials, ablation = check_timings(tables["clean_timings"], graphs, oracles)
    times, memory, ratios = {}, {}, {}
    for g, case in graphs.items():
        pairs = [trials[g, t] for t in range(1, int(case["trials"]) + 1)]
        seconds = [{e: float(r["solver_s"]) for e, r in pair.items()} for pair in pairs]
        times[g] = {e: median(p[e] for p in seconds) for e in pairs[0]}
        memory[g] = {e: max(int(p[e]["peak_rss_KiB"]) for p in pairs) / 2**20 for e in pairs[0]}
        ratios[g] = {e: median(p[e] / p[E] for p in seconds) for e in pairs[0] if e != E}
        if g in panels["N"]:
            require(all(p[G] < p[E] for p in seconds), f"Targeted trial outcome: {g}")

    main = panels["A"] + panels["N"] + panels["B"]
    require({g for g in main if times[g][G] < times[g][E]} == set(panels["N"]) | {"spal_004", "er1"},
            "Edmonds/Gabow rankings differ")
    require(all(memory[g][G] > memory[g][E] for g in main), "Edmonds/Gabow RSS ranking")
    require(sum(times[g][S] < times[g][E] for g in panels["B"]) == 36
            and sum(memory[g][S] < memory[g][E] for g in panels["B"]) == 47, "Suite B ranking")
    diagnostics = index(tables["diagnostics"], "graph_id", "engine")
    require(set(diagnostics) == {(g, e) for g in main for e in (E, G)}
            and all(r["logical_status"] == "checkpoint-equal" for r in diagnostics.values()),
            "Logical checkpoint coverage")
    check_profiles(tables, times)
    check_nca(tables)
    return panels, times, memory, ratios, ablation


def render(panels, times, memory, ratios, ablation):
    lines = [
        "# December 2026 measurements", "",
        "E = Edmonds, G = Gabow, S = Scaling (Hybrid). Times are medians in seconds; "
        "bold marks the smallest unrounded median. RSS is the largest peak in GiB. "
        "Time ratios are medians of within-trial ratios, not ratios of medians. "
        "See the [measurement notes](README.md) for scope and validation.", "",
    ]
    for panel, label in [("A", "Suite A: original"), ("N", "Suite A: targeted"),
                         ("B", "Suite B"), ("controls", "Exploratory controls")]:
        ids = panels[panel]
        lines.extend([f"## {label}", ""])
        if panel == "controls":
            lines.extend(["One paired trial per control, excluded from the main comparisons.", ""])
        else:
            avg = geometric_mean(ratios[g][G] for g in ids)
            wins = sum(times[g][G] < times[g][E] for g in ids)
            summary = f"G had a lower median than E on {wins}/{len(ids)} graphs. Geometric mean G/E: {avg:.4f}."
            if panel == "B":
                summary += f" S had the lowest median on {sum(times[g][S] < times[g][E] for g in ids)}/{len(ids)}."
            lines.extend([summary, ""])
        engines = (E, G, S) if panel == "B" else (E, G)
        titles = [e[0].upper() for e in engines]
        columns = ([f"{e} (s)" for e in titles] + [f"{e}/E" for e in titles[1:]]
                   + [f"{e} RSS" for e in titles])
        lines += ["| Graph | " + " | ".join(columns) + " |", "|---|" + "---:|" * len(columns)]
        for g in ids:
            values = []
            for e in engines:
                cell = f"{times[g][e]:.3f}"
                values.append(f"**{cell}**" if times[g][e] == min(times[g].values()) else cell)
            values += [f"{ratios[g][e]:.4f}" for e in engines[1:]]
            values += [f"{memory[g][e]:.3f}" for e in engines]
            lines.append(f"| `{g}` | " + " | ".join(values) + " |")
        lines.append("")

    lines += ["## Gabow nearest-common-ancestor comparison", "",
              "One paired trial per graph. These observations do not establish a speedup.", "",
              "| Graph | Lifting (s) | Constant query (s) | Time change |",
              "|---|---:|---:|---:|"]
    for g, pair in ablation.items():
        old, new = (float(pair[b]["solver_s"]) for b in ("lifting", "o1"))
        lines.append(f"| `{g}` | {old:.3f} | {new:.3f} | {100 * (new / old - 1):+.3f}% |")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write-tables", action="store_true", help="regenerate TABLES.md")
    args = parser.parse_args()
    text = render(*analyze(load_tables()))
    path = ROOT / "TABLES.md"
    if args.write_tables:
        path.write_bytes(text.encode("utf-8"))
    require(path.read_text(encoding="utf-8") == text, "Stale TABLES.md: rerun with --write-tables")
    print("December export verified: 99 main graphs, 780 clean solves, 45 profile graphs, "
          "16 controls, 3 NCA pairs; 2 original oracle exceptions retained.")


if __name__ == "__main__":
    main()
