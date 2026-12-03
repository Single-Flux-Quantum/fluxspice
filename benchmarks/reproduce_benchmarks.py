#!/usr/bin/env python3
"""
FluxSPICE v1.0.0-tasc Reproducibility Benchmark Runner

Runs the full 12-circuit MIT-LL SFQ5ee benchmark suite, the stiff dI/dt
step-rejection test (c17_perturbed_shock.cir), the single-SFQ pulse action
quantization deck (single_sfq.cir), and the worked tree-inductor SQUID
deck (worked_squid_lt.cir).

Usage (from release/ directory):
  python benchmarks/reproduce_benchmarks.py
  python benchmarks/reproduce_benchmarks.py --threads 1 2 4 8 --josim /path/to/josim-cli
"""
import argparse
import csv
import json
import math
import os
import platform
import re
import subprocess
import sys
import time

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CIR_DIR = os.path.join(ROOT_DIR, "circuits")
BENCH_DIR = os.path.join(ROOT_DIR, "benchmarks")

BENCHMARKS_12 = [
    ("shift_register_left", "shift_register_left.cir"),
    ("gray_counter", "gray_counter.cir"),
    ("c17", "c17.cir"),
    ("carry_lookahead_4b", "carry_lookahead_4b.cir"),
    ("alu", "alu.cir"),
    ("kogge_stone_4b", "kogge_stone_4b.cir"),
    ("brent_kung_4b", "brent_kung_4b.cir"),
    ("kogge_stone_8b", "kogge_stone_8b.cir"),
    ("brent_kung_8b", "brent_kung_8b.cir"),
    ("c432", "c432.cir"),
    ("c880", "c880.cir"),
    ("c6288", "c6288.cir"),
]


def default_cli_bin():
    candidates = [
        os.path.join(ROOT_DIR, "bin", "fluxspice-cli.exe"),
        os.path.join(ROOT_DIR, "bin", "fluxspice-cli"),
        os.path.join(ROOT_DIR, "build", "fluxspice-cli.exe"),
        os.path.join(ROOT_DIR, "build", "fluxspice-cli"),
    ]
    for c in candidates:
        if os.path.isfile(c):
            return c
    raise FileNotFoundError("Could not locate fluxspice-cli binary in release/bin or release/build.")


def parse_fluxspice_output(stdout_text):
    patterns = {
        "nodes": r"Nodes:\s+(\d+)",
        "jjs": r"Josephson Junctions:\s+(\d+)",
        "inductors": r"Inductors:\s+(\d+)",
        "resistors": r"Resistors:\s+(\d+)",
        "sources": r"Sources:\s+(\d+)",
        "tree_edges": r"Spanning Tree:\s+(\d+)\s+tree branches",
        "chord_edges": r"tree branches.*?,\s+(\d+)\s+cotree chords",
        "steps_total": r"Total Steps Evaluated:\s+(\d+)",
        "steps_acc_rej": r"\((\d+)\s+accepted,\s+(\d+)\s+rejected\)",
        "setup_s": r"Setup Latency:\s+([\d.]+)\s+seconds",
        "core_s": r"Core Integration Time:\s+([\d.]+)\s+seconds",
        "throughput": r"Throughput:\s+([\d.]+)\s+steps/sec",
    }
    res = {}
    for k, pat in patterns.items():
        m = re.search(pat, stdout_text)
        if not m:
            continue
        if k == "steps_acc_rej":
            res["steps_acc"] = int(m.group(1))
            res["steps_rej"] = int(m.group(2))
        elif k in ("setup_s", "core_s", "throughput"):
            res[k] = float(m.group(1))
        else:
            res[k] = int(m.group(1))
    return res


def run_fluxspice(cli_bin, cir_path, threads, csv_out):
    cwd = os.path.dirname(cir_path)
    fname = os.path.basename(cir_path)
    t0 = time.perf_counter()
    proc = subprocess.run(
        [cli_bin, "-v", "-t", str(threads), "-o", csv_out, fname],
        cwd=cwd,
        capture_output=True,
        text=True,
        check=True,
    )
    wall = time.perf_counter() - t0
    info = parse_fluxspice_output(proc.stdout)
    info["wall_s"] = round(wall, 4)
    return info


def run_josim(josim_bin, cir_path, csv_out, timeout_s=180.0):
    cwd = os.path.dirname(cir_path)
    fname = os.path.basename(cir_path)
    t0 = time.perf_counter()
    try:
        proc = subprocess.run(
            [josim_bin, "-o", csv_out, fname],
            cwd=cwd,
            capture_output=True,
            text=True,
            timeout=timeout_s,
        )
        wall = time.perf_counter() - t0
        status = "OK" if proc.returncode == 0 else f"ABORT({proc.returncode})"
        return {"status": status, "wall_s": round(wall, 4)}
    except subprocess.TimeoutExpired:
        return {"status": f"TIMEOUT(>{int(timeout_s)}s)", "wall_s": round(timeout_s, 4)}


def main():
    parser = argparse.ArgumentParser(description="FluxSPICE Reproducibility Benchmark Suite")
    parser.add_argument("--cli", default=None, help="Path to fluxspice-cli binary")
    parser.add_argument("--josim", default=None, help="Optional path to Release josim-cli binary")
    parser.add_argument("--threads", nargs="+", type=int, default=[1, 4], help="Thread counts (default: 1 4)")
    parser.add_argument("--timeout", type=float, default=180.0, help="JoSIM timeout seconds (default: 180)")
    parser.add_argument("--out", default=os.path.join(BENCH_DIR, "repro_results"), help="Output directory")
    args = parser.parse_args()

    cli_bin = os.path.abspath(args.cli) if args.cli else default_cli_bin()
    os.makedirs(args.out, exist_ok=True)
    print(f"Using FluxSPICE CLI: {cli_bin}")
    print(f"Platform: {platform.platform()} | Python {platform.python_version()}")
    print("=" * 92)

    results = {"platform": platform.platform(), "threads": args.threads, "benchmarks": []}
    for name, fname in BENCHMARKS_12:
        cir_path = os.path.join(CIR_DIR, fname)
        row = {"name": name, "deck": fname, "runs": {}}
        for nt in args.threads:
            csv_out = os.path.join(args.out, f"fs_{name}_{nt}t.csv")
            info = run_fluxspice(cli_bin, cir_path, nt, csv_out)
            row["runs"][str(nt)] = info
            if "nodes" not in row and "nodes" in info:
                for k in ("nodes", "jjs", "inductors", "resistors", "sources", "tree_edges", "chord_edges"):
                    if k in info:
                        row[k] = info[k]
        if args.josim:
            js_csv = os.path.join(args.out, f"js_{name}.csv")
            row["josim"] = run_josim(os.path.abspath(args.josim), cir_path, js_csv, args.timeout)
        results["benchmarks"].append(row)

        t1 = row["runs"][str(args.threads[0])]["core_s"]
        tmax = row["runs"][str(args.threads[-1])]["core_s"]
        js_str = f" | JS={row['josim']['status']} ({row['josim']['wall_s']}s)" if "josim" in row else ""
        print(
            f"{name:20s} | JJs={row.get('jjs', 0):6d} | "
            f"T{args.threads[0]}={t1:7.4f}s | T{args.threads[-1]}={tmax:7.4f}s | "
            f"Acc/Rej={row['runs'][str(args.threads[0])].get('steps_acc', 0)}/"
            f"{row['runs'][str(args.threads[0])].get('steps_rej', 0)}{js_str}"
        )

    # Extra validation decks
    extra_decks = [
        ("c17_perturbed_shock", os.path.join(BENCH_DIR, "c17_perturbed_shock.cir")),
        ("single_sfq", os.path.join(BENCH_DIR, "single_sfq.cir")),
        ("worked_squid_lt", os.path.join(BENCH_DIR, "worked_squid_lt.cir")),
    ]
    results["validation_decks"] = {}
    print("-" * 92)
    for name, path in extra_decks:
        csv_out = os.path.join(args.out, f"fs_{name}.csv")
        info = run_fluxspice(cli_bin, path, 1, csv_out)
        results["validation_decks"][name] = info
        print(
            f"{name:20s} | JJs={info.get('jjs', 0):6d} | Core={info.get('core_s', 0):.4f}s | "
            f"Steps={info.get('steps_total', 0)} ({info.get('steps_acc', 0)} acc / {info.get('steps_rej', 0)} rej)"
        )

    # Check single-SFQ flux quantum integral = Phi0
    PHI0 = 2.067833848e-15
    sfq_csv = os.path.join(args.out, "fs_single_sfq.csv")
    with open(sfq_csv, "r", newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        rows = [[float(x) for x in r] for r in reader if r]
    integral = 0.0
    for i in range(1, len(rows)):
        dt = rows[i][0] - rows[i - 1][0]
        integral += 0.5 * (rows[i][1] + rows[i - 1][1]) * dt
    results["single_sfq_flux_quanta"] = round(integral / PHI0, 6)
    print(f"Single-SFQ Quantization Check: integral V*dt / Phi0 = {integral / PHI0:.6f}")

    out_json = os.path.join(args.out, "repro_summary.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print("=" * 92)
    print(f"Saved reproduction summary to: {out_json}")


if __name__ == "__main__":
    main()
