#!/usr/bin/env python3
"""
FluxSPICE v1.0.0 Reproducibility Benchmark Runner

Runs the full 12-circuit MIT-LL SFQ5ee benchmark suite (all 12 decks wired cleanly
with matched .plot directives for apples-to-apples solver comparison), plus the
validation decks (c17_perturbed_shock.cir, single_sfq.cir, worked_squid_lt.cir).

Usage (from release/ directory):
  python3 benchmarks/reproduce_benchmarks.py --threads 1 2 4 8
  python3 benchmarks/reproduce_benchmarks.py --threads 1 2 4 8 --josim /usr/local/bin/josim-cli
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
    ("shift_register_left", "shift_register_left.cir", "8-bit SFQ Shift Register", "Tier 1 (Gate)"),
    ("gray_counter", "gray_counter.cir", "4-bit Gray Code Pipeline", "Tier 1 (Control)"),
    ("c17", "c17.cir", "ISCAS-85 c17", "Tier 1 (Logic)"),
    ("alu", "alu.cir", "2-bit SFQ ALU Core", "Tier 2 (Datapath)"),
    ("carry_lookahead_4b", "carry_lookahead_4b.cir", "4-bit CLA Adder", "Tier 2 (Arithmetic)"),
    ("brent_kung_4b", "brent_kung_4b.cir", "4-bit Brent-Kung", "Tier 2 (Prefix)"),
    ("kogge_stone_4b", "kogge_stone_4b.cir", "4-bit Kogge-Stone", "Tier 2 (Prefix)"),
    ("brent_kung_8b", "brent_kung_8b.cir", "8-bit Brent-Kung", "Tier 2 (Prefix)"),
    ("kogge_stone_8b", "kogge_stone_8b.cir", "8-bit Kogge-Stone", "Tier 2 (Prefix)"),
    ("c432", "c432.cir", "ISCAS-85 c432", "Tier 5 (Sign-Off)"),
    ("c880", "c880.cir", "ISCAS-85 c880", "Tier 5 (Stress)"),
    ("c6288", "c6288.cir", "ISCAS-85 c6288", "Tier 5 (VLSI)"),
]


def default_cli_bin():
    is_win = platform.system() == "Windows"
    if is_win:
        candidates = [
            os.path.join(ROOT_DIR, "build", "fluxspice-cli.exe"),
            os.path.join(ROOT_DIR, "build", "Release", "fluxspice-cli.exe"),
            os.path.join(ROOT_DIR, "bin", "fluxspice-cli.exe"),
        ]
    else:
        candidates = [
            os.path.join(ROOT_DIR, "build", "fluxspice-cli"),
            os.path.join(ROOT_DIR, "bin", "fluxspice-cli"),
        ]
    for c in candidates:
        if os.path.isfile(c) and (is_win or os.access(c, os.X_OK)):
            return c
    raise FileNotFoundError(
        "Could not locate an executable fluxspice-cli binary in build/ or bin/. "
        "Build from source with: cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel"
    )


def run_process_with_rss(cmd, cwd, timeout_s):
    """Runs cmd, returning (returncode, wall_s, peak_rss_mb, stdout_text, timed_out)."""
    t0 = time.perf_counter()
    if hasattr(os, "wait4") and hasattr(os, "WNOHANG"):
        import tempfile
        with tempfile.TemporaryFile(mode="w+b") as tmp_out:
            proc = subprocess.Popen(cmd, cwd=cwd, stdout=tmp_out, stderr=subprocess.STDOUT)
            timed_out = False
            while True:
                pid, status, rusage = os.wait4(proc.pid, os.WNOHANG)
                if pid == proc.pid:
                    wall = time.perf_counter() - t0
                    rc = os.waitstatus_to_exitcode(status)
                    rss_mb = (rusage.ru_maxrss / (1024.0 * 1024.0)) if platform.system() == "Darwin" else (rusage.ru_maxrss / 1024.0)
                    break
                if timeout_s is not None and (time.perf_counter() - t0) > timeout_s:
                    timed_out = True
                    proc.kill()
                    _, _, rusage = os.wait4(proc.pid, 0)
                    wall = time.perf_counter() - t0
                    rc = -9
                    rss_mb = (rusage.ru_maxrss / (1024.0 * 1024.0)) if platform.system() == "Darwin" else (rusage.ru_maxrss / 1024.0)
                    break
                time.sleep(0.02)
            tmp_out.seek(0)
            out_text = tmp_out.read().decode("utf-8", errors="replace")
            return rc, wall, rss_mb, out_text, timed_out
    else:
        try:
            proc = subprocess.run(
                cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                text=True, timeout=timeout_s,
            )
            return proc.returncode, time.perf_counter() - t0, 0.0, proc.stdout, False
        except subprocess.TimeoutExpired as exc:
            out_s = exc.stdout.decode("utf-8", errors="replace") if isinstance(exc.stdout, bytes) else (exc.stdout or "")
            return -9, time.perf_counter() - t0, 0.0, out_s, True


def parse_fluxspice_output(stdout_text):
    patterns = {
        "nodes": r"Nodes:\s+(\d+)",
        "jjs": r"Josephson Junctions:\s+(\d+)",
        "inductors": r"Inductors:\s+(\d+)",
        "resistors": r"Resistors:\s+(\d+)",
        "sources": r"Sources:\s+(\d+)",
        "tree_edges": r"Spanning Tree:\s+(\d+)\s+tree branches",
        "l_eps": r"\((\d+)\s+L_eps\)",
        "chord_edges": r"tree branches.*?,\s+(\d+)\s+cotree chords",
        "fjl_dim": r"Loop Matrix F_JL:\s+(\d+)\s+x\s+(\d+)",
        "coupled_dim": r"coupled SPD dim:\s+(\d+)",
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
        elif k == "fjl_dim":
            res["fjl_rows"] = int(m.group(1))
            res["fjl_cols"] = int(m.group(2))
        elif k in ("setup_s", "core_s", "throughput"):
            res[k] = float(m.group(1))
        else:
            res[k] = int(m.group(1))
    return res


def run_fluxspice(cli_bin, cir_path, threads, csv_out, timeout_s=600.0):
    cwd = os.path.dirname(cir_path)
    fname = os.path.basename(cir_path)
    rc, wall, rss_mb, out_text, timed_out = run_process_with_rss(
        [cli_bin, "-v", "-t", str(threads), "-o", csv_out, fname],
        cwd=cwd,
        timeout_s=timeout_s,
    )
    if timed_out:
        return {"status": f"TIMEOUT(>{int(timeout_s)}s)", "wall_s": round(wall, 4), "rss_mb": round(rss_mb, 2)}
    if rc != 0:
        raise RuntimeError(f"FluxSPICE failed (rc={rc}) on {fname}:\n{out_text}")
    info = parse_fluxspice_output(out_text)
    info["status"] = "OK"
    info["wall_s"] = round(wall, 4)
    info["rss_mb"] = round(rss_mb, 2)
    return info


def run_josim(josim_bin, cir_path, csv_out, timeout_s=600.0):
    cwd = os.path.dirname(cir_path)
    fname = os.path.basename(cir_path)
    rc, wall, rss_mb, _, timed_out = run_process_with_rss(
        [josim_bin, "-m", "-o", csv_out, fname],
        cwd=cwd,
        timeout_s=timeout_s,
    )
    if timed_out:
        return {"status": f"TIMEOUT(>{int(timeout_s)}s)", "wall_s": round(wall, 4), "rss_mb": round(rss_mb, 2)}
    status = "OK" if rc == 0 else f"ABORT({rc})"
    return {"status": status, "wall_s": round(wall, 4), "rss_mb": round(rss_mb, 2)}


def main():
    parser = argparse.ArgumentParser(description="FluxSPICE Reproducibility Benchmark Suite")
    parser.add_argument("--cli", default=None, help="Path to fluxspice-cli binary")
    parser.add_argument("--josim", default=None, help="Optional path to Release josim-cli binary")
    parser.add_argument("--threads", nargs="+", type=int, default=[1, 4], help="Thread counts (default: 1 4)")
    parser.add_argument("--timeout", type=float, default=600.0, help="Matched timeout seconds for both solvers (default: 600)")
    parser.add_argument("--out", default=os.path.join(BENCH_DIR, "repro_results"), help="Output directory")
    args = parser.parse_args()

    cli_bin = os.path.abspath(args.cli) if args.cli else default_cli_bin()
    os.makedirs(args.out, exist_ok=True)
    print(f"Using FluxSPICE CLI: {cli_bin}")
    print(f"Platform: {platform.platform()} | Python {platform.python_version()}")
    print("=" * 98)

    results = {"platform": platform.platform(), "threads": args.threads, "timeout_s": args.timeout, "benchmarks": []}
    for name, fname, label, tier in BENCHMARKS_12:
        cir_path = os.path.join(CIR_DIR, fname)
        row = {"name": name, "deck": fname, "label": label, "tier": tier, "runs": {}}
        for nt in args.threads:
            csv_out = os.path.join(args.out, f"fs_{name}_{nt}t.csv")
            info = run_fluxspice(cli_bin, cir_path, nt, csv_out, args.timeout)
            row["runs"][str(nt)] = info
            if "nodes" not in row and "nodes" in info:
                for k in ("nodes", "jjs", "inductors", "resistors", "sources",
                          "tree_edges", "l_eps", "chord_edges", "fjl_rows", "fjl_cols", "coupled_dim"):
                    if k in info:
                        row[k] = info[k]
        if args.josim:
            js_csv = os.path.join(args.out, f"js_{name}.csv")
            row["josim"] = run_josim(os.path.abspath(args.josim), cir_path, js_csv, args.timeout)
        results["benchmarks"].append(row)

        r0 = row["runs"][str(args.threads[0])]
        r1 = row["runs"][str(args.threads[-1])]
        t1 = r0.get("core_s", r0.get("wall_s", 0.0))
        tmax = r1.get("core_s", r1.get("wall_s", 0.0))
        js_str = (
            f" | JS={row['josim']['status']} ({row['josim']['wall_s']}s, {row['josim']['rss_mb']}MB)"
            if "josim" in row else ""
        )
        print(
            f"{name:20s} | JJs={row.get('jjs', 0):6d} | "
            f"T{args.threads[0]}={t1:7.4f}s ({r0.get('rss_mb', 0):.1f}MB) | "
            f"T{args.threads[-1]}={tmax:7.4f}s | "
            f"Acc/Rej={r0.get('steps_acc', 0)}/{r0.get('steps_rej', 0)}{js_str}",
            flush=True,
        )

    # Extra validation decks
    extra_decks = [
        ("c17_perturbed_shock", os.path.join(BENCH_DIR, "c17_perturbed_shock.cir")),
        ("single_sfq", os.path.join(BENCH_DIR, "single_sfq.cir")),
        ("worked_squid_lt", os.path.join(BENCH_DIR, "worked_squid_lt.cir")),
    ]
    results["validation_decks"] = {}
    print("-" * 98)
    for name, path in extra_decks:
        csv_out = os.path.join(args.out, f"fs_{name}.csv")
        info = run_fluxspice(cli_bin, path, 1, csv_out, args.timeout)
        results["validation_decks"][name] = info
        print(
            f"{name:20s} | JJs={info.get('jjs', 0):6d} | Core={info.get('core_s', 0):.4f}s | "
            f"Steps={info.get('steps_total', 0)} ({info.get('steps_acc', 0)} acc / {info.get('steps_rej', 0)} rej)",
            flush=True,
        )

    # Check single-SFQ flux quantum integral = Phi0
    PHI0 = 2.0678338484615535e-15
    sfq_csv = os.path.join(args.out, "fs_single_sfq.csv")
    with open(sfq_csv, "r", newline="") as f:
        reader = csv.reader(f)
        next(reader)
        rows = [[float(x) for x in r] for r in reader if r]
    integral = 0.0
    for i in range(1, len(rows)):
        dt = rows[i][0] - rows[i - 1][0]
        integral += 0.5 * (rows[i][1] + rows[i - 1][1]) * dt
    results["single_sfq_flux_quanta"] = round(integral / PHI0, 6)
    print(f"Single-SFQ Quantization Check: integral V*dt / Phi0 = {integral / PHI0:.6f}")

    # Verify worked_squid_lt.cir exports V(B1), V(B2), I(L1), I(L2)
    squid_csv = os.path.join(args.out, "fs_worked_squid_lt.csv")
    with open(squid_csv, "r", newline="") as f:
        squid_hdr = next(csv.reader(f))
    results["worked_squid_columns"] = squid_hdr
    print(f"Worked SQUID Probed Columns: {squid_hdr}")

    out_json = os.path.join(args.out, "repro_summary.json")
    with open(out_json, "w") as f:
        json.dump(results, f, indent=2)
    print("=" * 98)
    print(f"Saved reproduction summary to: {out_json}")


if __name__ == "__main__":
    main()
