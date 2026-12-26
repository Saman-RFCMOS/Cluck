#!/usr/bin/env python3
"""Milestone C regression & external SG13G2 correlation runner.

1. Exports fresh Touchstone files for all 8 SG13G2 benchmarks (0.1-65 GHz, 17 pts)
   via target/release/em-cli --check-physics.
2. Validates every exported .sNp file with scripts/validate_external_ref.py and
   enforces locked post-gauge-shift Milestone B golden tolerances.
3. Optionally overlays any matching external reference files (<bench>.sNp from
   openEMS, EMX, Sonnet, Momentum, or de-embedded SG13G2 measurements) via --ext-dir.
4. Writes docs/MILESTONE_C_REPORT.md and docs/milestone_c_report.json.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import validate_external_ref as ver

ROOT = Path(__file__).resolve().parent.parent

# Locked post-gauge-shift Milestone B golden baseline (0.1-65 GHz, 17 pts)
GOLDEN: dict[str, dict] = {
    "bar":          {"ports": 2, "r_low_ohm": 0.2200, "l_low_nh": 0.1500, "q_peak": 36.43},
    "txline":       {"ports": 2, "r_low_ohm": 0.4576, "l_low_nh": 0.1322, "q_peak": 11.66},
    "ind1t":        {"ports": 2, "r_low_ohm": 1.0978, "l_low_nh": 0.5283, "q_peak": 24.82},
    "ind2t":        {"ports": 2, "r_low_ohm": 1.8540, "l_low_nh": 1.5139, "q_peak": 25.81, "srf_ghz": 32.15},
    "ind_ct":       {"ports": 3, "l_diff_nh": 1.7648, "q_peak": 25.76, "srf_ghz": 28.29},
    "xfmr_planar":  {"ports": 4, "lp_nh": 0.5518, "ls_nh": 0.4813, "k": 0.5333, "il_min_db": 0.63, "srf_ghz": 54.18},
    "xfmr_stacked": {"ports": 4, "lp_nh": 0.4868, "ls_nh": 0.4970, "k": 0.7254, "il_min_db": 0.44, "srf_ghz": 40.16},
    "balun":        {"ports": 4, "lp_nh": 0.4337, "ls_nh": 0.4539, "k": 0.7154, "il_min_db": 0.46, "srf_ghz": 43.28},
}


def check_golden(name: str, m: dict, rel_tol_pct: float = 0.5) -> list[str]:
    g = GOLDEN[name]
    errs: list[str] = []
    if m["max_recip_err"] > 1e-10:
        errs.append(f"recip={m['max_recip_err']:.2e} > 1e-10")
    if m["min_passiv_eig"] < -1e-7:
        errs.append(f"passiv={m['min_passiv_eig']:.2e} < -1e-7")
    for key, ref_val in g.items():
        if key == "ports":
            continue
        got = m.get(key)
        if got is None:
            errs.append(f"missing {key}")
            continue
        if key == "il_min_db":
            if abs(got - ref_val) > 0.05:
                errs.append(f"{key}={got:.3f} vs {ref_val:.3f} (>0.05 dB)")
        else:
            pct = 100.0 * abs(got - ref_val) / max(abs(ref_val), 1e-12)
            if pct > rel_tol_pct:
                errs.append(f"{key}={got:.4f} vs {ref_val:.4f} ({pct:.2f}% > {rel_tol_pct:.2f}%)")
    return errs


def run_benchmark(em_cli: Path, name: str, out_dir: Path, f_start: float, f_stop: float, points: int) -> tuple[str, float]:
    cmd = [
        str(em_cli), "benchmark", "--name", name,
        "--f-start", f"{f_start:.3e}", "--f-stop", f"{f_stop:.3e}",
        "--points", str(points), "--out-dir", str(out_dir), "--check-physics",
    ]
    t0 = time.perf_counter()
    proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=False)
    dt_ms = (time.perf_counter() - t0) * 1e3
    if proc.returncode != 0:
        raise RuntimeError(f"em-cli failed on {name}:\n{proc.stdout}\n{proc.stderr}")
    return proc.stdout, dt_ms


def fmt_metric_summary(name: str, m: dict) -> str:
    p = m["n_ports"]
    if p == 2:
        srf = f"{m['srf_ghz']:.2f} GHz" if m.get("srf_ghz") else ">65 GHz"
        return f"R={m['r_low_ohm']:.4f} Ω, L={m['l_low_nh']:.4f} nH, Q_pk={m['q_peak']:.2f}, SRF={srf}"
    if p == 3:
        srf = f"{m['srf_ghz']:.2f} GHz" if m.get("srf_ghz") else ">65 GHz"
        return f"L_diff={m['l_diff_nh']:.4f} nH, Q_pk={m['q_peak']:.2f}, SRF_Y={srf}, dR={m['low_f_r_asym_ohm']:.3f} Ω"
    srf = f"{m['srf_ghz']:.2f} GHz" if m.get("srf_ghz") else ">65 GHz"
    il = f"{m['il_min_db']:.2f} dB" if m.get("il_min_db") is not None else "N/A"
    extra = ""
    if "balun_balanced" in m:
        bb = m["balun_balanced"]
        extra = f", bal@{bb['f_ghz']:.2f}GHz: dA={bb['amp_imb_db']:+.2f}dB/dPhi={bb['phase_imb_deg']:+.1f}°/CMRR={bb['cmrr_db']:.1f}dB"
    return f"Lp={m['lp_nh']:.4f}, Ls={m['ls_nh']:.4f}, k={m['k']:.4f}, IL_min={il}, SRF={srf}{extra}"


def main() -> int:
    ap = argparse.ArgumentParser(description="Run Milestone C regression & external correlation suite")
    ap.add_argument("--em-cli", type=Path, default=ROOT / "target/release/em-cli")
    ap.add_argument("--out-dir", type=Path, default=ROOT / "docs/golden_mB")
    ap.add_argument("--ext-dir", type=Path, default=None, help="Directory with external <bench>.sNp references")
    ap.add_argument("--report-md", type=Path, default=ROOT / "docs/MILESTONE_C_REPORT.md")
    ap.add_argument("--report-json", type=Path, default=ROOT / "docs/milestone_c_report.json")
    ap.add_argument("--include-wband", action="store_true", help="Also export 0.1-110 GHz check for bar/txline/ind1t/ind2t")
    ap.add_argument("--golden-tol-pct", type=float, default=0.5)
    ap.add_argument("--ext-max-l-pct", type=float, default=10.0)
    ap.add_argument("--ext-max-q-pct", type=float, default=15.0)
    ap.add_argument("--ext-max-k-pct", type=float, default=10.0)
    ap.add_argument("--ext-max-s-db", type=float, default=-15.0)
    args = ap.parse_args()

    if not args.em_cli.exists():
        sys.exit(f"Missing binary: {args.em_cli} (run cargo build --release -p em-cli)")

    args.out_dir.mkdir(parents=True, exist_ok=True)
    report: dict = {"primary_band_ghz": [0.1, 65.0], "benchmarks": {}, "external": {}, "wband": {}}
    failed = False

    print(f"=== Milestone C Regression Suite (0.1-65 GHz, 17 pts -> {args.out_dir}) ===")
    md_rows = []
    for name, spec in GOLDEN.items():
        stdout, dt_ms = run_benchmark(args.em_cli, name, args.out_dir, 1e8, 65e9, 17)
        snp = args.out_dir / f"{name}.s{spec['ports']}p"
        ts = ver.parse_touchstone(snp)
        m = ver.extract_metrics(ts, label=name)
        g_errs = check_golden(name, m, rel_tol_pct=args.golden_tol_pct)
        status = "PASS" if not g_errs else "FAIL"
        if g_errs:
            failed = True
        solve_m = re.search(r"solve=([0-9.]+) ms", stdout)
        solve_ms = float(solve_m.group(1)) if solve_m else dt_ms
        report["benchmarks"][name] = {"metrics": m, "golden_errors": g_errs, "solve_ms": solve_ms, "wall_ms": dt_ms}
        summary_str = fmt_metric_summary(name, m)
        print(f"  [{status}] {name:<13} {summary_str} | recip={m['max_recip_err']:.1e} minEig={m['min_passiv_eig']:+.2e} ({solve_ms:.0f} ms)")
        if g_errs:
            print(f"         golden diffs: {'; '.join(g_errs)}")
        md_rows.append(
            f"| `{name}` | `{spec['ports']}` | {summary_str} | `{m['max_recip_err']:.2e}` | `{m['min_passiv_eig']:+.2e}` | `{solve_ms:.0f} ms` | **{status}** |"
        )

    ext_rows = []
    if args.ext_dir is not None:
        print(f"\n=== External Reference Overlay ({args.ext_dir}) ===")
        for name, spec in GOLDEN.items():
            candidates: list[tuple[str, Path]] = [(name, args.ext_dir / f"{name}.s{spec['ports']}p")]
            if spec["ports"] == 2:
                candidates.append((f"{name}_diff", args.ext_dir / f"{name}_diff.s1p"))
            for key, ext_snp in candidates:
                if not ext_snp.exists():
                    continue
                cluck_snp = args.out_dir / f"{name}.s{spec['ports']}p"
                cmp_res = ver.compare_touchstone(ver.parse_touchstone(cluck_snp), ver.parse_touchstone(ext_snp), label=name)
                e_fails = []
                if cmp_res.get("l_low_err_pct") is not None and abs(cmp_res["l_low_err_pct"]) > args.ext_max_l_pct:
                    e_fails.append(f"|dL|={abs(cmp_res['l_low_err_pct']):.2f}%")
                if cmp_res.get("q_peak_err_pct") is not None and abs(cmp_res["q_peak_err_pct"]) > args.ext_max_q_pct:
                    e_fails.append(f"|dQ|={abs(cmp_res['q_peak_err_pct']):.2f}%")
                if cmp_res.get("k_err_pct") is not None and abs(cmp_res["k_err_pct"]) > args.ext_max_k_pct:
                    e_fails.append(f"|dk|={abs(cmp_res['k_err_pct']):.2f}%")
                if cmp_res["rms_s_err_db"] > args.ext_max_s_db:
                    e_fails.append(f"RMS|dS|={cmp_res['rms_s_err_db']:.1f} dB")
                status = "PASS" if not e_fails else "FAIL"
                if e_fails:
                    failed = True
                report["external"][key] = {"comparison": cmp_res, "failures": e_fails}
                dl = f"{cmp_res['l_low_err_pct']:+.2f}%" if cmp_res.get("l_low_err_pct") is not None else (
                    f"k:{cmp_res['k_err_pct']:+.2f}%" if cmp_res.get("k_err_pct") is not None else "-"
                )
                dq = f"{cmp_res['q_peak_err_pct']:+.2f}%" if cmp_res.get("q_peak_err_pct") is not None else "-"
                print(f"  [{status}] {key:<17} RMS|dS|={cmp_res['rms_s_err_db']:.1f} dB | max|dS|={cmp_res['max_s_err']:.4f} @ {cmp_res['worst_err_ghz']:.1f} GHz | dL/k={dl} | dQ={dq}")
                ext_rows.append(
                    f"| `{key}` | `{cmp_res['overlap_ghz'][0]:.1f}-{cmp_res['overlap_ghz'][1]:.1f}` | `{cmp_res['rms_s_err_db']:.1f} dB` | `{cmp_res['max_s_err']:.4f} @ {cmp_res['worst_err_ghz']:.1f} GHz` | `{dl}` | `{dq}` | **{status}** |"
                )

    wb_rows = []
    if args.include_wband:
        wb_dir = args.out_dir / "wband_110ghz"
        wb_dir.mkdir(parents=True, exist_ok=True)
        print(f"\n=== Extended W-Band Audit (65-110 GHz, 21 pts, <=2.9 GHz step -> {wb_dir}) ===")
        for name in ("bar", "txline", "ind1t", "ind2t"):
            cmd = [
                str(args.em_cli), "benchmark", "--name", name,
                "--f-start", "65e9", "--f-stop", "110e9", "--points", "21", "--out-dir", str(wb_dir),
            ]
            subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=True)
            m = ver.extract_metrics(ver.parse_touchstone(wb_dir / f"{name}.s2p"), label=name)
            report["wband"][name] = m
            ff = f"{m['first_nonpassive_ghz']:.1f} GHz" if m["first_nonpassive_ghz"] is not None else "PASS"
            print(f"  {name:<8} DM_min={m['min_dm_passiv']:+.3e} | CM_min={m['min_cm_passiv']:+.3e} | 1stFail={ff}")
            wb_rows.append(f"| `{name}` | `{m['min_dm_passiv']:+.3e}` | `{m['min_cm_passiv']:+.3e}` | `{ff}` |")

    md_lines = [
        "# Milestone C Regression & External Correlation Report",
        "",
        "## Primary Band (`0.1–65 GHz`, 17 pts, post-gauge-shift)",
        "| Benchmark | Ports | Metrics (extracted from `.sNp`) | `max|S_ij−S_ji|` | `minEig(I−S^H S)` | Solve | Golden |",
        "|---|---:|---|---:|---:|---:|---|",
        *md_rows,
        "",
    ]
    if ext_rows:
        md_lines += [
            f"## External Reference Correlation (`{args.ext_dir}`)",
            "| Benchmark | Overlap [GHz] | RMS `|dS|` | Max `|dS|` | `dL` / `dk` | `dQ_pk` | Gate |",
            "|---|---|---:|---:|---:|---:|---|",
            *ext_rows,
            "",
        ]
    else:
        md_lines += [
            "## External Reference Correlation",
            "No `--ext-dir` supplied yet. Drop matching `<bench>.s2p/.s3p/.s4p` files (openEMS, Sonnet, EMX, ADS Momentum, or de-embedded SG13G2 silicon) into a directory and run:",
            "```bash",
            "python3 scripts/run_milestone_c.py --ext-dir <path/to/refs>",
            "```",
            "",
        ]
    if wb_rows:
        md_lines += [
            "## Extended W-Band Audit (`65–110 GHz`, 21 pts, ≤2.9 GHz step)",
            "| Benchmark | `DM_min` (`1−|S_oo|²`) | `CM_min` (`1−|S_ee|²`) | 1st Non-Passive |",
            "|---|---:|---:|---|",
            *wb_rows,
            "",
        ]
    args.report_md.parent.mkdir(parents=True, exist_ok=True)
    args.report_md.write_text("\n".join(md_lines))
    args.report_json.parent.mkdir(parents=True, exist_ok=True)
    args.report_json.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Wrote {args.report_md} and {args.report_json}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
