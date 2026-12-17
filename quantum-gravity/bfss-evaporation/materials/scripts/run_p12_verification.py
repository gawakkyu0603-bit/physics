#!/usr/bin/env python3
"""Deterministic 2x Consecutive WSL2 Verification Harness for the BFSS Dynamic
Evaporation and Multi-Overlap Causal-Diamond Gluing Baseline Suite.

Executes every `scripts/verify_*.py` twice consecutively under strict single-threaded
determinism (`OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`,
`NUMEXPR_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, `BLIS_NUM_THREADS=1`,
`PYTHONHASHSEED=0`, `PYTHONDONTWRITEBYTECODE=1`, `LC_ALL=C.UTF-8`) using
`/usr/bin/python3 -u -B -W error`, verifies RC=0, zero warnings (empty stderr),
and bitwise-identical 2x raw stdout & canonical JSON SHA-256 across both runs.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

try:
    from audit_p12_hygiene import scan_stdout_hygiene
    _HYGIENE_MOD = getattr(scan_stdout_hygiene, "__module__", "")
except ModuleNotFoundError:
    _HYGIENE_MOD = ""

    def scan_stdout_hygiene(stdout_text: str, rel_label: str) -> dict[str, list[str]]:
        """Standalone fallback when the author-side hygiene auditor is omitted."""
        del stdout_text, rel_label
        return {}

HYGIENE_AUDITOR_AVAILABLE = bool(_HYGIENE_MOD)

ROOT = Path(__file__).resolve().parent.parent
SCRIPTS_DIR = ROOT / "scripts"
RESULTS_DIR = ROOT / "results"


def _det_env() -> dict[str, str]:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["NUMEXPR_NUM_THREADS"] = "1"
    env["VECLIB_MAXIMUM_THREADS"] = "1"
    env["BLIS_NUM_THREADS"] = "1"
    env["PYTHONHASHSEED"] = "0"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["LC_ALL"] = "C.UTF-8"
    env["LANG"] = "C.UTF-8"
    return env


def _canonical_json_sha256(obj: Any) -> str:
    payload = json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    return hashlib.sha256(payload).hexdigest()


def _extract_canonical_sha256(stdout_bytes: bytes) -> tuple[str, str]:
    """Return (sha256, mode) where mode is 'full_json', 'delimited_json', 'trailing_json',
    or 'canonical_lines' over the deterministic UTF-8 stdout lines."""
    text = stdout_bytes.decode("utf-8")
    stripped = text.strip()
    if stripped.startswith("{") and stripped.endswith("}"):
        try:
            parsed = json.loads(stripped)
            return _canonical_json_sha256(parsed), "full_json"
        except Exception:
            pass
    # Check for explicitly delimited JSON summary block (JSON_SUMMARY_START ... JSON_SUMMARY_END)
    s_tag = "JSON_SUMMARY_START\n"
    e_tag = "\nJSON_SUMMARY_END"
    s_idx = text.rfind(s_tag)
    e_idx = text.rfind(e_tag)
    if s_idx >= 0 and e_idx > s_idx:
        cand = text[s_idx + len(s_tag) : e_idx].strip()
        try:
            parsed = json.loads(cand)
            return _canonical_json_sha256(parsed), "delimited_json"
        except Exception:
            pass
    # Check for a trailing JSON block (e.g., pretty-printed summary dict at end of stdout)
    idx = text.rfind("\n{")
    if idx >= 0 and stripped.endswith("}"):
        cand = text[idx + 1 :].strip()
        try:
            parsed = json.loads(cand)
            return _canonical_json_sha256(parsed), "trailing_json"
        except Exception:
            pass
    return _canonical_json_sha256({"lines": text.splitlines()}), "canonical_lines"


def _run_once(script_path: Path, python_bin: str) -> dict[str, Any]:
    cmd = [python_bin, "-u", "-B", "-W", "error", str(script_path)]
    t0 = time.perf_counter()
    proc = subprocess.run(
        cmd,
        cwd=str(ROOT),
        env=_det_env(),
        capture_output=True,
        check=False,
    )
    dt = time.perf_counter() - t0
    raw_sha = hashlib.sha256(proc.stdout).hexdigest()
    canon_sha, canon_mode = _extract_canonical_sha256(proc.stdout)
    stderr_txt = proc.stderr.decode("utf-8", errors="replace")
    stdout_txt = proc.stdout.decode("utf-8", errors="replace")
    rel = script_path.relative_to(ROOT).as_posix()
    hyg = scan_stdout_hygiene(stdout_txt, rel)
    hyg_hits = sum(len(v) for v in hyg.values())
    return {
        "rc": int(proc.returncode),
        "wall_sec": round(dt, 3),
        "stderr": stderr_txt,
        "stdout_bytes": len(proc.stdout),
        "stdout_lines": len(proc.stdout.splitlines()),
        "raw_stdout_sha256": raw_sha,
        "canonical_json_sha256": canon_sha,
        "canonical_mode": canon_mode,
        "stdout_hygiene_hits": hyg_hits,
        "stdout_hygiene_detail": hyg,
    }


TIER_MAP: dict[str, str] = {
    "verify_4d_planck_endpoint_string_ball.py": "tier4_semiclassical_with_tier3_proxy",
    "verify_bfss_partial_deconfinement_hjx_mlsi.py": "tier3_bosonic_proxy_with_tier4_qot",
    "verify_bfss_pfaffian_gram_rank.py": "tier1_bfss_core",
    "verify_bfss_quadrupole_cubic_sumrule.py": "tier2_smooth_omega_with_tier3_proxy",
    "verify_bh_merger_reobservation_cloning.py": "tier4_operator_semiclassical_bridge",
    "verify_crossed_product_multipatch_dressing.py": "tier4_operator_core",
    "verify_diamond_gluing_qsystem_hsmi.py": "tier4_operator_core_with_tier3_fr_lp",
    "verify_evaporation_dynamics_and_jt_proxy.py": "tier4_semiclassical_with_tier3_jt_proxy",
    "verify_haagerup_ovw_2cosheaf_descent.py": "tier4_operator_core",
    "verify_haar_collapse_planar_momentum_stieltjes.py": "tier1_haar_with_tier3_tier4",
    "verify_hadamard_tachyon_horizon_dissolution.py": "tier2_tier4_with_tier3_jt_proxy",
    "verify_hyperfinite_foliation_separation.py": "tier4_nonstandard_foliation_bridge",
    "verify_intrinsic_signal_curvature_shift.py": "tier3_tier4_semiclassical_network",
    "verify_kerr_cauchy_censorship_exotic_r4.py": "tier4_semiclassical_topology_bridge",
    "verify_nontracial_qot_afw_petz_lift.py": "tier4_operator_core",
    "verify_overlap_cocycle_weyl_obstruction.py": "tier4_operator_core",
    "verify_planck_endpoint_myers_aehpv_lz.py": "tier3_ym_myers_tier4_with_tier3_jt_proxy",
    "verify_proxy_appendix_collapse_falsifiability.py": "tier3_quarantined_proxy",
    "verify_proxy_appendix_spin_hjx_bakry_emery.py": "tier3_quarantined_proxy",
    "verify_proxy_appendix_spin_qot_geodesics.py": "tier3_quarantined_proxy",
    "verify_qes_hsmi_recoil_fhsw_recovery.py": "tier4_operator_semiclassical_bridge",
    "verify_takesaki_foliation_qot_tracking.py": "tier4_with_tier3_spin_proxy",
    "verify_vaidya_higher_l_qes_curvature.py": "tier4_semiclassical_bridge",
    "verify_yukawa_trichotomy_loeb_hsmi.py": "tier1_tier2_bfss_with_tier4_nonstd",
}


def _classify_tier(script_name: str) -> str:
    if script_name not in TIER_MAP:
        raise KeyError(f"Unclassified verification script: {script_name}")
    return TIER_MAP[script_name]


def main() -> int:
    parser = argparse.ArgumentParser(description="Deterministic 2x runner for full 24-script verification suite.")
    parser.add_argument("--python", default="/usr/bin/python3", help="Python interpreter path.")
    parser.add_argument("--out", default=str(RESULTS_DIR / "full_24_sha256.json"), help="Manifest JSON output path.")
    parser.add_argument("--filter", default="", help="Optional substring filter on script filenames.")
    args = parser.parse_args()

    scripts = sorted(SCRIPTS_DIR.glob("verify_*.py"))
    if args.filter:
        scripts = [p for p in scripts if args.filter in p.name]

    entries: list[dict[str, Any]] = []
    timings: list[tuple[str, float, float]] = []
    passed_count = 0

    for idx, sp in enumerate(scripts, start=1):
        rel = sp.relative_to(ROOT).as_posix()
        r1 = _run_once(sp, args.python)
        r2 = _run_once(sp, args.python)
        same_raw = bool(r1["raw_stdout_sha256"] == r2["raw_stdout_sha256"])
        same_canon = bool(r1["canonical_json_sha256"] == r2["canonical_json_sha256"])
        zero_warn = bool(r1["rc"] == 0 and r2["rc"] == 0 and len(r1["stderr"]) == 0 and len(r2["stderr"]) == 0)
        if HYGIENE_AUDITOR_AVAILABLE:
            hyg_hits_tot = int(r1["stdout_hygiene_hits"]) + int(r2["stdout_hygiene_hits"])
            stdout_clean: bool | None = (hyg_hits_tot == 0)
            hyg_status = "audited_clean" if stdout_clean else "hygiene_violation"
            hyg_tag = str(int(stdout_clean))
            ok = bool(zero_warn and same_raw and same_canon and stdout_clean)
        else:
            stdout_clean = None
            hyg_status = "skipped_standalone"
            hyg_tag = "SKIP"
            ok = bool(zero_warn and same_raw and same_canon)
        if ok:
            passed_count += 1
        timings.append((sp.name, r1["wall_sec"], r2["wall_sec"]))
        status = "PASS" if ok else "FAIL"
        print(
            f"[{idx:02d}/{len(scripts):02d}] {status} {sp.name:50s} "
            f"t1={r1['wall_sec']:6.2f}s t2={r2['wall_sec']:6.2f}s "
            f"sha={r1['raw_stdout_sha256'][:16]}.. eq={int(same_raw)}/{int(same_canon)} hyg={hyg_tag}",
            flush=True,
        )
        if not ok:
            if r1["stderr"]:
                print(f"  STDERR(1): {r1['stderr'][:400]}", flush=True)
            if r2["stderr"]:
                print(f"  STDERR(2): {r2['stderr'][:400]}", flush=True)
            if HYGIENE_AUDITOR_AVAILABLE and (not stdout_clean):
                for cat, hs in r1["stdout_hygiene_detail"].items():
                    for h in hs[:5]:
                        print(f"  STDOUT_HYG[{cat}] L{h['line']} ({h['match']}): {h['snippet']}", flush=True)

        entries.append({
            "script": rel,
            "tier": _classify_tier(sp.name),
            "rc_run1": r1["rc"],
            "rc_run2": r2["rc"],
            "zero_warnings": zero_warn,
            "stdout_hygiene_status": hyg_status,
            "stdout_hygiene_clean": stdout_clean,
            "stdout_bytes": r1["stdout_bytes"],
            "stdout_lines": r1["stdout_lines"],
            "raw_stdout_sha256_run1": r1["raw_stdout_sha256"],
            "raw_stdout_sha256_run2": r2["raw_stdout_sha256"],
            "raw_stdout_bit_identical": same_raw,
            "canonical_mode": r1["canonical_mode"],
            "canonical_json_sha256_run1": r1["canonical_json_sha256"],
            "canonical_json_sha256_run2": r2["canonical_json_sha256"],
            "canonical_json_bit_identical": same_canon,
            "passed": ok,
        })

    all_passed = bool(passed_count == len(scripts) and len(scripts) > 0)
    manifest = {
        "suite": "bfss_dynamic_evap_diamond_gluing_full_24",
        "interpreter_flags": ["-u", "-B", "-W", "error"],
        "deterministic_env": {
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "MKL_NUM_THREADS": "1",
            "NUMEXPR_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "BLIS_NUM_THREADS": "1",
            "PYTHONHASHSEED": "0",
            "PYTHONDONTWRITEBYTECODE": "1",
            "LC_ALL": "C.UTF-8",
        },
        "total_scripts": len(scripts),
        "passed_scripts": passed_count,
        "all_passed": all_passed,
        "manifest_canonical_sha256": _canonical_json_sha256(entries),
        "scripts": entries,
    }

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes((json.dumps(manifest, indent=2, sort_keys=True, ensure_ascii=True) + "\n").encode("utf-8"))

    tot_t1 = sum(t[1] for t in timings)
    tot_t2 = sum(t[2] for t in timings)
    print(f"\nSUMMARY: {passed_count}/{len(scripts)} PASS | total_run1={tot_t1:.2f}s | total_run2={tot_t2:.2f}s | manifest_sha={manifest['manifest_canonical_sha256'][:16]}..")
    return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
