#!/usr/bin/env python3
"""
Reproducible Deterministic Verification Suite runner for the background-independent
16-supercharge SU(N) BFSS equivalence-map and six-wall numerical suite.

Executes all 9 stdout-only verification scripts (verify_01..04 and verify_06..10)
twice back-to-back under single-threaded deterministic Python (-u -B -W error) in an
isolated temporary working directory, verifies exact 2x raw and canonical SHA-256
bit-identity, validates that every individual recorded check equals 1 (exiting
non-zero if any check equals 0), and reports separate counts of independent
numerical tests vs algebraic consistency checks.

Modes:
  - Default (reproducible clean-room verification): reads pre-existing saved
    JSON artifacts in results/ BEFORE executing any script, confirms scripts do
    not touch results/, verifies run1 == run2 == pre-existing saved JSON, validates
    every recorded check == 1, and verifies byte-exact equality with
    results/p13_master_verification_manifest.json.
  - --update: verifies 2x bit-identity and 100% check pass for each script, writes
    refreshed results/<stem>.json artifacts (pure ASCII, pure LF), and writes
    results/p13_master_verification_manifest.json.

Pure ASCII, pure LF, no BOM, zero AST literal bools, zero wall-clock APIs.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from typing import Any


PER_SCRIPT_TIMEOUT_SEC = 1200
MAX_PARALLEL_WORKERS = 3

VERIFICATION_SCRIPTS: tuple[str, ...] = (
    "verify_01_equiv_map_local_lp_evap.py",
    "verify_02_pfaffian_d6_leeyang_envelope.py",
    "verify_03_nonstar_3k3_mehler_stieltjes.py",
    "verify_04_valley_complex_scaling_galois.py",
    "verify_06_ch2_clocks_cocycle_bundle.py",
    "verify_07_ch3_kms_susy_cs_sdp_k9.py",
    "verify_08_ch4_hsmi_mourre_hypoelliptic_yukawa.py",
    "verify_09_ch5_pfaffian_4tier_s9_leeyang.py",
    "verify_10_ch6_evap_rotkms_fuzzys3_berezin.py",
)


def _deterministic_env() -> dict[str, str]:
    return {
        "PATH": os.environ.get("PATH", "/usr/bin:/bin"),
        "HOME": os.environ.get("HOME", "/tmp"),
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
        "NUMEXPR_NUM_THREADS": "1",
        "VECLIB_MAXIMUM_THREADS": "1",
        "PYTHONHASHSEED": "0",
        "PYTHONDONTWRITEBYTECODE": "1",
        "SOURCE_DATE_EPOCH": "1700000000",
        "LC_ALL": "C.UTF-8",
        "LANG": "C.UTF-8",
    }


def _canonical_sha256(stdout_bytes: bytes) -> tuple[dict[str, Any], str]:
    text = stdout_bytes.decode("ascii", errors="strict")
    obj = json.loads(text)
    canon = json.dumps(obj, sort_keys=1, separators=(",", ":"), ensure_ascii=1).encode("ascii")
    return obj, hashlib.sha256(canon).hexdigest()


def _run_once(script_path: Path, run_cwd: Path) -> dict[str, Any]:
    proc = subprocess.run(
        [sys.executable, "-u", "-B", "-W", "error", str(script_path)],
        cwd=str(run_cwd),
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=_deterministic_env(),
        timeout=PER_SCRIPT_TIMEOUT_SEC,
        check=0,
    )
    if proc.returncode != 0:
        err_snip = proc.stderr.decode("utf-8", errors="replace")[-1600:]
        out_snip = proc.stdout.decode("utf-8", errors="replace")[-800:]
        raise RuntimeError(
            f"{script_path.name} failed with rc={proc.returncode}\n"
            f"STDERR:\n{err_snip}\nSTDOUT:\n{out_snip}"
        )
    if len(proc.stderr) != 0:
        err_snip = proc.stderr.decode("utf-8", errors="replace")[-1200:]
        raise RuntimeError(f"{script_path.name} emitted non-empty stderr:\n{err_snip}")
    parsed, canon_sha = _canonical_sha256(proc.stdout)
    return {
        "rc": int(proc.returncode),
        "stdout_bytes": proc.stdout,
        "stderr_len": len(proc.stderr),
        "raw_sha256": hashlib.sha256(proc.stdout).hexdigest(),
        "canonical_sha256": canon_sha,
        "parsed": parsed,
    }


def _verify_one_script(
    script_name: str, scripts_dir: Path, results_dir: Path, update_flag: int
) -> tuple[dict[str, Any], list[str], int]:
    script_path = scripts_dir / script_name
    if not script_path.is_file():
        raise FileNotFoundError(f"Missing verification script: {script_name}")
    script_bytes = script_path.read_bytes()
    script_sha = hashlib.sha256(script_bytes).hexdigest()

    expected_json_path = results_dir / f"{script_path.stem}.json"
    pre_saved_bytes: bytes | None = None
    pre_saved_stat_ns: int | None = None
    if update_flag == 0:
        if not expected_json_path.is_file():
            raise FileNotFoundError(f"Missing pre-existing saved JSON artifact: {expected_json_path.name}")
        pre_saved_bytes = expected_json_path.read_bytes()
        pre_saved_stat_ns = expected_json_path.stat().st_mtime_ns

    with tempfile.TemporaryDirectory(prefix="p13_verify_") as tmp_dir_str:
        run_cwd = Path(tmp_dir_str)
        run1 = _run_once(script_path, run_cwd)
        run2 = _run_once(script_path, run_cwd)
        cwd_leftovers = sorted(p.name for p in run_cwd.iterdir())

    raw_match = int(run1["raw_sha256"] == run2["raw_sha256"])
    canon_match = int(run1["canonical_sha256"] == run2["canonical_sha256"])
    bytes_match = int(run1["stdout_bytes"] == run2["stdout_bytes"])
    stdout_pure_ascii = int(all(b < 128 for b in run1["stdout_bytes"]))
    stdout_crlf = run1["stdout_bytes"].count(b"\r")

    parsed = run1["parsed"]
    ind_dict = parsed["independent_numerical_tests"]
    alg_dict = parsed["algebraic_consistency_checks"]
    all_dict = parsed["checks"]
    ind_passed = int(parsed["independent_tests_passed"])
    ind_total = int(parsed["independent_tests_total"])
    alg_passed = int(parsed["algebraic_checks_passed"])
    alg_total = int(parsed["algebraic_checks_total"])
    checks_passed = int(parsed["checks_passed"])
    checks_total = int(parsed["checks_total"])

    failed_keys = sorted(k for k, v in all_dict.items() if int(v) != 1)
    dict_schema_ok = int(
        isinstance(ind_dict, dict)
        and isinstance(alg_dict, dict)
        and isinstance(all_dict, dict)
        and set(ind_dict).isdisjoint(alg_dict)
        and (set(ind_dict) | set(alg_dict)) == set(all_dict)
        and len(ind_dict) == ind_total
        and len(alg_dict) == alg_total
        and len(all_dict) == checks_total
        and sum(int(v) for v in ind_dict.values()) == ind_passed
        and sum(int(v) for v in alg_dict.values()) == alg_passed
        and sum(int(v) for v in all_dict.values()) == checks_passed
        and all(int(v) == 1 for v in ind_dict.values())
        and all(int(v) == 1 for v in alg_dict.values())
        and all(int(v) == 1 for v in all_dict.values())
    )
    checks_ok = int(
        dict_schema_ok == 1
        and len(failed_keys) == 0
        and ind_passed == ind_total
        and alg_passed == alg_total
        and checks_passed == checks_total
        and (ind_total + alg_total) == checks_total
        and ind_total > 0
    )

    if update_flag == 1:
        if not (raw_match == 1 and canon_match == 1 and bytes_match == 1 and stdout_pure_ascii == 1 and stdout_crlf == 0):
            raise RuntimeError(f"{script_name} failed determinism or ASCII/LF hygiene check")
        if checks_ok != 1:
            raise RuntimeError(
                f"{script_name} recorded failing checks ({checks_passed}/{checks_total}): {failed_keys}"
            )
        expected_json_path.write_bytes(run1["stdout_bytes"])
        saved_bytes = expected_json_path.read_bytes()
        saved_untouched = 1
    else:
        if pre_saved_bytes is None or pre_saved_stat_ns is None:
            raise RuntimeError(f"Missing pre-saved snapshot for {script_name}")
        post_saved_bytes = expected_json_path.read_bytes()
        post_saved_stat_ns = expected_json_path.stat().st_mtime_ns
        saved_untouched = int(post_saved_bytes == pre_saved_bytes and post_saved_stat_ns == pre_saved_stat_ns)
        saved_bytes = pre_saved_bytes

    saved_matches_stdout = int(saved_bytes == run1["stdout_bytes"])
    saved_pure_ascii = int(all(b < 128 for b in saved_bytes))
    saved_crlf = saved_bytes.count(b"\r")

    script_ok = int(
        raw_match == 1
        and canon_match == 1
        and bytes_match == 1
        and saved_matches_stdout == 1
        and saved_untouched == 1
        and saved_pure_ascii == 1
        and saved_crlf == 0
        and checks_ok == 1
    )
    record = {
        "script": script_name,
        "result_json": expected_json_path.name,
        "script_sha256": script_sha,
        "script_bytes": len(script_bytes),
        "result_bytes": len(saved_bytes),
        "run1_rc": run1["rc"],
        "run2_rc": run2["rc"],
        "stderr_empty_both_runs": int(run1["stderr_len"] == 0 and run2["stderr_len"] == 0),
        "raw_sha256": run1["raw_sha256"],
        "canonical_sha256": run1["canonical_sha256"],
        "raw_2x_identical": raw_match,
        "canonical_2x_identical": canon_match,
        "stdout_bytes_2x_identical": bytes_match,
        "saved_json_matches_stdout": saved_matches_stdout,
        "saved_json_untouched_by_script": saved_untouched,
        "saved_json_pure_ascii": saved_pure_ascii,
        "saved_json_crlf_count": saved_crlf,
        "independent_tests_passed": ind_passed,
        "independent_tests_total": ind_total,
        "algebraic_checks_passed": alg_passed,
        "algebraic_checks_total": alg_total,
        "checks_passed": checks_passed,
        "checks_total": checks_total,
        "script_verified": script_ok,
    }
    return record, cwd_leftovers, script_ok


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Reproducible Deterministic Verification Suite runner for the BFSS six-wall suite."
    )
    parser.add_argument("--update", action="store_const", const=1, default=0)
    args = parser.parse_args()

    root_dir = Path(__file__).resolve().parent.parent
    scripts_dir = root_dir / "scripts"
    results_dir = root_dir / "results"
    if args.update == 1:
        results_dir.mkdir(parents=1, exist_ok=1)

    with ThreadPoolExecutor(max_workers=MAX_PARALLEL_WORKERS) as pool:
        futs = [
            pool.submit(_verify_one_script, script_name, scripts_dir, results_dir, int(args.update))
            for script_name in VERIFICATION_SCRIPTS
        ]
        results_list = [fut.result() for fut in futs]

    records: list[dict[str, Any]] = []
    cwd_leftovers: list[str] = []
    total_independent_tests_passed = 0
    total_independent_tests_count = 0
    total_algebraic_checks_passed = 0
    total_algebraic_checks_count = 0
    total_checks_passed = 0
    total_checks_count = 0
    all_scripts_ok = 1

    for rec, leftovers, script_ok in results_list:
        records.append(rec)
        cwd_leftovers.extend(leftovers)
        if script_ok != 1:
            all_scripts_ok = 0
        total_independent_tests_passed += int(rec["independent_tests_passed"])
        total_independent_tests_count += int(rec["independent_tests_total"])
        total_algebraic_checks_passed += int(rec["algebraic_checks_passed"])
        total_algebraic_checks_count += int(rec["algebraic_checks_total"])
        total_checks_passed += int(rec["checks_passed"])
        total_checks_count += int(rec["checks_total"])
    cwd_leftovers = sorted(cwd_leftovers)

    pycache_exists = int((scripts_dir / "__pycache__").exists())
    if len(cwd_leftovers) != 0 or pycache_exists != 0:
        all_scripts_ok = 0

    manifest_digest_src = "|".join(
        f"{r['script']}:{r['script_sha256']}:{r['raw_sha256']}:{r['canonical_sha256']}"
        for r in records
    ).encode("ascii")
    suite_aggregate_sha256 = hashlib.sha256(manifest_digest_src).hexdigest()

    payload = {
        "runner": "run_p13_verification.py",
        "scripts_count": len(records),
        "total_independent_tests_passed": total_independent_tests_passed,
        "total_independent_tests_count": total_independent_tests_count,
        "total_algebraic_checks_passed": total_algebraic_checks_passed,
        "total_algebraic_checks_count": total_algebraic_checks_count,
        "total_checks_passed": total_checks_passed,
        "total_checks_count": total_checks_count,
        "all_scripts_verified": all_scripts_ok,
        "scripts_pycache_exists": pycache_exists,
        "run_cwd_leftovers": cwd_leftovers,
        "suite_aggregate_sha256": suite_aggregate_sha256,
        "records": records,
    }
    text = json.dumps(payload, indent=2, sort_keys=1, ensure_ascii=1) + "\n"
    out_path = results_dir / "p13_master_verification_manifest.json"
    if args.update == 1:
        out_path.write_text(text, encoding="ascii", newline="\n")
    else:
        if not out_path.is_file():
            raise FileNotFoundError(f"Missing shipped manifest: {out_path.name}")
        shipped_bytes = out_path.read_bytes()
        if shipped_bytes != text.encode("ascii"):
            raise RuntimeError("Shipped p13_master_verification_manifest.json does not match clean-room verification output")
    print(text, end="")
    if not (
        all_scripts_ok == 1
        and total_checks_passed == total_checks_count
        and total_independent_tests_passed == total_independent_tests_count
        and total_algebraic_checks_passed == total_algebraic_checks_count
    ):
        raise RuntimeError(
            f"Verification suite failed: passed {total_checks_passed}/{total_checks_count}, "
            f"all_scripts_ok={all_scripts_ok}"
        )


if __name__ == "__main__":
    main()
