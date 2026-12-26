#!/usr/bin/env python3
"""
Reproducible Deterministic Verification Suite runner for the BFSS nonperturbative
obstruction & diamond-gluing monograph (paper14_bfss_nonpert_diamond_gluing).

Executes all 11 stdout-only verification scripts (verify_01..verify_11) twice
back-to-back under single-threaded deterministic Python (-u -B -W error) inside an
isolated temporary working directory, verifies:
  - 2x bitwise-identical raw stdout and canonical JSON SHA-256 digests;
  - zero stderr on both runs;
  - 100% check pass across independent_numerical_tests and algebraic_consistency_checks;
  - pure ASCII, pure LF, zero BOM, zero inline assert statements, zero AST literal bools;
  - in default mode (clean-room verification), verifies scripts never touch results/*.json
    and match pre-existing results/verify_*.json and results/p14_master_verification_manifest.json.

Pure ASCII, pure LF, no BOM, zero AST literal bools, zero wall-clock APIs.
"""

from __future__ import annotations

import argparse
import ast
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
MAX_PARALLEL_WORKERS = 4

VERIFICATION_SCRIPTS: tuple[str, ...] = (
    "verify_01_bgind_feshbach_ws_ktheory.py",
    "verify_02_k_ge_3_diamond_gluing_oaqec.py",
    "verify_03_kms_carleman_duhamel_pb.py",
    "verify_04_full9mat_kms_sdp_imsy.py",
    "verify_05_galois_allN_esa_mourre.py",
    "verify_06_entangled_pieri76_cascade_lanczos.py",
    "verify_07_pfaffian_uv_monodromy_opencaps.py",
    "verify_08_thermal_hmc_phase_cumulant.py",
    "verify_09_weak_poincare_a2_fuzzys3.py",
    "verify_10_epistemic_4tier_branching_dag.py",
    "verify_11_continuum_gluing_metastable_evap.py",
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


def _audit_script_hygiene(script_bytes: bytes) -> tuple[int, int, int, int]:
    pure_ascii = int(all(b < 128 for b in script_bytes))
    crlf_cnt = script_bytes.count(b"\r")
    tree = ast.parse(script_bytes.decode("ascii"))
    ast_bools = 0
    ast_asserts = 0
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, bool):
            ast_bools += 1
        if isinstance(node, ast.Assert):
            ast_asserts += 1
    return pure_ascii, crlf_cnt, ast_bools, ast_asserts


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


def _verify_one(
    script_name: str, scripts_dir: Path, results_dir: Path, update_flag: int
) -> tuple[dict[str, Any], list[str], int]:
    script_path = scripts_dir / script_name
    if not script_path.is_file():
        raise FileNotFoundError(f"Missing verification script: {script_name}")
    script_bytes = script_path.read_bytes()
    script_sha = hashlib.sha256(script_bytes).hexdigest()
    pure_ascii, crlf_cnt, ast_bools, ast_asserts = _audit_script_hygiene(script_bytes)

    expected_json_path = results_dir / f"{script_path.stem}.json"
    pre_saved_bytes: bytes | None = None
    pre_saved_mtime: int | None = None
    if update_flag == 0:
        if not expected_json_path.is_file():
            raise FileNotFoundError(f"Missing saved JSON: {expected_json_path.name}")
        pre_saved_bytes = expected_json_path.read_bytes()
        pre_saved_mtime = expected_json_path.stat().st_mtime_ns

    with tempfile.TemporaryDirectory(prefix="p14_verify_") as tmp_dir_str:
        run_cwd = Path(tmp_dir_str)
        run1 = _run_once(script_path, run_cwd)
        run2 = _run_once(script_path, run_cwd)
        cwd_leftovers = sorted(p.name for p in run_cwd.iterdir())

    raw_match = int(run1["raw_sha256"] == run2["raw_sha256"])
    canon_match = int(run1["canonical_sha256"] == run2["canonical_sha256"])
    bytes_match = int(run1["stdout_bytes"] == run2["stdout_bytes"])
    stdout_ascii = int(all(b < 128 for b in run1["stdout_bytes"]))
    stdout_crlf = run1["stdout_bytes"].count(b"\r")

    parsed = run1["parsed"]
    ind_dict = parsed["independent_numerical_tests"]
    alg_dict = parsed["algebraic_consistency_checks"]
    all_dict = parsed["checks"]
    ind_p = int(parsed["independent_tests_passed"])
    ind_t = int(parsed["independent_tests_total"])
    alg_p = int(parsed["algebraic_checks_passed"])
    alg_t = int(parsed["algebraic_checks_total"])
    chk_p = int(parsed["checks_passed"])
    chk_t = int(parsed["checks_total"])

    failed_keys = sorted(k for k, v in all_dict.items() if int(v) != 1)
    schema_ok = int(
        isinstance(ind_dict, dict)
        and isinstance(alg_dict, dict)
        and isinstance(all_dict, dict)
        and set(ind_dict).isdisjoint(alg_dict)
        and (set(ind_dict) | set(alg_dict)) == set(all_dict)
        and len(ind_dict) == ind_t
        and len(alg_dict) == alg_t
        and len(all_dict) == chk_t
        and sum(int(v) for v in ind_dict.values()) == ind_p
        and sum(int(v) for v in alg_dict.values()) == alg_p
        and sum(int(v) for v in all_dict.values()) == chk_p
    )
    checks_ok = int(
        schema_ok == 1
        and len(failed_keys) == 0
        and ind_p == ind_t
        and alg_p == alg_t
        and chk_p == chk_t
        and (ind_t + alg_t) == chk_t
        and ind_t > 0
    )

    if update_flag == 1:
        if not (
            raw_match == 1
            and canon_match == 1
            and bytes_match == 1
            and stdout_ascii == 1
            and stdout_crlf == 0
            and pure_ascii == 1
            and crlf_cnt == 0
            and ast_bools == 0
            and ast_asserts == 0
        ):
            raise RuntimeError(
                f"{script_name} failed hygiene/determinism: ascii={pure_ascii}, crlf={crlf_cnt}, "
                f"bools={ast_bools}, asserts={ast_asserts}, raw_match={raw_match}"
            )
        if checks_ok != 1:
            raise RuntimeError(f"{script_name} failed checks ({chk_p}/{chk_t}): {failed_keys}")
        expected_json_path.write_bytes(run1["stdout_bytes"])
        saved_bytes = expected_json_path.read_bytes()
        saved_untouched = 1
    else:
        if pre_saved_bytes is None or pre_saved_mtime is None:
            raise RuntimeError(f"Missing pre-saved snapshot for {script_name}")
        post_bytes = expected_json_path.read_bytes()
        post_mtime = expected_json_path.stat().st_mtime_ns
        saved_untouched = int(post_bytes == pre_saved_bytes and post_mtime == pre_saved_mtime)
        saved_bytes = pre_saved_bytes

    saved_match = int(saved_bytes == run1["stdout_bytes"])
    saved_ascii = int(all(b < 128 for b in saved_bytes))
    saved_crlf = saved_bytes.count(b"\r")

    verified = int(
        raw_match == 1
        and canon_match == 1
        and bytes_match == 1
        and stdout_ascii == 1
        and stdout_crlf == 0
        and pure_ascii == 1
        and crlf_cnt == 0
        and ast_bools == 0
        and ast_asserts == 0
        and checks_ok == 1
        and saved_untouched == 1
        and saved_match == 1
        and saved_ascii == 1
        and saved_crlf == 0
        and len(cwd_leftovers) == 0
    )
    entry = {
        "script": script_name,
        "script_sha256": script_sha,
        "script_bytes": len(script_bytes),
        "result_json": expected_json_path.name,
        "raw_stdout_sha256": run1["raw_sha256"],
        "canonical_sha256": run1["canonical_sha256"],
        "two_run_bitwise_identical": bytes_match,
        "stderr_empty_both_runs": int(run1["stderr_len"] == 0 and run2["stderr_len"] == 0),
        "saved_json_untouched_by_script": saved_untouched,
        "saved_json_matches_stdout": saved_match,
        "script_pure_ascii": pure_ascii,
        "script_crlf_count": crlf_cnt,
        "script_ast_bool_literals": ast_bools,
        "script_ast_asserts": ast_asserts,
        "independent_tests_passed": ind_p,
        "independent_tests_total": ind_t,
        "algebraic_checks_passed": alg_p,
        "algebraic_checks_total": alg_t,
        "checks_passed": chk_p,
        "checks_total": chk_t,
        "verified": verified,
    }
    return entry, failed_keys, verified


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run the BFSS nonperturbative obstruction & diamond-gluing deterministic verification suite."
    )
    parser.add_argument("--update", action="store_true", help="Refresh results/ JSONs and manifest.")
    args = parser.parse_args()
    update_flag = 1 if args.update else 0

    scripts_dir = Path(__file__).resolve().parent
    root_dir = scripts_dir.parent
    results_dir = root_dir / "results"
    results_dir.mkdir(parents=bool(1), exist_ok=bool(1))

    entries: list[dict[str, Any]] = []
    all_failed: dict[str, list[str]] = {}
    with ThreadPoolExecutor(max_workers=MAX_PARALLEL_WORKERS) as pool:
        futs = [
            pool.submit(_verify_one, sname, scripts_dir, results_dir, update_flag)
            for sname in VERIFICATION_SCRIPTS
        ]
        for fut in futs:
            entry, fkeys, _ = fut.result()
            entries.append(entry)
            if len(fkeys) > 0:
                all_failed[entry["script"]] = fkeys

    tot_ind_p = sum(int(e["independent_tests_passed"]) for e in entries)
    tot_ind_t = sum(int(e["independent_tests_total"]) for e in entries)
    tot_alg_p = sum(int(e["algebraic_checks_passed"]) for e in entries)
    tot_alg_t = sum(int(e["algebraic_checks_total"]) for e in entries)
    tot_chk_p = sum(int(e["checks_passed"]) for e in entries)
    tot_chk_t = sum(int(e["checks_total"]) for e in entries)
    all_ver = int(all(int(e["verified"]) == 1 for e in entries))
    pycache_exists = int((scripts_dir / "__pycache__").exists())

    agg_src = "\n".join(f"{e['script']}:{e['raw_stdout_sha256']}" for e in entries).encode("ascii")
    suite_sha = hashlib.sha256(agg_src).hexdigest()

    manifest = {
        "suite": "paper14_bfss_nonpert_diamond_gluing",
        "scripts_count": len(entries),
        "all_scripts_verified": all_ver,
        "scripts_pycache_exists": pycache_exists,
        "independent_tests_passed": tot_ind_p,
        "independent_tests_total": tot_ind_t,
        "algebraic_checks_passed": tot_alg_p,
        "algebraic_checks_total": tot_alg_t,
        "checks_passed": tot_chk_p,
        "checks_total": tot_chk_t,
        "suite_aggregate_sha256": suite_sha,
        "scripts": entries,
    }
    manifest_bytes = (json.dumps(manifest, sort_keys=1, indent=2, ensure_ascii=1) + "\n").encode("ascii")
    manifest_path = results_dir / "p14_master_verification_manifest.json"
    if update_flag == 1:
        if all_ver != 1 or pycache_exists != 0:
            raise RuntimeError(f"Suite update blocked: all_ver={all_ver}, pycache={pycache_exists}, failed={all_failed}")
        manifest_path.write_bytes(manifest_bytes)
        manifest_match = 1
    else:
        if not manifest_path.is_file():
            raise FileNotFoundError(f"Missing manifest: {manifest_path}")
        manifest_match = int(manifest_path.read_bytes() == manifest_bytes)

    print(
        json.dumps(
            {
                "all_scripts_verified": all_ver,
                "manifest_exact_match": manifest_match,
                "scripts_pycache_exists": pycache_exists,
                "checks_passed": tot_chk_p,
                "checks_total": tot_chk_t,
                "independent_tests": f"{tot_ind_p}/{tot_ind_t}",
                "algebraic_checks": f"{tot_alg_p}/{tot_alg_t}",
                "suite_aggregate_sha256": suite_sha,
                "failed_checks": all_failed,
            },
            sort_keys=1,
            indent=2,
            ensure_ascii=1,
        )
    )
    if all_ver != 1 or manifest_match != 1 or pycache_exists != 0:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
