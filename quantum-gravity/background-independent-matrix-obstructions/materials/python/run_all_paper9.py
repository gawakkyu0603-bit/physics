#!/usr/bin/env python3
"""
Paper 9 Production Master Runner (`run_all_paper9.py`):
Executes all 5 deterministic single-threaded numerical modules under strict
OMP_NUM_THREADS=1 / OPENBLAS_NUM_THREADS=1 / MKL_NUM_THREADS=1 / NUMEXPR_NUM_THREADS=1:
  - mod1_ikkt_scale_sk_knt.py
  - mod2_internal_spaces_cw_hs.py
  - mod3_diamond_intertwiner_connes.py
  - mod4_bootstrap_cosmo_osp.py
  - mod5_clock_desi_mirage.py

Runs an integrated strict AST audit verifying ZERO literal `True`/`False`
constants in any dict (or dict subscript assignment) across `mod1`..`mod5`,
validates every top-level verdict flag (`assert v is True`), enforces strict
string-only dict keys and RFC-8259 JSON (`allow_nan=False`), computes a
canonical SHA-256 hash over the deterministic payload (excluding volatile
wall-clock `runtime_sec` fields), writes pure-LF UTF-8 JSON to both
`python/paper9_results.json` and `docs/numerical_verification.json` (unless
`--no-mirror` is passed), and verifies disk round-trip canonical SHA-256
identity.
"""

import argparse
import ast
import hashlib
import json
import os
import platform
import sys
import time

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
PAPER9_ROOT = os.path.dirname(SCRIPT_DIR)
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import mod1_ikkt_scale_sk_knt as mod1
import mod2_internal_spaces_cw_hs as mod2
import mod3_diamond_intertwiner_connes as mod3
import mod4_bootstrap_cosmo_osp as mod4
import mod5_clock_desi_mirage as mod5


MODULE_FILES = [
    "mod1_ikkt_scale_sk_knt.py",
    "mod2_internal_spaces_cw_hs.py",
    "mod3_diamond_intertwiner_connes.py",
    "mod4_bootstrap_cosmo_osp.py",
    "mod5_clock_desi_mirage.py",
]


def _canonicalize(obj, path="$"):
    """Recursively strip volatile timing/hash fields and strictly enforce string-only dict keys."""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if not isinstance(k, str):
                raise TypeError(
                    f"Non-string dict key {k!r} (type {type(k).__name__}) at {path}: "
                    "all JSON payload dict keys must be str for guaranteed disk round-trip SHA-256 identity"
                )
            if k in ("runtime_sec", "total_runtime_sec", "module_runtimes_sec", "canonical_sha256"):
                continue
            out[k] = _canonicalize(v, f"{path}.{k}")
        return out
    if isinstance(obj, (list, tuple)):
        return [_canonicalize(x, f"{path}[{i}]") for i, x in enumerate(obj)]
    return obj


def _strip_volatile(obj):
    return _canonicalize(obj)


def canonical_sha256(payload):
    stripped = _canonicalize(payload)
    blob = json.dumps(
        stripped,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(blob).hexdigest()


def _count_numeric_leaves(obj):
    if isinstance(obj, bool):
        return 0
    if isinstance(obj, (int, float)):
        return 1
    if isinstance(obj, dict):
        return sum(_count_numeric_leaves(v) for v in obj.values())
    if isinstance(obj, (list, tuple)):
        return sum(_count_numeric_leaves(x) for x in obj)
    return 0


def _audit_zero_literal_bool_dicts():
    """Strict AST self-check verifying ZERO literal `True`/`False` constants in any dict across mod1..mod5."""
    violations = []
    verdict_entries_checked = 0
    for fname in MODULE_FILES:
        fpath = os.path.join(SCRIPT_DIR, fname)
        with open(fpath, "r", encoding="utf-8") as fh:
            tree = ast.parse(fh.read(), filename=fname)

        # Locate `verdict = {...}` dict definitions (both inline `"verdict": {...}` and local assignment `verdict = {...}`)
        verdict_dict_ids = set()
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign):
                for tgt in node.targets:
                    if isinstance(tgt, ast.Name) and tgt.id == "verdict" and isinstance(node.value, ast.Dict):
                        verdict_dict_ids.add(id(node.value))
            elif isinstance(node, ast.Dict):
                for k_node, v_node in zip(node.keys, node.values):
                    if isinstance(k_node, ast.Constant) and k_node.value == "verdict" and isinstance(v_node, ast.Dict):
                        verdict_dict_ids.add(id(v_node))

        # Audit every ast.Dict in the module
        for node in ast.walk(tree):
            if isinstance(node, ast.Dict):
                is_verdict = id(node) in verdict_dict_ids
                for k_node, v_node in zip(node.keys, node.values):
                    if is_verdict:
                        verdict_entries_checked += 1
                    if isinstance(v_node, ast.Constant) and isinstance(v_node.value, bool):
                        key_name = k_node.value if isinstance(k_node, ast.Constant) else "<dynamic>"
                        prefix = "verdict" if is_verdict else "dict"
                        violations.append(
                            f"{fname}:line {v_node.lineno}: {prefix}[{key_name!r}] is literal {v_node.value!r}"
                        )
            elif isinstance(node, ast.Assign):
                if isinstance(node.value, ast.Constant) and isinstance(node.value.value, bool):
                    for tgt in node.targets:
                        if isinstance(tgt, ast.Subscript):
                            violations.append(
                                f"{fname}:line {node.lineno}: subscript assignment to literal {node.value.value!r}"
                            )
    assert not violations, f"Literal bool dict entry violation(s) detected: {violations}"
    return verdict_entries_checked, violations


def run_all(out_path, mirror_path=None):
    verdict_entries_ast_checked, ast_violations = _audit_zero_literal_bool_dicts()

    t_start = time.perf_counter()
    r1 = mod1.run()
    r2 = mod2.run()
    r3 = mod3.run()
    r4 = mod4.run()
    r5 = mod5.run()
    total_rt = round(time.perf_counter() - t_start, 4)

    all_verdicts = {}
    for name, res in [
        ("mod1", r1),
        ("mod2", r2),
        ("mod3", r3),
        ("mod4", r4),
        ("mod5", r5),
    ]:
        for k, v in res["verdict"].items():
            assert v is True, f"Verdict FAILED: {name}.{k} = {v}"
            all_verdicts[f"{name}.{k}"] = v

    assert verdict_entries_ast_checked == len(all_verdicts), (
        f"AST verdict count {verdict_entries_ast_checked} != runtime verdict count {len(all_verdicts)}"
    )

    payload = {
        "meta": {
            "suite": "paper9_background_independent_ikkt_cosmo",
            "python_version": platform.python_version(),
            "omp_num_threads": os.environ["OMP_NUM_THREADS"],
            "openblas_num_threads": os.environ["OPENBLAS_NUM_THREADS"],
            "mkl_num_threads": os.environ["MKL_NUM_THREADS"],
            "numexpr_num_threads": os.environ["NUMEXPR_NUM_THREADS"],
            "verdict_count": len(all_verdicts),
            "verdict_literal_bool_ast_violations": len(ast_violations),
            "total_runtime_sec": total_rt,
            "module_runtimes_sec": {
                "mod1": r1["meta"]["runtime_sec"],
                "mod2": r2["meta"]["runtime_sec"],
                "mod3": r3["meta"]["runtime_sec"],
                "mod4": r4["meta"]["runtime_sec"],
                "mod5": r5["meta"]["runtime_sec"],
            },
        },
        "mod1_ikkt_scale_sk_knt": r1,
        "mod2_internal_spaces_cw_hs": r2,
        "mod3_diamond_intertwiner_connes": r3,
        "mod4_bootstrap_cosmo_osp": r4,
        "mod5_clock_desi_mirage": r5,
        "all_verdicts": all_verdicts,
        "all_passed": all(all_verdicts.values()),
    }

    stripped_for_count = _strip_volatile(payload)
    mod_only_count = _count_numeric_leaves({
        k: stripped_for_count[k]
        for k in [
            "mod1_ikkt_scale_sk_knt",
            "mod2_internal_spaces_cw_hs",
            "mod3_diamond_intertwiner_connes",
            "mod4_bootstrap_cosmo_osp",
            "mod5_clock_desi_mirage",
        ]
    })
    all_non_timing_count = _count_numeric_leaves(stripped_for_count)
    payload["meta"]["numeric_field_count_definition"] = (
        "Counts JSON numeric leaves (int/float, strictly excluding bool and volatile timing fields "
        "runtime_sec/total_runtime_sec/module_runtimes_sec): 'excluding_timing_and_top_level_meta' "
        "counts numeric leaves inside mod1..mod5 payloads only; 'all_non_timing_numeric_leaves' "
        "includes non-timing numeric fields in top-level meta (computed before inserting these two count fields)."
    )
    payload["meta"]["numeric_field_counts"] = {
        "excluding_timing_and_top_level_meta": mod_only_count,
        "all_non_timing_numeric_leaves": all_non_timing_count,
    }

    digest = canonical_sha256(payload)
    payload["meta"]["canonical_sha256"] = digest

    # Strict RFC-8259 JSON serialization (allow_nan=False), pure-LF UTF-8 (no BOM)
    text = json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    out_dir = os.path.dirname(os.path.abspath(out_path))
    os.makedirs(out_dir, exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    if mirror_path:
        mirror_dir = os.path.dirname(os.path.abspath(mirror_path))
        os.makedirs(mirror_dir, exist_ok=True)
        with open(mirror_path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(text)
        with open(out_path, "rb") as f1, open(mirror_path, "rb") as f2:
            assert f1.read() == f2.read(), f"Mirror mismatch between {out_path} and {mirror_path}"

    # Verify guaranteed disk round-trip canonical SHA-256 identity
    with open(out_path, "r", encoding="utf-8") as fh:
        reloaded = json.load(fh)
    roundtrip_digest = canonical_sha256(reloaded)
    assert roundtrip_digest == digest, (
        f"Disk round-trip canonical SHA-256 mismatch: memory={digest}, disk={roundtrip_digest}"
    )

    print(
        f"Paper 9 Suite PASSED ({len(all_verdicts)}/{len(all_verdicts)} verdicts TRUE; "
        f"{len(ast_violations)} literal bools via AST)"
    )
    print(f"Numeric leaves: mod1..5={mod_only_count}, all_non_timing={all_non_timing_count}")
    print(
        "Module runtimes (s): "
        f"mod1={r1['meta']['runtime_sec']:.2f}, "
        f"mod2={r2['meta']['runtime_sec']:.2f}, "
        f"mod3={r3['meta']['runtime_sec']:.2f}, "
        f"mod4={r4['meta']['runtime_sec']:.2f}, "
        f"mod5={r5['meta']['runtime_sec']:.2f}, "
        f"total={total_rt:.2f}"
    )
    print(f"Canonical SHA-256 (disk round-trip verified): {digest}")
    print(f"Output written to: {out_path}")
    if mirror_path:
        print(f"Identical mirror written to: {mirror_path}")
    return payload


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run Paper 9 deterministic numerical verification suite.")
    parser.add_argument(
        "--out",
        default=os.path.join(SCRIPT_DIR, "paper9_results.json"),
        help="Primary output JSON path.",
    )
    parser.add_argument(
        "--mirror",
        default=os.path.join(PAPER9_ROOT, "docs", "numerical_verification.json"),
        help="Identical mirror JSON path.",
    )
    parser.add_argument(
        "--no-mirror",
        action="store_true",
        help="Skip writing mirror JSON (useful for independent second-run checks).",
    )
    args = parser.parse_args()
    run_all(args.out, None if args.no_mirror else args.mirror)
