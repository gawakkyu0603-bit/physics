#!/usr/bin/env python3
"""Deterministic WSL2 AST + 2x SHA-256 Audit Harness for the 16F BFSS Monograph.

Enforces:
  1. Pure UTF-8 (no BOM) and pure LF line endings on scripts and generated JSON artifacts.
  2. Static AST audit: ZERO hardcoded literal or constant-folded bool (`True`/`False`) in:
     - any `ast.Dict` value (recursive through containers),
     - any `ast.Assert` test,
     - any `ast.Return` value,
     - any `ast.Assign` or `ast.AnnAssign` value (covering both variable bindings like `x = True`
       and subscript updates like `checks["k"] = True`),
     - any `dict(...)` or `.update(...)` keyword argument value.
  3. Two independent single-threaded deterministic executions via `/usr/bin/python3 -B -W error`
     with `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1`, `MKL_NUM_THREADS=1`,
     `NUMEXPR_NUM_THREADS=1`, `VECLIB_MAXIMUM_THREADS=1`, `PYTHONHASHSEED=0`, `LC_ALL=C.UTF-8`.
  4. Zero warnings (empty stderr), RC=0, bitwise identical raw + canonical JSON SHA-256 across both runs.
"""

from __future__ import annotations

import ast
import hashlib
import json
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent


def _rel_path(p: Path) -> str:
    try:
        return p.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return p.name


def _is_constant_expr(node: ast.AST) -> bool:
    if isinstance(node, ast.Constant):
        return True
    if isinstance(node, ast.UnaryOp):
        return _is_constant_expr(node.operand)
    if isinstance(node, ast.BinOp):
        return _is_constant_expr(node.left) and _is_constant_expr(node.right)
    if isinstance(node, ast.BoolOp):
        return all(_is_constant_expr(v) for v in node.values)
    if isinstance(node, ast.Compare):
        return _is_constant_expr(node.left) and all(_is_constant_expr(c) for c in node.comparators)
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "bool":
        return all(_is_constant_expr(a) for a in node.args) and not node.keywords
    return False


def _contains_literal_bool(node: ast.AST) -> list[tuple[int, str]]:
    hits: list[tuple[int, str]] = []
    if isinstance(node, ast.Constant) and isinstance(node.value, bool):
        hits.append((getattr(node, "lineno", -1), repr(node.value)))
    elif isinstance(node, (ast.Compare, ast.BoolOp)) and _is_constant_expr(node):
        hits.append((getattr(node, "lineno", -1), f"const-folded:{ast.unparse(node)}"))
    elif isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.Not) and _is_constant_expr(node):
        hits.append((getattr(node, "lineno", -1), f"const-folded:{ast.unparse(node)}"))
    elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "bool" and _is_constant_expr(node):
        hits.append((getattr(node, "lineno", -1), f"const-folded:{ast.unparse(node)}"))
    elif isinstance(node, (ast.List, ast.Tuple, ast.Set)):
        for elt in node.elts:
            hits.extend(_contains_literal_bool(elt))
    elif isinstance(node, ast.Dict):
        for val in node.values:
            if val is not None:
                hits.extend(_contains_literal_bool(val))
    elif isinstance(node, ast.IfExp):
        hits.extend(_contains_literal_bool(node.body))
        hits.extend(_contains_literal_bool(node.orelse))
    return hits


def audit_script_hygiene_and_ast(script_path: Path) -> dict[str, Any]:
    raw = script_path.read_bytes()
    has_bom = raw.startswith(b"\xef\xbb\xbf")
    has_cr = b"\r" in raw
    text = raw.decode("utf-8")
    tree = ast.parse(text, filename=str(script_path))

    violations: list[dict[str, Any]] = []

    for node in ast.walk(tree):
        if isinstance(node, ast.Dict):
            for k, v in zip(node.keys, node.values):
                if v is None:
                    continue
                for lineno, rep in _contains_literal_bool(v):
                    k_repr = ast.unparse(k) if k is not None else "**unpack"
                    violations.append(
                        {
                            "kind": "dict_literal_bool",
                            "lineno": lineno,
                            "detail": f"dict[{k_repr}] contains literal {rep}",
                        }
                    )
        elif isinstance(node, ast.Assert):
            if (isinstance(node.test, ast.Constant) and isinstance(node.test.value, bool)) or _is_constant_expr(node.test):
                violations.append(
                    {
                        "kind": "assert_literal_bool",
                        "lineno": node.lineno,
                        "detail": f"assert {ast.unparse(node.test)}",
                    }
                )
        elif isinstance(node, ast.Return) and node.value is not None:
            for lineno, rep in _contains_literal_bool(node.value):
                violations.append(
                    {
                        "kind": "return_literal_bool",
                        "lineno": lineno,
                        "detail": f"return contains literal {rep}",
                    }
                )
        elif isinstance(node, ast.Assign):
            for lineno, rep in _contains_literal_bool(node.value):
                tgts_repr = ", ".join(ast.unparse(t) for t in node.targets)
                violations.append(
                    {
                        "kind": "assign_literal_bool",
                        "lineno": lineno,
                        "detail": f"{tgts_repr} = ... literal {rep}",
                    }
                )
        elif isinstance(node, ast.AnnAssign) and node.value is not None:
            for lineno, rep in _contains_literal_bool(node.value):
                violations.append(
                    {
                        "kind": "annassign_literal_bool",
                        "lineno": lineno,
                        "detail": f"{ast.unparse(node.target)}: ... = literal {rep}",
                    }
                )
        elif isinstance(node, ast.Call):
            is_dict_ctor = isinstance(node.func, ast.Name) and node.func.id == "dict"
            is_update_call = isinstance(node.func, ast.Attribute) and node.func.attr == "update"
            if is_dict_ctor or is_update_call:
                for kw in node.keywords:
                    for lineno, rep in _contains_literal_bool(kw.value):
                        kw_name = kw.arg if kw.arg is not None else "**kwargs"
                        violations.append(
                            {
                                "kind": "dict_call_literal_bool",
                                "lineno": lineno,
                                "detail": f"{ast.unparse(node.func)}({kw_name}=... literal {rep})",
                            }
                        )

    return {
        "script": _rel_path(script_path),
        "bytes": len(raw),
        "utf8_no_bom": bool(not has_bom),
        "pure_lf": bool(not has_cr),
        "ast_literal_bool_violations": violations,
        "ast_violation_count": len(violations),
        "ast_clean": bool(len(violations) == 0 and (not has_bom) and (not has_cr)),
    }


def _det_env() -> dict[str, str]:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["NUMEXPR_NUM_THREADS"] = "1"
    env["VECLIB_MAXIMUM_THREADS"] = "1"
    env["BLIS_NUM_THREADS"] = "1"
    env["PYTHONHASHSEED"] = "0"
    env["LC_ALL"] = "C.UTF-8"
    env["LANG"] = "C.UTF-8"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    return env


def _canonical_json_sha256(obj: Any) -> str:
    payload = json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode("ascii")
    return hashlib.sha256(payload).hexdigest()


def run_single_deterministic(script_path: Path, json_out_path: Path | None) -> dict[str, Any]:
    cmd = ["/usr/bin/python3", "-B", "-W", "error", str(script_path)]
    if json_out_path is not None:
        cmd.extend(["--out", str(json_out_path)])
    t0 = time.perf_counter()
    proc = subprocess.run(
        cmd,
        env=_det_env(),
        capture_output=True,
        check=False,
    )
    elapsed = time.perf_counter() - t0
    stdout_bytes = proc.stdout
    stderr_text = proc.stderr.decode("utf-8", errors="replace")

    result: dict[str, Any] = {
        "rc": proc.returncode,
        "elapsed_sec": round(elapsed, 4),
        "stderr": stderr_text,
        "stdout_sha256": hashlib.sha256(stdout_bytes).hexdigest(),
        "stdout_bytes": len(stdout_bytes),
    }

    if json_out_path is not None and json_out_path.exists():
        jraw = json_out_path.read_bytes()
        jobj = json.loads(jraw.decode("utf-8"))
        result["json_file"] = _rel_path(json_out_path)
        result["json_utf8_no_bom"] = bool(not jraw.startswith(b"\xef\xbb\xbf"))
        result["json_pure_lf"] = bool(b"\r" not in jraw)
        result["json_raw_sha256"] = hashlib.sha256(jraw).hexdigest()
        result["json_canonical_sha256"] = _canonical_json_sha256(jobj)
        checks = jobj.get("checks", {})
        if isinstance(checks, dict):
            failed_checks = [k for k, v in checks.items() if v is not True]
            result["checks_total"] = len(checks)
            result["checks_failed"] = failed_checks
        else:
            result["checks_total"] = 0
            result["checks_failed"] = ["MISSING_CHECKS_DICT"]
    else:
        try:
            jobj = json.loads(stdout_bytes.decode("utf-8"))
            result["json_canonical_sha256"] = _canonical_json_sha256(jobj)
        except Exception as exc:
            result["json_parse_error"] = str(exc)

    return result


def audit_script(script_path: Path, json_out_path: Path | None) -> dict[str, Any]:
    static_report = audit_script_hygiene_and_ast(script_path)
    r1 = run_single_deterministic(script_path, json_out_path)
    r2 = run_single_deterministic(script_path, json_out_path)

    sha_key = "json_canonical_sha256" if "json_canonical_sha256" in r1 else "stdout_sha256"
    same_canonical = bool(r1.get(sha_key) is not None and r1.get(sha_key) == r2.get(sha_key))
    same_stdout = bool(r1["stdout_sha256"] == r2["stdout_sha256"])
    same_raw_json = bool(
        json_out_path is None
        or (r1.get("json_raw_sha256") is not None and r1.get("json_raw_sha256") == r2.get("json_raw_sha256"))
    )
    zero_warnings = bool(r1["rc"] == 0 and r2["rc"] == 0 and r1["stderr"] == "" and r2["stderr"] == "")
    all_checks_ok = bool(
        len(r1.get("checks_failed", [])) == 0
        and len(r2.get("checks_failed", [])) == 0
        and r1.get("checks_total", 0) > 0
    )
    json_hygiene = bool(
        json_out_path is None
        or (r1.get("json_utf8_no_bom") and r1.get("json_pure_lf") and r2.get("json_utf8_no_bom") and r2.get("json_pure_lf"))
    )

    overall_ok = bool(
        static_report["ast_clean"]
        and same_canonical
        and same_stdout
        and same_raw_json
        and zero_warnings
        and all_checks_ok
        and json_hygiene
    )

    return {
        "script": script_path.name,
        "static": static_report,
        "run1": r1,
        "run2": r2,
        "same_canonical_sha256": same_canonical,
        "same_stdout_sha256": same_stdout,
        "same_raw_json_sha256": same_raw_json,
        "zero_warnings": zero_warnings,
        "all_checks_ok": all_checks_ok,
        "json_hygiene": json_hygiene,
        "overall_pass": overall_ok,
    }


def main(argv: list[str]) -> int:
    if len(argv) < 2:
        print("Usage: audit_harness.py <script.py> [--out <json_path>] [--manifest <manifest.json>]", file=sys.stderr)
        return 2
    script_path = Path(argv[1]).resolve()
    json_out_path: Path | None = None
    manifest_path: Path | None = None
    i = 2
    while i < len(argv):
        if argv[i] == "--out" and i + 1 < len(argv):
            json_out_path = Path(argv[i + 1]).resolve()
            i += 2
        elif argv[i] == "--manifest" and i + 1 < len(argv):
            manifest_path = Path(argv[i + 1]).resolve()
            i += 2
        else:
            print(f"Unknown argument: {argv[i]}", file=sys.stderr)
            return 2

    report = audit_script(script_path, json_out_path)
    out_str = json.dumps(report, indent=2, sort_keys=True, ensure_ascii=True) + "\n"
    if manifest_path is not None:
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        existing: dict[str, Any] = {}
        if manifest_path.exists():
            existing = json.loads(manifest_path.read_text(encoding="utf-8"))
        existing[script_path.name] = report
        manifest_path.write_bytes(
            (json.dumps(existing, indent=2, sort_keys=True, ensure_ascii=True) + "\n").encode("utf-8")
        )
    print(out_str, end="")
    return 0 if report["overall_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
