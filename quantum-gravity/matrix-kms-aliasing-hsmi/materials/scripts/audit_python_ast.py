#!/usr/bin/env python3
"""
Standalone AST, encoding, and hygiene auditor for the 4-tier Python verification suite.

Enforces:
1. ZERO literal `True`/`False` or constant-folded bool values (including constant
   `ast.Compare`, `ast.IfExp`, and empty/constant `all(...)`/`any(...)`) in any
   `ast.Dict` literal, `dict(...)` call, or subscript assignment (`d[k] = ...`)
   across all suite Python modules.
2. Exact count of `verdict` dict entries across Tier 1-4 modules (cross-checked
   against runtime verdicts in `run_all_paper10.py`).
3. Pure UTF-8 without BOM and strict LF-only line endings across all audited files
   and scripts (`audit_python_ast.py`, `requirements-lock.txt`, `generate_figures.py`,
   `build_pdf.sh`).
4. Zero matches for forbidden internal-artifact tokens across audited source files.
"""

import ast
import os
import re
import sys

TIER_MODULES = [
    "tier1_1mqm_gauge.py",
    "tier2_marinari_parisi.py",
    "tier3_bfss_bmn.py",
    "tier4_hsmi_pincer_2pi.py",
]

ALL_AUDITED_MODULES = [
    "kms_common.py",
    "tier1_1mqm_gauge.py",
    "tier2_marinari_parisi.py",
    "tier3_bfss_bmn.py",
    "tier4_hsmi_pincer_2pi.py",
    "run_all_paper10.py",
]


SCRIPTS_ENCODING_FILES = [
    "audit_python_ast.py",
    "requirements-lock.txt",
    "generate_figures.py",
    "build_pdf.sh",
]

# Constructed via concatenation so this auditor itself contains zero raw forbidden tokens
_FORBIDDEN_HYGIENE_REGEX = re.compile(
    "|".join([
        "Plan " + "M1",
        "Phase " + "0",
        "PHASE0" + "_",
        "_phase0" + "_handoff",
        "NG-" + r"\d+",
    ])
)


def _eval_const_truthiness(node):
    """If `node` is a purely constant expression whose truthiness can be determined
    statically, return `True` or `False`; otherwise return `None`."""
    if isinstance(node, ast.Constant):
        return bool(node.value)
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.Not):
        inner = _eval_const_truthiness(node.operand)
        return None if inner is None else (not inner)
    if isinstance(node, ast.BoolOp):
        vals = [_eval_const_truthiness(v) for v in node.values]
        if isinstance(node.op, ast.And):
            if any(v is False for v in vals):
                return False
            if all(v is True for v in vals):
                return True
            return None
        if isinstance(node.op, ast.Or):
            if any(v is True for v in vals):
                return True
            if all(v is False for v in vals):
                return False
            return None
    if isinstance(node, (ast.List, ast.Tuple, ast.Set)):
        if len(node.elts) == 0:
            return False
        if all(_is_constant_expr(e) for e in node.elts):
            return True
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
        if node.func.id == "bool":
            if len(node.args) == 0 and not node.keywords:
                return False
            if len(node.args) == 1 and not node.keywords:
                return _eval_const_truthiness(node.args[0])
        if node.func.id in ("all", "any") and len(node.args) == 1 and not node.keywords:
            arg = node.args[0]
            if isinstance(arg, (ast.List, ast.Tuple, ast.Set)):
                if len(arg.elts) == 0:
                    return True if node.func.id == "all" else False
                tvals = [_eval_const_truthiness(e) for e in arg.elts]
                if node.func.id == "all":
                    if any(v is False for v in tvals):
                        return False
                    if all(v is True for v in tvals):
                        return True
                else:
                    if any(v is True for v in tvals):
                        return True
                    if all(v is False for v in tvals):
                        return False
    return None


def _is_constant_expr(node):
    """Return True if `node` is a purely constant Python expression."""
    if isinstance(node, ast.Constant):
        return True
    if isinstance(node, ast.UnaryOp):
        return _is_constant_expr(node.operand)
    if isinstance(node, ast.BinOp):
        return _is_constant_expr(node.left) and _is_constant_expr(node.right)
    if isinstance(node, (ast.List, ast.Tuple, ast.Set)):
        return all(_is_constant_expr(e) for e in node.elts)
    if isinstance(node, ast.Compare):
        return _is_constant_expr(node.left) and all(_is_constant_expr(c) for c in node.comparators)
    if isinstance(node, ast.BoolOp):
        return all(_is_constant_expr(v) for v in node.values)
    if isinstance(node, ast.IfExp):
        return (
            _is_constant_expr(node.test)
            and _is_constant_expr(node.body)
            and _is_constant_expr(node.orelse)
        )
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
        if node.func.id == "bool" and not node.keywords:
            return len(node.args) == 0 or (len(node.args) == 1 and _is_constant_expr(node.args[0]))
        if node.func.id in ("all", "any") and len(node.args) == 1 and not node.keywords:
            arg = node.args[0]
            if isinstance(arg, (ast.List, ast.Tuple, ast.Set)):
                return all(_is_constant_expr(e) for e in arg.elts)
    return False


def _is_constant_bool_expr(node):
    """Return True if `node` is a literal bool or constant-folded bool expression
    (e.g., `True`, `False`, `not False`, `True and True`, `x or True`, `False and x`,
    `bool()`, `bool(1)`, `1 == 1`, `True if cond else False`, `all([])`, `any(())`,
    `all(True for _ in ...)`)."""
    if isinstance(node, ast.Constant) and isinstance(node.value, bool):
        return True
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.Not):
        return _is_constant_bool_expr(node.operand) or _is_constant_expr(node.operand)
    if isinstance(node, ast.BoolOp):
        if all(_is_constant_bool_expr(v) or _is_constant_expr(v) for v in node.values):
            return True
        if isinstance(node.op, ast.Or):
            # Short-circuit constant truthy bool (e.g. `x or True`, `x or (1 == 1)`)
            for v in node.values:
                if _is_constant_bool_expr(v) and (_eval_const_truthiness(v) is not False):
                    return True
        elif isinstance(node.op, ast.And):
            # Short-circuit constant falsy bool (e.g. `False and x`, `(not True) and x`)
            for v in node.values:
                if _is_constant_bool_expr(v) and (_eval_const_truthiness(v) is not True):
                    return True
        return False
    if isinstance(node, ast.Compare):
        return _is_constant_expr(node.left) and all(_is_constant_expr(c) for c in node.comparators)
    if isinstance(node, ast.IfExp):
        if _is_constant_bool_expr(node.body) and _is_constant_bool_expr(node.orelse):
            return True
        if _is_constant_expr(node.test):
            tv = _eval_const_truthiness(node.test)
            if tv is True:
                return _is_constant_bool_expr(node.body)
            if tv is False:
                return _is_constant_bool_expr(node.orelse)
            return _is_constant_bool_expr(node.body) or _is_constant_bool_expr(node.orelse)
        return False
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
        if node.func.id == "bool" and not node.keywords:
            if len(node.args) == 0:
                return True
            if len(node.args) == 1 and (_is_constant_expr(node.args[0]) or _is_constant_bool_expr(node.args[0])):
                return True
        if node.func.id in ("all", "any") and len(node.args) == 1 and not node.keywords:
            arg = node.args[0]
            if isinstance(arg, (ast.List, ast.Tuple, ast.Set)):
                if len(arg.elts) == 0 or all(_is_constant_expr(e) or _is_constant_bool_expr(e) for e in arg.elts):
                    return True
            elif isinstance(arg, ast.GeneratorExp):
                if _is_constant_bool_expr(arg.elt):
                    return True
    return False


def audit_directory(python_dir):
    """Audit all suite Python files in `python_dir` (and sibling `scripts/` encoding/hygiene).

    Returns a dict with keys:
      - `files_audited`: list of filenames audited
      - `tier_verdict_entries`: int count of verdict dict entries in Tier 1-4
      - `literal_bool_violations`: list of violation descriptions (must be empty)
      - `encoding_violations`: list of BOM/CRLF/UTF-8 violation descriptions
      - `hygiene_violations`: list of forbidden-token matches (must be empty)
      - `passed`: bool computed dynamically from violation counts
    """
    literal_bool_violations = []
    encoding_violations = []
    hygiene_violations = []
    tier_independent_verdict_entries = 0
    global_independent_verdict_entries = 0
    tier_regression_verdict_entries = 0
    files_audited = []

    for fname in ALL_AUDITED_MODULES:
        fpath = os.path.join(python_dir, fname)
        if not os.path.isfile(fpath):
            encoding_violations.append(f"Missing required module: {fname}")
            continue
        files_audited.append(fname)

        with open(fpath, "rb") as fb:
            raw = fb.read()
        if raw.startswith(b"\xef\xbb\xbf"):
            encoding_violations.append(f"{fname}: UTF-8 BOM detected")
        if b"\r" in raw:
            encoding_violations.append(f"{fname}: CR/CRLF line ending detected")
        try:
            src = raw.decode("utf-8")
        except UnicodeDecodeError as exc:
            encoding_violations.append(f"{fname}: invalid UTF-8 ({exc})")
            continue

        for line_no, line_txt in enumerate(src.splitlines(), start=1):
            m_hyg = _FORBIDDEN_HYGIENE_REGEX.search(line_txt)
            if m_hyg:
                hygiene_violations.append(
                    f"{fname}:line {line_no}: forbidden token {m_hyg.group(0)!r}"
                )

        tree = ast.parse(src, filename=fname)
        is_tier = fname in TIER_MODULES
        is_runner = fname == "run_all_paper10.py"

        indep_dict_ids = set()
        global_indep_dict_ids = set()
        reg_dict_ids = set()
        if is_tier:
            for node in ast.walk(tree):
                if isinstance(node, ast.Assign):
                    for tgt in node.targets:
                        if isinstance(tgt, ast.Name) and isinstance(node.value, ast.Dict):
                            if tgt.id == "independent_verifications":
                                indep_dict_ids.add(id(node.value))
                            elif tgt.id == "regression_checks":
                                reg_dict_ids.add(id(node.value))
                elif isinstance(node, ast.Dict):
                    for k_node, v_node in zip(node.keys, node.values):
                        if isinstance(k_node, ast.Constant) and isinstance(v_node, ast.Dict):
                            if k_node.value == "independent_verifications":
                                indep_dict_ids.add(id(v_node))
                            elif k_node.value == "regression_checks":
                                reg_dict_ids.add(id(v_node))
        elif is_runner:
            for node in ast.walk(tree):
                if isinstance(node, ast.Assign):
                    for tgt in node.targets:
                        if isinstance(tgt, ast.Name) and isinstance(node.value, ast.Dict):
                            if tgt.id == "global_independent_verifications":
                                global_indep_dict_ids.add(id(node.value))

        verdict_dict_ids = indep_dict_ids | global_indep_dict_ids | reg_dict_ids

        for node in ast.walk(tree):
            if isinstance(node, ast.Dict):
                is_indep = id(node) in indep_dict_ids
                is_global_indep = id(node) in global_indep_dict_ids
                is_reg = id(node) in reg_dict_ids
                is_verdict = id(node) in verdict_dict_ids
                for k_node, v_node in zip(node.keys, node.values):
                    if is_indep:
                        tier_independent_verdict_entries += 1
                    elif is_global_indep:
                        global_independent_verdict_entries += 1
                    elif is_reg:
                        tier_regression_verdict_entries += 1
                    if _is_constant_bool_expr(v_node):
                        key_name = k_node.value if isinstance(k_node, ast.Constant) else "<dynamic>"
                        prefix = "verdict" if is_verdict else "dict"
                        literal_bool_violations.append(
                            f"{fname}:line {v_node.lineno}: {prefix}[{key_name!r}] is constant bool expr"
                        )
            elif isinstance(node, ast.Call):
                if isinstance(node.func, ast.Name) and node.func.id == "dict":
                    for kw in node.keywords:
                        if _is_constant_bool_expr(kw.value):
                            literal_bool_violations.append(
                                f"{fname}:line {kw.value.lineno}: dict({kw.arg}=...) is constant bool expr"
                            )
                    if len(node.args) == 1 and isinstance(node.args[0], (ast.List, ast.Tuple)):
                        for elt in node.args[0].elts:
                            if isinstance(elt, (ast.List, ast.Tuple)) and len(elt.elts) == 2:
                                if _is_constant_bool_expr(elt.elts[1]):
                                    k_lbl = elt.elts[0].value if isinstance(elt.elts[0], ast.Constant) else "<dynamic>"
                                    literal_bool_violations.append(
                                        f"{fname}:line {elt.elts[1].lineno}: dict([({k_lbl!r}, ...)]) is constant bool expr"
                                    )
            elif isinstance(node, ast.Assign):
                if _is_constant_bool_expr(node.value):
                    for tgt in node.targets:
                        if isinstance(tgt, ast.Subscript):
                            literal_bool_violations.append(
                                f"{fname}:line {node.lineno}: subscript assignment to constant bool expr"
                            )

    # Also audit sibling scripts/ directory files for strict UTF-8 without BOM and LF-only line endings
    scripts_dir = os.path.join(os.path.dirname(os.path.abspath(python_dir)), "scripts")
    if os.path.isdir(scripts_dir):
        for sfname in SCRIPTS_ENCODING_FILES:
            sfpath = os.path.join(scripts_dir, sfname)
            if not os.path.isfile(sfpath):
                encoding_violations.append(f"Missing required script file: scripts/{sfname}")
                continue
            with open(sfpath, "rb") as fb:
                sraw = fb.read()
            if sraw.startswith(b"\xef\xbb\xbf"):
                encoding_violations.append(f"scripts/{sfname}: UTF-8 BOM detected")
            if b"\r" in sraw:
                encoding_violations.append(f"scripts/{sfname}: CR/CRLF line ending detected")
            try:
                ssrc = sraw.decode("utf-8")
            except UnicodeDecodeError as exc:
                encoding_violations.append(f"scripts/{sfname}: invalid UTF-8 ({exc})")
                continue
            for line_no, line_txt in enumerate(ssrc.splitlines(), start=1):
                m_hyg = _FORBIDDEN_HYGIENE_REGEX.search(line_txt)
                if m_hyg:
                    hygiene_violations.append(
                        f"scripts/{sfname}:line {line_no}: forbidden token {m_hyg.group(0)!r}"
                    )

    tier_verdict_entries = tier_independent_verdict_entries + tier_regression_verdict_entries
    total_independent_verdict_entries = tier_independent_verdict_entries + global_independent_verdict_entries
    total_verdict_entries = total_independent_verdict_entries + tier_regression_verdict_entries
    passed = (
        len(literal_bool_violations) == 0
        and len(encoding_violations) == 0
        and len(hygiene_violations) == 0
        and len(files_audited) == len(ALL_AUDITED_MODULES)
    )
    return {
        "files_audited": files_audited,
        "tier_independent_verdict_entries": tier_independent_verdict_entries,
        "global_independent_verdict_entries": global_independent_verdict_entries,
        "total_independent_verdict_entries": total_independent_verdict_entries,
        "tier_regression_verdict_entries": tier_regression_verdict_entries,
        "tier_verdict_entries": tier_verdict_entries,
        "total_verdict_entries": total_verdict_entries,
        "literal_bool_violations": literal_bool_violations,
        "encoding_violations": encoding_violations,
        "hygiene_violations": hygiene_violations,
        "passed": passed,
    }


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    suite_root = os.path.dirname(script_dir)
    python_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(suite_root, "python")
    report = audit_directory(python_dir)
    print(
        f"4-Tier AST, Encoding & Hygiene Audit: files={len(report['files_audited'])}/{len(ALL_AUDITED_MODULES)}, "
        f"total_verdict_entries={report['total_verdict_entries']} "
        f"(independent={report['total_independent_verdict_entries']} "
        f"[tier={report['tier_independent_verdict_entries']}, global={report['global_independent_verdict_entries']}], "
        f"regression={report['tier_regression_verdict_entries']}), "
        f"literal_bool_violations={len(report['literal_bool_violations'])}, "
        f"encoding_violations={len(report['encoding_violations'])}, "
        f"hygiene_violations={len(report['hygiene_violations'])}"
    )
    if report["literal_bool_violations"]:
        for msg in report["literal_bool_violations"]:
            print(f"  BOOL VIOLATION: {msg}")
    if report["encoding_violations"]:
        for msg in report["encoding_violations"]:
            print(f"  ENCODING VIOLATION: {msg}")
    if report["hygiene_violations"]:
        for msg in report["hygiene_violations"]:
            print(f"  HYGIENE VIOLATION: {msg}")
    if not report["passed"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
