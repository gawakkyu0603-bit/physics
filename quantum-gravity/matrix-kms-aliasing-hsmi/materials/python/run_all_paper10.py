#!/usr/bin/env python3
"""
Production Master Runner (`run_all_paper10.py`):
Executes the 4-tier deterministic single-threaded matrix-KMS/HSMI numerical
verification suite under `/usr/bin/python3 -W error` with:
  OMP_NUM_THREADS=1, OPENBLAS_NUM_THREADS=1, MKL_NUM_THREADS=1, NUMEXPR_NUM_THREADS=1,
  PYTHONHASHSEED=0.

Modules orchestrated:
  - tier1_1mqm_gauge.py       (Thm 2 BMFA + Thm 4 Gauge/Parastatistics + 1D Resolvent)
  - tier2_marinari_parisi.py  (Thm 4 SUSY Marinari-Parisi Level-2 & SOS SK Comb)
  - tier3_bfss_bmn.py         (Thm 2 & Thm 4 Massless 16F BFSS / Mass-Deformed / Full BMN)
  - tier4_hsmi_pincer_2pi.py  (Thm 1, Thm 2 Obs-III, Thm 3 Obs-II/IV, Thm 5 Nested Patching)

Runs the integrated AST & encoding auditor (`scripts/audit_python_ast.py`) verifying
ZERO literal `True`/`False` constants in any dict/subscript assignment across all modules,
validates every Tier 1-4 verdict (`assert v is True`), writes a strictly deterministic
zero-timestamp pure-LF UTF-8 RFC-8259 JSON artifact (`paper10_results.json`), and
verifies both canonical SHA-256 and raw-byte disk round-trip identity.
"""

import argparse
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
PAPER10_ROOT = os.path.dirname(SCRIPT_DIR)
SCRIPTS_DIR = os.path.join(PAPER10_ROOT, "scripts")

for _p in (SCRIPT_DIR, SCRIPTS_DIR):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import audit_python_ast as ast_auditor
import kms_common as kc
import tier1_1mqm_gauge as tier1
import tier2_marinari_parisi as tier2
import tier3_bfss_bmn as tier3
import tier4_hsmi_pincer_2pi as tier4


def run_all(out_path):
    audit_report = ast_auditor.audit_directory(SCRIPT_DIR)
    if not audit_report["passed"]:
        raise RuntimeError(f"AST/encoding audit FAILED: {audit_report}")

    t_total_0 = time.perf_counter()
    tier_runtimes = {}

    t0 = time.perf_counter()
    r1 = tier1.run()
    tier_runtimes["tier1"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    r2 = tier2.run()
    tier_runtimes["tier2"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    r3 = tier3.run()
    tier_runtimes["tier3"] = time.perf_counter() - t0

    t0 = time.perf_counter()
    r4 = tier4.run()
    tier_runtimes["tier4"] = time.perf_counter() - t0

    total_rt = time.perf_counter() - t_total_0

    independent_verifications = {}
    regression_checks = {}
    all_verdicts = {}
    for name, res in [
        ("tier1", r1),
        ("tier2", r2),
        ("tier3", r3),
        ("tier4", r4),
    ]:
        for k, v in res["verdict"]["independent_verifications"].items():
            if v is not True:
                raise AssertionError(f"Independent verification FAILED: {name}.{k} = {v!r}")
            independent_verifications[f"{name}.{k}"] = v
            all_verdicts[f"{name}.{k}"] = v
        for k, v in res["verdict"]["regression_checks"].items():
            if v is not True:
                raise AssertionError(f"Regression check FAILED: {name}.{k} = {v!r}")
            regression_checks[f"{name}.{k}"] = v
            all_verdicts[f"{name}.{k}"] = v

    if audit_report["tier_independent_verdict_entries"] != len(independent_verifications):
        raise AssertionError(
            f"AST tier independent count {audit_report['tier_independent_verdict_entries']} != "
            f"runtime count {len(independent_verifications)}"
        )
    if audit_report["tier_regression_verdict_entries"] != len(regression_checks):
        raise AssertionError(
            f"AST regression count {audit_report['tier_regression_verdict_entries']} != "
            f"runtime count {len(regression_checks)}"
        )
    if audit_report["tier_verdict_entries"] != len(all_verdicts):
        raise AssertionError(
            f"AST tier verdict count {audit_report['tier_verdict_entries']} != "
            f"runtime tier verdict count {len(all_verdicts)}"
        )

    tiers_payload = {
        "tier1_1mqm_gauge": r1,
        "tier2_marinari_parisi": r2,
        "tier3_bfss_bmn": r3,
        "tier4_hsmi_pincer_2pi": r4,
    }

    # Exact 60-digit Decimal + global [0, infinity) self-audit AND coefficient-only exact rational
    # Bernstein + degree-48 Taylor self-audit across all 90 continuous SOS certificates
    sos_audit = kc.audit_all_sos_certificates_decimal(tiers_payload)
    if not sos_audit["passed"]:
        raise AssertionError(f"Continuous SOS 60-digit Decimal self-audit FAILED: {sos_audit}")

    t_bern_0 = time.perf_counter()
    sos_bernstein_audit = kc.audit_all_sos_coefficients_bernstein_rational(tiers_payload)
    bernstein_rt = time.perf_counter() - t_bern_0
    if not sos_bernstein_audit["passed"]:
        raise AssertionError(f"Continuous SOS Bernstein rational self-audit FAILED: {sos_bernstein_audit}")

    global_independent_verifications = {
        "global.sos_90_certs_coefficient_only_bernstein_rational_audit": (
            sos_bernstein_audit["passed"]
            and sos_bernstein_audit["total_certificates_audited"] == 90
            and len(sos_bernstein_audit["origin_fails"]) == 0
            and len(sos_bernstein_audit["bernstein_fails"]) == 0
            and len(sos_bernstein_audit["tail_fails"]) == 0
            and len(sos_bernstein_audit["obj_binary64_fails"]) == 0
            and len(sos_bernstein_audit["obj_decimal_str_fails"]) == 0
            and sos_bernstein_audit["min_certified_global_margin"] > 0.0
            and sos_audit["passed"]
            and sos_audit["total_certificates_audited"] == 90
            and len(sos_audit["obj_mismatch_fails"]) == 0
        ),
    }
    for k, v in global_independent_verifications.items():
        if v is not True:
            raise AssertionError(f"Global independent verification FAILED: {k} = {v!r}")
        independent_verifications[k] = v
        all_verdicts[k] = v

    if audit_report["global_independent_verdict_entries"] != len(global_independent_verifications):
        raise AssertionError(
            f"AST global independent count {audit_report['global_independent_verdict_entries']} != "
            f"runtime count {len(global_independent_verifications)}"
        )
    if audit_report["total_independent_verdict_entries"] != len(independent_verifications):
        raise AssertionError(
            f"AST total independent count {audit_report['total_independent_verdict_entries']} != "
            f"runtime count {len(independent_verifications)}"
        )
    if audit_report["total_verdict_entries"] != len(all_verdicts):
        raise AssertionError(
            f"AST total verdict count {audit_report['total_verdict_entries']} != "
            f"runtime count {len(all_verdicts)}"
        )

    payload = {
        "meta": {
            "suite": "paper10_matrix_kms_hsmi_bridge",
            "python_version": platform.python_version(),
            "omp_num_threads": os.environ["OMP_NUM_THREADS"],
            "openblas_num_threads": os.environ["OPENBLAS_NUM_THREADS"],
            "mkl_num_threads": os.environ["MKL_NUM_THREADS"],
            "numexpr_num_threads": os.environ["NUMEXPR_NUM_THREADS"],
            "independent_verification_count": len(independent_verifications),
            "regression_check_count": len(regression_checks),
            "verdict_count": len(all_verdicts),
            "ast_files_audited": len(audit_report["files_audited"]),
            "ast_literal_bool_violations": len(audit_report["literal_bool_violations"]),
            "encoding_violations": len(audit_report["encoding_violations"]),
            "hygiene_violations": len(audit_report["hygiene_violations"]),
            "sos_decimal_audit": {
                "decimal_precision_digits": 60,
                "total_certificates": sos_audit["total_certificates_audited"],
                "origin_fails": len(sos_audit["origin_fails"]),
                "tail_fails": len(sos_audit["tail_fails"]),
                "neg_gram_fails": len(sos_audit["neg_gram_fails"]),
                "neg_margin_fails": len(sos_audit["neg_margin_fails"]),
                "obj_mismatch_fails": len(sos_audit["obj_mismatch_fails"]),
                "passed": sos_audit["passed"],
            },
            "sos_bernstein_rational_audit": {
                "total_certificates": sos_bernstein_audit["total_certificates_audited"],
                "taylor_degree": sos_bernstein_audit["taylor_degree"],
                "max_bisection_depth_limit": sos_bernstein_audit["max_bisection_depth_limit"],
                "total_bernstein_subintervals": sos_bernstein_audit["total_bernstein_subintervals"],
                "max_bisection_depth_used": sos_bernstein_audit["max_bisection_depth_used"],
                "min_certified_global_margin": sos_bernstein_audit["min_certified_global_margin"],
                "min_certified_origin_margin": sos_bernstein_audit["min_certified_origin_margin"],
                "min_certified_tail_margin": sos_bernstein_audit["min_certified_tail_margin"],
                "max_taylor_remainder": sos_bernstein_audit["max_taylor_remainder"],
                "origin_fails": len(sos_bernstein_audit["origin_fails"]),
                "bernstein_fails": len(sos_bernstein_audit["bernstein_fails"]),
                "tail_fails": len(sos_bernstein_audit["tail_fails"]),
                "obj_binary64_fails": len(sos_bernstein_audit["obj_binary64_fails"]),
                "obj_decimal_str_fails": len(sos_bernstein_audit["obj_decimal_str_fails"]),
                "passed": sos_bernstein_audit["passed"],
            },
        },
        "tier1_1mqm_gauge": r1,
        "tier2_marinari_parisi": r2,
        "tier3_bfss_bmn": r3,
        "tier4_hsmi_pincer_2pi": r4,
        "independent_verifications": independent_verifications,
        "regression_checks": regression_checks,
        "all_verdicts": all_verdicts,
        "all_passed": all(all_verdicts.values()),
    }

    tiers_only_count = kc.count_numeric_leaves(tiers_payload)
    all_leaves_count = kc.count_numeric_leaves(payload)
    payload["meta"]["numeric_field_counts"] = {
        "tiers_1_to_4_numeric_leaves": tiers_only_count,
        "all_numeric_leaves": all_leaves_count,
    }

    digest = kc.canonical_sha256(payload)
    payload["meta"]["canonical_sha256"] = digest

    # Strict RFC-8259 JSON (allow_nan=False), deterministic zero-timestamp pure-LF UTF-8
    text = json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    out_dir = os.path.dirname(os.path.abspath(out_path))
    os.makedirs(out_dir, exist_ok=True)
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)

    with open(out_path, "rb") as fb:
        raw_bytes = fb.read()
    raw_sha256 = hashlib.sha256(raw_bytes).hexdigest()

    reloaded = json.loads(raw_bytes.decode("utf-8"))
    roundtrip_digest = kc.canonical_sha256(reloaded)
    if roundtrip_digest != digest:
        raise AssertionError(
            f"Disk round-trip canonical SHA-256 mismatch: memory={digest}, disk={roundtrip_digest}"
        )

    # Re-run BOTH exact 60-digit Decimal AND coefficient-only exact rational Bernstein SOS audits
    # on disk-reloaded JSON to certify exported floats verbatim
    sos_disk_audit = kc.audit_all_sos_certificates_decimal(reloaded)
    if not sos_disk_audit["passed"]:
        raise AssertionError(f"Disk-reloaded SOS 60-digit Decimal audit FAILED: {sos_disk_audit}")
    sos_disk_bernstein = kc.audit_all_sos_coefficients_bernstein_rational(reloaded)
    if not sos_disk_bernstein["passed"]:
        raise AssertionError(f"Disk-reloaded SOS Bernstein rational audit FAILED: {sos_disk_bernstein}")

    print(
        f"4-Tier Verification Suite PASSED ({len(all_verdicts)}/{len(all_verdicts)} verdicts TRUE: "
        f"{len(independent_verifications)} independent + {len(regression_checks)} regression; "
        f"{len(audit_report['literal_bool_violations'])} literal-bool AST violations; "
        f"{len(audit_report['encoding_violations'])} encoding violations; "
        f"{len(audit_report['hygiene_violations'])} hygiene violations)"
    )
    print(
        f"Continuous SOS Exact 60-Digit Decimal Audit (disk-reloaded): "
        f"{sos_disk_audit['total_certificates_audited']}/90 certificates PASSED "
        f"(origin_fails={len(sos_disk_audit['origin_fails'])}, "
        f"tail_fails={len(sos_disk_audit['tail_fails'])}, "
        f"neg_gram_fails={len(sos_disk_audit['neg_gram_fails'])}, "
        f"neg_margin_fails={len(sos_disk_audit['neg_margin_fails'])}, "
        f"obj_mismatch_fails={len(sos_disk_audit['obj_mismatch_fails'])})"
    )
    print(
        f"Continuous SOS Coefficient-Only Exact Rational Bernstein Audit (disk-reloaded, {bernstein_rt:.2f}s): "
        f"{sos_disk_bernstein['total_certificates_audited']}/90 certificates PASSED "
        f"(deg={sos_disk_bernstein['taylor_degree']}, subintervals={sos_disk_bernstein['total_bernstein_subintervals']}, "
        f"max_depth={sos_disk_bernstein['max_bisection_depth_used']}/{sos_disk_bernstein['max_bisection_depth_limit']}, "
        f"min_margin={sos_disk_bernstein['min_certified_global_margin']:.4e}, "
        f"obj_bin64_fails={len(sos_disk_bernstein['obj_binary64_fails'])}, "
        f"obj_decstr_fails={len(sos_disk_bernstein['obj_decimal_str_fails'])})"
    )
    print(f"Numeric leaves: tiers1..4={tiers_only_count}, all_payload={all_leaves_count}")
    print(
        "Tier runtimes (s, not stored in deterministic JSON): "
        f"tier1={tier_runtimes['tier1']:.2f}, "
        f"tier2={tier_runtimes['tier2']:.2f}, "
        f"tier3={tier_runtimes['tier3']:.2f}, "
        f"tier4={tier_runtimes['tier4']:.2f}, "
        f"total={total_rt:.2f}"
    )
    print(f"Canonical SHA-256 (round-trip verified): {digest}")
    print(f"Raw-file  SHA-256 (zero-timestamp JSON): {raw_sha256}")
    print(f"Output written to: {out_path}")
    return payload


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run deterministic 4-tier matrix-KMS/HSMI verification suite.")
    parser.add_argument(
        "--out",
        default=os.path.join(SCRIPT_DIR, "paper10_results.json"),
        help="Output JSON path.",
    )
    args = parser.parse_args()
    run_all(args.out)
