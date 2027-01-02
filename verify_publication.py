#!/usr/bin/env python3
"""Standalone publication-format, recursive allowlist, and traceability verifier.

Runs with zero private imports so external reviewers and CI can verify:
  1. Explicit `publication_inventory.json` completeness (substantive cases, abstention cases,
     expected figures, and strict root/case file allowlists — failing on deleted or stray files).
  2. Recursive JSON allowlist hygiene (no `patient_id`, `private_prompt`, NaN/Inf, host/workspace
     paths, or private imports across JSON, Markdown, Python, notebooks, PDFs, and PNGs).
  3. Cross-artifact traceability: SHA-256 input bindings, AST function bindings, claim-ID parity
     with `claims_metadata.json`, bounded tolerances, CI ordering/domain/estimand checks,
     exact paired-trial row invariants + mean/median/win-count/array recovery, notebook execution
     & stream consistency, and README anchor bindings.
  4. `--with-data`: verifies every raw file's SHA-256 checksum, runs `reproduce_audit.py`,
     `analysis.ipynb`, `explore.ipynb`, and `make_figures.py` in an isolated temporary copy,
     compares regenerated outputs against immutable published references, and leaves the
     original checkout unchanged.

Usage:
    uv run --frozen python verify_publication.py
    uv run --frozen python verify_publication.py --case case_04 --with-data
"""
from __future__ import annotations

import argparse
import ast
import concurrent.futures
import hashlib
import json
import math
import os
import platform
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import threading
import zlib
from pathlib import Path
from typing import Any


_INODE_SHA_CACHE: dict[tuple[int, int, int, int], str] = {}
_INODE_SHA_LOCK = threading.Lock()


def _sha256_file_dedup(fp: Path) -> str:
    st = fp.stat()
    key = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns)
    with _INODE_SHA_LOCK:
        cached = _INODE_SHA_CACHE.get(key)
    if cached is not None:
        return cached
    h = hashlib.sha256()
    with fp.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    digest = h.hexdigest()
    with _INODE_SHA_LOCK:
        _INODE_SHA_CACHE[key] = digest
    return digest


def _is_reference_env() -> bool:
    return platform.system() == "Darwin" and platform.machine() == "arm64" and sys.version_info[:2] == (3, 11)

REPO_ROOT = Path(__file__).resolve().parent

PUBLIC_EVIDENCE_SCHEMA_VERSION = "public_evidence_v1"
PUBLIC_INTERMEDIATES_SCHEMA_VERSION = "public_intermediates_v1"
PUBLIC_INVENTORY_SCHEMA_VERSION = "public_inventory_v1"
PUBLIC_ABSTENTION_SCHEMA_VERSION = "public_abstention_v1"

ALLOWED_ABSTENTION_JSON_KEYS: frozenset[str] = frozenset(
    {
        "schema_version",
        "case_id",
        "study",
        "verdict",
        "abstention_reason_code",
        "summary",
        "staged_artifacts_checked",
        "missing_evidence",
        "reopening_criteria",
    }
)

MAX_ALLOWED_LOCKED_TOL = 1e-5
MAX_ALLOWED_CROSS_TOL = 1e-3

ALLOWED_ROOT_FILENAMES = {
    "README.md", "METHODOLOGY.md", "PREREGISTRATION.md", "REVISION_HISTORY.md",
    "CONSISTENCY.md", "consistency_audit.json",
    "LICENSE", ".gitignore", ".python-version", "pyproject.toml", "uv.lock",
    "download_data.py", "data_manifest.json", "publication_inventory.json",
    "verify_publication.py",
}
ALLOWED_CASE_FILENAMES = {
    "README.md", "reproduce_audit.py", "make_figures.py", "audit_metrics.json",
    "evidence.json", "intermediate_results.json", "claims_metadata.json",
    "explore.ipynb", "analysis.ipynb",
}
ALLOWED_ABSTENTION_FILENAMES = {"README.md", "abstention.json"}
ALLOWED_TRIAL_ROW_KEYS = {
    "split_index", "trial_index", "model_seed", "train_n", "train_events", "test_n", "test_events",
    "baseline_score", "comparator_score", "paired_diff",
    "rsf_all147_c", "rsf_oob_topk_c", "rsf_test_informed_topk_c", "paired_diff_test_minus_oob",
    "ridge_cox_c", "ridge_penalizer_used", "ridge_l1_ratio_used", "ridge_fit_status",
    "ridge_fallback_used", "ridge_convergence_failures", "ridge_warning_count",
    "l1_cox_c", "l1_penalizer_used", "l1_l1_ratio_used", "l1_fit_status",
    "l1_fallback_used", "l1_convergence_failures", "l1_warning_count",
}
ALLOWED_SENSITIVITY_CHECK_KEYS = {
    "check_id", "label", "assumption_changed", "baseline_value", "perturbed_value",
    "delta", "baseline_metric_key", "perturbed_metric_key", "p_value_metric_key",
    "n_evaluated", "p_value", "direction_preserved", "note",
}
ALLOWED_STUDY_KEYS = {"title", "citation", "doi", "pmcid", "journal", "pub_year"}
ALLOWED_ABSTENTION_JSON_KEYS = {
    "schema_version", "case_id", "study", "verdict", "abstention_reason_code",
    "summary", "staged_artifacts_checked", "missing_evidence", "reopening_criteria",
}
ALLOWED_NOTEBOOK_CELL_KEYS_MARKDOWN = {"cell_type", "metadata", "source", "id"}
ALLOWED_NOTEBOOK_CELL_KEYS_CODE = {"cell_type", "metadata", "source", "id", "execution_count", "outputs"}
ALLOWED_MODEL_SETTINGS_SECTIONS = {
    "diagnostic_fixed_panel_rf": {"estimator", "n_estimators", "random_state", "exclude_batch1", "feature_count"},
    "prognostic_matched_fastrsf": {
        "estimator", "n_estimators", "min_split", "min_leaf", "top_k_selected",
        "permutation_importance_iters", "real_split_generator", "per_split_model_seeds",
        "gaussian_null_generator", "per_trial_model_seeds",
    },
    "prognostic_penalized_cox_alternatives": {
        "estimator", "ridge_primary_penalizer", "ridge_primary_l1_ratio",
        "l1_primary_penalizer", "l1_primary_l1_ratio", "fallback_schedule",
    },
    "bootstrap_provenance": {"diag_external_cohort2", "prog_saved_binary_auroc", "author_run_ipynb_displayed_ext2_ci"},
}
ALLOWED_MODEL_SETTINGS_SCALAR_KEYS = {
    "seed", "n_splits", "n_trials", "n_permutations", "n_bootstrap", "cv_folds",
    "estimator", "random_state", "model_seeds", "alpha", "regularization", "metric_scale", "notes",
}
ALLOWED_BOOTSTRAP_ENTRY_KEYS = {
    "estimand", "seed", "n_boot", "n_boot_requested", "accepted_draws", "resampling_unit", "quantile_convention",
    "estimator", "point_estimate", "ci_90", "ci_95", "displayed_ci", "source_cell",
    "code_quantile_convention", "note",
}
ALLOWED_COHORT_RECORD_KEYS = {
    "description", "eligible_n", "evaluated_n", "events", "non_events", "batch_breakdown",
    "excluded_batch1_ngc_n", "stage_ia_gc_n", "excluded_missing_biomarker_n", "mcnemar_2x2",
    "train_n", "train_events", "train_non_events", "test_n", "test_events", "test_non_events",
    "cutoff_2p1_confusion", "n_repeated_evaluations", "per_split_train_n", "per_split_train_events",
    "per_split_train_non_events", "per_split_test_n", "per_split_test_events", "per_split_test_non_events",
    "per_trial_train_n", "per_trial_train_events", "per_trial_train_non_events",
    "per_trial_test_n", "per_trial_test_events", "per_trial_test_non_events", "note",
}
COX_ROW_KEYS = {
    "ridge_cox_c", "ridge_penalizer_used", "ridge_l1_ratio_used", "ridge_fit_status",
    "ridge_fallback_used", "ridge_convergence_failures", "ridge_warning_count",
    "l1_cox_c", "l1_penalizer_used", "l1_l1_ratio_used", "l1_fit_status",
    "l1_fallback_used", "l1_convergence_failures", "l1_warning_count",
}
ALLOWED_COX_FIT_STATUSES = {
    "primary_ok", "primary_with_warnings", "fallback_ok", "fallback_with_warnings", "constant_prediction_failed",
}
ALLOWED_SELECTION_TABLE_ROW_KEYS = {
    "metabolite", "in_author_28pm", "oob_topk_count", "oob_topk_frequency",
    "test_informed_topk_count", "test_informed_topk_frequency",
}
ALLOWED_CONVERGENCE_KEYS = {
    "ridge_requested_penalizer", "ridge_requested_l1_ratio", "ridge_penalties_used",
    "ridge_valid_fits", "ridge_failed_fits", "ridge_fallbacks_triggered",
    "ridge_constant_prediction_fallbacks", "ridge_convergence_failures", "ridge_warning_count",
    "l1_requested_penalizer", "l1_requested_l1_ratio", "l1_penalties_used",
    "l1_valid_fits", "l1_failed_fits", "l1_fallbacks_triggered",
    "l1_constant_prediction_fallbacks", "l1_convergence_failures", "l1_warning_count",
}
ALLOWED_CLAIMS_META_KEYS = {
    "claim_id", "claim_role", "parent_claim_id", "paper_location", "exact_claim", "analysis_type",
    "dataset", "eligible_n", "events", "endpoint", "estimator", "reference_group",
    "executed_metric_key", "uncertainty", "limitation", "verdict", "rationale",
}
FORBIDDEN_KEY_NAMES = {
    "patient_id", "subject_id", "sample_id", "participant_id",
    "system_prompt", "raw_log", "api_key", "secret", "password", "token",
}
UNIT_INTERVAL_METRICS = {"auroc", "auc", "c_index", "sensitivity", "specificity", "accuracy", "p_value"}
RAW_DATA_EXTENSIONS = {
    ".csv", ".tsv", ".xpt", ".gz", ".bz2", ".xz", ".zip", ".tar",
    ".rds", ".rdata", ".xlsx", ".xls", ".parquet", ".feather", ".h5", ".hdf5", ".bam", ".fastq",
}
HOST_PATH_RE = re.compile(
    r"(?:/private/tmp/|(?<![A-Za-z0-9_])/tmp/|/var/folders/|(?<![A-Za-z0-9_])/Users/[A-Za-z0-9._-]+|(?<![A-Za-z0-9_])/home/[A-Za-z0-9._-]+)"
)
INTERNAL_PATH_RE = re.compile(
    r'(?:\bfile:///|\bC:\\\\Users\\\\|\bdeliverables/|\bbenchmarks/|\bdata_raw/|/\s*["\'](?:benchmarks|data_raw|deliverables)["\']|\bm3_poore_(?:batch2_)?pack\b|\bpoore_tcga_pack\b)'
)
TCGA_BARCODE_RE = re.compile(r"\bTCGA-[A-Z0-9]{2}-[A-Z0-9]{4}(?:-[0-9]{2}[A-Z])?\b")
PRIVATE_HARNESS_RE = re.compile(
    r"(?:\bGOOGLE_APPLICATION_CREDENTIALS\b|gs://[A-Za-z0-9_.-]+)"
)


def _is_finite_num(v: Any) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(float(v))


def _scan_json_recursive(obj: Any, path: str) -> list[str]:
    errs: list[str] = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            ks = str(k)
            if ks.lower() in FORBIDDEN_KEY_NAMES:
                errs.append(f"[forbidden_key] {path}.{ks}")
            errs.extend(_scan_json_recursive(v, f"{path}.{ks}"))
    elif isinstance(obj, list):
        for i, item in enumerate(obj):
            errs.extend(_scan_json_recursive(item, f"{path}[{i}]"))
    elif isinstance(obj, float) and not math.isfinite(obj):
        errs.append(f"[non_finite_float] {path}={obj!r}")
    elif isinstance(obj, str) and (HOST_PATH_RE.search(obj) or INTERNAL_PATH_RE.search(obj)):
        errs.append(f"[path_leak] {path}")
    elif isinstance(obj, str) and TCGA_BARCODE_RE.search(obj):
        errs.append(f"[tcga_barcode_leak] {path}")
    return errs


def _extract_funcs(py_path: Path) -> set[str]:
    tree = ast.parse(py_path.read_text(encoding="utf-8"))
    return {n.name for n in tree.body if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}


def _png_dims(path: Path) -> tuple[int, int]:
    data = path.read_bytes()
    if len(data) < 33 or data[:8] != b"\x89PNG\r\n\x1a\n":
        return (0, 0)
    pos = 8
    while pos + 12 <= len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        cdata = data[pos + 8 : pos + 8 + length]
        pos += 12 + length
        if ctype == b"IHDR" and len(cdata) >= 8:
            w, h = struct.unpack(">II", cdata[:8])
            return (int(w), int(h))
    return (0, 0)


def _stored_exact_close(a: Any, b: Any) -> bool:
    if not (_is_finite_num(a) and _is_finite_num(b)):
        return False
    return math.isclose(float(a), float(b), rel_tol=1e-12, abs_tol=1e-15)


def _check_pdf(path: Path, rel: str) -> list[str]:
    errs: list[str] = []
    raw = path.read_bytes()
    if not raw.startswith(b"%PDF-"):
        return [f"[invalid_pdf] {rel}"]
    if b"/EmbeddedFiles" in raw or b"/EmbeddedFile" in raw or b"/FileAttachment" in raw or b"/AF " in raw:
        errs.append(f"[pdf_embedded_attachment] {rel}")
    try:
        from pypdf import PdfReader
    except Exception as exc:
        return [f"[pdf_parser_unavailable] {rel}: pypdf is required ({exc})"]
    try:
        r = PdfReader(str(path))
        root = r.trailer.get("/Root")
        if root is not None:
            ro = root.get_object()
            names = ro.get("/Names")
            if names is not None and "/EmbeddedFiles" in names.get_object():
                errs.append(f"[pdf_embedded_attachment] {rel}")
            if "/AF" in ro:
                errs.append(f"[pdf_embedded_attachment] {rel}")
        meta = " ".join(f"{k}={v}" for k, v in (r.metadata or {}).items() if v is not None)
        annot_parts: list[str] = []
        for p in r.pages:
            for ann in p.get("/Annots") or []:
                obj = ann.get_object()
                if str(obj.get("/Subtype") or "") == "/FileAttachment" or "/FS" in obj or "/EF" in obj:
                    errs.append(f"[pdf_file_attachment_annotation] {rel}: prohibited page-level /FileAttachment or /FS")
                for ak in ("/Contents", "/T", "/TU"):
                    if ak in obj and obj[ak] is not None:
                        annot_parts.append(str(obj[ak]))
                a = obj.get("/A")
                if a:
                    a_obj = a.get_object() if hasattr(a, "get_object") else a
                    if "/URI" in a_obj:
                        uri = str(a_obj["/URI"])
                        annot_parts.append(uri)
                        if uri.lower().startswith("file://"):
                            errs.append(f"[pdf_local_uri_leak] {rel}: {uri}")
        txt = "\n".join([meta, *[p.extract_text() or "" for p in r.pages], *annot_parts])
    except Exception as exc:
        return [f"[pdf_parse_failed] {rel}: {exc}"]
    if HOST_PATH_RE.search(txt) or INTERNAL_PATH_RE.search(txt) or PRIVATE_HARNESS_RE.search(txt):
        errs.append(f"[pdf_leak] {rel}: leaked path or private token in PDF text/metadata/links")
    return errs


def _check_png(path: Path, rel: str) -> list[str]:
    data = path.read_bytes()
    if len(data) < 33 or data[:8] != b"\x89PNG\r\n\x1a\n":
        return [f"[invalid_png] {rel}"]
    pos = 8
    w = h = 0
    errs: list[str] = []
    while pos + 12 <= len(data):
        length = struct.unpack(">I", data[pos : pos + 4])[0]
        ctype = data[pos + 4 : pos + 8]
        cdata = data[pos + 8 : pos + 8 + length]
        pos += 12 + length
        if ctype == b"IHDR" and len(cdata) >= 8:
            w, h = struct.unpack(">II", cdata[:8])
        elif ctype in (b"tEXt", b"iTXt", b"zTXt"):
            try:
                txt = zlib.decompress(cdata.split(b"\x00", 1)[1][1:]).decode("utf-8", errors="ignore") if (ctype == b"zTXt" and b"\x00" in cdata) else cdata.decode("utf-8", errors="ignore")
            except Exception:
                txt = ""
            if HOST_PATH_RE.search(txt) or INTERNAL_PATH_RE.search(txt):
                errs.append(f"[png_metadata_leak] {rel}")
    if w <= 0 or h <= 0:
        errs.append(f"[invalid_png_dims] {rel}")
    return errs


def _check_repo_hygiene(repo_root: Path, inventory: dict[str, Any]) -> list[str]:
    errors: list[str] = []
    substantive = inventory.get("expected_substantive_cases") or {}
    abstentions = inventory.get("expected_abstention_cases") or {}
    allowed_case_dirs = {v["export_slug"] for v in substantive.values()} | set(abstentions.keys())

    for path in sorted(repo_root.rglob("*")):
        rel_parts = path.relative_to(repo_root).parts
        if not rel_parts or rel_parts[0] in {".git", ".venv", "data", "__pycache__"} or "__pycache__" in rel_parts:
            continue
        if not path.is_file():
            continue
        rel = path.relative_to(repo_root).as_posix()
        suffix = path.suffix.lower()
        if suffix in RAW_DATA_EXTENSIONS or path.name.lower().endswith(".bioc.json"):
            errors.append(f"[raw_data_file] {rel}: raw data files must not be tracked")
            continue
        if len(rel_parts) == 1:
            if path.name not in ALLOWED_ROOT_FILENAMES:
                errors.append(f"[disallowed_root_file] {rel}: not in root allowlist")
        elif rel_parts[0] == ".github":
            if rel != ".github/workflows/verify-publication.yml":
                errors.append(f"[disallowed_workflow_file] {rel}")
        elif rel_parts[0] in allowed_case_dirs:
            is_abst = rel_parts[0] in abstentions and rel_parts[0] not in {v["export_slug"] for v in substantive.values()}
            if len(rel_parts) == 2:
                if is_abst:
                    if path.name not in ALLOWED_ABSTENTION_FILENAMES:
                        errors.append(f"[disallowed_abstention_file] {rel}")
                elif not (path.name in ALLOWED_CASE_FILENAMES or path.name.endswith("_brief.pdf")):
                    errors.append(f"[disallowed_case_file] {rel}")
            elif len(rel_parts) == 3 and rel_parts[1] == "figures" and not is_abst:
                if not (path.name == "manifest.json" or suffix == ".png"):
                    errors.append(f"[disallowed_figure_file] {rel}")
            else:
                errors.append(f"[disallowed_nested_file] {rel}")
        else:
            errors.append(f"[disallowed_directory] {rel}: unexpected top-level directory {rel_parts[0]!r}")

        if suffix == ".pdf":
            errors.extend(_check_pdf(path, rel))
            continue
        if suffix == ".png":
            errors.extend(_check_png(path, rel))
            continue
        if suffix in {".jpg", ".jpeg", ".webp"}:
            continue

        text = path.read_text(encoding="utf-8", errors="replace")
        if rel != "verify_publication.py":
            if HOST_PATH_RE.search(text):
                errors.append(f"[host_path_leak] {rel}: contains host/tmp path")
            if INTERNAL_PATH_RE.search(text):
                errors.append(f"[internal_path_leak] {rel}: contains private workspace path")
            if PRIVATE_HARNESS_RE.search(text):
                errors.append(f"[private_harness_leak] {rel}: contains private harness reference")
            if TCGA_BARCODE_RE.search(text):
                errors.append(f"[tcga_barcode_leak] {rel}: contains patient/sample-level TCGA barcode")
        if suffix == ".ipynb":
            nb = json.loads(text)
            bad_meta = sorted(set((nb.get("metadata") or {}).keys()) - {"kernelspec", "language_info"})
            if bad_meta:
                errors.append(f"[notebook_metadata_leak] {rel}: {bad_meta}")
            for idx, cell in enumerate(nb.get("cells") or []):
                ctype = str(cell.get("cell_type") or "")
                allowed_ck = ALLOWED_NOTEBOOK_CELL_KEYS_CODE if ctype == "code" else ALLOWED_NOTEBOOK_CELL_KEYS_MARKDOWN
                bad_ck = sorted(set(cell.keys()) - allowed_ck)
                if bad_ck:
                    errors.append(f"[notebook_disallowed_cell_keys] {rel}: cell {idx} {bad_ck}")
                if cell.get("metadata"):
                    errors.append(f"[notebook_cell_metadata_leak] {rel}: cell {idx}")
                for out in cell.get("outputs") or []:
                    otype = out.get("output_type")
                    if otype == "error":
                        errors.append(f"[notebook_error] {rel}: cell {idx} {out.get('ename')}")
                    elif otype not in {"stream", "display_data", "execute_result"}:
                        errors.append(f"[notebook_output_type] {rel}: cell {idx} {otype!r}")
                    elif otype == "stream" and out.get("name") != "stdout":
                        errors.append(f"[notebook_stream_name] {rel}: cell {idx} unexpected stream name {out.get('name')!r}")
                    elif otype in {"display_data", "execute_result"}:
                        odata = out.get("data") or {}
                        bad_m = sorted(set(odata.keys()) - {"text/plain", "text/html", "image/png"})
                        if bad_m:
                            errors.append(f"[notebook_mime] {rel}: cell {idx} {bad_m}")
                        if otype == "display_data" and "image/png" in odata and "text/html" in odata:
                            errors.append(f"[notebook_mime_combo] {rel}: cell {idx} display_data image/png cannot carry text/html")
                        if otype == "execute_result" and "image/png" in odata:
                            errors.append(f"[notebook_mime_combo] {rel}: cell {idx} execute_result cannot carry image/png")
    return errors


_ISOLATED_NB_RUNNER = r"""
import ast, base64, contextlib, io, json, os, sys, tempfile, warnings
from pathlib import Path
warnings.filterwarnings("ignore")
os.environ.setdefault("MPLBACKEND", "Agg")
os.environ.setdefault("MPLCONFIGDIR", tempfile.mkdtemp(prefix="mpl_nb_"))
nb_path = Path(sys.argv[1]).resolve()
out_json_path = Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else None
sys.path.insert(0, str(nb_path.parent))
nb = json.loads(nb_path.read_text(encoding="utf-8"))
ns = {"__name__": "__main__"}
captured = []
for idx, cell in enumerate(nb.get("cells", [])):
    if cell.get("cell_type") != "code":
        continue
    src = "".join(cell.get("source", []))
    tree = ast.parse(src, mode="exec")
    last_expr = ast.Expression(body=tree.body.pop().value) if (tree.body and isinstance(tree.body[-1], ast.Expr)) else None
    buf = io.StringIO()
    outputs = []
    with contextlib.redirect_stdout(buf):
        if tree.body:
            exec(compile(tree, "<cell>", "exec"), ns)
        val = eval(compile(last_expr, "<cell>", "eval"), ns) if last_expr is not None else None
    stdout_txt = buf.getvalue()
    if stdout_txt:
        outputs.append({"output_type": "stream", "name": "stdout", "text": stdout_txt})
    if val is not None:
        expr_html = ""
        if hasattr(val, "_repr_html_"):
            try:
                expr_html = str(val._repr_html_() or "")
            except Exception:
                expr_html = ""
        mimes = ["text/plain"]
        if expr_html:
            mimes.append("text/html")
        outputs.append({"output_type": "execute_result", "mimes": sorted(mimes), "html": expr_html, "plain": repr(val)})
    if "matplotlib.pyplot" in sys.modules:
        plt = sys.modules["matplotlib.pyplot"]
        for fignum in list(plt.get_fignums()):
            fig = plt.figure(fignum)
            img_buf = io.BytesIO()
            fig.savefig(img_buf, format="png", dpi=150, bbox_inches="tight", facecolor="white")
            outputs.append({
                "output_type": "display_data",
                "mimes": ["image/png", "text/plain"],
                "png_b64": base64.b64encode(img_buf.getvalue()).decode("ascii"),
                "plain": f"<Figure size {fig.get_figwidth():.1f}x{fig.get_figheight():.1f} with {len(fig.axes)} Axes>",
            })
        plt.close("all")
    captured.append({"cell_index": idx, "outputs": outputs})
if out_json_path is not None:
    out_json_path.write_text(json.dumps(captured, indent=2), encoding="utf-8")
"""


def _normalize_nb_text(txt: str) -> str:
    return "\n".join(line.rstrip() for line in txt.strip().splitlines())


def _compare_values(ref: Any, got: Any, *, path: str, tol: float) -> list[str]:
    errs: list[str] = []
    if type(ref) is bool or type(got) is bool:
        if type(ref) is not type(got) or ref != got:
            errs.append(f"{path}: bool mismatch ({got!r} != {ref!r})")
    elif isinstance(ref, int) and isinstance(got, int):
        if ref != got:
            errs.append(f"{path}: int mismatch ({got} != {ref})")
    elif _is_finite_num(ref) and _is_finite_num(got):
        if abs(float(ref) - float(got)) > tol:
            errs.append(f"{path}: float mismatch ({got} != {ref}, tol={tol})")
    elif isinstance(ref, list) and isinstance(got, list):
        if len(ref) != len(got):
            errs.append(f"{path}: list length mismatch ({len(got)} != {len(ref)})")
        else:
            for i, (r_i, g_i) in enumerate(zip(ref, got)):
                errs.extend(_compare_values(r_i, g_i, path=f"{path}[{i}]", tol=tol))
    elif isinstance(ref, dict) and isinstance(got, dict):
        if set(ref.keys()) != set(got.keys()):
            errs.append(f"{path}: dict keys mismatch ({sorted(got)} != {sorted(ref)})")
        else:
            for k in sorted(ref.keys()):
                errs.extend(_compare_values(ref[k], got[k], path=f"{path}.{k}", tol=tol))
    elif ref != got:
        errs.append(f"{path}: value mismatch ({got!r} != {ref!r})")
    return errs


def _check_traceable_case(
    case_id: str,
    case_meta: dict[str, Any],
    manifest: dict[str, Any],
    *,
    with_data: bool,
    strict_tol: bool = False,
) -> list[str]:
    errors: list[str] = []
    slug = case_meta["export_slug"]
    case_dir = REPO_ROOT / slug
    for req in case_meta.get("required_files") or []:
        if not (case_dir / req).is_file():
            errors.append(f"{slug}: missing required artifact {req}")
    if errors:
        return errors

    ev = json.loads((case_dir / "evidence.json").read_text(encoding="utf-8"))
    if ev.get("schema_version") != PUBLIC_EVIDENCE_SCHEMA_VERSION:
        return [f"{slug}/evidence.json: unexpected schema_version {ev.get('schema_version')!r}"]
    if str(ev.get("case_id") or "") != case_id:
        errors.append(f"{slug}/evidence.json: case_id {ev.get('case_id')!r} != expected {case_id!r}")
    errors.extend(_scan_json_recursive(ev, f"{slug}.evidence"))

    metrics = json.loads((case_dir / "audit_metrics.json").read_text(encoding="utf-8"))
    errors.extend(_scan_json_recursive(metrics, f"{slug}.audit_metrics"))
    if not ev.get("allowed_metric_keys"):
        errors.append(f"{slug}/evidence.json: missing required non-empty allowed_metric_keys")
    else:
        extra_m = sorted(set(metrics.keys()) - set(ev["allowed_metric_keys"]))
        if extra_m:
            errors.append(f"{slug}/audit_metrics.json: unreviewed keys {extra_m}")
    for mk, mv in metrics.items():
        if isinstance(mv, dict):
            errors.append(f"{slug}/audit_metrics.json: nested dict disallowed for {mk!r}")

    inter = json.loads((case_dir / "intermediate_results.json").read_text(encoding="utf-8"))
    if inter.get("schema_version") != PUBLIC_INTERMEDIATES_SCHEMA_VERSION:
        errors.append(f"{slug}/intermediate_results.json: unexpected schema_version {inter.get('schema_version')!r}")
    if str(inter.get("case_id") or "") != case_id:
        errors.append(f"{slug}/intermediate_results.json: case_id {inter.get('case_id')!r} != expected {case_id!r}")
    errors.extend(_scan_json_recursive(inter, f"{slug}.intermediate_results"))
    # Deep validation of cohort_accounting (including nested batch_breakdown / mcnemar_2x2 / cutoff_2p1_confusion)
    ca_chk = inter.get("cohort_accounting")
    if not isinstance(ca_chk, dict) or not ca_chk:
        errors.append(f"{slug}/intermediate_results.json: cohort_accounting must be a non-empty dict")
    else:
        for cname, crec in ca_chk.items():
            if not isinstance(crec, dict):
                errors.append(f"{slug}/intermediate_results.json: cohort_accounting.{cname} must be dict")
                continue
            bad_ck = sorted(set(crec.keys()) - ALLOWED_COHORT_RECORD_KEYS)
            if bad_ck:
                errors.append(f"{slug}: cohort_accounting.{cname} disallowed keys {bad_ck}")
            for ck, cv in crec.items():
                if ck in ("description", "note"):
                    if not isinstance(cv, str):
                        errors.append(f"{slug}: cohort_accounting.{cname}.{ck} must be str")
                elif ck == "batch_breakdown":
                    if not isinstance(cv, dict) or not cv:
                        errors.append(f"{slug}: cohort_accounting.{cname}.batch_breakdown must be dict")
                    else:
                        for bn, bc in cv.items():
                            if not isinstance(bn, str) or not re.fullmatch(r"batch\d+", bn):
                                errors.append(f"{slug}: cohort_accounting.{cname}.batch_breakdown disallowed batch key {bn!r}")
                            if not isinstance(bc, dict):
                                errors.append(f"{slug}: cohort_accounting.{cname}.batch_breakdown.{bn} must be dict")
                            else:
                                for grp, cnt in bc.items():
                                    if grp not in ("GC", "NGC") or not isinstance(cnt, int) or isinstance(cnt, bool) or cnt < 0:
                                        errors.append(f"{slug}: cohort_accounting.{cname}.batch_breakdown.{bn}.{grp} must be non-negative int")
                elif ck == "mcnemar_2x2":
                    if not isinstance(cv, dict) or set(cv.keys()) - {"both_positive", "only_10dm_positive", "only_3bio_positive", "both_negative"}:
                        errors.append(f"{slug}: cohort_accounting.{cname}.mcnemar_2x2 invalid keys")
                    elif any(not isinstance(mv, int) or isinstance(mv, bool) or mv < 0 for mv in cv.values()):
                        errors.append(f"{slug}: cohort_accounting.{cname}.mcnemar_2x2 values must be non-negative int")
                elif ck == "cutoff_2p1_confusion":
                    if not isinstance(cv, dict) or set(cv.keys()) - {"tp", "fn", "fp", "tn"}:
                        errors.append(f"{slug}: cohort_accounting.{cname}.cutoff_2p1_confusion invalid keys")
                    elif any(not isinstance(mv, int) or isinstance(mv, bool) or mv < 0 for mv in cv.values()):
                        errors.append(f"{slug}: cohort_accounting.{cname}.cutoff_2p1_confusion values must be non-negative int")
                elif not isinstance(cv, int) or isinstance(cv, bool) or cv < 0:
                    errors.append(f"{slug}: cohort_accounting.{cname}.{ck} must be non-negative int")
            if (
                crec.get("evaluated_n") is not None
                and crec.get("events") is not None
                and crec.get("non_events") is not None
                and isinstance(crec["evaluated_n"], int) and not isinstance(crec["evaluated_n"], bool)
                and isinstance(crec["events"], int) and not isinstance(crec["events"], bool)
                and isinstance(crec["non_events"], int) and not isinstance(crec["non_events"], bool)
                and crec["events"] + crec["non_events"] != crec["evaluated_n"]
            ):
                errors.append(
                    f"{slug}: cohort_accounting.{cname} events ({crec['events']}) + non_events ({crec['non_events']}) != evaluated_n ({crec['evaluated_n']})"
                )
    ms = inter.get("model_settings_and_seeds") or {}
    if not isinstance(ms, dict):
        errors.append(f"{slug}/intermediate_results.json: model_settings_and_seeds must be a dict")
    else:
        bad_ms = sorted(set(ms.keys()) - (set(ALLOWED_MODEL_SETTINGS_SECTIONS.keys()) | ALLOWED_MODEL_SETTINGS_SCALAR_KEYS))
        if bad_ms:
            errors.append(f"{slug}/intermediate_results.json: unreviewed model_settings_and_seeds keys {bad_ms}")
        for sec_k, sec_v in ms.items():
            if sec_k in ALLOWED_MODEL_SETTINGS_SECTIONS:
                if not isinstance(sec_v, dict):
                    errors.append(f"{slug}/intermediate_results.json: model_settings_and_seeds.{sec_k} must be dict")
                else:
                    bad_sub = sorted(set(sec_v.keys()) - ALLOWED_MODEL_SETTINGS_SECTIONS[sec_k])
                    if bad_sub:
                        errors.append(f"{slug}/intermediate_results.json: unreviewed keys in {sec_k}: {bad_sub}")
                    if sec_k == "bootstrap_provenance":
                        for bk, bv in sec_v.items():
                            if isinstance(bv, dict):
                                bad_b = sorted(set(bv.keys()) - ALLOWED_BOOTSTRAP_ENTRY_KEYS)
                                if bad_b:
                                    errors.append(f"{slug}/intermediate_results.json: unreviewed bootstrap keys in {bk}: {bad_b}")
            elif isinstance(sec_v, dict):
                errors.append(f"{slug}/intermediate_results.json: unreviewed nested dict in model_settings_and_seeds.{sec_k}")
            elif sec_k in ("notes", "estimator", "metric_scale") and not isinstance(sec_v, str):
                errors.append(f"{slug}/intermediate_results.json: model_settings_and_seeds.{sec_k} must be str")
            elif sec_k == "model_seeds" and (not isinstance(sec_v, list) or any(not isinstance(x, int) or isinstance(x, bool) for x in sec_v)):
                errors.append(f"{slug}/intermediate_results.json: model_settings_and_seeds.model_seeds must be list[int]")
            elif sec_k in ("seed", "n_splits", "n_trials", "n_permutations", "n_bootstrap", "cv_folds", "random_state") and (not isinstance(sec_v, int) or isinstance(sec_v, bool)):
                errors.append(f"{slug}/intermediate_results.json: model_settings_and_seeds.{sec_k} must be int")
            elif sec_k in ("alpha", "regularization") and not (isinstance(sec_v, str) or _is_finite_num(sec_v)):
                errors.append(f"{slug}/intermediate_results.json: model_settings_and_seeds.{sec_k} must be str or finite num")
            elif isinstance(sec_v, list) and any(isinstance(x, (dict, list)) for x in sec_v):
                errors.append(f"{slug}/intermediate_results.json: nested dict/list disallowed in model_settings_and_seeds.{sec_k}")
    dpv = inter.get("diagnostic_panel_verification")
    if isinstance(dpv, dict):
        for slk in ("panel_10dm_notebook_order", "panel_10dm_matrix_order", "excluded_candidates_verified_absent"):
            if slk in dpv and dpv[slk] is not None:
                if not isinstance(dpv[slk], list) or any(not isinstance(x, str) for x in dpv[slk]):
                    errors.append(f"{slug}/intermediate_results.json: diagnostic_panel_verification.{slk} must be list[str]")
    fsf = inter.get("feature_selection_frequencies")
    if isinstance(fsf, dict):
        if fsf.get("author_published_28pm") is not None:
            if not isinstance(fsf["author_published_28pm"], list) or any(not isinstance(x, str) for x in fsf["author_published_28pm"]):
                errors.append(f"{slug}/intermediate_results.json: author_published_28pm must be list[str]")
        if fsf.get("cohort3_20split_selection_table") is not None:
            if not isinstance(fsf["cohort3_20split_selection_table"], list):
                errors.append(f"{slug}/intermediate_results.json: cohort3_20split_selection_table must be list")
            else:
                sel_col_types = {
                    "metabolite": "str", "in_author_28pm": "bool",
                    "oob_topk_count": "int", "oob_topk_frequency": "num",
                    "test_informed_topk_count": "int", "test_informed_topk_frequency": "num",
                }
                for s_i, s_row in enumerate(fsf["cohort3_20split_selection_table"]):
                    if not isinstance(s_row, dict):
                        errors.append(f"{slug}/intermediate_results.json: selection_table[{s_i}] must be dict")
                    else:
                        bad_sk = sorted(set(s_row.keys()) - ALLOWED_SELECTION_TABLE_ROW_KEYS)
                        if bad_sk:
                            errors.append(f"{slug}/intermediate_results.json: selection_table[{s_i}] disallowed keys {bad_sk}")
                        for sk, sv in s_row.items():
                            st = sel_col_types.get(sk)
                            if st == "str" and not isinstance(sv, str):
                                errors.append(f"{slug}: selection_table[{s_i}].{sk} must be str")
                            elif st == "bool" and not isinstance(sv, bool):
                                errors.append(f"{slug}: selection_table[{s_i}].{sk} must be bool")
                            elif st == "int" and (not isinstance(sv, int) or isinstance(sv, bool) or sv < 0):
                                errors.append(f"{slug}: selection_table[{s_i}].{sk} must be non-negative int")
                            elif st == "num" and not _is_finite_num(sv):
                                errors.append(f"{slug}: selection_table[{s_i}].{sk} must be finite num")
    sc_chk = inter.get("sensitivity_checks")
    exp_sc_ids = case_meta.get("expected_sensitivity_check_ids")
    if exp_sc_ids is not None:
        obs_sc_ids = [str(sc.get("check_id") or "") for sc in (sc_chk or []) if isinstance(sc, dict)]
        if sorted(obs_sc_ids) != sorted(exp_sc_ids):
            errors.append(f"{slug}/intermediate_results.json: sensitivity_checks IDs {obs_sc_ids} != contracted {exp_sc_ids}")
    exp_sc_bindings = case_meta.get("expected_sensitivity_check_bindings")
    if exp_sc_bindings is not None:
        obs_sc_map = {str(sc.get("check_id") or ""): sc for sc in (sc_chk or []) if isinstance(sc, dict)}
        if sorted(obs_sc_map.keys()) != sorted(exp_sc_bindings.keys()):
            errors.append(f"{slug}/intermediate_results.json: sensitivity_checks keys {sorted(obs_sc_map)} != contracted {sorted(exp_sc_bindings)}")
        for sc_id, exp_b in exp_sc_bindings.items():
            sc = obs_sc_map.get(sc_id)
            if not sc:
                continue
            for fk in ("baseline_metric_key", "perturbed_metric_key", "p_value_metric_key"):
                exp_mk = exp_b.get(fk)
                if sc.get(fk) != exp_mk:
                    errors.append(f"{slug}: sensitivity_checks[{sc_id!r}].{fk} ({sc.get(fk)!r}) != contracted {exp_mk!r}")
            if exp_b.get("p_value_must_be_null"):
                if sc.get("p_value") is not None:
                    errors.append(f"{slug}: sensitivity_checks[{sc_id!r}].p_value must be null per contract, got {sc.get('p_value')!r}")
            elif "expected_p_value" in exp_b:
                if sc.get("p_value") is None or not _stored_exact_close(sc["p_value"], exp_b["expected_p_value"]):
                    errors.append(f"{slug}: sensitivity_checks[{sc_id!r}].p_value ({sc.get('p_value')!r}) != contracted {exp_b['expected_p_value']!r}")
            if "expected_baseline_value" in exp_b:
                if sc.get("baseline_value") is None or not _stored_exact_close(sc["baseline_value"], exp_b["expected_baseline_value"]):
                    errors.append(f"{slug}: sensitivity_checks[{sc_id!r}].baseline_value ({sc.get('baseline_value')!r}) != contracted {exp_b['expected_baseline_value']!r}")
            if "expected_perturbed_value" in exp_b:
                if sc.get("perturbed_value") is None or not _stored_exact_close(sc["perturbed_value"], exp_b["expected_perturbed_value"]):
                    errors.append(f"{slug}: sensitivity_checks[{sc_id!r}].perturbed_value ({sc.get('perturbed_value')!r}) != contracted {exp_b['expected_perturbed_value']!r}")
            if "expected_delta" in exp_b:
                if sc.get("delta") is None or not _stored_exact_close(sc["delta"], exp_b["expected_delta"]):
                    errors.append(f"{slug}: sensitivity_checks[{sc_id!r}].delta ({sc.get('delta')!r}) != contracted {exp_b['expected_delta']!r}")
            if "expected_n_evaluated" in exp_b and sc.get("n_evaluated") != exp_b["expected_n_evaluated"]:
                errors.append(f"{slug}: sensitivity_checks[{sc_id!r}].n_evaluated ({sc.get('n_evaluated')!r}) != contracted {exp_b['expected_n_evaluated']!r}")
            if "expected_direction_preserved" in exp_b and sc.get("direction_preserved") is not exp_b["expected_direction_preserved"]:
                errors.append(f"{slug}: sensitivity_checks[{sc_id!r}].direction_preserved ({sc.get('direction_preserved')!r}) != contracted {exp_b['expected_direction_preserved']!r}")
    if sc_chk is not None:
        if not isinstance(sc_chk, list):
            errors.append(f"{slug}/intermediate_results.json: sensitivity_checks must be list")
        else:
            seen_sc_ids = set()
            for s_i, sc in enumerate(sc_chk):
                if not isinstance(sc, dict):
                    errors.append(f"{slug}: sensitivity_checks[{s_i}] must be dict")
                    continue
                bad_sck = sorted(set(sc.keys()) - ALLOWED_SENSITIVITY_CHECK_KEYS)
                if bad_sck:
                    errors.append(f"{slug}: sensitivity_checks[{s_i}] disallowed keys {bad_sck}")
                for rk in ("check_id", "label", "assumption_changed"):
                    if not isinstance(sc.get(rk), str) or not sc[rk].strip():
                        errors.append(f"{slug}: sensitivity_checks[{s_i}].{rk} must be non-empty str")
                sc_id = str(sc.get("check_id") or "")
                if sc_id in seen_sc_ids:
                    errors.append(f"{slug}: duplicate sensitivity check_id {sc_id!r}")
                seen_sc_ids.add(sc_id)
                for nk in ("baseline_value", "perturbed_value", "delta", "p_value"):
                    if sc.get(nk) is not None and not _is_finite_num(sc[nk]):
                        errors.append(f"{slug}: sensitivity_checks[{s_i}].{nk} must be finite num or null")
                if sc.get("p_value") is not None and not (0.0 <= float(sc["p_value"]) <= 1.0):
                    errors.append(f"{slug}: sensitivity_checks[{s_i}].p_value ({sc['p_value']}) out of [0, 1]")
                if sc.get("baseline_value") is not None and sc.get("perturbed_value") is not None:
                    if sc.get("delta") is None:
                        errors.append(f"{slug}: sensitivity_checks[{s_i}].delta is required when both baseline_value and perturbed_value are present")
                    else:
                        exp_d = float(sc["perturbed_value"]) - float(sc["baseline_value"])
                        obs_d = float(sc["delta"])
                        if abs(obs_d - exp_d) > 1e-4 or (abs(exp_d) > 1e-9 and obs_d * exp_d < 0):
                            errors.append(f"{slug}: sensitivity_checks[{s_i}].delta ({sc['delta']}) != perturbed - baseline ({exp_d:.6f})")
                for val_f, key_f in (("baseline_value", "baseline_metric_key"), ("perturbed_value", "perturbed_metric_key"), ("p_value", "p_value_metric_key")):
                    mk = sc.get(key_f)
                    if mk is not None:
                        if not isinstance(mk, str) or mk not in metrics or not _is_finite_num(metrics[mk]):
                            errors.append(f"{slug}: sensitivity_checks[{s_i}].{key_f} ({mk!r}) invalid")
                        elif sc.get(val_f) is None or not _stored_exact_close(sc[val_f], metrics[mk]):
                            errors.append(f"{slug}: sensitivity_checks[{s_i}].{val_f} != audit_metrics[{mk!r}]")
                if sc.get("n_evaluated") is not None and (not isinstance(sc["n_evaluated"], int) or isinstance(sc["n_evaluated"], bool) or sc["n_evaluated"] < 0):
                    errors.append(f"{slug}: sensitivity_checks[{s_i}].n_evaluated must be non-negative int or null")
                if sc.get("direction_preserved") is not None and not isinstance(sc["direction_preserved"], bool):
                    errors.append(f"{slug}: sensitivity_checks[{s_i}].direction_preserved must be bool or null")
                if sc.get("note") is not None and not isinstance(sc["note"], str):
                    errors.append(f"{slug}: sensitivity_checks[{s_i}].note must be str or null")
    aa_chk = inter.get("additional_aggregates")
    if isinstance(aa_chk, dict):
        for tname, col_t in (
            ("diagnostic_threshold_sensitivity", {"threshold": "num", "gc_n": "int", "ngc_n": "int", "tp": "int", "fn": "int", "fp": "int", "tn": "int", "sensitivity_gt": "num", "specificity_le": "num"}),
            ("prognostic_cutoff_sensitivity", {"risk_cutoff": "num", "high_risk_n": "int", "low_risk_n": "int", "tp": "int", "fn": "int", "fp": "int", "tn": "int", "logrank_p": "num"}),
        ):
            if aa_chk.get(tname) is not None:
                if not isinstance(aa_chk[tname], list):
                    errors.append(f"{slug}: additional_aggregates.{tname} must be list")
                else:
                    for ti, trow in enumerate(aa_chk[tname]):
                        if not isinstance(trow, dict):
                            errors.append(f"{slug}: additional_aggregates.{tname}[{ti}] must be dict")
                            continue
                        bad_tk = sorted(set(trow.keys()) - set(col_t.keys()))
                        if bad_tk:
                            errors.append(f"{slug}: additional_aggregates.{tname}[{ti}] disallowed keys {bad_tk}")
                        for tk, tv in trow.items():
                            tt = col_t.get(tk)
                            if tt == "int" and (not isinstance(tv, int) or isinstance(tv, bool) or tv < 0):
                                errors.append(f"{slug}: additional_aggregates.{tname}[{ti}].{tk} must be non-negative int")
                            elif tt == "num" and not _is_finite_num(tv):
                                errors.append(f"{slug}: additional_aggregates.{tname}[{ti}].{tk} must be finite num")
    cf_chk = inter.get("convergence_and_fallbacks")
    if isinstance(cf_chk, dict):
        bad_cfk = sorted(set(cf_chk.keys()) - ALLOWED_CONVERGENCE_KEYS)
        if bad_cfk:
            errors.append(f"{slug}/intermediate_results.json: convergence_and_fallbacks disallowed keys {bad_cfk}")
        for ck, cv in cf_chk.items():
            if ck in ("ridge_penalties_used", "l1_penalties_used"):
                if not isinstance(cv, list) or any(not _is_finite_num(x) for x in cv):
                    errors.append(f"{slug}/intermediate_results.json: convergence_and_fallbacks.{ck} must be list[finite_num]")
            elif ck in ("ridge_requested_penalizer", "ridge_requested_l1_ratio", "l1_requested_penalizer", "l1_requested_l1_ratio"):
                if not _is_finite_num(cv):
                    errors.append(f"{slug}/intermediate_results.json: convergence_and_fallbacks.{ck} must be finite num")
            elif not isinstance(cv, int) or isinstance(cv, bool) or cv < 0:
                errors.append(f"{slug}/intermediate_results.json: convergence_and_fallbacks.{ck} must be non-negative int")
    readme = (case_dir / "README.md").read_text(encoding="utf-8")
    repro_funcs = _extract_funcs(case_dir / "reproduce_audit.py")
    manifest_entries = (manifest.get("cases") or {}).get(case_id, [])
    manifest_map = {str(e["relative_path"]): e for e in manifest_entries}

    tols = ev.get("numerical_tolerances") or {}
    locked_tol = float(tols.get("locked_env_abs_tol", 1e-6))
    cross_tol = float(tols.get("cross_platform_abs_tol", 1e-4))
    if not (0 < locked_tol <= MAX_ALLOWED_LOCKED_TOL):
        errors.append(f"{slug}: locked_env_abs_tol {locked_tol} exceeds max {MAX_ALLOWED_LOCKED_TOL}")
        locked_tol = 1e-6
    if not (0 < cross_tol <= MAX_ALLOWED_CROSS_TOL):
        errors.append(f"{slug}: cross_platform_abs_tol {cross_tol} exceeds max {MAX_ALLOWED_CROSS_TOL}")
        cross_tol = 1e-4

    cohort_acc = inter.get("cohort_accounting") or {}
    claims = ev.get("headline_claims") or []
    if not claims:
        errors.append(f"{slug}/evidence.json: headline_claims is empty")

    exp_claim_bindings = case_meta.get("expected_claim_bindings") or {}
    if exp_claim_bindings:
        obs_cids = {str(c.get("claim_id") or "") for c in claims}
        exp_cids = set(exp_claim_bindings.keys())
        if obs_cids != exp_cids:
            missing_c = sorted(exp_cids - obs_cids)
            extra_c = sorted(obs_cids - exp_cids)
            if missing_c:
                errors.append(f"{slug}/evidence.json: missing contracted claim_id(s) {missing_c}")
            if extra_c:
                errors.append(f"{slug}/evidence.json: unexpected non-contracted claim_id(s) {extra_c}")
    primary_ids = {c["claim_id"] for c in claims if c.get("claim_role", "primary_paper_claim") == "primary_paper_claim"}
    for claim in claims:
        cid = claim["claim_id"]
        if claim.get("claim_role") == "subordinate_audit_check" and claim.get("parent_claim_id") not in primary_ids:
            errors.append(f"{case_id}:{cid}: invalid parent_claim_id")
        afunc = str(claim.get("analysis_function") or "")
        atype = str(claim.get("analysis_type") or "")
        if afunc not in repro_funcs:
            errors.append(f"{case_id}:{cid}: function {afunc!r} missing in reproduce_audit.py")
        if atype == "static_code_inspection" and not afunc.startswith("inspect_"):
            errors.append(f"{case_id}:{cid}: static_code_inspection must bind to an inspect_* function, not {afunc!r}")
        if atype != "static_code_inspection" and afunc.startswith("inspect_"):
            errors.append(f"{case_id}:{cid}: non-static analysis_type {atype!r} cannot bind to static inspector {afunc!r}")
        if cid in exp_claim_bindings:
            ecb = exp_claim_bindings[cid]
            if ecb.get("analysis_function") and afunc != ecb["analysis_function"]:
                errors.append(f"{case_id}:{cid}: analysis_function {afunc!r} != contracted {ecb['analysis_function']!r}")
            if ecb.get("analysis_type") and atype != ecb["analysis_type"]:
                errors.append(f"{case_id}:{cid}: analysis_type {atype!r} != contracted {ecb['analysis_type']!r}")
            if ecb.get("metric_key") and claim["metric"]["metric_key"] != ecb["metric_key"]:
                errors.append(f"{case_id}:{cid}: metric_key != contracted {ecb['metric_key']!r}")
            if ecb.get("p_value_metric_key") and (claim.get("uncertainty") or {}).get("p_value_metric_key") != ecb["p_value_metric_key"]:
                errors.append(f"{case_id}:{cid}: p_value_metric_key != contracted {ecb['p_value_metric_key']!r}")
            if ecb.get("interval_type") and (claim.get("uncertainty") or {}).get("interval_type") != ecb["interval_type"]:
                errors.append(f"{case_id}:{cid}: interval_type != contracted {ecb['interval_type']!r}")
            if ecb.get("ci_lower_metric_key") and (claim.get("uncertainty") or {}).get("ci_lower_metric_key") != ecb["ci_lower_metric_key"]:
                errors.append(f"{case_id}:{cid}: ci_lower_metric_key != contracted {ecb['ci_lower_metric_key']!r}")
            if ecb.get("ci_upper_metric_key") and (claim.get("uncertainty") or {}).get("ci_upper_metric_key") != ecb["ci_upper_metric_key"]:
                errors.append(f"{case_id}:{cid}: ci_upper_metric_key != contracted {ecb['ci_upper_metric_key']!r}")
            if ecb.get("empirical_range_source") and (claim.get("uncertainty") or {}).get("empirical_range_source") != ecb["empirical_range_source"]:
                errors.append(f"{case_id}:{cid}: empirical_range_source missing or disagrees with contract")
        mpaths = claim["input_version"].get("manifest_paths") or []
        fchecksums = claim["input_version"].get("file_checksums") or {}
        if not mpaths:
            errors.append(f"{case_id}:{cid}: manifest_paths is empty")
        for mp in mpaths:
            sha = fchecksums.get(mp)
            if not sha:
                errors.append(f"{case_id}:{cid}: missing SHA-256 checksum for {mp!r}")
            elif mp not in manifest_map or manifest_map[mp].get("sha256") != sha:
                errors.append(f"{case_id}:{cid}: checksum mismatch for {mp!r}")
        m = claim["metric"]
        mkey = m["metric_key"]
        if claim.get("analysis_type") == "static_code_inspection" and m.get("direction") != "boolean_indicator":
            errors.append(f"{case_id}:{cid}: static_code_inspection must use boolean_indicator")
        if mkey not in metrics:
            errors.append(f"{case_id}:{cid}: metric_key {mkey!r} missing in audit_metrics.json")
        else:
            actual = metrics[mkey]
            if isinstance(actual, bool) or isinstance(m["value"], bool):
                if type(actual) is not type(m["value"]) or bool(actual) != bool(m["value"]):
                    errors.append(f"{case_id}:{cid}: boolean mismatch for {mkey}")
            elif not _stored_exact_close(actual, m["value"]):
                errors.append(f"{case_id}:{cid}: stored value {m['value']} != audit_metrics[{mkey!r}] ({actual})")
            dc = m.get("direction_check")
            if dc:
                target = float(metrics[dc["comparator_metric_key"]]) if dc.get("comparator_metric_key") else float(dc["threshold"])
                op = dc["operator"]
                val_f = float(actual)
                ok = (
                    (op == ">" and val_f > target) or (op == ">=" and val_f >= target)
                    or (op == "<" and val_f < target) or (op == "<=" and val_f <= target)
                    or (op == "==" and math.isclose(val_f, target, abs_tol=1e-6))
                )
                if not ok:
                    errors.append(f"{case_id}:{cid}: direction_check failed ({val_f} {op} {target})")

        unc = claim.get("uncertainty") or {}
        ci_lo, ci_hi = unc.get("ci_lower"), unc.get("ci_upper")
        lo_k, hi_k = unc.get("ci_lower_metric_key"), unc.get("ci_upper_metric_key")
        if lo_k and (lo_k not in metrics or not _stored_exact_close(ci_lo, metrics[lo_k])):
            errors.append(f"{case_id}:{cid}: ci_lower mismatch vs {lo_k}")
        if hi_k and (hi_k not in metrics or not _stored_exact_close(ci_hi, metrics[hi_k])):
            errors.append(f"{case_id}:{cid}: ci_upper mismatch vs {hi_k}")
        p_val, p_key = unc.get("p_value"), unc.get("p_value_metric_key")
        if p_val is not None:
            if not p_key or p_key not in metrics or not _is_finite_num(metrics[p_key]):
                errors.append(f"{case_id}:{cid}: p_value ({p_val}) must bind to a valid p_value_metric_key")
            elif not _stored_exact_close(p_val, metrics[p_key]):
                errors.append(f"{case_id}:{cid}: stored p_value ({p_val}) != audit_metrics[{p_key!r}] ({metrics[p_key]})")
        elif p_key:
            errors.append(f"{case_id}:{cid}: p_value_metric_key {p_key!r} declared but p_value is None")
        er_src = unc.get("empirical_range_source")
        if "range" in str(unc.get("interval_type") or "").lower() and er_src is None:
            errors.append(f"{case_id}:{cid}: interval_type {unc.get('interval_type')!r} requires empirical_range_source")
        if er_src is not None:
            tb_name, tb_col = str(er_src.get("trial_block") or ""), str(er_src.get("column") or "")
            tb_rows = ((inter.get("paired_trials") or {}).get(tb_name) or {}).get("rows") or []
            if not tb_rows or tb_col not in tb_rows[0]:
                errors.append(f"{case_id}:{cid}: empirical_range_source {er_src!r} missing from paired_trials")
            else:
                vals_er = [float(r[tb_col]) for r in tb_rows]
                exp_lo, exp_hi = round(min(vals_er), 6), round(max(vals_er), 6)
                if not (_is_finite_num(ci_lo) and _is_finite_num(ci_hi)) or abs(float(ci_lo) - exp_lo) > 2e-6 or abs(float(ci_hi) - exp_hi) > 2e-6:
                    errors.append(f"{case_id}:{cid}: empirical_range [{ci_lo}, {ci_hi}] != recovered [{exp_lo}, {exp_hi}]")
        if ci_lo is not None or ci_hi is not None:
            if not (_is_finite_num(ci_lo) and _is_finite_num(ci_hi)) or float(ci_lo) > float(ci_hi):
                errors.append(f"{case_id}:{cid}: invalid CI ({ci_lo}, {ci_hi})")
            elif str(m.get("name", "")).lower() in UNIT_INTERVAL_METRICS and not (0.0 <= float(ci_lo) <= 1.0 and 0.0 <= float(ci_hi) <= 1.0):
                errors.append(f"{case_id}:{cid}: unit-interval CI out of bounds ({ci_lo}, {ci_hi})")
        itype_l = str(unc.get("interval_type") or "").lower()
        if lo_k and hi_k:
            if ("95pct" in itype_l or "95%" in itype_l) and ("ci90" in lo_k or "ci90" in hi_k):
                errors.append(f"{case_id}:{cid}: 95% interval_type bound to 90% CI keys")
            if ("90pct" in itype_l or "90%" in itype_l) and ("ci95" in lo_k or "ci95" in hi_k):
                errors.append(f"{case_id}:{cid}: 90% interval_type bound to 95% CI keys")
            if mkey.startswith("diag_") and not (lo_k.startswith("diag_") and hi_k.startswith("diag_")):
                errors.append(f"{case_id}:{cid}: swapped diagnostic/prognostic CI keys")
            if mkey.startswith("prog_") and not (lo_k.startswith("prog_") and hi_k.startswith("prog_")):
                errors.append(f"{case_id}:{cid}: swapped prognostic/diagnostic CI keys")

        den = claim["denominator"]
        if _is_finite_num(m.get("value")):
            v_f = float(m["value"])
            v_cands = set()
            if v_f == int(v_f):
                v_cands.add(str(int(v_f)))
                v_cands.add(f"{int(v_f):,}")
            if 0.0 <= abs(v_f) <= 1.0 and abs(v_f * 100.0 - round(v_f * 100.0)) < 1e-6:
                v_cands.add(f"{int(round(abs(v_f) * 100.0))}%")
            for d_p in (1, 2, 3, 4, 5, 6):
                v_cands.add(f"{v_f:.{d_p}f}")
                v_cands.add(f"{abs(v_f):.{d_p}f}")
                v_cands.add(f"{v_f * 100.0:.{d_p}f}")
                v_cands.add(f"{abs(v_f) * 100.0:.{d_p}f}")
            _cleaned_hs = re.sub(
                r"\b(?:Extended\s+Data\s+Fig\.?|Supp(?:lementary)?\.?\s+(?:Fig\.?|Table)|Figure|Fig\.?|Table|Eq\.?)\s*[0-9]+[A-Za-z0-9.\-]*"
                r"|\b[CSL][0-9]+\b",
                " ",
                str(claim.get("headline_statement") or ""),
            )
            if not any(
                re.search(rf"(?<![0-9.,]){re.escape(vc)}" if vc.endswith("%") else rf"(?<![0-9.,]){re.escape(vc)}(?![0-9]|,[0-9]|\.[0-9])", _cleaned_hs)
                for vc in v_cands
            ):
                errors.append(f"{case_id}:{cid}: headline_statement does not match bound metric value ({m['value']})")
        if not (0 < int(den["evaluated_n"]) <= int(den["eligible_n"])):
            errors.append(f"{case_id}:{cid}: invalid denominator {den}")
        if den.get("events") is not None and not (0 <= int(den["events"]) <= int(den["evaluated_n"])):
            errors.append(f"{case_id}:{cid}: invalid event count {den}")
        ckey = den.get("cohort_accounting_key")
        if ckey:
            crec = cohort_acc.get(ckey, {})
            if crec.get("eligible_n") != den["eligible_n"] or crec.get("evaluated_n") != den["evaluated_n"]:
                errors.append(f"{case_id}:{cid}: cohort_accounting N mismatch for {ckey}")
            if den.get("events") is not None and crec.get("events") != den["events"]:
                errors.append(f"{case_id}:{cid}: cohort_accounting events mismatch for {ckey}")
        for anchor in claim.get("brief_anchors") or []:
            if anchor not in readme:
                errors.append(f"{case_id}:{cid}: anchor {anchor!r} missing from README.md")

    # Validate challenges_and_negative_controls reproduction_commands statically
    repro_p = case_dir / "reproduce_audit.py"
    _rf_names: set[str] = set()
    _rf_lits: dict[str, set[str]] = {}
    if repro_p.is_file():
        _rtree = ast.parse(repro_p.read_text(encoding="utf-8"))
        for _node in _rtree.body:
            if isinstance(_node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                _rf_names.add(_node.name)
                _rf_lits[_node.name] = {
                    sub.value for sub in ast.walk(_node) if isinstance(sub, ast.Constant) and isinstance(sub.value, str)
                }
    for ch in ev.get("challenges_and_negative_controls") or []:
        chid = str(ch.get("challenge_id") or "unknown")
        cmd = str(ch.get("reproduction_command") or "").strip()
        if cmd:
            if cmd != f"uv run --frozen python {slug}/reproduce_audit.py":
                cm_rx = re.fullmatch(
                    r'uv run --frozen python -c "import sys; sys\.path\.insert\(0, \'([a-zA-Z0-9_-]+)\'\); import reproduce_audit as ra; ([^"`$]+)"',
                    cmd,
                )
                if not cm_rx:
                    errors.append(f"{case_id}:{chid}: reproduction_command does not match canonical safe form")
                else:
                    c_cid, c_body = cm_rx.group(1), cm_rx.group(2)
                    if c_cid != slug:
                        errors.append(f"{case_id}:{chid}: reproduction_command targets wrong case {c_cid!r} (expected {slug!r})")
                    try:
                        _btree = ast.parse(c_body, mode="exec")
                    except SyntaxError as _exc:
                        errors.append(f"{case_id}:{chid}: reproduction_command syntax error: {_exc}")
                        _btree = None
                    if _btree is not None:
                        if len(_btree.body) != 1:
                            errors.append(f"{case_id}:{chid}: reproduction_command body must have 1 statement, got {len(_btree.body)}")
                        else:
                            _ra_calls, _sub_keys = [], []
                            for _nd in ast.walk(_btree.body[0]):
                                if isinstance(_nd, (ast.Import, ast.ImportFrom)):
                                    errors.append(f"{case_id}:{chid}: reproduction_command body cannot import")
                                elif isinstance(_nd, ast.Call) and isinstance(_nd.func, ast.Attribute):
                                    if isinstance(_nd.func.value, ast.Name) and _nd.func.value.id == "ra":
                                        _ra_calls.append(_nd.func.attr)
                                    else:
                                        errors.append(f"{case_id}:{chid}: reproduction_command calls disallowed .{_nd.func.attr}()")
                                elif isinstance(_nd, ast.Subscript):
                                    if isinstance(_nd.slice, ast.Constant) and isinstance(_nd.slice.value, str):
                                        _sub_keys.append(_nd.slice.value)
                                    else:
                                        errors.append(f"{case_id}:{chid}: reproduction_command subscript must be string literal")
                            if len(_ra_calls) != 1:
                                errors.append(f"{case_id}:{chid}: reproduction_command must invoke exactly 1 ra.<func>() call")
                            else:
                                called = _ra_calls[0]
                                exp_fn = str(ch.get("analysis_function") or "")
                                if called not in _rf_names:
                                    errors.append(f"{case_id}:{chid}: reproduction_command calls nonexistent ra.{called}()")
                                elif exp_fn and called != exp_fn:
                                    errors.append(f"{case_id}:{chid}: reproduction_command calls ra.{called}() != {exp_fn!r}")
                                mk = str(ch.get("metric_key") or "")
                                for ik in _sub_keys:
                                    if ik not in ({mk} | _rf_lits.get(called, set())):
                                        errors.append(f"{case_id}:{chid}: reproduction_command indexes unexpected key {ik!r}")

    cm_path = case_dir / "claims_metadata.json"
    if cm_path.is_file():
        cm = json.loads(cm_path.read_text(encoding="utf-8"))
        errors.extend(_scan_json_recursive(cm, f"{slug}.claims_metadata"))
        if cm.get("schema_version") != "2.0":
            errors.append(f"{slug}/claims_metadata.json: expected exact string schema_version '2.0', got {cm.get('schema_version')!r}")
        if str(cm.get("case_id") or "") != case_id:
            errors.append(f"{slug}/claims_metadata.json: case_id {cm.get('case_id')!r} != expected {case_id!r}")
        cm_claims = cm.get("claims") or []
        seen_cm_ids = set()
        for idx, item in enumerate(cm_claims):
            bad_k = sorted(set(item.keys()) - ALLOWED_CLAIMS_META_KEYS)
            if bad_k:
                errors.append(f"{slug}/claims_metadata.json[{idx}]: disallowed keys {bad_k}")
            mcid = str(item.get("claim_id") or "")
            if not mcid or mcid in seen_cm_ids:
                errors.append(f"{slug}/claims_metadata.json[{idx}]: missing or duplicate claim_id {mcid!r}")
            seen_cm_ids.add(mcid)
        cm_by_id = {c["claim_id"]: c for c in cm_claims}
        ev_by_id = {c["claim_id"]: c for c in claims}
        if set(cm_by_id.keys()) != set(ev_by_id.keys()):
            errors.append(f"{slug}: claims_metadata.json claim IDs disagree with evidence.json")
        else:
            for cid, cm_c in cm_by_id.items():
                ev_c = ev_by_id[cid]
                if cm_c.get("executed_metric_key") != ev_c["metric"]["metric_key"]:
                    errors.append(f"{case_id}:{cid}: claims_metadata executed_metric_key mismatch")
                if cm_c.get("analysis_type") != ev_c["analysis_type"]:
                    errors.append(f"{case_id}:{cid}: claims_metadata analysis_type mismatch")
                if cm_c.get("eligible_n") != ev_c["denominator"].get("eligible_n"):
                    errors.append(f"{case_id}:{cid}: claims_metadata eligible_n mismatch")
                if cm_c.get("events") != ev_c["denominator"].get("events"):
                    errors.append(f"{case_id}:{cid}: claims_metadata events mismatch")
                if str(cm_c.get("verdict") or "").upper() != str(ev_c.get("verdict") or "").upper():
                    errors.append(f"{case_id}:{cid}: claims_metadata verdict mismatch")
                if cm_c.get("claim_role") != ev_c.get("claim_role") or cm_c.get("parent_claim_id") != ev_c.get("parent_claim_id"):
                    errors.append(f"{case_id}:{cid}: claims_metadata role/parent mismatch")

    paired_trials = inter.get("paired_trials") or {}
    req_pt_blocks = case_meta.get("expected_paired_trial_blocks")
    pt_contract_map = req_pt_blocks if isinstance(req_pt_blocks, dict) else {}
    if isinstance(req_pt_blocks, dict):
        for req_blk in sorted(pt_contract_map.keys()):
            if req_blk not in paired_trials:
                errors.append(f"{case_id}: missing required paired_trials block {req_blk!r}")
    elif isinstance(req_pt_blocks, list) and req_pt_blocks:
        for req_blk in req_pt_blocks:
            if req_blk not in paired_trials:
                errors.append(f"{case_id}: missing required paired_trials block {req_blk!r}")
    elif any(k.endswith("_trials") and isinstance(v, list) for k, v in metrics.items()) and not paired_trials:
        errors.append(f"{case_id}: audit_metrics.json contains trial arrays but paired_trials is empty")

    fastrsf_cfg = (inter.get("model_settings_and_seeds") or {}).get("prognostic_matched_fastrsf") or {}
    for bname, block in paired_trials.items():
        rows = block.get("rows") or []
        blk_contract = pt_contract_map.get(bname) or {}
        exp_cnt = blk_contract.get("expected_row_count", block.get("expected_row_count"))
        if not rows or (exp_cnt is not None and len(rows) != int(exp_cnt)):
            errors.append(f"{case_id}:{bname}: unexpected row count {len(rows)}")
            continue
        req_row_keys = set(blk_contract.get("required_row_keys") or [])
        exp_seeds = None
        if "real" in bname and isinstance(fastrsf_cfg.get("per_split_model_seeds"), list):
            exp_seeds = [int(s) for s in fastrsf_cfg["per_split_model_seeds"]]
        elif ("gaussian" in bname or "noise" in bname) and isinstance(fastrsf_cfg.get("per_trial_model_seeds"), list):
            exp_seeds = [int(s) for s in fastrsf_cfg["per_trial_model_seeds"]]
        if exp_seeds is not None and [r.get("model_seed") for r in rows] != exp_seeds:
            errors.append(f"{case_id}:{bname}: model_seed sequence does not match experiment design")
        seen_idx, seen_seeds = set(), set()
        for r_idx, r in enumerate(rows):
            if req_row_keys:
                cox_null_k = {"ridge_cox_c", "l1_cox_c"}
                missing_rk = sorted(k for k in req_row_keys if (k not in r) or (r[k] is None and k not in cox_null_k))
                if missing_rk:
                    errors.append(f"{case_id}:{bname}[{r_idx}]: missing required row key(s) {missing_rk}")
            bad_rk = sorted(set(r.keys()) - ALLOWED_TRIAL_ROW_KEYS)
            if bad_rk:
                errors.append(f"{case_id}:{bname}[{r_idx}]: disallowed row keys {bad_rk}")
            for sk, stk in (("ridge_cox_c", "ridge_fit_status"), ("l1_cox_c", "l1_fit_status")):
                if sk in r or stk in r:
                    st_v = r.get(stk)
                    if not isinstance(st_v, str) or st_v not in ALLOWED_COX_FIT_STATUSES:
                        errors.append(f"{case_id}:{bname}[{r_idx}]: invalid {stk} ({st_v!r})")
                    elif st_v == "constant_prediction_failed":
                        if r.get(sk) is not None:
                            errors.append(f"{case_id}:{bname}[{r_idx}]: {stk}='constant_prediction_failed' requires {sk}=null")
                    elif r.get(sk) is None or not _is_finite_num(r.get(sk)):
                        errors.append(f"{case_id}:{bname}[{r_idx}]: {stk}={st_v!r} requires finite {sk}")
            for ik in ("split_index", "trial_index", "model_seed", "train_n", "train_events", "test_n", "test_events", "ridge_convergence_failures", "ridge_warning_count", "l1_convergence_failures", "l1_warning_count"):
                if ik in r and (not isinstance(r[ik], int) or isinstance(r[ik], bool)):
                    errors.append(f"{case_id}:{bname}[{r_idx}]: {ik} must be int")
            for nk in ("baseline_score", "comparator_score", "paired_diff", "rsf_all147_c", "rsf_oob_topk_c", "rsf_test_informed_topk_c", "paired_diff_test_minus_oob", "ridge_penalizer_used", "ridge_l1_ratio_used", "l1_penalizer_used", "l1_l1_ratio_used"):
                if nk in r and not _is_finite_num(r[nk]):
                    errors.append(f"{case_id}:{bname}[{r_idx}]: {nk} must be finite num")
            for bk in ("ridge_fallback_used", "l1_fallback_used"):
                if bk in r and not isinstance(r[bk], bool):
                    errors.append(f"{case_id}:{bname}[{r_idx}]: {bk} must be bool")
            iv = r.get("split_index") if "split_index" in r else r.get("trial_index")
            if not isinstance(iv, int) or isinstance(iv, bool):
                errors.append(f"{case_id}:{bname}[{r_idx}]: missing or non-int split/trial index")
            elif iv in seen_idx or r.get("model_seed") in seen_seeds:
                errors.append(f"{case_id}:{bname}[{r_idx}]: duplicate index or seed")
            if isinstance(iv, int):
                seen_idx.add(iv)
            seen_seeds.add(r.get("model_seed"))
            if block.get("expected_total_n_per_row") is not None and (r["train_n"] + r["test_n"]) != block["expected_total_n_per_row"]:
                errors.append(f"{case_id}:{bname}[{r_idx}]: train_n+test_n mismatch")
            if block.get("expected_test_n_per_row") is not None and r["test_n"] != block["expected_test_n_per_row"]:
                errors.append(f"{case_id}:{bname}[{r_idx}]: test_n ({r['test_n']}) != {block['expected_test_n_per_row']}")
            if block.get("expected_total_n_per_row") is not None and block.get("expected_test_n_per_row") is not None:
                exp_tr_n = int(block["expected_total_n_per_row"]) - int(block["expected_test_n_per_row"])
                if r["train_n"] != exp_tr_n:
                    errors.append(f"{case_id}:{bname}[{r_idx}]: train_n ({r['train_n']}) != {exp_tr_n}")
            if block.get("expected_total_events_per_row") is not None and (r["train_events"] + r["test_events"]) != block["expected_total_events_per_row"]:
                errors.append(f"{case_id}:{bname}[{r_idx}]: train_events+test_events mismatch")
            if block.get("expected_test_events_per_row") is not None and r["test_events"] != block["expected_test_events_per_row"]:
                errors.append(f"{case_id}:{bname}[{r_idx}]: test_events ({r['test_events']}) != {block['expected_test_events_per_row']}")
            if "rsf_test_informed_topk_c" in r and "rsf_oob_topk_c" in r and "paired_diff_test_minus_oob" in r:
                if abs((float(r["rsf_test_informed_topk_c"]) - float(r["rsf_oob_topk_c"])) - float(r["paired_diff_test_minus_oob"])) > 2e-6:
                    errors.append(f"{case_id}:{bname}[{r_idx}]: paired_diff != test - oob")
        valid_cox_statuses = ALLOWED_COX_FIT_STATUSES - {"constant_prediction_failed"}
        is_contracted_non_cox = bool(req_row_keys) and not (req_row_keys & COX_ROW_KEYS)
        any_row_has_cox = any(bool(set(r.keys()) & COX_ROW_KEYS) for r in rows)
        if is_contracted_non_cox and any_row_has_cox:
            for r_i, r in enumerate(rows):
                bad_cx = sorted(set(r.keys()) & COX_ROW_KEYS)
                if bad_cx:
                    errors.append(f"{case_id}:{bname}[{r_i}]: Cox field(s) {bad_cx} disallowed in non-Cox block")
        has_cox_rows = (not is_contracted_non_cox) and (bool(req_row_keys & COX_ROW_KEYS) or any_row_has_cox)
        if has_cox_rows:
            for r_i, r in enumerate(rows):
                for req_ck in ("ridge_fit_status", "ridge_cox_c", "l1_fit_status", "l1_cox_c"):
                    if req_ck not in r:
                        errors.append(f"{case_id}:{bname}[{r_i}]: Cox block missing required field {req_ck!r}")
            if not isinstance(cf_chk, dict) or not cf_chk:
                errors.append(f"{case_id}: Cox rows present in {bname} but convergence_and_fallbacks is missing or empty")
            else:
                obs_counts = {
                    "ridge_valid_fits": sum(1 for r in rows if isinstance(r.get("ridge_fit_status"), str) and r.get("ridge_fit_status") in valid_cox_statuses),
                    "ridge_failed_fits": sum(1 for r in rows if r.get("ridge_fit_status") == "constant_prediction_failed"),
                    "l1_valid_fits": sum(1 for r in rows if isinstance(r.get("l1_fit_status"), str) and r.get("l1_fit_status") in valid_cox_statuses),
                    "l1_failed_fits": sum(1 for r in rows if r.get("l1_fit_status") == "constant_prediction_failed"),
                }
                for ck_n, exp_cv in obs_counts.items():
                    if ck_n not in cf_chk or cf_chk[ck_n] is None:
                        errors.append(f"{case_id}: convergence_and_fallbacks missing required Cox count {ck_n!r}")
                    elif cf_chk[ck_n] != exp_cv:
                        errors.append(f"{case_id}: {ck_n} ({cf_chk[ck_n]}) != row count ({exp_cv})")
        sum_b = block.get("summary_metric_bindings") or {}
        if not sum_b:
            errors.append(f"{case_id}:{bname}: missing summary_metric_bindings")
        for col, binding in sum_b.items():
            mkey = binding["metric_key"] if isinstance(binding, dict) else binding
            prec = int(binding.get("precision", 4)) if isinstance(binding, dict) else 4
            if col in ("ridge_cox_c", "l1_cox_c"):
                valid_v = [float(r[col]) for r in rows if r.get(col) is not None]
                if not valid_v:
                    if metrics.get(mkey) is not None:
                        errors.append(f"{case_id}:{bname}: zero valid fits for {col} requires {mkey}=null")
                else:
                    mean_val = round(sum(valid_v) / len(valid_v), prec)
                    if metrics.get(mkey) is None or abs(mean_val - float(metrics[mkey])) > 1e-12:
                        errors.append(f"{case_id}:{bname}: exact rounded valid-fit mean({col})={mean_val} != {metrics.get(mkey)}")
            else:
                mean_val = round(sum(float(r[col]) for r in rows) / len(rows), prec)
                if abs(mean_val - float(metrics[mkey])) > 1e-12:
                    errors.append(f"{case_id}:{bname}: exact rounded mean({col})={mean_val} != {metrics[mkey]}")
        for col, binding in (block.get("median_metric_bindings") or {}).items():
            mkey = binding["metric_key"] if isinstance(binding, dict) else binding
            prec = int(binding.get("precision", 6)) if isinstance(binding, dict) else 6
            vals = sorted(float(r[col]) for r in rows)
            mid = len(vals) // 2
            med = vals[mid] if len(vals) % 2 == 1 else 0.5 * (vals[mid - 1] + vals[mid])
            if abs(round(med, prec) - float(metrics[mkey])) > 1e-12:
                errors.append(f"{case_id}:{bname}: exact rounded median({col}) mismatch")
        for col, mkey in (block.get("win_count_bindings") or {}).items():
            wins = sum(1 for r in rows if float(r[col]) > 0.0)
            if int(metrics[mkey]) != wins:
                errors.append(f"{case_id}:{bname}: win count {wins} != {metrics[mkey]}")
        for col, arr_k in (block.get("trial_array_bindings") or {}).items():
            arr = metrics.get(arr_k) or []
            if len(arr) != len(rows) or any(abs(float(a) - float(r[col])) > 2e-6 for a, r in zip(arr, rows)):
                errors.append(f"{case_id}:{bname}: trial array {arr_k} disagrees with paired rows")

    # Exact PDF presence & extracted PDF brief anchor verification
    exp_pdf = case_meta.get("expected_pdf")
    if exp_pdf:
        actual_pdfs = sorted(p.name for p in case_dir.glob("*.pdf"))
        if actual_pdfs != [exp_pdf]:
            errors.append(f"{slug}: PDF files {actual_pdfs} != expected [{exp_pdf!r}]")
        pdf_fp = case_dir / exp_pdf
        if pdf_fp.is_file():
            try:
                from pypdf import PdfReader
                pdf_txt = re.sub(r"\s+", " ", " ".join((pg.extract_text() or "") for pg in PdfReader(str(pdf_fp)).pages))
                for claim in claims:
                    for anchor in claim.get("brief_anchors") or []:
                        if str(anchor) not in pdf_txt:
                            errors.append(f"{slug}/{exp_pdf}: brief anchor {anchor!r} missing from extracted PDF text")
            except Exception as exc:
                errors.append(f"{slug}/{exp_pdf}: PDF text extraction failed ({exc})")

    # Figures inventory, exact PNG file set, and SHA-256/dimension verification
    exp_figs = case_meta.get("expected_figures") or []
    exp_hashes = case_meta.get("expected_figure_hashes") or {}
    fig_dir = case_dir / "figures"
    fig_man_path = fig_dir / "manifest.json"
    fig_man_by_name = {}
    if fig_man_path.is_file():
        fm_raw = json.loads(fig_man_path.read_text(encoding="utf-8"))
        fm_items = fm_raw.get("figures", fm_raw) if isinstance(fm_raw, dict) else fm_raw
        fig_man_by_name = {str(it.get("filename") or ""): it for it in fm_items}
    if exp_figs:
        disk_all_figs = sorted(p.name for p in fig_dir.iterdir() if p.is_file()) if fig_dir.is_dir() else []
        if disk_all_figs != sorted(["manifest.json", *exp_figs]):
            errors.append(f"{slug}/figures: directory entries {disk_all_figs} != expected {sorted(['manifest.json', *exp_figs])}")
    for ef in exp_figs:
        fpath = fig_dir / ef
        if not fpath.is_file():
            errors.append(f"{slug}/figures/{ef}: missing expected figure")
        else:
            actual_sha = hashlib.sha256(fpath.read_bytes()).hexdigest()
            if ef in exp_hashes and actual_sha != exp_hashes[ef]:
                errors.append(f"{slug}/figures/{ef}: SHA-256 mismatch vs publication_inventory.json")
            fm_it = fig_man_by_name.get(ef) or {}
            if fm_it.get("sha256") and actual_sha != fm_it["sha256"]:
                errors.append(f"{slug}/figures/{ef}: SHA-256 mismatch vs figures/manifest.json")
            w, h = _png_dims(fpath)
            if fm_it.get("width") and fm_it.get("height") and (w, h) != (int(fm_it["width"]), int(fm_it["height"])):
                errors.append(f"{slug}/figures/{ef}: dimensions {(w, h)} != manifest")
        if ef not in readme:
            errors.append(f"{slug}/README.md: missing link to {ef}")

    # Analysis notebook import & contextual stream check
    known_strs = {f"{float(v):.3f}" for v in metrics.values() if _is_finite_num(v)}
    known_strs |= {s[:5] for s in re.findall(r"\b0\.\d{3,6}\b", json.dumps(inter))}
    nb = json.loads((case_dir / "analysis.ipynb").read_text(encoding="utf-8"))
    imports_repro = False
    for idx, cell in enumerate(nb.get("cells") or []):
        if cell.get("cell_type") != "code":
            continue
        if cell.get("execution_count") is None:
            errors.append(f"{slug}/analysis.ipynb: cell {idx} unexecuted")
        tree = ast.parse("".join(cell.get("source") or []))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import) and any(a.name == "reproduce_audit" for a in node.names):
                imports_repro = True
            elif isinstance(node, ast.ImportFrom) and node.module == "reproduce_audit":
                imports_repro = True
        for out in cell.get("outputs") or []:
            if out.get("output_type") == "stream":
                stxt = "".join(out.get("text") or [])
                for mh in re.finditer(r"\b(?:C|C-index|AUROC)\s*=\s*(0\.\d{3,6}|1\.000)\b", stxt):
                    if mh.group(1)[:5] not in known_strs:
                        errors.append(f"{slug}/analysis.ipynb cell {idx}: untraced stream claim {mh.group(0)!r}")
                if "prog_repro_c" in metrics and _is_finite_num(metrics["prog_repro_c"]):
                    for cm in re.finditer(r"saved\s+prognostic\s+(?:harrell\s+)?(?:c|c-index)\s*[:=]\s*(0\.\d{3,6}|1\.000)", stxt, flags=re.I):
                        if abs(float(cm.group(1)) - float(metrics["prog_repro_c"])) > 1e-3:
                            errors.append(f"{slug}/analysis.ipynb cell {idx}: contextual stream claim {cm.group(0)!r} contradicts prog_repro_c")
                if "diag_ext2_auc" in metrics and _is_finite_num(metrics["diag_ext2_auc"]):
                    for cm in re.finditer(r"(?:saved\s+)?external\s+(?:cohort\s*2\s+)?(?:10-dm\s+)?auroc\s*[:=]\s*(0\.\d{3,6}|1\.000)", stxt, flags=re.I):
                        if abs(float(cm.group(1)) - float(metrics["diag_ext2_auc"])) > 1e-3:
                            errors.append(f"{slug}/analysis.ipynb cell {idx}: contextual stream claim {cm.group(0)!r} contradicts diag_ext2_auc")
            elif out.get("output_type") in ("execute_result", "display_data"):
                odata = out.get("data") or {}
                if "image/png" in odata:
                    errors.append(f"{slug}/analysis.ipynb cell {idx}: inline image/png output disallowed in tabular analysis.ipynb")
                html_raw = "".join(odata.get("text/html") or []) if isinstance(odata.get("text/html"), list) else str(odata.get("text/html") or "")
                plain_raw = "".join(odata.get("text/plain") or []) if isinstance(odata.get("text/plain"), list) else str(odata.get("text/plain") or "")
                html_nostyle = re.sub(r"<style.*?</style>", " ", html_raw, flags=re.S | re.I)
                html_txt = re.sub(r"<[^>]+>", " ", html_nostyle)
                rendered_txt = html_txt + "\n" + plain_raw
                if "prog_repro_c" in metrics and _is_finite_num(metrics["prog_repro_c"]):
                    for tr_m in re.finditer(r"<tr\b[^>]*>(.*?)</tr>", html_nostyle, flags=re.S | re.I):
                        row_txt = re.sub(r"<[^>]+>", " ", tr_m.group(1))
                        if re.search(r"harrell\s+c-?index", row_txt, flags=re.I):
                            for val_m in re.finditer(r"\b(0\.\d{3,6}|1\.0{3,6})\b", row_txt):
                                if abs(float(val_m.group(1)) - float(metrics["prog_repro_c"])) > 1e-3:
                                    errors.append(f"{slug}/analysis.ipynb cell {idx}: HTML table row Harrell C {val_m.group(1)} contradicts prog_repro_c")
                    for hm in re.finditer(r"harrell\s+c-?index[^0-9]{1,40}(0\.\d{3,6}|1\.0{3,6})", rendered_txt, flags=re.I):
                        if abs(float(hm.group(1)) - float(metrics["prog_repro_c"])) > 1e-3:
                            errors.append(f"{slug}/analysis.ipynb cell {idx}: display/HTML Harrell C {hm.group(1)} contradicts prog_repro_c")
                if html_raw and plain_raw and "..." not in plain_raw:
                    html_nums = sorted(re.findall(r"\b\d+\.\d{4,6}\b", html_txt))
                    plain_nums = sorted(re.findall(r"\b\d+\.\d{4,6}\b", plain_raw))
                    if html_nums and plain_nums and html_nums != plain_nums:
                        errors.append(f"{slug}/analysis.ipynb cell {idx}: text/html numeric values disagree with text/plain")
    if not imports_repro:
        errors.append(f"{slug}/analysis.ipynb: does not import reproduce_audit")

    # Static contextual check on explore.ipynb display outputs
    explore_nb_p = case_dir / "explore.ipynb"
    if explore_nb_p.is_file():
        exp_nb = json.loads(explore_nb_p.read_text(encoding="utf-8"))
        for ec_i, ecell in enumerate(exp_nb.get("cells") or []):
            if ecell.get("cell_type") != "code":
                continue
            for eout in ecell.get("outputs") or []:
                if eout.get("output_type") in ("execute_result", "display_data"):
                    edata = eout.get("data") or {}
                    eh_raw = "".join(edata.get("text/html") or []) if isinstance(edata.get("text/html"), list) else str(edata.get("text/html") or "")
                    ep_raw = "".join(edata.get("text/plain") or []) if isinstance(edata.get("text/plain"), list) else str(edata.get("text/plain") or "")
                    erend = re.sub(r"<[^>]+>", " ", re.sub(r"<style.*?</style>", " ", eh_raw, flags=re.S | re.I)) + "\n" + ep_raw
                    if "prog_repro_c" in metrics and _is_finite_num(metrics["prog_repro_c"]):
                        for hm in re.finditer(r"harrell\s+c(?:-?index)?[^0-9]{1,40}(0\.\d{3,6}|1\.0{3,6})", erend, flags=re.I):
                            if abs(float(hm.group(1)) - float(metrics["prog_repro_c"])) > 1e-3:
                                errors.append(f"{slug}/explore.ipynb cell {ec_i}: display output Harrell C {hm.group(1)} contradicts prog_repro_c")

    if with_data:
        data_dir = REPO_ROOT / "data" / case_id
        if not data_dir.is_dir():
            errors.append(f"{case_id}: --with-data requested but data/{case_id} does not exist")
            return errors
        # 1. Verify every manifest file checksum before executing
        if not manifest_entries:
            errors.append(f"{case_id}: no manifest entries found for --with-data verification")
            return errors
        for entry in manifest_entries:
            fp = data_dir / entry["relative_path"]
            if not fp.is_file():
                errors.append(f"{case_id}: missing raw data file {entry['relative_path']}")
                return errors
            actual_sha = _sha256_file_dedup(fp)
            if entry.get("sha256") and actual_sha != entry["sha256"]:
                errors.append(f"{case_id}: SHA-256 mismatch on {entry['relative_path']}")
                return errors
        # 2. Run reproduction, notebooks, and figures in an isolated temp copy; compare to immutable refs
        with tempfile.TemporaryDirectory(prefix=f"verify_{case_id}_") as td:
            iso_root = Path(td)
            iso_case = iso_root / slug
            shutil.copytree(case_dir, iso_case)
            shutil.copy2(REPO_ROOT / "data_manifest.json", iso_root / "data_manifest.json")
            # Remove copied outputs so regeneration must produce fresh non-empty files
            (iso_case / "audit_metrics.json").unlink()
            (iso_case / "intermediate_results.json").unlink()
            env = dict(
                os.environ,
                DATA_DIR=str(data_dir),
                MPLBACKEND="Agg",
                MPLCONFIGDIR=str(iso_root / "mpl"),
                OPENBLAS_NUM_THREADS="1",
                VECLIB_MAXIMUM_THREADS="1",
                OMP_NUM_THREADS="1",
                MKL_NUM_THREADS="1",
                NUMEXPR_NUM_THREADS="1",
            )

            r1 = subprocess.run([sys.executable, "-B", str(iso_case / "reproduce_audit.py")], cwd=str(iso_case), env=env, capture_output=True, text=True)
            if r1.returncode != 0:
                errors.append(f"{case_id}/reproduce_audit.py failed: {r1.stderr or r1.stdout}")
                return errors
            if not (iso_case / "audit_metrics.json").is_file() or not (iso_case / "intermediate_results.json").is_file():
                errors.append(f"{case_id}/reproduce_audit.py did not regenerate audit_metrics.json and intermediate_results.json")
                return errors
            fresh_metrics = json.loads((iso_case / "audit_metrics.json").read_text(encoding="utf-8"))
            fresh_inter = json.loads((iso_case / "intermediate_results.json").read_text(encoding="utf-8"))
            if not fresh_metrics or not fresh_inter:
                errors.append(f"{case_id}: regenerated JSON artifacts are empty")
                return errors
            use_locked = bool(strict_tol or _is_reference_env())
            active_tol = locked_tol if use_locked else cross_tol
            tol_label = f"locked_tol={locked_tol:g}" if use_locked else f"cross_tol={cross_tol:g}"
            print(
                f"[{case_id}] --with-data tolerance mode: {tol_label} "
                f"({platform.system()} {platform.machine()}, Python {sys.version_info.major}.{sys.version_info.minor})",
                flush=True,
            )
            errors.extend(_compare_values(metrics, fresh_metrics, path=f"{case_id}.regen.audit_metrics", tol=active_tol))
            errors.extend(_compare_values(inter, fresh_inter, path=f"{case_id}.regen.intermediate_results", tol=active_tol))

            for nb_name in ("analysis.ipynb", "explore.ipynb"):
                cap_path = iso_root / f"{nb_name}.captured.json"
                r_nb = subprocess.run([sys.executable, "-B", "-c", _ISOLATED_NB_RUNNER, str(iso_case / nb_name), str(cap_path)], cwd=str(iso_case), env=env, capture_output=True, text=True)
                if r_nb.returncode != 0:
                    errors.append(f"{case_id}/{nb_name} isolated execution failed: {r_nb.stderr or r_nb.stdout}")
                elif cap_path.is_file():
                    import base64 as _b64, io as _io
                    from PIL import Image as _PILImage
                    saved_nb = json.loads((case_dir / nb_name).read_text(encoding="utf-8"))
                    cap_by_idx = {c["cell_index"]: c["outputs"] for c in json.loads(cap_path.read_text(encoding="utf-8"))}
                    for c_idx, cell in enumerate(saved_nb.get("cells") or []):
                        if cell.get("cell_type") != "code":
                            continue
                        saved_outs = cell.get("outputs") or []
                        live_outs = cap_by_idx.get(c_idx, [])
                        saved_types = [o.get("output_type") for o in saved_outs]
                        live_types = [o.get("output_type") for o in live_outs]
                        if saved_types != live_types:
                            errors.append(f"{case_id}/{nb_name} cell {c_idx}: saved output sequence {saved_types} != live {live_types}")
                            continue
                        for o_i, (so, lo) in enumerate(zip(saved_outs, live_outs)):
                            ot = so.get("output_type")
                            if ot == "stream":
                                if so.get("name") != lo.get("name", "stdout"):
                                    errors.append(f"{case_id}/{nb_name} cell {c_idx}[{o_i}]: stream name {so.get('name')!r} != {lo.get('name')!r}")
                                st = _normalize_nb_text("".join(so.get("text") or []))
                                lt = _normalize_nb_text(str(lo.get("text") or ""))
                                if st != lt:
                                    errors.append(f"{case_id}/{nb_name} cell {c_idx}[{o_i}]: saved stdout differs from isolated execution")
                            elif ot == "execute_result":
                                sd = so.get("data") or {}
                                if sorted(sd.keys()) != list(lo.get("mimes") or []):
                                    errors.append(f"{case_id}/{nb_name} cell {c_idx}[{o_i}]: execute_result MIME keys {sorted(sd.keys())} != live {lo.get('mimes')}")
                                sh = _normalize_nb_text("".join(sd.get("text/html") or []) if isinstance(sd.get("text/html"), list) else str(sd.get("text/html") or ""))
                                lh = _normalize_nb_text(str(lo.get("html") or ""))
                                if sh != lh:
                                    errors.append(f"{case_id}/{nb_name} cell {c_idx}[{o_i}]: saved execute_result HTML differs from isolated execution")
                                sp = _normalize_nb_text("".join(sd.get("text/plain") or []) if isinstance(sd.get("text/plain"), list) else str(sd.get("text/plain") or ""))
                                lp = _normalize_nb_text(str(lo.get("plain") or ""))
                                if sp != lp:
                                    errors.append(f"{case_id}/{nb_name} cell {c_idx}[{o_i}]: saved execute_result text/plain differs from isolated execution")
                            elif ot == "display_data":
                                sd = so.get("data") or {}
                                if sorted(sd.keys()) != list(lo.get("mimes") or []):
                                    errors.append(f"{case_id}/{nb_name} cell {c_idx}[{o_i}]: display_data MIME keys {sorted(sd.keys())} != live {lo.get('mimes')}")
                                sp = _normalize_nb_text("".join(sd.get("text/plain") or []) if isinstance(sd.get("text/plain"), list) else str(sd.get("text/plain") or ""))
                                lp = _normalize_nb_text(str(lo.get("plain") or ""))
                                if sp != lp:
                                    errors.append(f"{case_id}/{nb_name} cell {c_idx}[{o_i}]: display_data text/plain differs from isolated execution")
                                sb64 = sd.get("image/png")
                                lb64 = lo.get("png_b64")
                                if bool(sb64) != bool(lb64):
                                    errors.append(f"{case_id}/{nb_name} cell {c_idx}[{o_i}]: display_data image/png presence mismatch")
                                elif sb64 and lb64:
                                    s_img = _PILImage.open(_io.BytesIO(_b64.b64decode(sb64))).convert("RGBA")
                                    l_img = _PILImage.open(_io.BytesIO(_b64.b64decode(lb64))).convert("RGBA")
                                    if s_img.size != l_img.size or s_img.tobytes() != l_img.tobytes():
                                        errors.append(f"{case_id}/{nb_name} cell {c_idx}[{o_i}]: inline display_data PNG RGBA pixels differ from isolated execution")

            if (iso_case / "make_figures.py").is_file():
                shutil.rmtree(iso_case / "figures", ignore_errors=True)
                r_fg = subprocess.run([sys.executable, "-B", str(iso_case / "make_figures.py")], cwd=str(iso_case), env=env, capture_output=True, text=True)
                if r_fg.returncode != 0:
                    errors.append(f"{case_id}/make_figures.py failed: {r_fg.stderr or r_fg.stdout}")
                else:
                    from PIL import Image
                    for ef in exp_figs:
                        ref_fp = case_dir / "figures" / ef
                        new_fp = iso_case / "figures" / ef
                        if not new_fp.is_file():
                            errors.append(f"{case_id}: isolated make_figures.py did not regenerate {ef}")
                        else:
                            ref_img = Image.open(ref_fp).convert("RGBA")
                            new_img = Image.open(new_fp).convert("RGBA")
                            if ref_img.size != new_img.size or ref_img.tobytes() != new_img.tobytes():
                                errors.append(f"{case_id}/figures/{ef}: decoded RGBA pixels/dimensions differ from freshly regenerated figure")
    return errors


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify public audit repository hygiene and claim traceability.")
    parser.add_argument("--case", action="append", default=None, help="Restrict case checks to specific case_id(s)")
    parser.add_argument("--with-data", action="store_true", help="Verify raw SHA-256s and re-run scripts/notebooks/figures in isolation")
    parser.add_argument("--strict-tol", action="store_true", help="Force locked_env_abs_tol (1e-6) during --with-data verification regardless of platform")
    parser.add_argument(
        "--jobs",
        "-j",
        type=int,
        default=None,
        help="Parallel workers for --with-data isolated case replay (default: min(4, cpu_count) when --with-data is set, else 1)",
    )
    args = parser.parse_args()

    inv_path = REPO_ROOT / "publication_inventory.json"
    if not inv_path.is_file():
        print("Publication verification FAILED: missing publication_inventory.json", file=sys.stderr)
        sys.exit(1)
    inventory = json.loads(inv_path.read_text(encoding="utf-8"))
    if inventory.get("schema_version") != PUBLIC_INVENTORY_SCHEMA_VERSION:
        print("Publication verification FAILED: invalid publication_inventory.json schema_version", file=sys.stderr)
        sys.exit(1)

    errors = _check_repo_hygiene(REPO_ROOT, inventory)
    # Validate registered_slate, expected_scorecard_counts, and root README.md consistency
    _slate = inventory.get("registered_slate")
    _sc_counts = inventory.get("expected_scorecard_counts")
    _is_pilot = bool(inventory.get("is_filtered_pilot"))
    _tot_reg = inventory.get("total_registered_slate")
    _exp_subst = inventory.get("expected_substantive_cases") or {}
    _exp_abst = inventory.get("expected_abstention_cases") or {}
    _rm_p = REPO_ROOT / "README.md"
    _rm = _rm_p.read_text(encoding="utf-8") if _rm_p.is_file() else ""
    _needs_slate = (
        (_slate is not None) != (_sc_counts is not None)
        or ((not _is_pilot) and isinstance(_tot_reg, int) and _tot_reg != len(_exp_subst) + len(_exp_abst))
        or ("## Calibration Scorecard" in _rm)
        or ("## Abstentions & Staging Log" in _rm)
    )
    if _needs_slate and (_slate is None or _sc_counts is None):
        errors.append("publication_inventory.json: registered_slate and expected_scorecard_counts are both required")
    elif _slate is not None:
        if not isinstance(_slate, dict) or not _slate:
            errors.append("publication_inventory.json: registered_slate must be a non-empty dict")
        else:
            if not _is_pilot and isinstance(_tot_reg, int) and len(_slate) != _tot_reg:
                errors.append(f"publication_inventory.json: registered_slate has {len(_slate)} entries != {_tot_reg}")
            _s_ids, _p_ids, _a_ids = set(), set(), set()
            for _cid, _ent in sorted(_slate.items()):
                if not isinstance(_ent, dict):
                    errors.append(f"registered_slate.{_cid}: expected dict")
                    continue
                _disp = _ent.get("disposition")
                _verd = str(_ent.get("verdict") or "").upper()
                if _disp == "substantive":
                    _s_ids.add(_cid)
                    if _verd not in {"HOLDS", "FRAGILE", "INVALIDATED"}:
                        errors.append(f"registered_slate.{_cid}: invalid substantive verdict {_verd!r}")
                    _slug = str((_exp_subst.get(_cid) or {}).get("export_slug") or _cid)
                    _ev_p = REPO_ROOT / _slug / "evidence.json"
                    if _ev_p.is_file():
                        _ev_v = str((json.loads(_ev_p.read_text(encoding="utf-8")).get("verdict") or {}).get("final_verdict") or "").upper()
                        if _ev_v != _verd:
                            errors.append(f"registered_slate.{_cid}: verdict {_verd!r} != {_slug}/evidence.json verdict {_ev_v!r}")
                elif _disp == "pending_dossier":
                    _p_ids.add(_cid)
                    if _verd not in {"HOLDS", "FRAGILE", "INVALIDATED"}:
                        errors.append(f"registered_slate.{_cid}: invalid pending_dossier verdict {_verd!r}")
                elif _disp == "abstention":
                    _a_ids.add(_cid)
                    if _verd not in {"UNDERSPECIFIED_CANNOT_DECIDE", "UNVERIFIED", "ABSTAINED"}:
                        errors.append(f"registered_slate.{_cid}: invalid abstention verdict {_verd!r}")
                    if not isinstance(_ent.get("reason"), str) or not _ent["reason"].strip():
                        errors.append(f"registered_slate.{_cid}: abstention missing reason")
                else:
                    errors.append(f"registered_slate.{_cid}: invalid disposition {_disp!r}")
            if _s_ids != set(_exp_subst.keys()):
                errors.append(f"registered_slate substantive IDs {sorted(_s_ids)} != expected_substantive_cases")
            _all_s = _s_ids | _p_ids
            if isinstance(_sc_counts, dict):
                _calc = {
                    "substantive_total": len(_all_s),
                    "abstention_total": len(_a_ids),
                    "HOLDS": sum(1 for c in _all_s if str(_slate[c].get("verdict")).upper() == "HOLDS"),
                    "FRAGILE": sum(1 for c in _all_s if str(_slate[c].get("verdict")).upper() == "FRAGILE"),
                    "INVALIDATED": sum(1 for c in _all_s if str(_slate[c].get("verdict")).upper() == "INVALIDATED"),
                    "abstained_or_unverified": len(_a_ids),
                }
                if "completed_dossier_total" in _sc_counts:
                    _calc["completed_dossier_total"] = len(_s_ids)
                if "pending_dossier_total" in _sc_counts:
                    _calc["pending_dossier_total"] = len(_p_ids)
                for _k, _v in _calc.items():
                    if _sc_counts.get(_k) != _v:
                        errors.append(f"expected_scorecard_counts.{_k} ({_sc_counts.get(_k)}) != {_v}")
                if _rm:
                    if "## Calibration Scorecard" in _rm or "Outcome breakdown" in _rm:
                        for _lbl in ("HOLDS", "FRAGILE", "INVALIDATED"):
                            if f"**{_sc_counts[_lbl]} `{_lbl}`**" not in _rm:
                                errors.append(f"README.md: missing expected scorecard count '**{_sc_counts[_lbl]} `{_lbl}`**'")
                    if "Outcome breakdown" in _rm and f"**{_sc_counts['abstained_or_unverified']} Abstained" not in _rm:
                        errors.append(f"README.md: missing expected abstained count '**{_sc_counts['abstained_or_unverified']} Abstained'")
                    if "## Calibration Scorecard" in _rm:
                        _rt = _sc_counts.get("registered_total", _tot_reg)
                        _st = _sc_counts["substantive_total"]
                        _at = _sc_counts["abstention_total"]
                        _it = _sc_counts["INVALIDATED"]
                        for _tok in (
                            f"**Registered studies:** **{_rt}**",
                            f"**Substantive coverage:** **{_st} / {_rt}**",
                            f"**{_at}** abstained / unverified",
                            f"**Observed invalidations:** **`{_it} / {max(_st, 1)}`**",
                            f"(**`{_it} / {_rt}`**",
                        ):
                            if _tok not in _rm:
                                errors.append(f"README.md: Calibration Scorecard missing expected token {_tok!r}")
                    for _cid in sorted(_s_ids):
                        _ev = str(_slate[_cid]["verdict"]).upper()
                        _sr = re.search(
                            rf"^\|\s*`{re.escape(_cid)}`\s*\|(?:[^|\n]*\|){{1,3}}\s*\*\*([A-Z_ \u2014-]+)\*\*\s*\|",
                            _rm,
                            flags=re.M,
                        )
                        if not _sr:
                            errors.append(f"README.md: missing substantive dossier table row for {_cid}")
                        else:
                            _gv = _sr.group(1).strip()
                            _av = {_ev}
                            if str(inventory.get("cluster_id") or "") == "clinical_ml_biomarkers_v1" and _cid == "case_04" and _ev == "INVALIDATED":
                                _av.add("MIXED EVIDENCE \u2014 PROGNOSTIC VALIDATION INVALIDATED")
                            if _gv not in _av:
                                errors.append(f"README.md: substantive row for {_cid} shows {_gv!r} != {_ev!r}")
                    for _cid in sorted(_a_ids):
                        _ev = str(_slate[_cid]["verdict"]).upper()
                        _row_m = re.search(rf"^\|\s*`{re.escape(_cid)}`\s*\|[^|\n]+\|\s*\*\*([A-Z_ -]+)\*\*\s*\|", _rm, flags=re.M)
                        if not _row_m:
                            errors.append(f"README.md: missing abstention table row for {_cid}")
                        elif _row_m.group(1).strip() != _ev:
                            errors.append(f"README.md: abstention row for {_cid} shows {_row_m.group(1).strip()!r} != {_ev!r}")
                        if _cid == "case_04" and "case_04` remains `INVALIDATED`" in _rm:
                            errors.append("README.md: contradictory footnote claims case_04 remains INVALIDATED despite abstention")
    manifest = json.loads((REPO_ROOT / "data_manifest.json").read_text(encoding="utf-8"))

    substantive = inventory.get("expected_substantive_cases") or {}
    abstentions = inventory.get("expected_abstention_cases") or {}
    known_cases = set(substantive.keys()) | set(abstentions.keys())

    slug_to_cid = {str(v.get("export_slug") or k): k for k, v in substantive.items()}
    if args.case:
        raw_selected = [c.strip() for c in args.case if c.strip()]
        selected = []
        for tok in raw_selected:
            if tok in known_cases:
                selected.append(tok)
            elif tok in slug_to_cid:
                selected.append(slug_to_cid[tok])
            elif tok.endswith("_seed") and tok[: -len("_seed")] in known_cases:
                selected.append(tok[: -len("_seed")])
            else:
                selected.append(tok)
        unknown = [c for c in selected if c not in known_cases]
        if unknown:
            print(f"Publication verification FAILED: unknown --case value(s): {', '.join(unknown)}", file=sys.stderr)
            sys.exit(1)
        target_subst = {k: v for k, v in substantive.items() if k in selected}
        target_abst = {k: v for k, v in abstentions.items() if k in selected}
    else:
        target_subst = substantive
        target_abst = abstentions

    for cid, meta in sorted(target_abst.items()):
        for req in meta.get("required_files") or ["README.md"]:
            if not (REPO_ROOT / cid / req).is_file():
                errors.append(f"{cid}: missing required abstention file {req}")
        abst_json = REPO_ROOT / cid / "abstention.json"
        if abst_json.is_file():
            aj = json.loads(abst_json.read_text(encoding="utf-8"))
            errors.extend(_scan_json_recursive(aj, f"{cid}.abstention"))
            bad_ak = sorted(set(aj.keys()) - ALLOWED_ABSTENTION_JSON_KEYS)
            if bad_ak:
                errors.append(f"{cid}/abstention.json: disallowed keys {bad_ak}")
            if aj.get("schema_version") != "public_abstention_v1" or str(aj.get("case_id") or "") != cid:
                errors.append(f"{cid}/abstention.json: invalid schema_version or case_id")
            st_obj = aj.get("study")
            if not isinstance(st_obj, dict) or set(st_obj.keys()) - ALLOWED_STUDY_KEYS or not st_obj:
                errors.append(f"{cid}/abstention.json: invalid or unreviewed keys in study")
            else:
                for sk, sv in st_obj.items():
                    if sk == "pub_year":
                        if not isinstance(sv, int) or isinstance(sv, bool) or not (1900 <= sv <= 2100):
                            errors.append(f"{cid}/abstention.json: study.pub_year must be valid int")
                    elif not isinstance(sv, str) or not sv.strip():
                        errors.append(f"{cid}/abstention.json: study.{sk} must be non-empty str")
            v_obj = aj.get("verdict")
            if not isinstance(v_obj, dict) or set(v_obj.keys()) - {"final_verdict", "badge_label", "substantive_verdict_issued"}:
                errors.append(f"{cid}/abstention.json: invalid verdict object")
            else:
                if v_obj.get("final_verdict") != "UNDERSPECIFIED_CANNOT_DECIDE":
                    errors.append(f"{cid}/abstention.json: final_verdict must be 'UNDERSPECIFIED_CANNOT_DECIDE'")
                if v_obj.get("substantive_verdict_issued") is not False:
                    errors.append(f"{cid}/abstention.json: substantive_verdict_issued must be False")
                if not isinstance(v_obj.get("badge_label"), str) or not v_obj["badge_label"].strip():
                    errors.append(f"{cid}/abstention.json: badge_label must be non-empty str")
            for rs in ("abstention_reason_code", "summary"):
                if not isinstance(aj.get(rs), str) or not aj[rs].strip():
                    errors.append(f"{cid}/abstention.json: {rs} must be non-empty str")
            for rl in ("staged_artifacts_checked", "missing_evidence", "reopening_criteria"):
                lv = aj.get(rl)
                if not isinstance(lv, list) or not lv or any(not isinstance(x, str) or not x.strip() for x in lv):
                    errors.append(f"{cid}/abstention.json: {rl} must be non-empty list[str]")

    expected_traceable = 0
    checked_traceable = 0
    traceable_targets: list[tuple[str, dict[str, Any]]] = []
    for cid, meta in sorted(target_subst.items()):
        slug = meta["export_slug"]
        cdir = REPO_ROOT / slug
        has_traceable_files = any((cdir / fn).is_file() for fn in ("evidence.json", "analysis.ipynb", "intermediate_results.json"))
        if has_traceable_files and not meta.get("traceable"):
            errors.append(f"{cid}: publication_inventory.json sets traceable=false despite traceable artifacts in {slug}/")
        if meta.get("traceable") or has_traceable_files:
            expected_traceable += 1
            checked_traceable += 1
            traceable_targets.append((cid, meta))

    if traceable_targets:
        if args.jobs is not None:
            effective_jobs = max(1, int(args.jobs))
        elif args.with_data:
            effective_jobs = max(1, min(4, os.cpu_count() or 1))
        else:
            effective_jobs = 1

        if effective_jobs > 1 and len(traceable_targets) > 1:
            case_errors_by_id: dict[str, list[str]] = {}
            with concurrent.futures.ThreadPoolExecutor(
                max_workers=min(effective_jobs, len(traceable_targets))
            ) as pool:
                fut_to_cid = {
                    pool.submit(
                        _check_traceable_case,
                        cid,
                        meta,
                        manifest,
                        with_data=args.with_data,
                        strict_tol=args.strict_tol,
                    ): cid
                    for cid, meta in traceable_targets
                }
                for fut in concurrent.futures.as_completed(fut_to_cid):
                    cid = fut_to_cid[fut]
                    case_errors_by_id[cid] = fut.result()
            for cid, _ in traceable_targets:
                errors.extend(case_errors_by_id.get(cid, []))
        else:
            for cid, meta in traceable_targets:
                errors.extend(
                    _check_traceable_case(
                        cid, meta, manifest, with_data=args.with_data, strict_tol=args.strict_tol
                    )
                )

    if target_subst and checked_traceable == 0:
        errors.append("No traceable substantive cases verified (check publication_inventory.json).")

    if errors:
        print(f"Publication verification FAILED ({len(errors)} error(s)):", file=sys.stderr)
        for e in errors:
            print(f"  - {e}", file=sys.stderr)
        sys.exit(1)
    print(
        f"Publication verification PASSED (0 errors; {len(target_subst)} substantive, "
        f"{len(target_abst)} abstention, {checked_traceable} traceable bundle(s))."
    )


if __name__ == "__main__":
    main()
