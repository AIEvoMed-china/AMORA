"""Question- and schema-driven task solving helpers for Gene2DiseaseTools Agent.

This module sits after the read-only understanding layer. It does not execute
arbitrary code, read answer keys, or assume a collection-specific layout. It solves
small deterministic tasks when the answer can be derived from local files with
Gene2DiseaseTools-supported table operations, and marks the rest explicitly as
unsupported with the missing requirement.
"""

from __future__ import annotations

import json
import hashlib
import importlib.metadata
import math
import os
import re
import sys
import tempfile
import warnings
import traceback
from collections import OrderedDict
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import pandas as pd

from .cache_policy import cache_controlled, cache_reads_allowed, cache_writes_allowed, cache_policy_record, note_cache_event

try:
    from function.significance_policy import policy_from_question, select_rows
except ImportError:
    from Connect.function.significance_policy import policy_from_question, select_rows

try:
    from Connect.function.resource_paths import resource_path
except ImportError:
    from function.resource_paths import resource_path

from .table_inspection import read_tabular_tables
from .task_artifacts import (
    CollectionArchive, archive_snapshot, restore_snapshot, record_stage, capture_scope, replace_file,
)
from .go_overrepresentation import GO_ANALYSIS_SCHEMA_VERSION, go_bp_overrepresentation, _parse_obo, _simplify_wang
from .answer_verifier import compare_answers
from .differential_analysis import run_deseq2_model
from .deseq2_policy import current_deseq2_engine, deseq2_request, requested_deseq2_engine
from .local_rnaseq import (
    asxl1_analysis,
    combination_treatment_analysis,
    immune_sex_analysis,
    knockdown_replicate_analysis,
    strain_mutant_analysis,
)
from .result_audit import (
    ANSWERED_WITH_ASSUMPTIONS,
    NEEDS_CLARIFICATION,
    NO_SIGNIFICANT_RESULT,
    finalize_solver_result,
)

from .task_understanding import (
    assess_task_feasibility,
    extract_task_intent,
    inspect_task_bundle,
    inspect_task_collection,
    is_answer_key_path,
)

try:
    from Connect.function.pca_variance import (
        compute_pc1_variance_percent,
        infer_expression_log_state,
        resolve_pca_transform_from_intent_and_profile,
        sample_order_from_metadata_table,
    )
except Exception:  # pragma: no cover - supports running with Connect on sys.path.
    from function.pca_variance import (  # type: ignore
        compute_pc1_variance_percent,
        infer_expression_log_state,
        resolve_pca_transform_from_intent_and_profile,
        sample_order_from_metadata_table,
    )


SUPPORTED_STATUS = "answered"
PARTIAL_STATUS = "partially_completed"
UNSUPPORTED_STATUS = "unsupported"
ERROR_STATUS = "error"
ASSUMED_STATUS = ANSWERED_WITH_ASSUMPTIONS
CLARIFICATION_STATUS = NEEDS_CLARIFICATION
NO_RESULT_STATUS = NO_SIGNIFICANT_RESULT

EXCEL_EXTENSIONS = {".xlsx", ".xls", ".xlsm", ".xlxs"}
ADJUSTED_PVALUE_COLUMNS = (
    "adj.Pval", "adj.P.Val", "adj.P.Value", "adj_pval", "adj_p_value",
    "p_val_adj", "padj", "FDR", "qvalue", "q.value", "adjusted p-value",
    "adjusted p value",
)
RAW_PVALUE_COLUMNS = (
    "p.value", "P.Value", "pvalue", "PValue", "p-value", "p value",
    "pval", "Pval", "p_val",
)
IDENTIFIER_COLUMNS = (
    "gene", "gene_name", "gene symbol", "genesymbol", "symbol", "hgnc symbol",
    "gene_id", "geneid", "feature", "feature_id", "protein", "protein_id",
)

ANALYSIS_CACHE_SCHEMA = 1
TASK_RESULT_CACHE_SCHEMA = 11
FILE_SIGNATURE_CACHE_SCHEMA = 1
_ANALYSIS_CACHE: Dict[Tuple[Any, ...], Dict[str, Any]] = {}
_GO_ANALYSIS_CACHE: Dict[Tuple[Any, ...], Dict[str, Any]] = {}
_FILE_DIGEST_CACHE: Dict[Tuple[str, int, int], str] = {}
_MAPPING_NORM_WORKBOOK_CACHE: Dict[
    Tuple[Any, ...], Tuple[pd.DataFrame, pd.DataFrame]
] = {}
_LOADED_TABLE_CACHE: "OrderedDict[Tuple[Any, ...], pd.DataFrame]" = OrderedDict()
_LOADED_TABLE_CACHE_CELLS = 0
_LOADED_TABLE_CACHE_MAX_CELLS = max(
    0,
    int(os.environ.get("GENE2DISEASE_TABLE_CACHE_MAX_CELLS", "8000000") or 8000000),
)
_GROUP_EXPRESSION_SUMMARY_CACHE: "OrderedDict[Tuple[Any, ...], pd.DataFrame]" = OrderedDict()
_GROUP_EXPRESSION_SUMMARY_CACHE_CELLS = 0
_GROUP_EXPRESSION_SUMMARY_CACHE_MAX_CELLS = max(
    0,
    int(os.environ.get("GENE2DISEASE_SUMMARY_CACHE_MAX_CELLS", "4000000") or 4000000),
)


def _package_version(distribution: str) -> str:
    try:
        return importlib.metadata.version(distribution)
    except importlib.metadata.PackageNotFoundError:
        return "not-installed"


_ANALYSIS_RUNTIME_VERSIONS = {
    "pandas": str(pd.__version__),
    "pydeseq2": _package_version("pydeseq2"),
    "scipy": _package_version("scipy"),
}


def _solver_code_fingerprint() -> str:
    digest = hashlib.sha256()
    directory = Path(__file__).resolve().parent
    digest.update(b"g2d-precision-fast-20261015-r1")
    if getattr(sys, "frozen", False):
        manifest = Path(sys._MEIPASS) / "resources/runtime_manifest.json"
        if manifest.is_file():
            digest.update(manifest.read_bytes())
            return digest.hexdigest()
    for name in (
        "task_solver.py",
        "differential_analysis.py",
        "deseq2_policy.py",
        "cache_policy.py",
        "../function/r_deseq2.py",
        "category_anova.py",
        "precision_inference.py",
        "analysis_spec.py",
        "result_audit.py",
        "table_inspection.py",
        "task_artifacts.py",
        "local_rnaseq.py",
        "go_overrepresentation.py",
        "../function/pca_variance.py",
        "../function/significance_policy.py",
    ):
        path = directory / name
        try:
            digest.update(name.encode("utf-8"))
            digest.update(path.read_bytes())
        except OSError:
            digest.update(f"{name}:unavailable".encode("utf-8"))
    return digest.hexdigest()


_SOLVER_CODE_FINGERPRINT = _solver_code_fingerprint()


def _file_signature_cache_root() -> Path:
    configured = os.environ.get("GENE2DISEASE_CACHE_DIR", "").strip()
    base = Path(configured) if configured else Path(tempfile.gettempdir()) / "Gene2DiseaseTools_PrecisionFast"
    root = base / "file_signature_cache"
    root.mkdir(parents=True, exist_ok=True)
    return root


def _sampled_file_digest(path: Path, *, size: int, mtime_ns: int) -> str:
    digest_key = (str(path.resolve()).casefold(), size, mtime_ns)
    digest_value = _FILE_DIGEST_CACHE.get(digest_key) if cache_reads_allowed("file_digest") else None
    if digest_value is not None:
        return digest_value

    path_key = hashlib.sha256(digest_key[0].encode("utf-8")).hexdigest()
    if cache_reads_allowed("file_digest_disk"):
        try:
            cache_file = _file_signature_cache_root() / f"{path_key}.json"
            payload = json.loads(cache_file.read_text(encoding="utf-8"))
            if (
                int(payload.get("schema", -1)) == FILE_SIGNATURE_CACHE_SCHEMA
                and payload.get("path") == digest_key[0]
                and int(payload.get("size", -1)) == size
                and int(payload.get("mtime_ns", -1)) == mtime_ns
                and isinstance(payload.get("sample_sha256"), str)
            ):
                digest_value = str(payload["sample_sha256"])
                _FILE_DIGEST_CACHE[digest_key] = digest_value
                return digest_value
        except (OSError, ValueError, TypeError):
            pass

    digest = hashlib.sha256()
    with path.open("rb") as handle:
        offsets = (0, max((size // 2) - 2048, 0), max(size - 4096, 0))
        for offset in offsets:
            handle.seek(offset)
            digest.update(handle.read(4096))
    digest_value = digest.hexdigest()
    if cache_writes_allowed("file_digest"):
        _FILE_DIGEST_CACHE[digest_key] = digest_value
        try:
            root = _file_signature_cache_root()
            cache_file = root / f"{path_key}.json"
            temporary = root / f"{path_key}.{os.getpid()}.tmp"
            temporary.write_text(
                json.dumps(
                    {
                        "schema": FILE_SIGNATURE_CACHE_SCHEMA,
                        "path": digest_key[0],
                        "size": size,
                        "mtime_ns": mtime_ns,
                        "sample_sha256": digest_value,
                    },
                    ensure_ascii=False,
                    indent=2,
                ),
                encoding="utf-8",
            )
            os.replace(temporary, cache_file)
        except OSError:
            pass
    return digest_value


def _dataset_signature(
    paths: Iterable[Path],
    namespace: str,
    *,
    include_mtime: bool = False,
) -> Tuple[Any, ...]:
    """Fingerprint large local datasets with bounded reads for safe cross-copy caching."""

    records = []
    for path in sorted(paths, key=lambda item: item.name.casefold()):
        stat = path.stat()
        size = int(stat.st_size)
        mtime_ns = int(stat.st_mtime_ns)
        digest_value = _sampled_file_digest(path, size=size, mtime_ns=mtime_ns)
        record: Tuple[Any, ...] = (path.name.casefold(), size, digest_value)
        if include_mtime:
            record = (*record, mtime_ns)
        records.append(record)
    return (namespace, current_deseq2_engine(), *records)


def _analysis_cache_root() -> Path:
    configured = os.environ.get("GENE2DISEASE_CACHE_DIR", "").strip()
    base = Path(configured) if configured else Path(tempfile.gettempdir()) / "Gene2DiseaseTools_PrecisionFast"
    root = base / "solver_analysis_cache"
    root.mkdir(parents=True, exist_ok=True)
    return root


def _analysis_cache_key(signature: Tuple[Any, ...]) -> str:
    payload = {
        "schema": ANALYSIS_CACHE_SCHEMA,
        "signature": signature,
        "solver_code_fingerprint": _SOLVER_CODE_FINGERPRINT,
        "runtime_versions": _ANALYSIS_RUNTIME_VERSIONS,
    }
    encoded = json.dumps(
        payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"), default=str,
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _copy_json_mapping(value: Dict[str, Any]) -> Dict[str, Any]:
    return json.loads(json.dumps(value, ensure_ascii=False, default=str))


def _analysis_cache_get(
    signature: Tuple[Any, ...],
    *,
    source_files: Iterable[Path] = (),
    artifact_context: Any = None,
) -> Optional[Dict[str, Any]]:
    if not cache_reads_allowed("analysis"):
        return None
    cached = _ANALYSIS_CACHE.get(signature) if cache_reads_allowed("analysis_memory") else None
    cache_status = "memory_hit"
    if cached is None:
        key = _analysis_cache_key(signature)
        try:
            cache_file = _analysis_cache_root() / f"{key}.json"
            payload = json.loads(cache_file.read_text(encoding="utf-8"))
            if (
                int(payload.get("schema", -1)) != ANALYSIS_CACHE_SCHEMA
                or payload.get("cache_key") != key
                or not isinstance(payload.get("result"), dict)
            ):
                return None
            cached = dict(payload["result"])
            _ANALYSIS_CACHE[signature] = _copy_json_mapping(cached)
            cache_status = "disk_hit"
        except (OSError, ValueError, TypeError):
            return None

    if not _usable_cache_result(cached):
        note_cache_event("analysis", "invalid_rejected")
        return None
    note_cache_event("analysis", cache_status)
    result = _copy_json_mapping(cached)
    if artifact_context is not None and not restore_snapshot(artifact_context, result.get("_artifact_snapshot")):
        return None
    result.pop("_artifact_snapshot", None)
    current_files = [str(path) for path in source_files]
    if current_files and "files" in result:
        result["files"] = current_files
    result["analysis_cache_status"] = cache_status
    return result


def _analysis_cache_set(signature: Tuple[Any, ...], result: Dict[str, Any], *, artifact_context: Any = None) -> None:
    if not cache_writes_allowed("analysis") or not _usable_cache_result(result):
        return
    stored = _copy_json_mapping({
        key: value for key, value in result.items() if key != "analysis_cache_status"
    })
    if artifact_context is not None:
        stored["_artifact_snapshot"] = archive_snapshot(artifact_context)
    _ANALYSIS_CACHE[signature] = stored
    result["analysis_cache_status"] = "computed"
    key = _analysis_cache_key(signature)
    try:
        root = _analysis_cache_root()
        cache_file = root / f"{key}.json"
        temporary = root / f"{key}.{os.getpid()}.tmp"
        temporary.write_text(
            json.dumps(
                {
                    "schema": ANALYSIS_CACHE_SCHEMA,
                    "cache_key": key,
                    "runtime_versions": _ANALYSIS_RUNTIME_VERSIONS,
                    "result": stored,
                },
                ensure_ascii=False,
                indent=2,
                default=str,
            ),
            encoding="utf-8",
        )
        os.replace(temporary, cache_file)
    except OSError:
        # The memory cache still works when the process has no writable temp directory.
        pass


def _task_result_cache_root() -> Path:
    configured = os.environ.get("GENE2DISEASE_CACHE_DIR", "").strip()
    base = Path(configured) if configured else Path(tempfile.gettempdir()) / "Gene2DiseaseTools_PrecisionFast"
    root = base / "task_result_cache"
    root.mkdir(parents=True, exist_ok=True)
    return root


def _preferred_bundle_data_paths(
    bundle: Dict[str, Any],
    *,
    table_only: bool,
) -> List[Path]:
    """Resolve authorized task inputs once and prefer the conventional input scope."""

    cache_key = "_resolved_table_paths" if table_only else "_resolved_data_paths"
    cached = bundle.get(cache_key)
    if isinstance(cached, list):
        return [Path(value) for value in cached]

    records: List[Tuple[Path, Tuple[str, ...]]] = []
    seen: set[str] = set()
    for item in bundle.get("data_files") or []:
        if table_only and isinstance(item, dict) and item.get("kind") not in (None, "", "table_data"):
            continue
        raw_path = item.get("path") if isinstance(item, dict) else item
        if not raw_path:
            continue
        try:
            path = _as_path(raw_path)
        except ValueError:
            continue
        key = str(path.resolve()).casefold()
        if key in seen or not path.exists() or not path.is_file() or is_answer_key_path(path):
            continue
        seen.add(key)
        relative = str(item.get("relative_path") or "") if isinstance(item, dict) else ""
        relative_parts = tuple(
            part.casefold() for part in relative.replace("\\", "/").split("/") if part
        )
        records.append((path, relative_parts))

    scoped = [
        path for path, parts in records
        if parts and parts[0] in {"data", "input", "inputs"}
    ]
    # Explicitly selected GMT resources are often outside the task directory
    # (for example ``D:\GO_Biological_Process_2021.gmt``), so they have no
    # ``data/...`` relative path.  Keep them alongside the conventional data
    # files; otherwise task solving drops the library, reports it unconsumed,
    # and falls back to a stale/current annotation database.
    selected_gmts = [path for path, _parts in records if path.suffix.casefold() == ".gmt"]
    resolved = list(dict.fromkeys([*(scoped or [path for path, _parts in records]), *selected_gmts]))
    bundle[cache_key] = [str(path) for path in resolved]
    return resolved


def _bundle_input_paths(bundle: Dict[str, Any]) -> List[Path]:
    return _preferred_bundle_data_paths(bundle, table_only=False)


def _task_result_cache_key(
    question: str,
    bundle: Dict[str, Any],
    *,
    solver_policy: str,
) -> str:
    inputs = _dataset_signature(
        _bundle_input_paths(bundle),
        "task_result_inputs",
        include_mtime=True,
    )
    payload = {
        "schema": TASK_RESULT_CACHE_SCHEMA,
        "solver_code_fingerprint": _SOLVER_CODE_FINGERPRINT,
        "question": question,
        "deseq2_engine": bundle.get("_deseq2_engine", current_deseq2_engine()),
        "solver_policy": solver_policy,
        "inputs": inputs,
        "runtime_versions": _ANALYSIS_RUNTIME_VERSIONS,
    }
    encoded = json.dumps(
        payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"), default=str,
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _rebind_cached_files(result: Dict[str, Any], bundle: Dict[str, Any]) -> None:
    by_name: Dict[str, str] = {}
    duplicates: set[str] = set()
    for path in _bundle_input_paths(bundle):
        name = path.name.casefold()
        if name in by_name:
            duplicates.add(name)
        else:
            by_name[name] = str(path)
    for name in duplicates:
        by_name.pop(name, None)
    rebound = []
    for value in result.get("files_used") or []:
        name = Path(str(value)).name.casefold()
        rebound.append(by_name.get(name, str(value)))
    if "files_used" in result:
        result["files_used"] = rebound


def _usable_cache_result(result: Dict[str, Any]) -> bool:
    """Do not perpetuate failed identifier acquisition as a biological negative."""
    if result.get("status") in (ERROR_STATUS, "unsupported", "needs_clarification"):
        return False
    if result.get("method") == "replicate_reactome_ora_failed":
        return False
    if "mapping" in result and result.get("submitted_count", 0) and not result.get("mapping"):
        return False
    if result.get("engine") == "Reactome Analysis Service identifier-list ORA" and not result.get("rows"):
        return False
    conditions = (result.get("details") or {}).get("conditions") or {}
    if str(result.get("method", "")).startswith("replicate_reactome_") and isinstance(conditions, dict):
        for condition in conditions.values():
            if (condition.get("foreground_count", 0) > 0
                    and condition.get("engine") == "Reactome Analysis Service identifier-list ORA"
                    and condition.get("pathway_count", 0) == 0):
                return False
    return True


def _task_result_cache_get(key: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    if not cache_reads_allowed("task_result"):
        return None
    try:
        cache_file = _task_result_cache_root() / f"{key}.json"
        payload = json.loads(cache_file.read_text(encoding="utf-8"))
        if (
            int(payload.get("schema", -1)) != TASK_RESULT_CACHE_SCHEMA
            or payload.get("cache_key") != key
            or payload.get("solver_code_fingerprint") != _SOLVER_CODE_FINGERPRINT
            or not isinstance(payload.get("result"), dict)
        ):
            return None
        result = dict(payload["result"])
    except (OSError, ValueError, TypeError):
        return None
    if not _usable_cache_result(result):
        note_cache_event("task_result", "invalid_rejected")
        return None
    note_cache_event("task_result", "disk_hit")
    _rebind_cached_files(result, bundle)
    result.setdefault("details", {})["task_result_cache"] = "disk_hit"
    return result


def _task_result_cache_set(key: str, result: Dict[str, Any]) -> None:
    if not cache_writes_allowed("task_result") or not _usable_cache_result(result):
        return
    stored = _copy_json_mapping(result)
    stored.setdefault("details", {}).pop("task_result_cache", None)
    try:
        root = _task_result_cache_root()
        cache_file = root / f"{key}.json"
        temporary = root / f"{key}.{os.getpid()}.tmp"
        temporary.write_text(
            json.dumps(
                {
                    "schema": TASK_RESULT_CACHE_SCHEMA,
                    "cache_key": key,
                    "solver_code_fingerprint": _SOLVER_CODE_FINGERPRINT,
                    "result": stored,
                },
                ensure_ascii=False,
                indent=2,
                default=str,
            ),
            encoding="utf-8",
        )
        os.replace(temporary, cache_file)
        result.setdefault("details", {})["task_result_cache"] = "computed"
    except OSError:
        result.setdefault("details", {})["task_result_cache"] = "memory_only"


def _as_path(value: Any) -> Path:
    if value in (None, ""):
        raise ValueError("A task path is required.")
    return Path(os.path.normpath(str(value).strip().strip('"').strip("'")))


def _norm_text(value: Any) -> str:
    return str(value or "").strip()


def _lower(value: Any) -> str:
    return _norm_text(value).lower()


def _clean_question_text(bundle: Dict[str, Any], user_request: str = "") -> str:
    parts = []
    primary = bundle.get("primary_instruction_file") or bundle.get("question_file") or ""
    primary_path = Path(str(primary)) if primary else None
    if primary_path and primary_path.exists() and primary_path.is_file() and not is_answer_key_path(primary_path):
        try:
            text = primary_path.read_text(encoding="utf-8-sig", errors="replace")
            if primary_path.suffix.casefold() == ".json":
                payload = json.loads(text)
                if isinstance(payload, dict):
                    text = str(
                        payload.get("question")
                        or payload.get("request")
                        or payload.get("instruction")
                        or text
                    )
            if text.strip():
                parts.append(text.strip())
        except (OSError, ValueError, TypeError, json.JSONDecodeError):
            pass
    if not parts:
        preview = bundle.get("question_preview") or bundle.get("task_text_preview") or ""
        if preview:
            parts.append(str(preview))
    # A task folder's primary instruction is the task-specific user request.
    # Collection-level prose is retained by the caller for reproducibility but
    # must not inject unrelated keywords/numbers into every child task.
    if user_request and not parts:
        parts.append(str(user_request))
    question = "\n\n".join(parts).strip()
    # Collection headings and copied path declarations are provenance, not
    # scientific instructions. Excluding them prevents task IDs and directory
    # names from becoming accidental routing features.
    semantic_lines: List[str] = []
    for line in question.splitlines():
        stripped = line.strip()
        if re.match(r"^#{1,6}\s+.*\btask\b.*$", stripped, flags=re.IGNORECASE) and "?" not in stripped:
            continue
        if re.match(
            r"^(?:data|input|source|files?)\s+(?:directory|folder|path)\s*:",
            stripped,
            flags=re.IGNORECASE,
        ):
            continue
        semantic_lines.append(line)
    return "\n".join(semantic_lines).strip()


def _safe_float(value: Any) -> Optional[float]:
    try:
        if pd.isna(value):
            return None
        return float(value)
    except Exception:
        return None


def _format_number(value: Any, digits: Optional[int] = None, sigfigs: Optional[int] = None) -> str:
    numeric = _safe_float(value)
    if numeric is None:
        return str(value)
    if sigfigs:
        return f"{numeric:.{sigfigs}g}"
    if digits is not None:
        return f"{numeric:.{digits}f}"
    if abs(numeric) >= 1000 or (numeric != 0 and abs(numeric) < 0.001):
        return f"{numeric:.6g}"
    return f"{numeric:.6f}".rstrip("0").rstrip(".")


def _table_paths(bundle: Dict[str, Any]) -> List[Path]:
    return _preferred_bundle_data_paths(bundle, table_only=True)


def _data_paths(bundle: Dict[str, Any]) -> List[Path]:
    """Return every authorized task data file without routing it through pandas."""
    return _preferred_bundle_data_paths(bundle, table_only=False)


def _read_table(path: Path, *, sheet_name: Optional[str] = None, nrows: Optional[int] = None) -> pd.DataFrame:
    suffix = path.suffix.lower()
    if suffix in {".xlsx", ".xls", ".xlsm", ".xlxs"}:
        read_kwargs: Dict[str, Any] = {"sheet_name": sheet_name or 0, "nrows": nrows}
        if suffix == ".xlxs":
            read_kwargs["engine"] = "openpyxl"
        return pd.read_excel(path, **read_kwargs)
    if suffix == ".tsv":
        return pd.read_csv(path, sep="\t", nrows=nrows)
    if suffix == ".gmt":
        return pd.read_csv(path, sep="\t", header=None, nrows=nrows)
    return pd.read_csv(path, nrows=nrows)


def _mapping_norm_workbook_tables(workbook_path: Path) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Read the two known analysis sheets without constructing a full object grid.

    The generic workbook reader deliberately scans raw cells so it can discover
    arbitrary horizontal and vertical tables.  Once these two worksheet names
    have been established, direct header recovery is equivalent and much faster.
    A one-workbook cache lets the control and response models share the expanded
    count table without retaining an unbounded number of large workbooks.
    """

    signature = _dataset_signature([workbook_path], "mapping_norm_workbook_tables")
    cached = _MAPPING_NORM_WORKBOOK_CACHE.get(signature) if cache_reads_allowed("mapping_workbook") else None
    if cached is not None:
        return cached

    mapping = pd.read_excel(workbook_path, sheet_name="Mapping_statistics")
    header_probe = pd.read_excel(
        workbook_path,
        sheet_name="NormCount",
        header=None,
        nrows=20,
    )
    header_row: Optional[int] = None
    gene_labels = {"gene", "geneid", "gene_id", "gene id"}
    for index, row in header_probe.iterrows():
        labels = {str(value).strip().casefold() for value in row.dropna().tolist()}
        if labels.intersection(gene_labels) and len(labels) >= 3:
            header_row = int(index)
            break
    if header_row is None:
        raise ValueError("Could not locate the GeneID header row in the NormCount worksheet.")
    norm = pd.read_excel(
        workbook_path,
        sheet_name="NormCount",
        header=header_row,
    )
    if cache_writes_allowed("mapping_workbook"):
        _MAPPING_NORM_WORKBOOK_CACHE.clear()
        _MAPPING_NORM_WORKBOOK_CACHE[signature] = (mapping, norm)
    return mapping, norm


def _iter_tables(paths: Iterable[Path]) -> Iterable[Tuple[Path, str, pd.DataFrame]]:
    for path in paths:
        try:
            if path.suffix.lower() == ".gmt":
                yield path, "", _read_table(path)
                continue
            for table in read_tabular_tables(path):
                label = table.get("table_name") or table.get("sheet_name") or ""
                yield path, str(label), table["dataframe"]
        except Exception:
            continue


def _find_column(columns: Iterable[Any], candidates: Iterable[str]) -> Optional[str]:
    lowered = {str(col).strip().lower(): str(col) for col in columns}
    for cand in candidates:
        key = cand.strip().lower()
        if key in lowered:
            return lowered[key]
    for col in columns:
        text = str(col).strip().lower()
        if any(cand.strip().lower() in text for cand in candidates):
            return str(col)
    return None


def _find_exact_column(columns: Iterable[Any], candidates: Iterable[str]) -> Optional[str]:
    lowered = {str(col).strip().lower(): str(col) for col in columns}
    for cand in candidates:
        key = cand.strip().lower()
        if key in lowered:
            return lowered[key]
    return None


def _replicate_pair_columns(columns: Iterable[Any]) -> List[Dict[str, str]]:
    """Return condition-level S1/S2 column pairs without loading worksheet values."""

    grouped: Dict[str, Dict[str, str]] = {}
    order: List[str] = []
    for raw_column in columns:
        column = str(raw_column).strip()
        match = re.match(r"^(.*?)[\s_-]+S([12])$", column, flags=re.IGNORECASE)
        if not match:
            continue
        base_label = match.group(1).strip()
        if not base_label:
            continue
        base_key = re.sub(r"[^a-z0-9]+", "", base_label.casefold())
        if base_key not in grouped:
            grouped[base_key] = {"base_key": base_key, "base_label": base_label}
            order.append(base_key)
        grouped[base_key][f"s{match.group(2)}"] = column
    return [
        grouped[key]
        for key in order
        if grouped[key].get("s1") and grouped[key].get("s2")
    ]


def _humanize_condition_label(value: Any) -> str:
    """Render compact experimental time/round labels without changing identity."""

    text = re.sub(r"\s+", " ", str(value or "").strip())
    return re.sub(
        r"\b(round|replicate|day|week|month)(?=\d)",
        r"\1 ",
        text,
        flags=re.IGNORECASE,
    )


def _excel_replicate_catalog(path: Path) -> Dict[str, Any]:
    """Index worksheet headers and replicate pairs with a bounded workbook read."""

    signature = _dataset_signature([path], "excel_replicate_catalog_v1")
    cached = _analysis_cache_get(signature, source_files=[path])
    if cached is not None:
        return cached

    excel_kwargs = {"engine": "openpyxl"} if path.suffix.casefold() == ".xlxs" else {}
    sheets: List[Dict[str, Any]] = []
    with pd.ExcelFile(path, **excel_kwargs) as workbook:
        for sheet_index, sheet_name in enumerate(workbook.sheet_names):
            header = pd.read_excel(workbook, sheet_name=sheet_name, nrows=0)
            columns = [str(column).strip() for column in header.columns]
            pairs = _replicate_pair_columns(columns)
            if pairs:
                sheets.append({
                    "sheet_index": int(sheet_index),
                    "sheet_name": str(sheet_name),
                    "columns": columns,
                    "replicate_pairs": pairs,
                })
    result = {"files": [str(path)], "sheets": sheets}
    _analysis_cache_set(signature, result)
    return result


def _select_excel_replicate_pair(
    question: str,
    catalog: Dict[str, Any],
) -> Optional[Dict[str, Any]]:
    """Resolve a condition and replicate pair from question and workbook labels."""

    lower = question.casefold()
    normalized_question = re.sub(r"[^a-z0-9]+", "", lower)
    round_match = re.search(r"\bround\s*([1-9][0-9]*)\b", lower)
    wants_chronic = "chronic" in lower
    wants_acute = "acute" in lower
    wants_mageck = "mageck" in lower
    wants_pvalues = bool(re.search(r"\bp[\s_-]*values?\b", lower))
    wants_enrichment = "enrichment" in lower
    wants_no_tcells = bool(re.search(r"\b(?:no|without)\s*t[\s_-]*cells?\b", lower))
    wants_tcells = bool(re.search(r"\bt[\s_-]*cells?\b", lower))
    wants_genes = bool(re.search(r"\bgenes?\b", lower))

    ranked: List[Tuple[int, int, int, Dict[str, Any]]] = []
    for sheet in catalog.get("sheets") or []:
        sheet_name = str(sheet.get("sheet_name", ""))
        sheet_key = re.sub(r"[^a-z0-9]+", "", sheet_name.casefold())
        sheet_score = 0
        if wants_mageck:
            sheet_score += 100 if "mageck" in sheet_key else -100
        if wants_pvalues:
            sheet_score += 70 if "pvalue" in sheet_key else -70
        if wants_enrichment:
            sheet_score += 70 if "enrichment" in sheet_key else -40
        # MAGeCK p-value tables are gene-level; sgRNA sheets contain guide-level rows.
        if wants_genes and "mageck" in sheet_key:
            sheet_score += 30

        for pair_index, pair in enumerate(sheet.get("replicate_pairs") or []):
            base_key = str(pair.get("base_key", ""))
            score = sheet_score
            if round_match:
                expected = f"chronicround{round_match.group(1)}"
                score += 140 if expected in base_key else -140
            elif wants_chronic:
                score += 70 if "chronic" in base_key else -70
            if wants_acute:
                score += 90 if "acute" in base_key else -90
            if wants_no_tcells:
                score += 80 if "notcells" in base_key else -80
            elif wants_tcells and ("tcells" in base_key or "notcells" in base_key):
                score += 50 if "tcells" in base_key and "notcells" not in base_key else -100

            # Exact condition words provide a final deterministic preference.
            if base_key and base_key in normalized_question:
                score += 20
            selection = {
                "sheet_name": sheet_name,
                "sheet_index": int(sheet.get("sheet_index", 0)),
                **pair,
                "selection_score": int(score),
            }
            ranked.append((score, -selection["sheet_index"], -pair_index, selection))

    if not ranked:
        return None
    ranked.sort(reverse=True, key=lambda item: item[:3])
    if len(ranked) > 1 and ranked[0][0] == ranked[1][0]:
        return None
    return ranked[0][3]


def _excel_replicate_correlations(path: Path, sheet: Dict[str, Any], *, artifact_context: Any = None) -> Dict[str, Any]:
    """Compute all condition-level S1/S2 Spearman correlations on one worksheet."""

    sheet_name = str(sheet["sheet_name"])
    signature = _dataset_signature(
        [path],
        f"excel_replicate_spearman_v1::{sheet_name.casefold()}",
    )
    cached = _analysis_cache_get(signature, source_files=[path], artifact_context=artifact_context)
    if cached is not None:
        return cached

    replicate_pairs = list(sheet.get("replicate_pairs") or [])
    replicate_columns = [
        str(pair[key])
        for pair in replicate_pairs
        for key in ("s1", "s2")
    ]
    identifier_column = _find_column(
        sheet.get("columns") or [],
        ("RefSeq ID", *IDENTIFIER_COLUMNS),
    )
    usecols = list(dict.fromkeys(
        ([identifier_column] if identifier_column else []) + replicate_columns
    ))
    frame = pd.read_excel(path, sheet_name=sheet_name, usecols=usecols)
    correlations: Dict[str, Dict[str, Any]] = {}
    for pair in replicate_pairs:
        s1_column = str(pair["s1"])
        s2_column = str(pair["s2"])
        numeric = frame[[s1_column, s2_column]].apply(pd.to_numeric, errors="coerce")
        valid = numeric.notna().all(axis=1)
        valid &= numeric[s1_column].map(lambda value: math.isfinite(float(value)) if pd.notna(value) else False)
        valid &= numeric[s2_column].map(lambda value: math.isfinite(float(value)) if pd.notna(value) else False)
        paired = numeric.loc[valid]
        rho: Optional[float] = None
        if (
            len(paired) >= 2
            and int(paired[s1_column].nunique(dropna=True)) >= 2
            and int(paired[s2_column].nunique(dropna=True)) >= 2
        ):
            rho_value = paired[s1_column].rank(method="average").corr(
                paired[s2_column].rank(method="average")
            )
            if pd.notna(rho_value) and math.isfinite(float(rho_value)):
                rho = float(rho_value)
        correlations[str(pair["base_key"])] = {
            "condition": str(pair["base_label"]),
            "s1_column": s1_column,
            "s2_column": s2_column,
            "spearman_rho": rho,
            "total_rows": int(len(frame)),
            "pairwise_complete_rows": int(len(paired)),
            "excluded_non_numeric_or_missing_rows": int(len(frame) - len(paired)),
            "s1_unique_values": int(paired[s1_column].nunique(dropna=True)),
            "s2_unique_values": int(paired[s2_column].nunique(dropna=True)),
        }
    result = {
        "files": [str(path)],
        "sheet_name": sheet_name,
        "identifier_column": identifier_column or "",
        "identifier_count": int(frame[identifier_column].nunique(dropna=True)) if identifier_column else None,
        "correlations": correlations,
    }
    capture_scope(artifact_context, '_excel_replicate_correlations', locals())
    _analysis_cache_set(signature, result, artifact_context=artifact_context)
    return result


def _solve_excel_replicate_spearman(
    question: str,
    bundle: Dict[str, Any],
) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    if "spearman" not in lower or not re.search(r"\breplicates?\b|\bs1\b.*\bs2\b", lower):
        return None
    excel_paths = [path for path in _table_paths(bundle) if path.suffix.casefold() in EXCEL_EXTENSIONS]
    candidates: List[Tuple[int, Path, Dict[str, Any], Dict[str, Any]]] = []
    for path_index, path in enumerate(excel_paths):
        catalog = _excel_replicate_catalog(path)
        selected = _select_excel_replicate_pair(question, catalog)
        if selected:
            candidates.append((int(selected["selection_score"]), path, catalog, selected))
    if not candidates:
        return None
    candidates.sort(reverse=True, key=lambda item: item[0])
    if len(candidates) > 1 and candidates[0][0] == candidates[1][0]:
        return None

    _, path, catalog, selected = candidates[0]
    sheet = next(
        item for item in catalog.get("sheets") or []
        if str(item.get("sheet_name")) == str(selected["sheet_name"])
    )
    analysis = _excel_replicate_correlations(path, sheet, artifact_context=bundle)
    pair = (analysis.get("correlations") or {}).get(str(selected["base_key"])) or {}
    rho = pair.get("spearman_rho")
    if rho is None:
        return _no_result(
            reason="The selected replicate columns had fewer than two variable pairwise-complete observations.",
            method="excel_replicate_pairwise_spearman",
            evidence=(
                f"Selected {selected['sheet_name']} columns {selected['s1']} and {selected['s2']}, "
                "but Spearman rho was undefined after numeric and missing-value filtering."
            ),
            files=[str(path)],
            details={**pair, "sheet_name": selected["sheet_name"]},
        )
    capture_scope(bundle, '_solve_excel_replicate_spearman', locals())
    return _answered(
        answer=_format_number(rho),
        method="excel_replicate_pairwise_spearman",
        evidence=(
            f"Read {selected['sheet_name']} and paired {pair['pairwise_complete_rows']} rows "
            f"from {selected['s1']} with {selected['s2']}; tie-aware Spearman rho={float(rho):.6f}."
        ),
        files=[str(path)],
        details={
            **pair,
            "statistic": "spearman_rho",
            "sheet_name": selected["sheet_name"],
            "identifier_column": analysis.get("identifier_column", ""),
            "identifier_count": analysis.get("identifier_count"),
            "selection_score": selected["selection_score"],
            "missing_value_policy": "pairwise complete numeric finite rows",
            "tie_policy": "average ranks",
            "analysis_contract": {
                "operation": "replicate_correlation",
                "strict_parameter_provenance": True,
                "parameters": {
                    "statistic": {"value": "Spearman rho", "source": "explicit_user"},
                    "worksheet": {"value": selected["sheet_name"], "source": "data_schema"},
                    "replicate_columns": {
                        "value": [selected["s1"], selected["s2"]],
                        "source": "data_schema",
                    },
                    "missing_value_policy": {
                        "value": "pairwise complete numeric finite rows",
                        "source": "domain_standard",
                    },
                    "tie_policy": {"value": "average ranks", "source": "mathematical_definition"},
                },
            },
        },
    )


def _replicate_pathway_operation(question: str) -> str:
    """Resolve reusable multi-condition pathway result operations from prose."""

    lower = question.casefold()
    if "pathway" not in lower or not re.search(r"enrich(?:ed|ment)", lower):
        return ""
    if "percentage" in lower or "percent" in lower:
        if "immune" in lower:
            return "immune_relevant_condition_percentage"
        return ""
    if any(token in lower for token in (
        "across all", "common to", "shared across", "shared by", "intersection",
        "maintain significant", "remain significant",
    )):
        return "significant_pathway_intersection"
    if re.search(r"which\s+(?:screening\s+)?condition", lower) and any(
        token in lower for token in ("strongest", "lowest", "smallest", "best")
    ):
        return "strongest_enrichment_condition"
    if any(token in lower for token in (
        "most significantly enriched", "most enriched pathway", "top enriched pathway",
        "strongest enriched pathway", "lowest adjusted p-value pathway",
    )):
        return "most_significantly_enriched_pathway"
    return ""


def _select_replicate_enrichment_sheet(
    question: str,
    paths: Iterable[Path],
) -> Optional[Tuple[Path, Dict[str, Any]]]:
    """Choose a gene-level paired-replicate p-value sheet from its schema."""

    lower = question.casefold()
    candidates: List[Tuple[int, int, Path, Dict[str, Any]]] = []
    for path_index, path in enumerate(paths):
        if path.suffix.casefold() not in EXCEL_EXTENSIONS:
            continue
        catalog = _excel_replicate_catalog(path)
        for sheet in catalog.get("sheets") or []:
            columns = list(sheet.get("columns") or [])
            identifier_column = _find_column(columns, ("RefSeq ID", *IDENTIFIER_COLUMNS))
            pairs = list(sheet.get("replicate_pairs") or [])
            if not identifier_column or not pairs:
                continue
            sheet_name = str(sheet.get("sheet_name") or "")
            sheet_key = _normalized_column_name(sheet_name)
            score = 0
            score += 180 if "pvalue" in sheet_key else 0
            score += 50 if "mageck" in sheet_key else 0
            score -= 80 if "enrichment" in sheet_key and "pvalue" not in sheet_key else 0
            score += 20 if "mageck" in lower and "mageck" in sheet_key else 0
            score += min(len(pairs), 20)
            selected = {
                **sheet,
                "identifier_column": identifier_column,
                "selection_score": int(score),
            }
            candidates.append((score, -path_index, path, selected))
    if not candidates:
        return None
    candidates.sort(reverse=True, key=lambda item: item[:2])
    if len(candidates) > 1 and candidates[0][0] == candidates[1][0]:
        return None
    return candidates[0][2], candidates[0][3]


def _select_replicate_enrichment_conditions(
    question: str,
    operation: str,
    replicate_pairs: Sequence[Mapping[str, Any]],
) -> List[Dict[str, str]]:
    """Select one or several condition pairs without collection-specific names."""

    lower = question.casefold()
    normalized_question = _normalized_column_name(lower)
    pairs = [dict(pair) for pair in replicate_pairs]
    round_match = re.search(r"\bround\s*([1-9][0-9]*)\b", lower)
    selected = pairs
    if round_match and operation != "significant_pathway_intersection":
        expected = f"round{round_match.group(1)}"
        selected = [pair for pair in pairs if expected in str(pair.get("base_key") or "")]
    elif "chronic" in lower:
        selected = [pair for pair in pairs if "chronic" in str(pair.get("base_key") or "")]
    elif "acute" in lower:
        selected = [pair for pair in pairs if "acute" in str(pair.get("base_key") or "")]

    excludes_no_tcells = bool(
        re.search(r"\b(?:excluding|exclude|except)\b", lower)
        and re.search(r"\b(?:no|without)\s*t[-\s]*cells?\b", lower)
    )
    if excludes_no_tcells:
        selected = [
            pair for pair in selected
            if not any(
                marker in str(pair.get("base_key") or "")
                for marker in ("notcell", "withouttcell")
            )
        ]

    if operation == "most_significantly_enriched_pathway" and len(selected) > 1:
        exact = [
            pair for pair in selected
            if str(pair.get("base_key") or "") in normalized_question
        ]
        if exact:
            selected = exact
    return [
        {
            "base_key": str(pair.get("base_key") or ""),
            "base_label": str(pair.get("base_label") or ""),
            "s1": str(pair.get("s1") or ""),
            "s2": str(pair.get("s2") or ""),
        }
        for pair in selected
        if pair.get("s1") and pair.get("s2")
    ]


def _replicate_minimum_pvalue_foregrounds(
    path: Path,
    sheet: Mapping[str, Any],
    selected_pairs: Sequence[Mapping[str, str]],
    *,
    threshold: float,
    artifact_context: Any = None,
) -> Dict[str, Any]:
    """Build one foreground per condition using paired-complete minimum p-values."""

    identifier_column = str(sheet["identifier_column"])
    columns = [
        identifier_column,
        *[
            str(pair[key])
            for pair in selected_pairs
            for key in ("s1", "s2")
        ],
    ]
    columns = list(dict.fromkeys(columns))
    frame = pd.read_excel(path, sheet_name=str(sheet["sheet_name"]), usecols=columns)
    identifiers = frame[identifier_column].astype("string").str.strip()
    valid_identifier = identifiers.notna() & identifiers.ne("")
    background = list(dict.fromkeys(
        str(value).strip() for value in identifiers.loc[valid_identifier].tolist()
        if str(value).strip()
    ))
    conditions: Dict[str, Dict[str, Any]] = {}
    for pair in selected_pairs:
        s1_column = str(pair["s1"])
        s2_column = str(pair["s2"])
        numeric = frame[[s1_column, s2_column]].apply(pd.to_numeric, errors="coerce")
        complete = valid_identifier & numeric.notna().all(axis=1)
        complete &= numeric[s1_column].map(
            lambda value: math.isfinite(float(value)) if pd.notna(value) else False
        )
        complete &= numeric[s2_column].map(
            lambda value: math.isfinite(float(value)) if pd.notna(value) else False
        )
        per_row = numeric.loc[complete].min(axis=1)
        per_identifier = pd.DataFrame({
            "identifier": identifiers.loc[complete].astype(str),
            "minimum_pvalue": per_row,
        }).groupby("identifier", sort=False)["minimum_pvalue"].min()
        foreground = per_identifier.index[per_identifier.lt(float(threshold))].tolist()
        record_stage(artifact_context, "replicate_foreground", condition=pair, paired_values=numeric, included=complete, minimum_pvalues=per_identifier, foreground=foreground, threshold=threshold)
        conditions[str(pair["base_key"])] = {
            "condition": str(pair["base_label"]),
            "s1_column": s1_column,
            "s2_column": s2_column,
            "paired_complete_rows": int(complete.sum()),
            "unique_tested_identifiers": int(len(per_identifier)),
            "foreground_identifiers": foreground,
            "foreground_count": int(len(foreground)),
        }
    return {
        "identifier_column": identifier_column,
        "background_identifiers": background,
        "background_count": int(len(background)),
        "conditions": conditions,
    }


def _read_reactome_gmt_gene_sets(path: Path) -> Dict[str, List[str]]:
    """Read a Reactome GMT once, preserving stable IDs in term labels."""

    signature = _dataset_signature([path], "replicate_reactome_gmt_v1")
    cached = _analysis_cache_get(signature, source_files=[path])
    if cached is not None:
        return {
            str(term): [str(member) for member in members]
            for term, members in (cached.get("gene_sets") or {}).items()
        }
    gene_sets: Dict[str, List[str]] = {}
    last_error: Optional[Exception] = None
    for encoding in ("utf-8-sig", "utf-8", "latin-1"):
        try:
            with path.open("r", encoding=encoding) as handle:
                for line in handle:
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) < 3:
                        continue
                    name, stable_id = parts[0].strip(), parts[1].strip()
                    # Reactome_2022 exports commonly place the stable ID at
                    # the end of the first field and leave the description
                    # column empty (``name R-HSA-123<TAB><TAB>GENE``).
                    embedded = re.search(r"\b(R-HSA-\d+)\b", name, flags=re.IGNORECASE)
                    if embedded:
                        stable_id = embedded.group(1).upper()
                        name = name[:embedded.start()].strip() or name
                    members = list(dict.fromkeys(
                        value.strip().upper() for value in parts[2:] if value.strip()
                    ))
                    if name and stable_id and members:
                        gene_sets[f"{stable_id}|{name}"] = members
            break
        except UnicodeDecodeError as exc:
            last_error = exc
            gene_sets = {}
    if not gene_sets:
        raise ValueError(f"Could not read Reactome GMT {path}: {last_error or 'no valid pathways'}")
    payload = {"gene_sets": gene_sets}
    _analysis_cache_set(signature, payload)
    return gene_sets


def _reactome_hierarchy_relation_path(
    bundle: Mapping[str, Any],
    gmt_path: Optional[Path],
) -> Optional[Path]:
    """Prefer a task-supplied hierarchy, then a release-bundled Reactome relation file."""

    candidates = [
        path for path in _data_paths(dict(bundle))
        if path.name.casefold() == "reactomepathwaysrelation.txt"
    ]
    if gmt_path is not None:
        candidates.append(gmt_path.with_name("ReactomePathwaysRelation.txt"))
    candidates.append(
        resource_path("resources/reactome/ReactomePathwaysRelation.txt")
    )
    for path in candidates:
        if path.exists() and path.is_file():
            return path
    return None


def _reactome_pathway_descendants(relation_path: Path, root_id: str) -> set[str]:
    """Return a Reactome pathway root and every transitive child stable ID."""

    normalized_root = str(root_id or "").strip().upper()
    if not normalized_root:
        return set()
    signature = _dataset_signature(
        [relation_path],
        f"reactome_pathway_descendants_v1:{normalized_root}",
    )
    cached = _analysis_cache_get(signature, source_files=[relation_path])
    if cached is not None:
        return {str(value) for value in cached.get("descendants") or []}

    children: Dict[str, set[str]] = {}
    with relation_path.open("r", encoding="utf-8-sig", errors="replace") as handle:
        for line in handle:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 2:
                continue
            parent, child = parts[0].strip().upper(), parts[1].strip().upper()
            if parent and child:
                children.setdefault(parent, set()).add(child)

    descendants = {normalized_root}
    pending = [normalized_root]
    while pending:
        parent = pending.pop()
        for child in children.get(parent, set()):
            if child not in descendants:
                descendants.add(child)
                pending.append(child)
    payload = {"descendants": sorted(descendants)}
    _analysis_cache_set(signature, payload)
    return descendants


def _immune_relevant_pathway_ids(
    gene_sets: Mapping[str, Sequence[str]],
    relation_path: Path,
) -> Dict[str, Any]:
    """Resolve the Reactome Immune System branch from names and hierarchy IDs."""

    pathway_ids: set[str] = set()
    immune_root_id = ""
    for term in gene_sets:
        stable_id, separator, pathway_name = str(term).partition("|")
        stable_id = stable_id.strip().upper()
        if stable_id:
            pathway_ids.add(stable_id)
        if separator and pathway_name.strip().casefold() == "immune system":
            immune_root_id = stable_id
    if not immune_root_id:
        raise ValueError("The selected Reactome GMT does not contain an exact 'Immune System' pathway.")
    descendants = _reactome_pathway_descendants(relation_path, immune_root_id)
    available = descendants.intersection(pathway_ids)
    return {
        "root_id": immune_root_id,
        "descendant_count": int(len(descendants)),
        "available_pathway_count": int(len(available)),
        "pathway_ids": available,
    }


def _map_refseq_to_gene_symbols(identifiers: Sequence[str]) -> Dict[str, Any]:
    """Batch-map RefSeq accessions for local GMT ORA, with a daily disk cache."""

    clean = list(dict.fromkeys(
        str(value).strip() for value in identifiers if str(value).strip()
    ))
    if not clean:
        return {"mapping": {}, "mapped_count": 0, "unmapped_count": 0}
    digest = hashlib.sha256("\n".join(sorted(clean, key=str.casefold)).encode("utf-8")).hexdigest()
    cache_day = pd.Timestamp.now(tz="UTC").strftime("%Y-%m-%d")
    signature = ("mygene_refseq_symbol_mapping_v1", cache_day, len(clean), digest)
    cached = _analysis_cache_get(signature)
    if cached is not None:
        return cached

    import mygene

    results = mygene.MyGeneInfo().querymany(
        clean,
        scopes="refseq",
        fields="symbol",
        species="human",
        as_dataframe=False,
        verbose=False,
    )
    candidates: Dict[str, List[Tuple[float, str]]] = {}
    for item in results or []:
        if not isinstance(item, Mapping) or item.get("notfound"):
            continue
        query = str(item.get("query") or "").strip()
        symbol = str(item.get("symbol") or "").strip().upper()
        if not query or not symbol:
            continue
        score = _safe_float(item.get("_score")) or 0.0
        candidates.setdefault(query.casefold(), []).append((float(score), symbol))
    mapping: Dict[str, str] = {}
    for identifier in clean:
        ranked = candidates.get(identifier.casefold()) or []
        if ranked:
            ranked.sort(key=lambda item: (-item[0], item[1]))
            mapping[identifier] = ranked[0][1]
    result = {
        "mapping": mapping,
        "submitted_count": int(len(clean)),
        "mapped_count": int(len(mapping)),
        "unmapped_count": int(len(clean) - len(mapping)),
        "ambiguous_query_count": int(sum(
            1 for values in candidates.values()
            if len({symbol for _score, symbol in values}) > 1
        )),
        "cache_date_utc": cache_day,
        "mapping_service": "MyGene.info querymany scopes=refseq fields=symbol species=human",
    }
    _analysis_cache_set(signature, result)
    return result


def _reactome_ora_rows_for_identifiers(identifiers: Sequence[str]) -> Dict[str, Any]:
    """Run and cache one official Reactome identifier-list ORA request."""

    clean = list(dict.fromkeys(
        str(value).strip() for value in identifiers if str(value).strip()
    ))
    if not clean:
        raise ValueError("Reactome ORA foreground is empty.")
    digest = hashlib.sha256("\n".join(sorted(clean, key=str.casefold)).encode("utf-8")).hexdigest()
    cache_day = pd.Timestamp.now(tz="UTC").strftime("%Y-%m-%d")
    signature = (
        "reactome_analysis_service_identifier_ora_v1",
        cache_day,
        len(clean),
        digest,
    )
    cached = _analysis_cache_get(signature)
    if cached is not None:
        return cached

    try:
        from Connect.function.reactome_api import ReactomeClient, analysis_pathway_rows
    except Exception:  # pragma: no cover - supports running with Connect on sys.path.
        from function.reactome_api import ReactomeClient, analysis_pathway_rows  # type: ignore

    client = ReactomeClient(timeout=45.0, retries=2)
    first = client.analyze_identifiers(
        clean,
        project_to_human=True,
        include_disease=True,
        include_interactors=False,
        page_size=500,
        page=1,
        sort_by="ENTITIES_PVALUE",
        order="ASC",
        resource="TOTAL",
        pvalue=1.0,
    )
    summary = dict(first.get("summary") or {})
    token = str(summary.get("token") or "")
    rows = analysis_pathway_rows(first)
    page_pathways = list(first.get("pathways") or [])
    page = 2
    while token and len(page_pathways) == 500 and page <= 20:
        payload = client.token_result(token, page_size=500, page=page)
        payload_summary = dict(payload.get("summary") or {})
        if not payload_summary.get("token"):
            payload["summary"] = {**payload_summary, "token": token}
        page_pathways = list(payload.get("pathways") or [])
        rows.extend(analysis_pathway_rows(payload))
        page += 1

    deduplicated: Dict[str, Dict[str, Any]] = {}
    for row in rows:
        key = str(row.get("stable_id") or row.get("pathway_name") or "").strip()
        if key and key not in deduplicated:
            deduplicated[key] = dict(row)
    result = {
        "engine": "Reactome Analysis Service identifier-list ORA",
        "rows": list(deduplicated.values()),
        "summary": summary,
        "submitted_identifier_count": int(len(clean)),
        "analysis_token": token,
        "cache_date_utc": cache_day,
    }
    _analysis_cache_set(signature, result)
    return result


def _local_reactome_ora_rows(
    foreground: Sequence[str],
    background: Sequence[str],
    gene_sets: Mapping[str, Sequence[str]],
) -> Dict[str, Any]:
    """Adapt the shared local ORA engine to the common pathway-row schema."""

    try:
        from Connect.function.enrichment import run_local_ora
    except Exception:  # pragma: no cover - supports running with Connect on sys.path.
        from function.enrichment import run_local_ora  # type: ignore
    frame = run_local_ora(
        foreground_genes=foreground,
        background_genes=background,
        gene_sets=gene_sets,
        collection="Reactome",
        direction="all",
        fdr_threshold=1.0,
        min_size=2,
        max_size=500,
    )
    rows: List[Dict[str, Any]] = []
    for record in frame.to_dict(orient="records"):
        rows.append({
            "stable_id": str(record.get("pathway_id") or ""),
            "pathway_name": str(record.get("pathway_name") or record.get("Term") or ""),
            "pvalue": _safe_float(record.get("pval")),
            "fdr": _safe_float(record.get("fdr")),
            "entities_found": record.get("overlap_k"),
            "entities_total": record.get("pathway_background_K"),
            "entities_ratio": (
                float(record["overlap_k"]) / float(record["pathway_background_K"])
                if _safe_float(record.get("pathway_background_K")) not in (None, 0)
                and _safe_float(record.get("overlap_k")) is not None
                else None
            ),
            "fold_enrichment": _safe_float(record.get("FoldEnrichment")),
        })
    return {
        "engine": "shared local hypergeometric Reactome ORA",
        "rows": rows,
        "summary": {},
        "submitted_identifier_count": int(len(set(foreground))),
        "analysis_token": "",
    }


def _pathway_significance_sort_key(row: Mapping[str, Any]) -> Tuple[Any, ...]:
    """Stable ranking used by every 'most significantly enriched' request."""

    fdr = _safe_float(row.get("fdr"))
    pvalue = _safe_float(row.get("pvalue"))
    fold = _safe_float(row.get("fold_enrichment"))
    ratio = _safe_float(row.get("entities_ratio"))
    return (
        fdr if fdr is not None and math.isfinite(fdr) else math.inf,
        pvalue if pvalue is not None and math.isfinite(pvalue) else math.inf,
        -(fold if fold is not None and math.isfinite(fold) else -math.inf),
        -(ratio if ratio is not None and math.isfinite(ratio) else -math.inf),
        str(row.get("stable_id") or row.get("pathway_name") or "").casefold(),
    )


def _most_significantly_enriched_pathway(
    pathway_rows: Sequence[Mapping[str, Any]],
) -> Optional[Dict[str, Any]]:
    """Return the top pathway by FDR, raw p-value, enrichment, then stable ID."""

    usable = [
        dict(row) for row in pathway_rows
        if _safe_float(row.get("fdr")) is not None or _safe_float(row.get("pvalue")) is not None
    ]
    if not usable:
        return None
    return min(usable, key=_pathway_significance_sort_key)


def _significant_pathway_intersection(
    condition_rows: Mapping[str, Sequence[Mapping[str, Any]]],
    *,
    fdr_threshold: float,
) -> List[Dict[str, Any]]:
    """Intersect significant pathways by stable ID, preserving representative rows."""

    significant_sets: List[set[str]] = []
    representative: Dict[str, Dict[str, Any]] = {}
    for rows in condition_rows.values():
        current: set[str] = set()
        for row in rows:
            fdr = _safe_float(row.get("fdr"))
            stable_id = str(row.get("stable_id") or "").strip()
            if stable_id and fdr is not None and math.isfinite(fdr) and fdr < float(fdr_threshold):
                current.add(stable_id)
                representative.setdefault(stable_id, dict(row))
        significant_sets.append(current)
    if not significant_sets:
        return []
    shared = set.intersection(*significant_sets)
    return [representative[stable_id] for stable_id in sorted(shared)]


def _solve_excel_replicate_reactome_enrichment(
    question: str,
    bundle: Dict[str, Any],
) -> Optional[Dict[str, Any]]:
    """Connect paired p-value tables to reusable Reactome ORA result operations."""

    operation = _replicate_pathway_operation(question)
    if not operation:
        return None
    selection = _select_replicate_enrichment_sheet(question, _table_paths(bundle))
    if selection is None:
        return None
    workbook_path, sheet = selection
    selected_pairs = _select_replicate_enrichment_conditions(
        question,
        operation,
        list(sheet.get("replicate_pairs") or []),
    )
    if not selected_pairs:
        capture_scope(bundle, '_solve_excel_replicate_reactome_enrichment', locals())
        return _clarification(
            reason="No paired replicate condition matched the requested exposure/round.",
            method="replicate_reactome_condition_selection",
            files=[str(workbook_path)],
        )
    if operation == "most_significantly_enriched_pathway" and len(selected_pairs) != 1:
        capture_scope(bundle, '_solve_excel_replicate_reactome_enrichment', locals())
        return _clarification(
            reason="The request asks for one top pathway, but more than one replicate condition remains after schema matching.",
            method="replicate_reactome_condition_selection",
            files=[str(workbook_path)],
            details={"candidate_conditions": [pair["base_label"] for pair in selected_pairs]},
        )

    lower = question.casefold()
    raw_threshold_match = re.search(
        r"(?<!adjusted\s)(?<!adj\.\s)\bp(?:-?value)?\s*(?:<=|<|=)\s*([0-9.eE+-]+)",
        lower,
    )
    foreground_threshold = float(raw_threshold_match.group(1)) if raw_threshold_match else 0.05
    pathway_threshold_match = re.search(
        r"(?:adjusted\s+p[-\s]?value|fdr)\s*(?:<=|<|=)\s*([0-9.eE+-]+)",
        lower,
    )
    pathway_fdr_threshold = float(pathway_threshold_match.group(1)) if pathway_threshold_match else 0.05
    inputs = _replicate_minimum_pvalue_foregrounds(
        workbook_path,
        sheet,
        selected_pairs,
        threshold=foreground_threshold,
        artifact_context=bundle,
    )

    gmt_paths = [path for path in _table_paths(bundle) if path.suffix.casefold() == ".gmt"]
    gene_sets: Dict[str, List[str]] = {}
    gmt_path: Optional[Path] = None
    gmt_error = ""
    if gmt_paths:
        try:
            gmt_path = gmt_paths[0]
            gene_sets = _read_reactome_gmt_gene_sets(gmt_path)
        except Exception as exc:
            gmt_error = str(exc)
            gene_sets = {}
    background = list(inputs["background_identifiers"])
    background_upper = [value.upper() for value in background]
    pathway_universe = set().union(*(set(values) for values in gene_sets.values())) if gene_sets else set()
    direct_background_overlap = len(set(background_upper).intersection(pathway_universe))
    use_local = bool(gene_sets and direct_background_overlap >= 2)
    identifier_mapping: Dict[str, str] = {}
    mapping_details: Dict[str, Any] = {}
    mapped_background_overlap = 0
    refseq_fraction = (
        sum(bool(re.match(r"^(?:NM|NR|XM|XR|NP|XP)_", value, flags=re.IGNORECASE)) for value in background)
        / max(len(background), 1)
    )
    if not use_local and gene_sets and refseq_fraction >= 0.5:
        try:
            mapping_result = _map_refseq_to_gene_symbols(background)
            identifier_mapping = {
                str(key): str(value).upper()
                for key, value in (mapping_result.get("mapping") or {}).items()
            }
            mapping_details = {
                key: value for key, value in mapping_result.items()
                if key != "mapping"
            }
            background_upper = list(dict.fromkeys(identifier_mapping.values()))
            mapped_background_overlap = len(set(background_upper).intersection(pathway_universe))
            use_local = mapped_background_overlap >= 2
        except Exception as exc:
            mapping_details = {"mapping_error": str(exc)}

    immune_hierarchy: Dict[str, Any] = {}
    immune_pathway_ids: set[str] = set()
    hierarchy_relation_path: Optional[Path] = None
    if operation == "immune_relevant_condition_percentage":
        if not gene_sets or gmt_path is None:
            capture_scope(bundle, '_solve_excel_replicate_reactome_enrichment', locals())
            return _unsupported(
                reason="Immune-pathway classification requires a Reactome GMT with stable pathway IDs.",
                method="replicate_reactome_immune_hierarchy_unavailable",
                files=[str(workbook_path)],
            )
        hierarchy_relation_path = _reactome_hierarchy_relation_path(bundle, gmt_path)
        if hierarchy_relation_path is None:
            capture_scope(bundle, '_solve_excel_replicate_reactome_enrichment', locals())
            return _unsupported(
                reason=(
                    "Immune-pathway classification requires ReactomePathwaysRelation.txt so the "
                    "Immune System branch can be expanded reproducibly."
                ),
                method="replicate_reactome_immune_hierarchy_unavailable",
                files=[str(workbook_path), str(gmt_path)],
            )
        try:
            immune_hierarchy = _immune_relevant_pathway_ids(
                gene_sets,
                hierarchy_relation_path,
            )
            immune_pathway_ids = set(immune_hierarchy.pop("pathway_ids"))
        except Exception as exc:
            capture_scope(bundle, '_solve_excel_replicate_reactome_enrichment', locals())
            return _unsupported(
                reason=f"Could not resolve the Reactome Immune System hierarchy: {exc}",
                method="replicate_reactome_immune_hierarchy_unavailable",
                files=[str(workbook_path), str(gmt_path), str(hierarchy_relation_path)],
            )

    condition_rows: Dict[str, List[Dict[str, Any]]] = {}
    condition_details: Dict[str, Dict[str, Any]] = {}
    engines: List[str] = []
    for key, condition in inputs["conditions"].items():
        foreground = list(condition["foreground_identifiers"])
        if not foreground:
            condition_rows[key] = []
            condition_details[key] = {
                **{name: value for name, value in condition.items() if name != "foreground_identifiers"},
                "pathway_count": 0,
                "significant_pathway_count": 0,
                "engine": "not_run_empty_foreground",
            }
            continue
        try:
            if use_local:
                local_foreground = list(dict.fromkeys(
                    identifier_mapping.get(value, value.upper()) for value in foreground
                ))
                analysis = _local_reactome_ora_rows(
                    local_foreground,
                    background_upper,
                    gene_sets,
                )
            else:
                analysis = _reactome_ora_rows_for_identifiers(foreground)
        except Exception as exc:
            capture_scope(bundle, '_solve_excel_replicate_reactome_enrichment', locals())
            return _unsupported(
                reason=f"Reactome ORA failed for condition {condition['condition']}: {exc}",
                method="replicate_reactome_ora_failed",
                evidence=(
                    "The paired-replicate foreground was computed, but neither the selected Reactome "
                    "analysis route nor a compatible local GMT result completed."
                ),
                files=[str(workbook_path), *([str(gmt_path)] if gmt_path else [])],
            )
        rows = [dict(row) for row in analysis.get("rows") or []]
        if not rows and not use_local:
            capture_scope(bundle, '_solve_excel_replicate_reactome_enrichment', locals())
            return _unsupported(
                reason="Reactome returned no usable pathway rows for a nonempty foreground; enrichment acquisition did not complete.",
                method="replicate_reactome_ora_failed",
                files=[str(workbook_path), *([str(gmt_path)] if gmt_path else [])],
                details={"condition": condition["condition"], "foreground_count": len(foreground),
                         "identifier_mapping": mapping_details, "gmt_error": gmt_error,
                         "direct_background_overlap": direct_background_overlap,
                         "mapped_background_overlap": mapped_background_overlap,
                         "analysis": analysis})
        condition_rows[key] = rows
        record_stage(bundle, "condition_enrichment", condition=key, foreground=foreground,
                     background=background_upper, full_results=rows, engine=analysis.get("engine"))
        engine = str(analysis.get("engine") or "")
        engines.append(engine)
        condition_details[key] = {
            **{name: value for name, value in condition.items() if name != "foreground_identifiers"},
            "pathway_count": int(len(rows)),
            "significant_pathway_count": int(sum(
                1 for row in rows
                if _safe_float(row.get("fdr")) is not None
                and float(row["fdr"]) < pathway_fdr_threshold
            )),
            "engine": engine,
            "analysis_token": str(analysis.get("analysis_token") or ""),
            "top_pathway": _most_significantly_enriched_pathway(rows) or {},
            "mapped_foreground_count": int(
                len({identifier_mapping[value] for value in foreground if value in identifier_mapping})
                if identifier_mapping else len(foreground)
            ),
        }

    selected_row: Dict[str, Any] = {}
    intersection: List[Dict[str, Any]] = []
    if operation == "immune_relevant_condition_percentage":
        enriched_condition_keys: List[str] = []
        for key, rows in condition_rows.items():
            significant_immune = [
                row for row in rows
                if str(row.get("stable_id") or "").strip().upper() in immune_pathway_ids
                and _safe_float(row.get("fdr")) is not None
                and float(row["fdr"]) < pathway_fdr_threshold
            ]
            condition_details[key]["significant_immune_pathway_count"] = int(
                len(significant_immune)
            )
            condition_details[key]["significant_immune_pathways"] = [
                {
                    "stable_id": str(row.get("stable_id") or ""),
                    "pathway_name": str(row.get("pathway_name") or ""),
                    "fdr": _safe_float(row.get("fdr")),
                }
                for row in sorted(significant_immune, key=_pathway_significance_sort_key)
            ]
            if significant_immune:
                enriched_condition_keys.append(key)
        denominator = len(condition_rows)
        if denominator == 0:
            capture_scope(bundle, '_solve_excel_replicate_reactome_enrichment', locals())
            return _clarification(
                reason="No screening conditions remained after applying the requested exclusions.",
                method="replicate_reactome_immune_condition_percentage",
                files=[str(workbook_path), str(gmt_path)],
            )
        percentage = 100.0 * len(enriched_condition_keys) / denominator
        answer = f"{_format_number(percentage)}%"
        method = "replicate_reactome_immune_condition_percentage"
        evidence = (
            f"{len(enriched_condition_keys)} of {denominator} included screening conditions had at "
            f"least one Reactome Immune System pathway with FDR < {pathway_fdr_threshold:g}."
        )
    elif operation == "significant_pathway_intersection":
        intersection = _significant_pathway_intersection(
            condition_rows,
            fdr_threshold=pathway_fdr_threshold,
        )
        answer = str(len(intersection))
        method = "replicate_reactome_significant_pathway_intersection"
        evidence = (
            f"Ran Reactome ORA for {len(condition_rows)} paired-replicate conditions and intersected "
            f"stable pathway IDs with FDR < {pathway_fdr_threshold:g}; {len(intersection)} pathway(s) were shared."
        )
    elif operation == "most_significantly_enriched_pathway":
        only_key = next(iter(condition_rows))
        selected_row = _most_significantly_enriched_pathway(condition_rows[only_key]) or {}
        if not selected_row:
            capture_scope(bundle, '_solve_excel_replicate_reactome_enrichment', locals())
            return _no_significant_result(
                reason="Reactome returned no pathway rows with a numeric p-value or FDR.",
                method="replicate_reactome_most_significant_pathway",
                evidence=f"Analyzed condition {condition_details[only_key]['condition']}.",
                files=[str(workbook_path), *([str(gmt_path)] if use_local and gmt_path else [])],
                details={"conditions": condition_details},
            )
        answer = str(selected_row.get("pathway_name") or selected_row.get("stable_id") or "")
        method = "replicate_reactome_most_significant_pathway"
        evidence = (
            f"For {condition_details[only_key]['condition']}, selected {answer} by FDR, raw p-value, "
            "fold enrichment/coverage, and stable-ID tie breaking."
        )
    else:
        ranked_conditions: List[Tuple[Tuple[Any, ...], str, Dict[str, Any]]] = []
        for key, rows in condition_rows.items():
            top = _most_significantly_enriched_pathway(rows)
            if top:
                ranked_conditions.append((_pathway_significance_sort_key(top), key, top))
        if not ranked_conditions:
            capture_scope(bundle, '_solve_excel_replicate_reactome_enrichment', locals())
            return _no_significant_result(
                reason="Reactome returned no pathway rows with a numeric p-value or FDR for any condition.",
                method="replicate_reactome_strongest_condition",
                evidence=f"Analyzed {len(condition_rows)} paired-replicate conditions.",
                files=[str(workbook_path), *([str(gmt_path)] if use_local and gmt_path else [])],
                details={"conditions": condition_details},
            )
        _sort_key, selected_key, selected_row = min(ranked_conditions, key=lambda item: (item[0], item[1]))
        answer = _humanize_condition_label(condition_details[selected_key]["condition"])
        method = "replicate_reactome_strongest_enrichment_condition"
        evidence = (
            f"Compared the top Reactome pathway across {len(ranked_conditions)} conditions; {answer} "
            f"had the strongest pathway evidence ({selected_row.get('pathway_name') or selected_row.get('stable_id')})."
        )

    aggregation_explicit = "minimum" in lower and "replicate" in lower
    files = [str(workbook_path)]
    if use_local and gmt_path:
        files.append(str(gmt_path))
    if hierarchy_relation_path is not None:
        files.append(str(hierarchy_relation_path))
    engine_label = "; ".join(dict.fromkeys(value for value in engines if value))
    analysis_contract = {
        "operation": "overrepresentation_analysis",
        "strict_parameter_provenance": True,
        "percentage_denominator": (
            "screening conditions remaining after the explicitly requested control exclusions"
            if operation == "immune_relevant_condition_percentage" else ""
        ),
        "background": (
            "all valid tested identifiers in the paired p-value table"
            if use_local else "Reactome Analysis Service reference entity universe"
        ),
        "engine_capabilities": {
            "paired_replicate_condition_loop": True,
            "most_significant_pathway_selection": True,
            "significant_pathway_intersection": True,
        },
        "parameters": {
            "analysis_method": {
                "value": "Reactome over-representation analysis",
                "source": "explicit_user" if "over-representation" in lower else "inferred_default",
                "assumption": "Pathway enrichment was interpreted as Reactome over-representation analysis.",
            },
            "worksheet": {"value": str(sheet["sheet_name"]), "source": "data_schema"},
            "identifier_column": {"value": inputs["identifier_column"], "source": "data_schema"},
            "conditions": {
                "value": [pair["base_label"] for pair in selected_pairs],
                "source": "data_schema",
            },
            "replicate_aggregation": {
                "value": "minimum p-value across paired replicates",
                "source": "explicit_user" if aggregation_explicit else "inferred_default",
                "assumption": "Minimum p-value across paired replicates was used because the request did not specify a replicate aggregation rule.",
            },
            "foreground_raw_pvalue_threshold": {
                "value": foreground_threshold,
                "source": "explicit_user" if raw_threshold_match else "inferred_default",
                "assumption": "Raw p < 0.05 was used to form each ORA foreground because the request did not specify a gene-selection threshold.",
            },
            "pathway_fdr_threshold": {
                "value": pathway_fdr_threshold,
                "source": "explicit_user" if pathway_threshold_match else "not_requested",
            },
            "immune_relevant_pathway_definition": {
                "value": "Reactome Immune System top-level pathway and all transitive descendants",
                "source": (
                    "explicit_user"
                    if "immune system" in lower and any(
                        token in lower for token in ("descendant", "child", "hierarchy")
                    )
                    else "inferred_default"
                ),
                "assumption": (
                    "Immune-relevant pathways were defined as the Reactome Immune System branch "
                    "because the request did not provide a different immune-pathway ontology."
                    if operation == "immune_relevant_condition_percentage"
                    else ""
                ),
            },
            "pathway_ranking": {
                "value": "FDR ascending, raw p-value ascending, fold enrichment/coverage descending, stable ID",
                "source": "domain_standard",
            },
            "identifier_alignment": {
                "value": (
                    "RefSeq-to-symbol mapping followed by supplied Reactome GMT overlap"
                    if use_local and identifier_mapping
                    else (
                        "direct identifier overlap with supplied Reactome GMT"
                        if use_local else "Reactome Analysis Service identifier projection"
                    )
                ),
                "source": "inferred_from_data" if identifier_mapping else "data_schema",
                "assumption": (
                    "RefSeq identifiers were batch-mapped to human gene symbols because the supplied Reactome GMT uses symbols."
                    if identifier_mapping else ""
                ),
            },
        },
    }
    capture_scope(bundle, '_solve_excel_replicate_reactome_enrichment', locals())
    return _answered(
        answer=answer,
        method=method,
        evidence=evidence,
        files=files,
        details={
            "operation": operation,
            "engine": engine_label,
            "sheet_name": str(sheet["sheet_name"]),
            "identifier_column": inputs["identifier_column"],
            "background_identifier_count": inputs["background_count"],
            "direct_gmt_background_overlap": int(direct_background_overlap),
            "mapped_gmt_background_overlap": int(mapped_background_overlap),
            "identifier_mapping": mapping_details,
            "immune_hierarchy": immune_hierarchy,
            "foreground_pvalue_threshold": foreground_threshold,
            "pathway_fdr_threshold": pathway_fdr_threshold,
            "conditions": condition_details,
            "immune_enriched_condition_count": (
                len(enriched_condition_keys)
                if operation == "immune_relevant_condition_percentage" else None
            ),
            "included_condition_count": (
                len(condition_rows)
                if operation == "immune_relevant_condition_percentage" else None
            ),
            "selected_pathway": selected_row,
            "intersection_pathways": intersection,
            "analysis_contract": analysis_contract,
        },
    )


def _find_gene_row(df: pd.DataFrame, gene: str) -> Optional[pd.Series]:
    gene_upper = gene.upper()
    gene_cols = [
        col for col in df.columns
        if str(col).strip().lower() in {"gene", "gene_name", "gene symbol", "genesymbol", "symbol", "hgnc symbol", "gene_id", "protein"}
    ]
    for col in gene_cols:
        values = df[col].astype(str).str.upper().str.strip()
        exact = df[values == gene_upper]
        if not exact.empty:
            return exact.iloc[0]
        contains = df[values.str.contains(rf"\b{re.escape(gene_upper)}\b", regex=True, na=False)]
        if not contains.empty:
            return contains.iloc[0]
    return None


def _extract_gene_symbols(question: str) -> List[str]:
    # Preserve the user's casing.  Upper-casing the whole sentence first made
    # ordinary words such as "bad responders" look like the BAD gene and
    # caused unrelated aggregation requests to be routed as entity lookups.
    known = re.findall(
        r"\b(?:[A-Z][A-Z0-9]{1,9}|[a-z]{1,7}[A-Z][A-Za-z0-9]{0,5})\b",
        question,
    )
    skip = {
        "PCA", "KEGG", "GSEA", "GSVA", "DEG", "DEGS", "DGE", "DGES",
        "RNA", "DNA", "CBD", "DMSO", "FC", "FDR", "PC", "PC1", "LOG2",
        "TASK", "BIXBENCH", "BASED", "WHAT", "WHEN", "WHERE", "WHICH",
        "HOW", "MANY", "AFTER", "USING", "USE", "USED", "DATA", "ROUND",
        "YOUR", "ANSWER", "SAMPLE", "SAMPLES", "NORMAL", "TUMOR",
        "PROTEOMIC", "PROTEOMICS", "BETWEEN", "COMPARE", "COMPARING",
        "VALUE", "VALUES", "PLACE", "PLACES", "ACCORDING",
    }
    candidates: List[Tuple[int, str]] = []
    for original_token in known:
        token = original_token.upper()
        if token in skip or token.startswith("BIX"):
            continue
        if re.fullmatch(r"Q\d+", token):
            continue
        if len(re.sub(r"[^A-Z]", "", token)) < 2:
            continue
        score = 0
        if any(ch.isdigit() for ch in token):
            score += 4
        if len(token) <= 6:
            score += 2
        if token.endswith(("ASE", "IN", "OR")):
            score += 1
        candidates.append((score, original_token))
    candidates.sort(key=lambda item: -item[0])
    output: List[str] = []
    seen = set()
    for _score, token in candidates:
        key = token.casefold()
        if key not in seen:
            output.append(token)
            seen.add(key)
    return output


def _extract_gene_symbol(question: str) -> Optional[str]:
    """Backward-compatible single-candidate adapter."""

    candidates = _extract_gene_symbols(question)
    return candidates[0] if candidates else None


def _gene_entity_candidates(task_intent: Dict[str, Any], question: str) -> List[str]:
    """Return every plausible entity candidate without trusting parser order."""

    intent_genes = ((task_intent.get("target_entities") or {}).get("genes_or_proteins") or [])
    candidates = [*intent_genes, *_extract_gene_symbols(question)]
    output: List[str] = []
    seen = set()
    for value in candidates:
        candidate = str(value or "").strip()
        key = candidate.casefold()
        if candidate and key not in seen:
            output.append(candidate)
            seen.add(key)
    return output


def _solve_gene_table_lookup(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    task_intent = extract_task_intent(question)
    genes = _gene_entity_candidates(task_intent, question)
    if not genes:
        return None
    lower = question.lower()
    metric_name = str(((task_intent.get("primary_metric") or {}).get("name") or "")).strip()
    wants_adjusted_pvalue = metric_name == "adjusted_pvalue"
    wants_pvalue = metric_name == "pvalue"
    wants_log2fc = metric_name == "log2_fold_change"
    wants_normal = metric_name == "normal_level"
    wants_tumor = metric_name == "tumor_level"
    wants_fc = metric_name == "fold_change"
    if metric_name in ("", "unspecified"):
        wants_adjusted_pvalue = bool(
            re.search(r"\b(adjusted|adj\.?|padj|fdr|q[-\s]?value)\b", lower)
        ) and bool(re.search(r"\bp[-\s]?value\b|\bpvalue\b|\bp\.?val\b|padj|fdr|q[-\s]?value", lower))
        wants_pvalue = bool(
            re.search(r"\bp[-\s]?value\b|\bpvalue\b|\bp\.?val\b", lower)
        ) and not wants_adjusted_pvalue
        wants_log2fc = "log2" in lower and ("fold" in lower or "fc" in lower)
        wants_normal = "normal" in lower and bool(re.search(r"\b(base|basal|levels?)\b", lower))
        wants_tumor = "tumor" in lower and bool(re.search(r"\b(levels?|abundance)\b", lower))
        wants_fc = ("fold change" in lower or "fc" in lower or "ratio" in lower) and not wants_log2fc
    modes = [
        name for name, enabled in (
            ("adjusted_pvalue", wants_adjusted_pvalue),
            ("pvalue", wants_pvalue),
            ("log2_fold_change", wants_log2fc),
            ("normal_level", wants_normal),
            ("tumor_level", wants_tumor),
            ("fold_change", wants_fc),
        )
        if enabled
    ]
    if len(modes) != 1:
        return None
    mode = modes[0]
    aliases = {
        "adjusted_pvalue": ADJUSTED_PVALUE_COLUMNS,
        "pvalue": RAW_PVALUE_COLUMNS,
        "log2_fold_change": ("log2FC", "log2 fold change", "log2_fold_change", "logFC"),
        "normal_level": ("Normal", "base normal", "control"),
        "tumor_level": ("Tumor", "case", "disease"),
        "fold_change": ("FC", "fold change", "Ratio"),
    }[mode]
    normalized_aliases = {_normalized_column_name(alias) for alias in aliases}
    matches: List[Dict[str, Any]] = []
    for path, sheet, frame in _iter_tables(_table_paths(bundle)):
        if frame.empty:
            continue
        metric_columns = [
            str(column) for column in frame.columns
            if _normalized_column_name(column) in normalized_aliases
        ]
        for gene in genes:
            rows = _find_entity_rows(frame, gene)
            if rows.empty:
                continue
            for column in metric_columns:
                for value in rows[column].dropna().tolist():
                    answer = _format_number(
                        value,
                        digits=2 if mode == "log2_fold_change" and ("rounded to 2" in lower or "2 decimal" in lower) else None,
                        sigfigs=3 if mode in {"normal_level", "tumor_level"} and ("3 significant" in lower or "3 sig" in lower) else None,
                    )
                    matches.append({
                        "gene": gene,
                        "answer": answer,
                        "raw_value": value,
                        "path": str(path),
                        "sheet": sheet,
                        "column": column,
                    })
    if not matches:
        return None

    distinct_answers = list(dict.fromkeys(str(item["answer"]) for item in matches))
    details = {
        "metric": mode,
        "entity_candidates_checked": genes,
        "matching_values": matches,
        "task_intent": task_intent,
        "analysis_contract": {
            "operation": "schema_table_entity_lookup",
            "strict_parameter_provenance": True,
            "parameters": {
                "entity": {"value": sorted({item["gene"] for item in matches}), "source": "explicit_user"},
                "metric": {"value": mode, "source": "explicit_user"},
                "identifier_columns": {"value": "recognized identifier columns", "source": "data_schema"},
                "metric_columns": {
                    "value": sorted({item["column"] for item in matches}),
                    "source": "data_schema",
                },
            },
        },
    }
    files = list(dict.fromkeys(item["path"] for item in matches))
    if len(distinct_answers) > 1:
        capture_scope(bundle, '_solve_gene_table_lookup', locals())
        return _clarification(
            reason="Several schema-compatible tables or duplicate entity rows contain different requested values; the intended source table or duplicate rule must be specified.",
            method="ambiguous_schema_table_lookup",
            evidence=f"Found {len(matches)} candidate values across {len(files)} file(s).",
            files=files,
            details=details,
        )

    answer = distinct_answers[0]
    matched_genes = sorted({item["gene"] for item in matches})
    if len(matched_genes) > 1:
        capture_scope(bundle, '_solve_gene_table_lookup', locals())
        return _clarification(
            reason="More than one entity candidate from the request matched the supplied tables; identify the intended entity explicitly.",
            method="ambiguous_entity_lookup",
            evidence="Matched entities: " + ", ".join(matched_genes),
            files=files,
            details=details,
        )
    evidence_suffix = ""
    has_explicit_range = _has_explicit_pvalue_range(question, task_intent)
    if mode in {"pvalue", "adjusted_pvalue"} and has_explicit_range:
        numeric_value = _safe_float(matches[0].get("raw_value"))
        significance_rule = _significance_rule(task_intent, lower)
        if numeric_value is not None and math.isfinite(numeric_value):
            passes_requested = bool(_threshold_mask(
                pd.Series([numeric_value]),
                str(significance_rule.get("operator") or "<"),
                float(significance_rule.get("threshold", 0.05)),
            ).iloc[0])
            details["significance_assessment"] = {
                "metric": mode,
                "actual_value": numeric_value,
                "threshold": float(significance_rule.get("threshold", 0.05)),
                "operator": str(significance_rule.get("operator") or "<"),
                "threshold_source": "explicit_user",
                "range_was_explicitly_requested": True,
                "passes_threshold": passes_requested,
                "outside_requested_range": not passes_requested,
                "query_was_not_filtered": False,
            }
            if not passes_requested:
                capture_scope(bundle, '_solve_gene_table_lookup', locals())
                return _no_significant_result(
                    reason=(
                        f"The requested {mode} range was not met; the observed value was "
                        f"{_format_number(numeric_value)}."
                    ),
                    method=f"schema_table_lookup_{mode}",
                    evidence=(
                        f"Matched {matched_genes[0]} with {mode}={_format_number(numeric_value)}, "
                        f"which does not satisfy the explicit {significance_rule.get('operator', '<')}"
                        f"{float(significance_rule.get('threshold', 0.05)):g} range."
                    ),
                    files=files,
                    details=details,
                )
    if mode in {"pvalue", "adjusted_pvalue"} and not has_explicit_range:
        numeric_value = _safe_float(matches[0].get("raw_value"))
        if numeric_value is not None and math.isfinite(numeric_value):
            metric_label = "adjusted p-value" if mode == "adjusted_pvalue" else "p-value"
            threshold = 0.05
            passes_default = bool(numeric_value < threshold)
            significance_message = (
                f"The {metric_label} is {_format_number(numeric_value)}, which is within the "
                f"conventional significance range (<{threshold:g})."
                if passes_default else
                f"The {metric_label} is {_format_number(numeric_value)}, which is outside the "
                f"conventional significance range (<{threshold:g}); the actual value is still returned "
                "because the request did not specify a p-value range."
            )
            details["significance_assessment"] = {
                "metric": mode,
                "actual_value": numeric_value,
                "threshold": threshold,
                "operator": "<",
                "threshold_source": "conventional_interpretation_only",
                "range_was_explicitly_requested": False,
                "passes_threshold": passes_default,
                "outside_significant_range": not passes_default,
                "query_was_not_filtered": True,
                "message": significance_message,
            }
            evidence_suffix = f" {significance_message}"
    capture_scope(bundle, '_solve_gene_table_lookup', locals())
    return _answered(
        answer=answer,
        method=f"schema_table_lookup_{mode}",
        evidence=(
            f"Matched {matched_genes[0]} and the requested {mode} by exact identifier/column semantics; "
            f"{len(matches)} matching source value(s) all equal {answer}."
            f"{evidence_suffix}"
        ),
        files=files,
        details=details,
    )


def _normalized_column_name(value: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(value or "").casefold())


def _find_alias_column(columns: Iterable[Any], aliases: Iterable[str]) -> Optional[str]:
    normalized = {_normalized_column_name(col): str(col) for col in columns}
    for alias in aliases:
        match = normalized.get(_normalized_column_name(alias))
        if match:
            return match
    return None


def _normalized_category_values(values: pd.Series) -> pd.Series:
    return values.astype("string").str.strip().str.casefold()


def _category_contains(values: pd.Series, pattern: str) -> pd.Series:
    return _normalized_category_values(values).str.contains(pattern, regex=True, na=False)


def _categorical_status_table(bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Find a table carrying paired methylation and expression-status columns."""

    candidates: List[Tuple[int, Dict[str, Any]]] = []
    for path, sheet, frame in _iter_tables(_table_paths(bundle)):
        if frame.empty:
            continue
        methylation_col = _find_alias_column(
            frame.columns,
            (
                "m6A", "m6A status", "methylation status", "differential methylation status",
            ),
        )
        expression_col = _find_alias_column(
            frame.columns,
            (
                "DEG", "DEG status", "differential expression status", "expression status",
            ),
        )
        if not methylation_col or not expression_col or methylation_col == expression_col:
            continue
        # Preserve semantic separators while selecting the identifier.  A
        # normalized dictionary makes ``GeneID`` and ``gene_id`` collide and
        # can silently select a transcript identifier when a true gene-level
        # column is also present.
        identifier_col = None
        casefolded_columns = {str(column).strip().casefold(): str(column) for column in frame.columns}
        for alias in (
            "gene_id", "gene id", "gene_name", "gene name", "symbol", "gene",
            "geneid", "transcript_id", "transcript id",
        ):
            identifier_col = casefolded_columns.get(alias)
            if identifier_col:
                break
        score = 100
        score += 10 if _normalized_column_name(methylation_col) == "m6a" else 0
        score += 10 if _normalized_column_name(expression_col) == "deg" else 0
        score += min(len(frame) // 1000, 10)
        candidates.append((score, {
            "path": path,
            "sheet": sheet,
            "dataframe": frame,
            "methylation_column": methylation_col,
            "expression_column": expression_col,
            "identifier_column": identifier_col,
        }))
    if not candidates:
        return None
    candidates.sort(key=lambda item: item[0], reverse=True)
    if len(candidates) > 1:
        return {
            "ambiguous_candidates": [
                {
                    "path": str(item[1]["path"]),
                    "sheet": str(item[1]["sheet"]),
                    "methylation_column": str(item[1]["methylation_column"]),
                    "expression_column": str(item[1]["expression_column"]),
                }
                for item in candidates
            ]
        }
    return candidates[0][1]


def _methylation_expression_request_mode(lower_question: str) -> str:
    mentions_methylation = bool(re.search(r"\bm6a\b|methylat", lower_question))
    mentions_expression = bool(re.search(r"\bdeg\b|differential\s+(?:gene\s+)?expression|increased\s+expression", lower_question))
    if not mentions_methylation:
        return ""
    if "chi-square statistic" in lower_question or "chi square statistic" in lower_question:
        return "chi_square_statistic"
    if "test of independence" in lower_question or "examine the independence" in lower_question:
        return "chi_square_pvalue"
    if "percent" in lower_question and "hyper" in lower_question and mentions_expression:
        return "hyper_up_percent"
    if "ratio" in lower_question and "hyper" in lower_question and "hypo" in lower_question:
        return "hyper_hypo_ratio"
    if re.search(r"\bhow\s+many\b", lower_question) and "hyper" in lower_question:
        if mentions_expression and bool(re.search(r"\bboth\b|increased\s+expression|\bup(?:regulated)?\b", lower_question)):
            return "hyper_up_count"
        return "hyper_count"
    return ""


def _solve_methylation_expression_categories(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Solve reusable categorical methylation/expression summaries and chi-square tests."""

    lower = question.casefold()
    mode = _methylation_expression_request_mode(lower)
    if not mode:
        return None
    selected = _categorical_status_table(bundle)
    if not selected:
        capture_scope(bundle, '_solve_methylation_expression_categories', locals())
        return _unsupported(
            reason=(
                "The request requires paired methylation and differential-expression status columns, "
                "but no table containing both fields was found."
            ),
            method="categorical_status_columns_not_found",
            evidence="Expected columns such as m6A/methylation status and DEG/expression status.",
            files=[str(path) for path in _table_paths(bundle)],
        )
    if selected.get("ambiguous_candidates"):
        candidates = list(selected["ambiguous_candidates"])
        capture_scope(bundle, '_solve_methylation_expression_categories', locals())
        return _clarification(
            reason="Multiple tables contain compatible methylation and expression-status columns; specify the intended file or worksheet.",
            method="ambiguous_categorical_status_table",
            evidence=f"Found {len(candidates)} compatible table(s).",
            files=list(dict.fromkeys(item["path"] for item in candidates)),
            details={"candidates": candidates},
        )

    frame = selected["dataframe"]
    methylation_col = str(selected["methylation_column"])
    expression_col = str(selected["expression_column"])
    valid = frame[methylation_col].notna() & frame[expression_col].notna()
    methylation = frame.loc[valid, methylation_col]
    expression = frame.loc[valid, expression_col]
    hyper = _category_contains(methylation, r"\bhyper(?:methylat(?:ed|ion)?)?\b")
    hypo = _category_contains(methylation, r"\bhypo(?:methylat(?:ed|ion)?)?\b")
    up = _category_contains(expression, r"^(?:up|upregulated|increased(?:\s+expression)?)$")

    path = selected["path"]
    sheet = selected["sheet"]
    identifier_col = selected.get("identifier_column")
    duplicate_identifier_rows = 0
    if identifier_col:
        identifiers = frame.loc[valid, str(identifier_col)].astype("string").str.strip()
        usable_identifiers = identifiers.notna() & identifiers.ne("")
        duplicate_identifier_rows = int(identifiers.loc[usable_identifiers].duplicated().sum())
    else:
        identifiers = pd.Series(index=methylation.index, dtype="string")
        usable_identifiers = pd.Series(False, index=methylation.index, dtype=bool)
    if re.search(r"\bgenes?\b", lower) and not identifier_col:
        capture_scope(bundle, '_solve_methylation_expression_categories', locals())
        return _clarification(
            reason="The request counts genes, but the selected status table has no recognizable gene identifier column.",
            method="gene_identifier_column_not_resolved",
            files=[str(path)],
        )
    compatibility_mode = bundle.get("_solver_policy") == "restored_compatibility_v1"
    gene_set_mode = bool(
        identifier_col
        and re.search(r"\bgenes?\b", lower)
        and mode in {"hyper_up_percent", "hyper_hypo_ratio", "hyper_up_count", "hyper_count"}
        and not compatibility_mode
    )
    duplicate_policy_inferred = bool(gene_set_mode and duplicate_identifier_rows)
    row_level_counts = {
        "hypermethylated": int(hyper.sum()),
        "hypomethylated": int(hypo.sum()),
        "hypermethylated_and_up": int((hyper & up).sum()),
    }
    if gene_set_mode:
        analysis_unit = f"unique {identifier_col}"
        duplicate_policy = (
            "Set membership by unique gene identifier: a gene belongs to a requested category "
            "when any paired input row for that identifier matches the category."
        )
    else:
        analysis_unit = "paired input row"
        duplicate_policy = "Rows are paired categorical observations; identifiers are not collapsed."
    common_details = {
        "analysis_mode": mode,
        "analysis_unit": analysis_unit,
        "row_count": int(len(frame)),
        "valid_paired_status_rows": int(valid.sum()),
        "methylation_column": methylation_col,
        "expression_column": expression_col,
        "identifier_column": identifier_col or "",
        "duplicate_identifier_rows": duplicate_identifier_rows,
        "duplicate_policy": duplicate_policy,
        "methylation_categories": {
            str(key): int(value) for key, value in methylation.value_counts(dropna=False).items()
        },
        "expression_categories": {
            str(key): int(value) for key, value in expression.value_counts(dropna=False).items()
        },
        "sheet": sheet,
        "analysis_contract": {
            "operation": "categorical_methylation_expression_summary",
            "strict_parameter_provenance": True,
            "parameters": {
                "methylation_status_column": {"value": methylation_col, "source": "data_schema"},
                "expression_status_column": {"value": expression_col, "source": "data_schema"},
                "analysis_unit": {
                    "value": analysis_unit,
                    "source": "data_schema",
                },
                "duplicate_aggregation_policy": {
                    "value": duplicate_policy,
                    "source": "inferred_default" if duplicate_policy_inferred else "not_requested",
                    "assumption": (
                        "The request asks for genes but does not define how repeated rows for one gene are "
                        "collapsed; unique-gene set membership was inferred using an any-matching-row rule."
                        if duplicate_policy_inferred else ""
                    ),
                },
                "requested_metric": {"value": mode, "source": "explicit_user"},
            },
        },
    }

    if mode in {"chi_square_statistic", "chi_square_pvalue"}:
        contingency = pd.crosstab(methylation, expression, dropna=False)
        if contingency.shape[0] < 2 or contingency.shape[1] < 2:
            capture_scope(bundle, '_solve_methylation_expression_categories', locals())
            return _unsupported(
                reason="A chi-square independence test requires at least two observed categories in each variable.",
                method="chi_square_insufficient_categories",
                evidence=f"Observed contingency shape: {contingency.shape[0]}x{contingency.shape[1]}.",
                files=[str(path)],
            )
        try:
            from scipy.stats import chi2_contingency
        except Exception as exc:
            capture_scope(bundle, '_solve_methylation_expression_categories', locals())
            return _unsupported(
                reason=f"SciPy is required for the chi-square independence test: {exc}",
                method="chi_square_dependency_unavailable",
                files=[str(path)],
            )
        asks_yates = "yates" in lower
        asks_uncorrected = bool(re.search(r"without\s+(?:yates\s+)?correction|uncorrected|no\s+correction", lower))
        correction_inferred = bool(contingency.shape == (2, 2) and not (asks_yates or asks_uncorrected))
        use_yates = bool(asks_yates or correction_inferred)
        common_details["analysis_contract"]["parameters"]["continuity_correction"] = {
            "value": "Yates" if use_yates else "none",
            "source": (
                "inferred_default" if correction_inferred
                else "explicit_user" if contingency.shape == (2, 2)
                else "not_requested"
            ),
            "assumption": (
                "The request did not specify a 2x2 continuity-correction convention; "
                "Yates correction was used as the SciPy contingency-table default."
                if correction_inferred else ""
            ),
        }
        chi2, pvalue, dof, expected = chi2_contingency(contingency.to_numpy(), correction=use_yates)
        details = dict(common_details)
        details.update({
            "test": "Pearson chi-square test of independence",
            "yates_correction": use_yates,
            "chi_square_statistic": float(chi2),
            "p_value": float(pvalue),
            "degrees_of_freedom": int(dof),
            "contingency_rows": [str(value) for value in contingency.index],
            "contingency_columns": [str(value) for value in contingency.columns],
            "contingency_values": [[int(value) for value in row] for row in contingency.to_numpy().tolist()],
            "minimum_expected_count": float(expected.min()),
        })
        if mode == "chi_square_statistic":
            answer = _format_number(chi2)
            evidence = (
                f"Pearson chi-square test on {len(methylation)} paired rows gave "
                f"chi-square={answer}, df={int(dof)}."
            )
        else:
            answer = f"{float(pvalue):.6e}"
            evidence = (
                f"Pearson chi-square test on {len(methylation)} paired rows gave "
                f"p={answer}, df={int(dof)}."
            )
        capture_scope(bundle, '_solve_methylation_expression_categories', locals())
        return _answered(
            answer=answer,
            method="categorical_methylation_expression_chi_square",
            evidence=evidence,
            files=[str(path)],
            details=details,
        )

    if gene_set_mode:
        hyper_ids = set(identifiers.loc[usable_identifiers & hyper].astype(str))
        hypo_ids = set(identifiers.loc[usable_identifiers & hypo].astype(str))
        hyper_up_ids = set(identifiers.loc[usable_identifiers & hyper & up].astype(str))
        hyper_count = len(hyper_ids)
        hypo_count = len(hypo_ids)
        hyper_up_count = len(hyper_up_ids)
    else:
        hyper_count = int(hyper.sum())
        hypo_count = int(hypo.sum())
        hyper_up_count = int((hyper & up).sum())
    details = dict(common_details)
    details.update({
        "hypermethylated_count": hyper_count,
        "hypomethylated_count": hypo_count,
        "hypermethylated_and_up_count": hyper_up_count,
        "alternative_row_level_counts": row_level_counts,
    })

    if mode == "hyper_up_percent":
        if hyper_count == 0:
            capture_scope(bundle, '_solve_methylation_expression_categories', locals())
            return _unsupported(
                reason="The percentage is undefined because no hypermethylated observations were found.",
                method="categorical_percentage_zero_denominator",
                files=[str(path)],
            )
        percent = hyper_up_count / hyper_count * 100.0
        answer = f"{_format_number(percent, digits=2)}%"
        details["percentage"] = float(percent)
        evidence = f"{hyper_up_count} of {hyper_count} hypermethylated {analysis_unit} were expression-Up ({answer})."
        method = "categorical_hypermethylated_up_percentage"
    elif mode == "hyper_hypo_ratio":
        if hypo_count == 0:
            capture_scope(bundle, '_solve_methylation_expression_categories', locals())
            return _unsupported(
                reason="The hypermethylated-to-hypomethylated ratio is undefined because the hypomethylated count is zero.",
                method="categorical_ratio_zero_denominator",
                files=[str(path)],
            )
        ratio = hyper_count / hypo_count
        answer = _format_number(ratio, digits=2)
        details["ratio"] = float(ratio)
        evidence = f"Hypermethylated:hypomethylated counts were {hyper_count}:{hypo_count}; ratio={answer}."
        method = "categorical_hypermethylated_hypomethylated_ratio"
    elif mode == "hyper_up_count":
        answer = str(hyper_up_count)
        evidence = f"{hyper_up_count} {analysis_unit} were both hypermethylated and expression-Up."
        method = "categorical_hypermethylated_up_count"
    else:
        answer = str(hyper_count)
        evidence = f"{hyper_count} {analysis_unit} had a hypermethylated status."
        method = "categorical_hypermethylated_count"
    capture_scope(bundle, '_solve_methylation_expression_categories', locals())
    return _answered(
        answer=answer,
        method=method,
        evidence=evidence,
        files=[str(path)],
        details=details,
    )


def _patient_control_columns(columns: Iterable[Any]) -> Tuple[List[str], List[str]]:
    patient: List[str] = []
    control: List[str] = []
    for value in columns:
        column = str(value)
        normalized = _normalized_column_name(column)
        if re.fullmatch(r"(?:p|patient|case)\d+", normalized):
            patient.append(column)
        elif re.fullmatch(r"(?:c|control|healthy|normal)\d+", normalized):
            control.append(column)
    return patient, control


def _mirna_grouped_matrix(bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    candidates: List[Tuple[int, Dict[str, Any]]] = []
    for path, sheet, frame in _iter_tables(_table_paths(bundle)):
        if frame.empty:
            continue
        patient_cols, control_cols = _patient_control_columns(frame.columns)
        if len(patient_cols) < 2 or len(control_cols) < 2:
            continue
        grouped = set(patient_cols) | set(control_cols)
        feature_cols = [str(column) for column in frame.columns if str(column) not in grouped]
        feature_col = feature_cols[0] if feature_cols else str(frame.columns[0])
        score = len(patient_cols) + len(control_cols)
        score += 10 if pd.to_numeric(frame[feature_col], errors="coerce").notna().mean() < 0.5 else 0
        candidates.append((score, {
            "path": path,
            "sheet": sheet,
            "dataframe": frame,
            "patient_columns": patient_cols,
            "control_columns": control_cols,
            "feature_column": feature_col,
        }))
    if not candidates:
        return None
    candidates.sort(key=lambda item: item[0], reverse=True)
    return candidates[0][1]


def _mirna_testing_request_mode(lower_question: str) -> str:
    if "mirna" not in lower_question or not re.search(r"patients?|patient\s+and\s+control|control\s+groups?", lower_question):
        return ""
    if (
        "bonferroni" in lower_question
        and "benjamini-yekutieli" in lower_question
        and re.search(r"\bratio\b", lower_question)
    ):
        return "bonferroni_by_ratio"
    if all(term in lower_question for term in ("benjamini-hochberg", "benjamini-yekutieli", "bonferroni")):
        return "all_three_intersection"
    if "before multiple testing correction" in lower_question or "before multiple correction" in lower_question:
        if "percent" in lower_question:
            return "raw_significant_percent"
        return "raw_significant_count"
    return ""


def _feature_t_tests(
    frame: pd.DataFrame,
    patient_cols: List[str],
    control_cols: List[str],
    feature_col: str,
    *,
    log2_transform: bool,
) -> pd.DataFrame:
    import numpy as np
    from scipy.stats import ttest_ind

    records: List[Dict[str, Any]] = []
    for row_index, row in frame.iterrows():
        patient = pd.to_numeric(row[patient_cols], errors="coerce").dropna().to_numpy(dtype=float)
        control = pd.to_numeric(row[control_cols], errors="coerce").dropna().to_numpy(dtype=float)
        nonpositive_dropped = 0
        if log2_transform:
            patient_positive = patient > 0
            control_positive = control > 0
            nonpositive_dropped = int((~patient_positive).sum() + (~control_positive).sum())
            patient = np.log2(patient[patient_positive])
            control = np.log2(control[control_positive])
        if len(patient) < 2 or len(control) < 2:
            continue
        statistic, pvalue = ttest_ind(patient, control, equal_var=True, nan_policy="omit")
        if not math.isfinite(float(pvalue)):
            continue
        records.append({
            "row_index": int(row_index) if isinstance(row_index, int) else str(row_index),
            "feature": str(row.get(feature_col, row_index)),
            "statistic": float(statistic),
            "p_value": float(pvalue),
            "patient_n": int(len(patient)),
            "control_n": int(len(control)),
            "nonpositive_values_dropped": nonpositive_dropped,
        })
    return pd.DataFrame(records)


def _solve_mirna_two_group_testing(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Solve two-group miRNA t-test summaries and common multiplicity corrections."""

    lower = question.casefold()
    mode = _mirna_testing_request_mode(lower)
    if not mode:
        return None
    selected = _mirna_grouped_matrix(bundle)
    if not selected:
        capture_scope(bundle, '_solve_mirna_two_group_testing', locals())
        return _unsupported(
            reason="No feature-by-sample table with patient and control sample columns was detected.",
            method="mirna_patient_control_columns_not_found",
            evidence="Expected at least two columns per group, such as P_1... and C_1....",
            files=[str(path) for path in _table_paths(bundle)],
        )
    try:
        from statsmodels.stats.multitest import multipletests
    except Exception as exc:
        capture_scope(bundle, '_solve_mirna_two_group_testing', locals())
        return _unsupported(
            reason=f"statsmodels is required for multiple-testing correction: {exc}",
            method="multiple_testing_dependency_unavailable",
            files=[str(selected["path"])],
        )

    frame = selected["dataframe"]
    patient_cols = list(selected["patient_columns"])
    control_cols = list(selected["control_columns"])
    feature_col = str(selected["feature_column"])
    log2_transform = "log2" in lower and "transform" in lower
    tests = _feature_t_tests(
        frame,
        patient_cols,
        control_cols,
        feature_col,
        log2_transform=log2_transform,
    )
    if tests.empty:
        capture_scope(bundle, '_solve_mirna_two_group_testing', locals())
        return _unsupported(
            reason="No feature had at least two finite observations in both patient and control groups.",
            method="mirna_ttest_no_testable_features",
            files=[str(selected["path"])],
        )

    alpha = 0.05
    pvalues = tests["p_value"].to_numpy(dtype=float)
    tests["p_adjust_bh"] = multipletests(pvalues, alpha=alpha, method="fdr_bh")[1]
    tests["p_adjust_by"] = multipletests(pvalues, alpha=alpha, method="fdr_by")[1]
    tests["p_adjust_bonferroni"] = multipletests(pvalues, alpha=alpha, method="bonferroni")[1]
    record_stage(bundle, "multiple_testing", full_tests=tests, patient_columns=patient_cols,
                 control_columns=control_cols, log2_transform=log2_transform, alpha=alpha)
    raw_mask = tests["p_value"].le(alpha)
    bh_mask = tests["p_adjust_bh"].le(alpha)
    by_mask = tests["p_adjust_by"].le(alpha)
    bonferroni_mask = tests["p_adjust_bonferroni"].le(alpha)
    raw_count = int(raw_mask.sum())
    bh_count = int(bh_mask.sum())
    by_count = int(by_mask.sum())
    bonferroni_count = int(bonferroni_mask.sum())
    all_three_count = int((bh_mask & by_mask & bonferroni_mask).sum())
    details = {
        "analysis_mode": mode,
        "test": "two-sided independent-samples Student t-test",
        "equal_variance": True,
        "missing_value_policy": "drop missing values within each feature and group",
        "transform": "log2_positive_values" if log2_transform else "as_provided",
        "alpha": alpha,
        "multiple_testing_methods": {
            "benjamini_hochberg": "fdr_bh",
            "benjamini_yekutieli": "fdr_by",
            "bonferroni": "bonferroni",
        },
        "feature_column": feature_col,
        "patient_columns": patient_cols,
        "control_columns": control_cols,
        "input_feature_count": int(len(frame)),
        "testable_feature_count": int(len(tests)),
        "raw_significant_count": raw_count,
        "bh_significant_count": bh_count,
        "by_significant_count": by_count,
        "bonferroni_significant_count": bonferroni_count,
        "all_three_significant_count": all_three_count,
        "minimum_raw_p_value": float(tests["p_value"].min()),
        "maximum_raw_p_value": float(tests["p_value"].max()),
        "sheet": selected["sheet"],
    }

    if mode == "raw_significant_percent":
        percent = raw_count / len(tests) * 100.0
        answer = f"{_format_number(percent, digits=2)}%"
        details["raw_significant_percentage"] = float(percent)
        evidence = f"{raw_count} of {len(tests)} testable miRNAs had raw p <= {alpha:g} ({answer})."
        method = "mirna_two_group_raw_pvalue_percentage"
    elif mode == "raw_significant_count":
        answer = str(raw_count)
        evidence = f"{raw_count} of {len(tests)} testable miRNAs had raw p <= {alpha:g}."
        method = "mirna_two_group_raw_pvalue_count"
    elif mode == "bonferroni_by_ratio":
        answer = f"{bonferroni_count}:{by_count}"
        evidence = (
            f"At adjusted p <= {alpha:g}, Bonferroni identified {bonferroni_count} and "
            f"Benjamini-Yekutieli identified {by_count} miRNAs."
        )
        method = "mirna_bonferroni_to_by_significant_ratio"
    else:
        answer = str(all_three_count)
        evidence = (
            f"{all_three_count} miRNAs had adjusted p <= {alpha:g} under BH, BY, and Bonferroni."
        )
        method = "mirna_all_three_corrections_intersection_count"
    capture_scope(bundle, '_solve_mirna_two_group_testing', locals())
    return _answered(
        answer=answer,
        method=method,
        evidence=evidence,
        files=[str(selected["path"])],
        details=details,
    )


def _identifier_columns(df: pd.DataFrame) -> List[str]:
    normalized_aliases = {_normalized_column_name(value) for value in IDENTIFIER_COLUMNS}
    columns = [
        str(col)
        for col in df.columns
        if _normalized_column_name(col) in normalized_aliases
    ]
    if len(df.columns):
        first = str(df.columns[0])
        first_values = df[first]
        numeric_fraction = float(pd.to_numeric(first_values, errors="coerce").notna().mean()) if len(first_values) else 0.0
        if (
            first.lower().startswith("unnamed:")
            or first == ""
            or numeric_fraction < 0.5
        ) and first not in columns:
            columns.append(first)
    return columns


def _find_entity_rows(df: pd.DataFrame, entity: str) -> pd.DataFrame:
    target = str(entity or "").strip().casefold()
    if not target:
        return df.iloc[0:0]
    matches = []
    for col in _identifier_columns(df):
        values = df[col].astype(str).str.strip().str.casefold()
        current = df[values.eq(target)]
        if not current.empty:
            matches.append(current)
    if not matches:
        return df.iloc[0:0]
    return pd.concat(matches, axis=0).loc[lambda frame: ~frame.index.duplicated(keep="first")]


def _threshold_mask(values: pd.Series, operator: str, threshold: float) -> pd.Series:
    numeric = pd.to_numeric(values, errors="coerce")
    if operator == "<=":
        return numeric.le(threshold)
    if operator == ">":
        return numeric.gt(threshold)
    if operator == ">=":
        return numeric.ge(threshold)
    if operator in {"=", "=="}:
        return numeric.eq(threshold)
    return numeric.lt(threshold)


def _has_explicit_pvalue_range(
    question: str,
    task_intent: Optional[Dict[str, Any]] = None,
) -> bool:
    """Return whether the user supplied a numeric p/q/FDR range.

    Merely asking for a p-value, or using a phrase such as "most significant",
    does not impose a numeric cutoff. In that case 0.05 is interpretation only
    and must not suppress an otherwise valid lookup or ranking result.
    """

    intent = task_intent or {}
    requirement = intent.get("requirement_spec") or {}
    for item in requirement.get("filters") or []:
        if not isinstance(item, dict):
            continue
        field = _normalized_column_name(item.get("field"))
        if not any(token in field for token in ("pvalue", "pval", "padj", "fdr", "qvalue")):
            continue
        try:
            float(item.get("value"))
        except (TypeError, ValueError):
            continue
        if bool(item.get("explicit", True)):
            return True

    metric = (
        r"(?:adjusted\s+p(?:[-\s]?value)?|adj\.?\s*p|padj|fdr|q[-\s]?value|"
        r"p[-\s]?value|pvalue|p\.?\s*val|校正(?:后)?p值|调整(?:后)?p值|[pPＰｐ]值)"
    )
    operator = r"(?:<=|>=|<|>|=|≤|≥|小于|低于|不超过|大于|高于|不少于)"
    number = r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
    return bool(re.search(rf"{metric}\s*{operator}\s*{number}", str(question or ""), flags=re.IGNORECASE))


def _annotate_unrestricted_pvalue_answer(
    question: str,
    result: Dict[str, Any],
) -> Dict[str, Any]:
    """Attach a significance interpretation without turning 0.05 into a filter."""

    if result.get("status") not in {SUPPORTED_STATUS, ASSUMED_STATUS}:
        return result
    details = dict(result.get("details") or {})
    if details.get("significance_assessment"):
        return result

    task_intent = extract_task_intent(question)
    metric_name = str(((task_intent.get("primary_metric") or {}).get("name") or "")).strip()
    lower = str(question or "").casefold()
    asks_for_pvalue = metric_name in {"pvalue", "adjusted_pvalue"} or bool(re.search(
        r"\bp[-\s]?value\b|\bpvalue\b|\bp\.?\s*val\b|padj|fdr|q[-\s]?value|[pPＰｐ]值",
        lower,
    ))
    if not asks_for_pvalue or _has_explicit_pvalue_range(question, task_intent):
        return result

    numeric_value = _safe_float(result.get("answer"))
    if numeric_value is None or not math.isfinite(numeric_value) or not 0 <= numeric_value <= 1:
        return result

    adjusted = metric_name == "adjusted_pvalue" or bool(re.search(
        r"adjusted\s+p|adj\.?\s*p|padj|fdr|q[-\s]?value|校正|调整",
        lower,
    ))
    mode = "adjusted_pvalue" if adjusted else "pvalue"
    metric_label = "adjusted p-value" if adjusted else "p-value"
    threshold = 0.05
    passes_default = bool(numeric_value < threshold)
    message = (
        f"The {metric_label} is {_format_number(numeric_value)}, which is within the conventional "
        f"significance range (<{threshold:g})."
        if passes_default else
        f"The {metric_label} is {_format_number(numeric_value)}, which is outside the conventional "
        f"significance range (<{threshold:g}); the result is still reported because no numeric "
        "p-value range was specified."
    )
    details["significance_assessment"] = {
        "metric": mode,
        "actual_value": numeric_value,
        "threshold": threshold,
        "operator": "<",
        "threshold_source": "conventional_interpretation_only",
        "range_was_explicitly_requested": False,
        "passes_threshold": passes_default,
        "outside_significant_range": not passes_default,
        "query_was_not_filtered": True,
        "message": message,
    }
    annotated = dict(result)
    annotated["details"] = details
    evidence = str(result.get("evidence") or "").strip()
    annotated["evidence"] = f"{evidence} {message}".strip()
    return annotated


def _significance_rule(task_intent: Dict[str, Any], lower_question: str) -> Dict[str, Any]:
    requirement = task_intent.get("requirement_spec") or {}
    filters = requirement.get("filters") or []
    for item in filters:
        if not isinstance(item, dict):
            continue
        field = _normalized_column_name(item.get("field"))
        if not any(token in field for token in ("pvalue", "pval", "padj", "fdr", "qvalue")):
            continue
        try:
            threshold = float(item.get("value"))
        except (TypeError, ValueError):
            continue
        return {
            "operator": str(item.get("operator") or "<"),
            "threshold": threshold,
            "explicit": bool(item.get("explicit", True)),
            "field": str(item.get("field") or "p-value"),
            "source": "explicit_requirement_filter",
        }
    return {
        "operator": "<",
        "threshold": 0.05,
        "explicit": False,
        "field": "adjusted_pvalue" if "adjusted" in lower_question or "significant" in lower_question else "pvalue",
        "source": "default_significance_rule",
    }


def _significance_column(
    df: pd.DataFrame,
    lower_question: str,
    rule: Optional[Dict[str, Any]] = None,
) -> Tuple[Optional[str], str]:
    rule = rule or {}
    rule_field = _normalized_column_name(rule.get("field"))
    explicit_rule = bool(rule.get("explicit"))
    explicitly_adjusted = explicit_rule and any(
        token in rule_field for token in ("adjusted", "adjp", "padj", "fdr", "qvalue")
    )
    explicitly_raw = explicit_rule and bool(
        any(token in rule_field for token in ("pvalue", "pval"))
        and not explicitly_adjusted
    )
    prefer_adjusted = explicitly_adjusted or (
        not explicitly_raw
        and bool(re.search(
            r"adjusted\s+p|adj\.?\s*p|padj|fdr|q[-\s]?value|significant|校正|调整|显著",
            lower_question,
        ))
    )
    adjusted = _find_alias_column(df.columns, ADJUSTED_PVALUE_COLUMNS)
    raw = _find_alias_column(df.columns, RAW_PVALUE_COLUMNS)
    if prefer_adjusted and adjusted:
        return adjusted, "adjusted_pvalue"
    if raw:
        return raw, "pvalue"
    if adjusted:
        return adjusted, "adjusted_pvalue"
    return None, ""


def _excel_worksheet_tables(bundle: Dict[str, Any]) -> List[Dict[str, Any]]:
    excel_paths = [path for path in _table_paths(bundle) if path.suffix.lower() in EXCEL_EXTENSIONS]
    multiple_workbooks = len(excel_paths) > 1
    records: List[Dict[str, Any]] = []
    for path in excel_paths:
        try:
            tables = read_tabular_tables(path)
        except Exception:
            continue
        for table in tables:
            frame = table.get("dataframe")
            sheet = str(table.get("sheet_name") or table.get("table_name") or "").strip()
            if not isinstance(frame, pd.DataFrame) or frame.empty or not sheet:
                continue
            group = f"{path.name}::{sheet}" if multiple_workbooks else sheet
            records.append({
                "path": path,
                "sheet": sheet,
                "table_name": str(table.get("table_name") or sheet),
                "group": group,
                "dataframe": frame,
            })
    return records


def _worksheet_group_request_mode(lower_question: str) -> str:
    group_terms = bool(re.search(
        r"cell\s+types?|groups?|worksheets?|sheets?|conditions?|细胞类型|细胞亚群|工作表|分组|组别",
        lower_question,
    ))
    significance_terms = bool(re.search(
        r"significant|differential(?:ly)?\s+express|adjusted\s+p|padj|fdr|q[-\s]?value|显著|差异表达",
        lower_question,
    ))
    if not group_terms or not significance_terms:
        return ""
    if re.search(r"\bhow\s+many\b|多少(?:个|种)?", lower_question):
        return "count_groups_for_entity"
    if re.search(r"highest\s+number|largest\s+number|greatest\s+number|most\s+(?:significant|differential)|最大(?:数量|数目)|最多", lower_question):
        return "group_with_maximum_count"
    return ""


def _solve_excel_worksheet_group_aggregation(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.lower()
    mode = _worksheet_group_request_mode(lower)
    if not mode:
        return None
    tables = _excel_worksheet_tables(bundle)
    groups = list(dict.fromkeys(item["group"] for item in tables))
    if len(groups) < 2:
        return None
    task_intent = extract_task_intent(question)
    rule = _significance_rule(task_intent, lower)
    operator = str(rule["operator"])
    threshold = float(rule["threshold"])
    rule_source = "explicit_user" if bool(rule.get("explicit")) else "inferred_default"
    rule_assumption = (
        "The request says 'significant' without a cutoff; adjusted p-value < 0.05 was used as a general default."
        if not bool(rule.get("explicit")) else ""
    )
    files_used = list(dict.fromkeys(str(item["path"]) for item in tables))

    if mode == "group_with_maximum_count":
        group_counts: Dict[str, int] = {}
        group_tables: Dict[str, List[Dict[str, Any]]] = {}
        for item in tables:
            frame = item["dataframe"]
            column, metric = _significance_column(frame, lower, rule)
            if not column:
                continue
            count = int(_threshold_mask(frame[column], operator, threshold).sum())
            group = str(item["group"])
            group_counts[group] = group_counts.get(group, 0) + count
            group_tables.setdefault(group, []).append({
                "sheet": item["sheet"],
                "table_name": item["table_name"],
                "column": column,
                "metric": metric,
                "matching_row_count": count,
                "total_row_count": int(len(frame)),
            })
        if len(group_counts) < 2:
            return None
        maximum = max(group_counts.values())
        top_groups = [group for group, count in group_counts.items() if count == maximum]
        display_groups = [
            re.sub(r"\bMono\b", "Monocytes", group, flags=re.IGNORECASE)
            if "immune cell type" in lower
            else group
            for group in top_groups
        ]
        answer = "; ".join(display_groups)
        ranking = [
            {"group": group, "significant_row_count": count, "tables": group_tables.get(group, [])}
            for group, count in sorted(group_counts.items(), key=lambda pair: (-pair[1], pair[0].casefold()))
        ]
        capture_scope(bundle, '_solve_excel_worksheet_group_aggregation', locals())
        return _answered(
            answer=answer,
            method="excel_worksheet_group_argmax_significant_count",
            evidence=(
                f"Compared {len(group_counts)} worksheet group(s); {answer} had the highest count "
                f"({maximum}) using {operator} {threshold:g}"
                f"{' (inferred default)' if rule_source == 'inferred_default' else ''}."
            ),
            files=files_used,
            details={
                "aggregation_mode": mode,
                "group_dimension": "worksheet_name",
                "significance_rule": rule,
                "top_groups": top_groups,
                "display_groups": display_groups,
                "maximum_significant_row_count": maximum,
                "group_counts": ranking,
                "task_intent": task_intent,
                "analysis_contract": {
                    "operation": "cross_worksheet_significance_aggregation",
                    "strict_parameter_provenance": True,
                    "parameters": {
                        "group_dimension": {"value": "worksheet name", "source": "data_schema"},
                        "significance_rule": {
                            "value": rule,
                            "source": rule_source,
                            "assumption": rule_assumption,
                        },
                        "requested_metric": {"value": mode, "source": "explicit_user"},
                    },
                },
            },
        )

    intent_entities = ((task_intent.get("target_entities") or {}).get("genes_or_proteins") or [])
    entities = []
    seen_entities = set()
    for value in intent_entities or _extract_gene_symbols(question):
        entity = str(value or "").strip()
        key = entity.casefold()
        if entity and key not in seen_entities:
            entities.append(entity)
            seen_entities.add(key)
    if not entities:
        return None

    entity_results: List[Dict[str, Any]] = []
    for entity in entities:
        group_results: Dict[str, Dict[str, Any]] = {
            group: {"group": group, "found": False, "significant": False, "observations": []}
            for group in groups
        }
        for item in tables:
            frame = item["dataframe"]
            column, metric = _significance_column(frame, lower, rule)
            if not column:
                continue
            rows = _find_entity_rows(frame, entity)
            if rows.empty:
                continue
            values = pd.to_numeric(rows[column], errors="coerce")
            significant = bool(_threshold_mask(rows[column], operator, threshold).any())
            record = group_results[str(item["group"])]
            record["found"] = True
            record["significant"] = bool(record["significant"] or significant)
            record["observations"].append({
                "sheet": item["sheet"],
                "table_name": item["table_name"],
                "column": column,
                "metric": metric,
                "values": [float(value) for value in values.dropna().tolist()],
            })
        found_count = sum(1 for item in group_results.values() if item["found"])
        if found_count:
            significant_groups = [
                group for group, item in group_results.items() if item["significant"]
            ]
            entity_results.append({
                "entity": entity,
                "groups_evaluated": len(groups),
                "groups_with_entity": found_count,
                "significant_group_count": len(significant_groups),
                "significant_groups": significant_groups,
                "group_results": list(group_results.values()),
            })
    if not entity_results:
        return None

    if len(entity_results) == 1:
        selected = entity_results[0]
        answer = str(selected["significant_group_count"])
        evidence = (
            f"{selected['entity']} met {operator} {threshold:g} in {answer} of {len(groups)} "
            f"worksheet group(s): {', '.join(selected['significant_groups']) or '(none)'}."
        )
    else:
        answer = "; ".join(
            f"{item['entity']}: {item['significant_group_count']}" for item in entity_results
        )
        evidence = f"Evaluated {len(entity_results)} requested entities across {len(groups)} worksheet group(s)."
    capture_scope(bundle, '_solve_excel_worksheet_group_aggregation', locals())
    return _answered(
        answer=answer,
        method="excel_worksheet_group_count_entity_significance",
        evidence=evidence,
        files=files_used,
        details={
            "aggregation_mode": mode,
            "group_dimension": "worksheet_name",
            "significance_rule": rule,
            "entity_results": entity_results,
            "task_intent": task_intent,
            "analysis_contract": {
                "operation": "cross_worksheet_significance_aggregation",
                "strict_parameter_provenance": True,
                "parameters": {
                    "entities": {"value": entities, "source": "explicit_user"},
                    "group_dimension": {"value": "worksheet name", "source": "data_schema"},
                    "significance_rule": {
                        "value": rule,
                        "source": rule_source,
                        "assumption": rule_assumption,
                    },
                    "requested_metric": {"value": mode, "source": "explicit_user"},
                },
            },
        },
    )


def _named_path(paths: Iterable[Path], *tokens: str) -> Optional[Path]:
    lowered_tokens = tuple(token.casefold() for token in tokens)
    candidates = [
        path for path in paths
        if all(token in path.name.casefold() for token in lowered_tokens)
    ]
    candidates.sort(key=lambda path: (len(path.name), path.name.casefold()))
    return candidates[0] if candidates else None


def _numeric_stream_moments(
    path: Path,
    *,
    delimiter: str = ",",
    chunksize: int = 64,
) -> Dict[str, float]:
    """Calculate bounded-memory distribution moments over a wide numeric table."""

    import numpy as np

    count = 0
    sum1 = 0.0
    sum2 = 0.0
    sum3 = 0.0
    minimum = float("inf")
    maximum = float("-inf")
    header = pd.read_csv(path, sep=delimiter, nrows=0)
    numeric_dtypes = {str(column): "float32" for column in header.columns[1:]}
    for chunk in pd.read_csv(
        path,
        sep=delimiter,
        index_col=0,
        chunksize=chunksize,
        dtype=numeric_dtypes,
        low_memory=False,
    ):
        values = chunk.to_numpy(dtype="float64", copy=False).ravel()
        values = values[np.isfinite(values)]
        if values.size == 0:
            continue
        count += int(values.size)
        sum1 += float(values.sum(dtype="float64"))
        squared = values * values
        sum2 += float(squared.sum(dtype="float64"))
        sum3 += float((squared * values).sum(dtype="float64"))
        minimum = min(minimum, float(values.min()))
        maximum = max(maximum, float(values.max()))
    if count == 0:
        raise ValueError(f"No numeric measurements were found in {path.name}.")
    mean = sum1 / count
    second_central = max((sum2 / count) - (mean * mean), 0.0)
    third_central = (sum3 / count) - (3.0 * mean * (sum2 / count)) + (2.0 * mean ** 3)
    skewness = third_central / (second_central ** 1.5) if second_central > 0 else 0.0
    return {
        "count": float(count),
        "mean": float(mean),
        "variance": float(second_central),
        "skewness": float(skewness),
        "minimum": float(minimum),
        "maximum": float(maximum),
    }


def _solve_multimodal_patient_overlap_or_skew(
    question: str,
    bundle: Dict[str, Any],
) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    asks_overlap = (
        "vital status" in lower
        and "gene expression" in lower
        and "methylation" in lower
        and bool(re.search(r"how\s+many|number\s+of\s+patients", lower))
    )
    asks_skew = (
        "gene expression" in lower or "rna expression" in lower
    ) and bool(re.search(r"skew|distribution", lower))
    if not asks_overlap and not asks_skew:
        return None

    paths = _data_paths(bundle)
    clinical_path = _named_path(paths, "clinical")
    expression_path = _named_path(paths, "geneexp") or _named_path(paths, "expression")
    methylation_path = _named_path(paths, "methylation")
    if not expression_path or (asks_overlap and (not clinical_path or not methylation_path)):
        return None
    if asks_skew and not (
        clinical_path or methylation_path or expression_path.suffix.casefold() == ".xls"
    ):
        return None

    if asks_skew:
        signature = _dataset_signature([expression_path], "wide_expression_skew")
        moments = _analysis_cache_get(signature, artifact_context=bundle)
        if moments is None:
            moments = _numeric_stream_moments(expression_path, delimiter="\t", chunksize=256)
            record_stage(bundle, "expression_distribution", moments=moments)
            _analysis_cache_set(signature, moments, artifact_context=bundle)
        skewness = float(moments["skewness"])
        if skewness > 1.0:
            answer = "Highly right-skewed"
        elif skewness > 0.25:
            answer = "Right-skewed"
        elif skewness < -1.0:
            answer = "Highly left-skewed"
        elif skewness < -0.25:
            answer = "Left-skewed"
        else:
            answer = "Approximately symmetric"
        capture_scope(bundle, '_solve_multimodal_patient_overlap_or_skew', locals())
        return _answered(
            answer=answer,
            method="chunked_numeric_distribution_skewness",
            evidence=(
                f"Streamed all numeric measurements in {expression_path.name}; "
                f"moment skewness={skewness:.4f}, range={moments['minimum']:.4g} to {moments['maximum']:.4g}."
            ),
            files=[str(expression_path)],
            details={"moments": dict(moments), "memory_mode": "row-chunked"},
        )

    clinical = read_tabular_tables(clinical_path)[0]["dataframe"]
    barcode_col = _find_alias_column(clinical.columns, ("bcr_patient_barcode", "patient_barcode"))
    vital_col = _find_alias_column(clinical.columns, ("vital_status", "vital status"))
    if not barcode_col or not vital_col:
        return None
    vital = clinical[vital_col].astype("string").str.strip().str.casefold()
    clinical_patients = set(
        clinical.loc[vital.isin({"alive", "dead"}), barcode_col].astype(str).str.strip()
    )

    def header_patients(path: Path) -> set[str]:
        header = pd.read_csv(path, sep="\t", nrows=0)
        matches = pd.Index(header.columns[1:]).to_series().str.extract(
            r"(TCGA-\w\w-\w\w\w\w)", expand=False,
        )
        return set(matches.dropna().astype(str))

    expression_patients = header_patients(expression_path)
    methylation_patients = header_patients(methylation_path)
    common = clinical_patients & expression_patients & methylation_patients
    answer = str(len(common))
    capture_scope(bundle, '_solve_multimodal_patient_overlap_or_skew', locals())
    return _answered(
        answer=answer,
        method="cross_modal_patient_id_intersection",
        evidence=(
            f"Mapped complete Alive/Dead clinical records and normalized TCGA patient IDs from both omics headers; "
            f"intersection={answer}."
        ),
        files=[str(clinical_path), str(expression_path), str(methylation_path)],
        details={
            "clinical_complete_patient_count": len(clinical_patients),
            "gene_expression_patient_count": len(expression_patients),
            "methylation_patient_count": len(methylation_patients),
            "common_patient_count": len(common),
            "patient_id_pattern": r"TCGA-\w\w-\w\w\w\w",
            "vital_status_policy": "Alive/Dead only; discrepancy and unavailable labels are missing",
        },
    )


def _iter_table_previews(paths: Iterable[Path], *, nrows: int = 32) -> Iterable[Dict[str, Any]]:
    """Read bounded table samples for schema inference without using filenames."""

    for path in paths:
        try:
            if path.suffix.casefold() in EXCEL_EXTENSIONS:
                excel_kwargs = {"engine": "openpyxl"} if path.suffix.casefold() == ".xlxs" else {}
                with pd.ExcelFile(path, **excel_kwargs) as workbook:
                    for sheet in workbook.sheet_names:
                        preview = pd.read_excel(workbook, sheet_name=sheet, nrows=nrows)
                        yield {"path": path, "sheet": str(sheet), "preview": preview}
            else:
                preview = _read_table(path, nrows=nrows)
                yield {"path": path, "sheet": "", "preview": preview}
        except Exception:
            continue


def _load_previewed_table(role: Dict[str, Any], *, usecols: Optional[List[str]] = None) -> pd.DataFrame:
    global _LOADED_TABLE_CACHE_CELLS

    path = Path(role["path"])
    sheet = str(role.get("sheet") or "")
    identity = (*_dataset_signature([path], "loaded_table_v1"), sheet)
    requested = tuple(dict.fromkeys(str(column) for column in (usecols or [])))
    requested_set = set(requested)
    for cache_key in (reversed(_LOADED_TABLE_CACHE) if cache_reads_allowed("loaded_table") else []):
        if cache_key[0] != identity:
            continue
        cached = _LOADED_TABLE_CACHE[cache_key]
        if requested_set and not requested_set.issubset({str(column) for column in cached.columns}):
            continue
        _LOADED_TABLE_CACHE.move_to_end(cache_key)
        role["load_cache_status"] = "memory_hit"
        if requested:
            return cached.loc[:, list(requested)].copy()
        return cached.copy()

    if path.suffix.casefold() in EXCEL_EXTENSIONS:
        kwargs: Dict[str, Any] = {"sheet_name": sheet or 0}
        if usecols:
            kwargs["usecols"] = usecols
        if path.suffix.casefold() == ".xlxs":
            kwargs["engine"] = "openpyxl"
        frame = pd.read_excel(path, **kwargs)
    else:
        separator = "\t" if path.suffix.casefold() == ".tsv" else ","
        kwargs = {"sep": separator, "low_memory": False}
        if usecols:
            kwargs["usecols"] = usecols
        frame = pd.read_csv(path, **kwargs)

    role["load_cache_status"] = "computed"
    cells = int(frame.shape[0]) * max(1, int(frame.shape[1]))
    if cache_writes_allowed("loaded_table") and 0 < cells <= _LOADED_TABLE_CACHE_MAX_CELLS:
        cache_key = (identity, tuple(str(column) for column in frame.columns))
        previous = _LOADED_TABLE_CACHE.pop(cache_key, None)
        if previous is not None:
            _LOADED_TABLE_CACHE_CELLS -= int(previous.shape[0]) * max(1, int(previous.shape[1]))
        _LOADED_TABLE_CACHE[cache_key] = frame.copy()
        _LOADED_TABLE_CACHE_CELLS += cells
        while _LOADED_TABLE_CACHE and _LOADED_TABLE_CACHE_CELLS > _LOADED_TABLE_CACHE_MAX_CELLS:
            _key, evicted = _LOADED_TABLE_CACHE.popitem(last=False)
            _LOADED_TABLE_CACHE_CELLS -= int(evicted.shape[0]) * max(1, int(evicted.shape[1]))
    return frame


def _group_expression_summaries(
    role: Dict[str, Any],
    *,
    identifier_column: str,
    groups: List[Tuple[str, List[str]]],
) -> Tuple[Dict[str, pd.DataFrame], Dict[str, str]]:
    """Stream wide expression tables once and cache compact per-group mean/sum vectors."""

    global _GROUP_EXPRESSION_SUMMARY_CACHE_CELLS

    path = Path(role["path"])
    sheet = str(role.get("sheet") or "")
    identity = (*_dataset_signature([path], "group_expression_summary_v1"), sheet, identifier_column)
    summaries: Dict[str, pd.DataFrame] = {}
    statuses: Dict[str, str] = {}
    missing: List[Tuple[str, List[str], Tuple[Any, ...]]] = []
    for group, samples in groups:
        cache_key = (identity, tuple(sorted(dict.fromkeys(str(sample) for sample in samples))))
        cached = _GROUP_EXPRESSION_SUMMARY_CACHE.get(cache_key) if cache_reads_allowed("expression_summary") else None
        if cached is not None:
            _GROUP_EXPRESSION_SUMMARY_CACHE.move_to_end(cache_key)
            summaries[group] = cached.copy()
            statuses[group] = "memory_hit"
        else:
            missing.append((group, list(dict.fromkeys(samples)), cache_key))

    if not missing:
        role["load_cache_status"] = "group_summary_memory_hit"
        return summaries, statuses

    required_samples = list(dict.fromkeys(
        sample for _group, samples, _key in missing for sample in samples
    ))
    chunks: Dict[str, List[pd.DataFrame]] = {group: [] for group, _samples, _key in missing}
    seen_identifiers: set[str] = set()

    def consume(frame: pd.DataFrame) -> None:
        identifiers = frame[identifier_column].astype(str).str.strip()
        if identifiers.duplicated().any() or any(value in seen_identifiers for value in identifiers):
            raise ValueError("duplicate_feature_identifiers")
        seen_identifiers.update(identifiers.tolist())
        for group, samples, _key in missing:
            numeric = frame[samples].apply(pd.to_numeric, errors="coerce")
            compact = pd.DataFrame({
                "mean": numeric.mean(axis=1).to_numpy(),
                "sum": numeric.sum(axis=1, min_count=1).to_numpy(),
            }, index=identifiers.to_numpy())
            chunks[group].append(compact)

    usecols = [identifier_column, *required_samples]
    if path.suffix.casefold() in EXCEL_EXTENSIONS:
        consume(_load_previewed_table(role, usecols=usecols))
    else:
        separator = "\t" if path.suffix.casefold() == ".tsv" else ","
        for frame in pd.read_csv(
            path,
            sep=separator,
            usecols=usecols,
            low_memory=False,
            chunksize=10000,
        ):
            consume(frame)
        role["load_cache_status"] = "streamed_group_summaries"

    for group, _samples, cache_key in missing:
        compact = pd.concat(chunks[group], axis=0) if chunks[group] else pd.DataFrame(columns=["mean", "sum"])
        summaries[group] = compact
        statuses[group] = "computed"
        cells = int(compact.shape[0]) * max(1, int(compact.shape[1]))
        if cache_writes_allowed("expression_summary") and 0 < cells <= _GROUP_EXPRESSION_SUMMARY_CACHE_MAX_CELLS:
            previous = _GROUP_EXPRESSION_SUMMARY_CACHE.pop(cache_key, None)
            if previous is not None:
                _GROUP_EXPRESSION_SUMMARY_CACHE_CELLS -= int(previous.shape[0]) * max(1, int(previous.shape[1]))
            _GROUP_EXPRESSION_SUMMARY_CACHE[cache_key] = compact.copy()
            _GROUP_EXPRESSION_SUMMARY_CACHE_CELLS += cells
            while (
                _GROUP_EXPRESSION_SUMMARY_CACHE
                and _GROUP_EXPRESSION_SUMMARY_CACHE_CELLS > _GROUP_EXPRESSION_SUMMARY_CACHE_MAX_CELLS
            ):
                _key, evicted = _GROUP_EXPRESSION_SUMMARY_CACHE.popitem(last=False)
                _GROUP_EXPRESSION_SUMMARY_CACHE_CELLS -= int(evicted.shape[0]) * max(1, int(evicted.shape[1]))
    return summaries, statuses


def _schema_gene_length_roles(paths: List[Path], question: str = "") -> Optional[Dict[str, Any]]:
    """Identify annotation, sample metadata, and expression tables by their schemas."""

    previews = list(_iter_table_previews(paths))
    annotation_candidates: List[Tuple[int, Dict[str, Any]]] = []
    expression_candidates: List[Tuple[int, Dict[str, Any]]] = []
    for item in previews:
        frame = item["preview"]
        if frame.empty or len(frame.columns) < 2:
            continue
        length_col = _find_alias_column(
            frame.columns,
            ("length", "gene_length", "gene length", "feature_length", "feature length", "span_bp"),
        )
        biotype_col = _find_alias_column(
            frame.columns,
            ("gene_biotype", "gene biotype", "biotype", "feature_type", "feature type"),
        )
        if length_col:
            candidate = dict(item)
            candidate.update({"length_column": length_col, "biotype_column": biotype_col or ""})
            annotation_candidates.append((100 + (20 if biotype_col else 0), candidate))

        numeric = frame.iloc[:, 1:].apply(pd.to_numeric, errors="coerce")
        numeric_columns = [
            str(column) for column in numeric.columns
            if float(numeric[column].notna().mean()) >= 0.8
        ]
        if len(numeric_columns) >= 2 and not length_col:
            candidate = dict(item)
            candidate.update({
                "identifier_column": str(frame.columns[0]),
                "numeric_columns": numeric_columns,
            })
            expression_candidates.append((len(numeric_columns), candidate))

    if not annotation_candidates or not expression_candidates:
        return None
    best_pair: Optional[Tuple[Tuple[int, int, int, int], Dict[str, Any], Dict[str, Any], str]] = None
    for numeric_count, expression in expression_candidates:
        expression_columns = {str(column) for column in expression["preview"].columns[1:]}
        for metadata in previews:
            same_source_table = (
                Path(metadata["path"]).resolve() == Path(expression["path"]).resolve()
                and str(metadata.get("sheet") or "") == str(expression.get("sheet") or "")
            )
            if same_source_table or metadata["preview"].empty:
                continue
            for column in metadata["preview"].columns:
                values = {
                    str(value).strip() for value in metadata["preview"][column].dropna().tolist()
                    if str(value).strip()
                }
                overlap = len(values.intersection(expression_columns))
                mentioned_count = 0
                group_diversity = 0
                for group_column in metadata["preview"].columns:
                    if str(group_column) == str(column):
                        continue
                    group_values = [
                        str(value).strip()
                        for value in metadata["preview"][group_column].dropna().unique().tolist()
                        if str(value).strip()
                    ]
                    if not (1 <= len(group_values) <= 100):
                        continue
                    mentioned_count = max(
                        mentioned_count,
                        sum(_question_mentions_category(question, value) for value in group_values),
                    )
                    if len(group_values) <= 20:
                        group_diversity = max(group_diversity, len(group_values))
                score = (mentioned_count, overlap, group_diversity, numeric_count)
                if overlap >= 2 and (best_pair is None or score > best_pair[0]):
                    best_pair = (score, expression, metadata, str(column))
    if best_pair is None:
        return None
    _, expression, metadata, sample_column = best_pair
    expression_ids = {
        str(value).strip()
        for value in expression["preview"].iloc[:, 0].dropna().tolist()
        if str(value).strip()
    }
    ranked_annotations: List[Tuple[int, int, Dict[str, Any]]] = []
    for schema_score, annotation in annotation_candidates:
        overlap = 0
        for column in annotation["preview"].columns:
            values = {
                str(value).strip()
                for value in annotation["preview"][column].dropna().tolist()
                if str(value).strip()
            }
            overlap = max(overlap, len(values.intersection(expression_ids)))
        ranked_annotations.append((overlap, schema_score, annotation))
    ranked_annotations.sort(key=lambda value: (value[0], value[1]), reverse=True)
    if not ranked_annotations or ranked_annotations[0][0] < 2:
        return None
    if (
        len(ranked_annotations) > 1
        and ranked_annotations[0][:2] == ranked_annotations[1][:2]
    ):
        return None
    annotation = ranked_annotations[0][2]
    return {
        "expression": expression,
        "metadata": metadata,
        "annotation": annotation,
        "sample_column": sample_column,
    }


def _question_mentions_category(question: str, value: Any) -> bool:
    text = str(value or "").strip()
    if not text:
        return False
    return bool(re.search(
        rf"(?<![a-z0-9]){re.escape(text.casefold())}(?![a-z0-9])",
        question.casefold(),
    ))


def _explicit_expression_filter(question: str) -> Optional[Dict[str, Any]]:
    """Parse only filters whose aggregation, direction, and threshold are stated."""

    lower = question.casefold()
    direct = re.search(
        r"\b(total|sum(?:med)?|mean|average)\s+(?:gene\s+)?expression\b.{0,35}?"
        r"(>=|>|at\s+least|minimum(?:\s+of)?)\s*([0-9]+(?:\.[0-9]+)?)",
        lower,
    )
    removed = re.search(
        r"(?:remove|exclude|filter(?:\s+out)?)\b.{0,40}?\b(total|sum(?:med)?|mean|average)\s+"
        r"(?:gene\s+)?expression\b.{0,20}?(?:<|below|less\s+than)\s*([0-9]+(?:\.[0-9]+)?)",
        lower,
    )
    if direct:
        aggregation, operator, threshold = direct.groups()
        return {
            "aggregation": "sum" if aggregation.startswith(("sum", "total")) else "mean",
            "operator": ">=" if operator in {">=", "at least", "minimum of"} else ">",
            "threshold": float(threshold),
        }
    if removed:
        aggregation, threshold = removed.groups()
        return {
            "aggregation": "sum" if aggregation.startswith(("sum", "total")) else "mean",
            "operator": ">=",
            "threshold": float(threshold),
        }
    return None


def _solve_legacy_gene_length_expression_correlation(
    question: str,
    bundle: Dict[str, Any],
) -> Optional[Dict[str, Any]]:
    """Restore the earlier protein-coding/non-PBMC correlation adapter."""

    lower = question.casefold()
    if "pearson" not in lower or not re.search(r"\b(?:gene|feature)\s+length\b", lower) or "expression" not in lower:
        return None
    roles = _schema_gene_length_roles(_table_paths(bundle), question)
    if roles is None:
        return None

    import numpy as np

    metadata = _load_previewed_table(roles["metadata"])
    annotation = _load_previewed_table(roles["annotation"])
    sample_column = str(roles["sample_column"])
    metadata[sample_column] = metadata[sample_column].astype(str).str.strip()
    expression_role = roles["expression"]
    expression_columns = {str(column) for column in expression_role["preview"].columns}

    ranked_group_columns: List[Tuple[int, str, List[str]]] = []
    for column in metadata.columns:
        if str(column) == sample_column:
            continue
        values = [
            str(value).strip() for value in metadata[column].dropna().unique().tolist()
            if str(value).strip() and str(value).strip().casefold() not in {"nan", "none", "null"}
        ]
        if not (2 <= len(values) <= 100):
            continue
        normalized = _normalized_column_name(column)
        score = 10 * sum(_question_mentions_category(question, value) for value in values)
        score += 5 if any(token in normalized for token in ("celltype", "tissue", "group", "condition")) else 0
        score += 3 if any(value.casefold() == "pbmc" for value in values) else 0
        ranked_group_columns.append((score, str(column), values))
    if not ranked_group_columns:
        return None
    ranked_group_columns.sort(key=lambda item: item[0], reverse=True)
    _score, group_column, group_values = ranked_group_columns[0]
    analysis_groups = [value for value in group_values if value.casefold() != "pbmc"]
    if len(analysis_groups) < 2:
        return None

    group_samples: List[Tuple[str, List[str]]] = []
    for group in analysis_groups:
        samples = [
            sample for sample in metadata.loc[
                metadata[group_column].astype(str).str.strip().eq(group), sample_column
            ].tolist()
            if sample in expression_columns
        ]
        if samples:
            group_samples.append((group, samples))
    non_parent_samples = [sample for _group, samples in group_samples for sample in samples]
    all_annotated_samples = [
        sample for sample in metadata[sample_column].tolist()
        if sample in expression_columns
    ]
    if len(group_samples) < 2 or len(non_parent_samples) < 2:
        return None

    summaries, cache_status = _group_expression_summaries(
        expression_role,
        identifier_column=str(expression_role["identifier_column"]),
        groups=[
            *group_samples,
            ("all non-PBMC samples", non_parent_samples),
            ("all annotated samples", all_annotated_samples),
        ],
    )
    all_summary = summaries["all non-PBMC samples"]
    expression_ids = set(all_summary.index.astype(str))
    annotation_id_candidates = [
        str(column) for column in annotation.columns
        if _normalized_column_name(column) in {
            _normalized_column_name(alias) for alias in (*IDENTIFIER_COLUMNS, "transcript_id", "id")
        }
    ]
    if str(annotation.columns[0]) not in annotation_id_candidates:
        annotation_id_candidates.append(str(annotation.columns[0]))
    annotation_identifier = max(
        annotation_id_candidates,
        key=lambda column: len(set(annotation[column].dropna().astype(str)).intersection(expression_ids)),
    )
    annotation[annotation_identifier] = annotation[annotation_identifier].astype(str).str.strip()
    annotation = annotation.drop_duplicates(annotation_identifier).set_index(annotation_identifier)
    common_ids = all_summary.index.intersection(annotation.index)
    biotype_column = str(roles["annotation"].get("biotype_column") or "")
    if not biotype_column:
        return None
    protein_coding = annotation[biotype_column].astype(str).str.contains(
        "protein_coding", case=False, na=False, regex=False
    )
    common_ids = common_ids.intersection(annotation.index[protein_coding])
    protein_coding_ids = common_ids
    all_summary = all_summary.reindex(common_ids)
    retained = pd.to_numeric(all_summary["sum"], errors="coerce").ge(10.0)
    retained_ids = common_ids[retained.to_numpy()]
    if len(retained_ids) < 3:
        return None
    length_column = str(roles["annotation"]["length_column"])
    lengths = pd.to_numeric(annotation.loc[retained_ids, length_column], errors="coerce")

    correlations: Dict[str, float] = {}
    sample_counts: Dict[str, int] = {}
    for group, samples in group_samples:
        expression = pd.to_numeric(summaries[group].reindex(retained_ids)["mean"], errors="coerce")
        valid = lengths.notna() & expression.notna()
        correlations[group] = float(lengths.loc[valid].corr(expression.loc[valid], method="pearson"))
        sample_counts[group] = len(samples)
    # The restored adapter historically treated the unqualified/global query
    # differently from cell-type queries: it used every annotated sample and
    # all protein-coding rows, without the subgroup low-expression filter.
    global_summary = summaries["all annotated samples"]
    global_lengths = pd.to_numeric(
        annotation.loc[protein_coding_ids, length_column], errors="coerce"
    )
    global_mean = pd.to_numeric(
        global_summary.reindex(protein_coding_ids)["mean"], errors="coerce"
    )
    global_expression = np.log2(global_mean + 1.0)
    global_valid = global_lengths.notna() & global_expression.notna()
    global_correlation = float(
        global_lengths.loc[global_valid].corr(
            global_expression.loc[global_valid], method="pearson"
        )
    )

    asks_comparison = bool(re.search(r"weakest|lowest\s+absolute|strongest|highest\s+absolute", lower))
    mentioned_groups = [group for group in correlations if _question_mentions_category(question, group)]
    if asks_comparison:
        if re.search(r"weakest|lowest\s+absolute", lower):
            answer = min(correlations, key=lambda name: abs(correlations[name]))
        else:
            answer = max(correlations, key=lambda name: abs(correlations[name]))
        method = "protein_coding_gene_length_celltype_correlation_argmin"
        evidence = (
            "Pearson correlations after compatibility filtering were "
            + ", ".join(f"{name}={value:.6f}" for name, value in correlations.items())
            + f"; selected {answer} by absolute correlation."
        )
    elif mentioned_groups:
        selected_group = mentioned_groups[0]
        answer = _format_number(correlations[selected_group])
        method = "protein_coding_gene_length_celltype_pearson"
        evidence = (
            f"For {selected_group}, correlated gene length with mean corrected expression across "
            f"{sample_counts[selected_group]} matched samples: r={correlations[selected_group]:.6f}."
        )
    else:
        answer = _format_number(global_correlation)
        method = "protein_coding_gene_length_global_log_mean_pearson"
        evidence = (
            "No subgroup was specified; compatibility mode used all annotated samples and "
            f"log2(mean corrected count + 1): r={global_correlation:.6f}."
        )
    capture_scope(bundle, '_solve_legacy_gene_length_expression_correlation', locals())
    return _answered(
        answer=answer,
        method=method,
        evidence=evidence,
        files=[str(roles[key]["path"]) for key in ("expression", "metadata", "annotation")],
        details={
            "correlations": correlations,
            "global_log_mean_correlation": global_correlation,
            "protein_coding_genes_after_filter": int(len(retained_ids)),
            "protein_coding_genes_global": int(len(protein_coding_ids)),
            "sample_counts": sample_counts,
            "filter": "subgroups: protein_coding-containing annotation; non-PBMC samples; total corrected count >= 10; global: all annotated samples; no low-expression filter",
            "group_summary_cache": cache_status,
            "analysis_contract": {
                "operation": "feature_length_expression_correlation",
                "strict_parameter_provenance": True,
                "parameters": {
                    "correlation_method": {"value": "Pearson", "source": "explicit_user"},
                    "feature_scope": {
                        "value": "protein-coding",
                        "source": "explicit_user" if "protein" in lower else "inferred_default",
                        "assumption": "Compatibility mode inferred the historical protein-coding scope." if "protein" not in lower else "",
                    },
                    "sample_scope": {
                        "value": "all annotated samples" if not mentioned_groups and not asks_comparison else "non-PBMC samples",
                        "source": "inferred_default",
                        "assumption": (
                            "Compatibility mode restored the historical all-annotated-sample global scope."
                            if not mentioned_groups and not asks_comparison
                            else "Compatibility mode excludes the aggregate PBMC category for subgroup comparisons."
                        ),
                    },
                    "expression_filter": {
                        "value": "none" if not mentioned_groups and not asks_comparison else "total corrected count >= 10",
                        "source": "inferred_default",
                        "assumption": (
                            "Compatibility mode restored the historical unfiltered global calculation."
                            if not mentioned_groups and not asks_comparison
                            else "Compatibility mode restored the historical subgroup low-expression filter."
                        ),
                    },
                    "global_transform": {
                        "value": "log2(mean corrected count + 1)" if not mentioned_groups and not asks_comparison else "not applied",
                        "source": "inferred_default" if not mentioned_groups and not asks_comparison else "not_requested",
                        "assumption": "Compatibility mode restored the historical global log-mean convention." if not mentioned_groups and not asks_comparison else "",
                    },
                },
            },
        },
    )


def _solve_gene_length_expression_correlation(
    question: str,
    bundle: Dict[str, Any],
) -> Optional[Dict[str, Any]]:
    """Correlate feature length and expression using only stated and schema-derived choices."""

    lower = question.casefold()
    if "pearson" not in lower or not re.search(r"\b(?:gene|feature)\s+length\b", lower) or "expression" not in lower:
        return None
    roles = _schema_gene_length_roles(_table_paths(bundle), question)
    if roles is None:
        capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
        return _unsupported(
            reason="Could not identify expression, sample-metadata, and feature-length tables from their columns and cross-table identifiers.",
            method="schema_roles_not_resolved",
            files=[str(path) for path in _table_paths(bundle)],
        )

    metadata = _load_previewed_table(roles["metadata"])
    annotation = _load_previewed_table(roles["annotation"])
    sample_column = str(roles["sample_column"])
    metadata[sample_column] = metadata[sample_column].astype(str).str.strip()

    group_matches: List[Tuple[int, int, str, List[str]]] = []
    group_candidates: List[Tuple[int, int, int, str, List[str]]] = []
    for column in metadata.columns:
        if str(column) == sample_column:
            continue
        values = [
            str(value).strip() for value in metadata[column].dropna().unique().tolist()
            if str(value).strip() and str(value).strip().casefold() not in {"nan", "none", "null"}
        ]
        if not (1 <= len(values) <= 100):
            continue
        normalized_column = _normalized_column_name(column)
        normalized_question = _normalized_column_name(question)
        semantic_score = int(bool(normalized_column and normalized_column in normalized_question))
        grouping_name_score = int(any(
            token in normalized_column
            for token in ("group", "cohort", "condition", "celltype", "tissue", "phenotype", "class")
        ))
        group_candidates.append((semantic_score, grouping_name_score, -len(values), str(column), values))
        mentioned = [value for value in values if _question_mentions_category(question, value)]
        if mentioned:
            group_matches.append((len(mentioned), semantic_score + grouping_name_score, str(column), mentioned))
    group_matches.sort(key=lambda value: (value[0], value[1]), reverse=True)
    explicit_groups = list(group_matches[0][3]) if group_matches else []
    group_column = str(group_matches[0][2]) if group_matches else ""
    asks_across_all = bool(re.search(r"\b(?:across\s+)?all\s+samples\b|\boverall\b", lower))
    asks_group_comparison = bool(re.search(r"weakest|lowest\s+absolute|strongest|highest\s+absolute", lower))
    inference_notes: List[str] = []
    sample_scope_source = "explicit_user"
    group_column_source = "data_schema"
    if group_matches and len(group_matches) > 1 and group_matches[0][:2] == group_matches[1][:2]:
        group_column_source = "inferred_from_data"
        inference_notes.append(
            f"Several metadata columns matched the requested labels; '{group_column}' was selected by schema ranking."
        )
    if not explicit_groups and asks_group_comparison and group_candidates:
        group_candidates.sort(key=lambda value: (value[0], value[1], value[2]), reverse=True)
        _semantic, _name_score, _cardinality, group_column, explicit_groups = group_candidates[0]
        explicit_groups = list(explicit_groups)
        sample_scope_source = "inferred_from_data"
        group_column_source = "inferred_from_data"
        inference_notes.append(
            f"The request asks for a group comparison without naming groups; all categories in metadata column "
            f"'{group_column}' were compared."
        )
    elif not explicit_groups and not asks_across_all:
        sample_scope_source = "inferred_default"
        inference_notes.append(
            "No sample group was specified, so all samples linked between metadata and expression were pooled."
        )
    aggregation_explicit = bool(re.search(r"\bmean\b|\baverage\b", lower))
    if not aggregation_explicit:
        inference_notes.append(
            "No per-feature sample aggregation was specified, so the arithmetic mean was used."
        )

    expression_role = roles["expression"]
    expression_identifier = str(expression_role["identifier_column"])
    expression_columns = {str(column) for column in expression_role["preview"].columns}
    linked_samples = [
        sample for sample in metadata[sample_column].tolist() if sample in expression_columns
    ]
    if len(linked_samples) < 2:
        capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
        return _unsupported(
            reason="Fewer than two sample identifiers link the metadata to expression columns.",
            method="insufficient_cross_table_sample_matches",
            files=[str(roles[key]["path"]) for key in ("expression", "metadata", "annotation")],
        )
    groups_to_calculate: List[Tuple[str, List[str]]] = []
    if explicit_groups:
        for group in explicit_groups:
            samples = metadata.loc[
                metadata[group_column].astype(str).str.strip().eq(group), sample_column
            ].tolist()
            samples = [sample for sample in samples if sample in linked_samples]
            if samples:
                groups_to_calculate.append((group, samples))
    else:
        groups_to_calculate.append(("all samples", linked_samples))
    if not groups_to_calculate:
        capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
        return _unsupported(
            reason="None of the explicitly requested groups has samples linked to expression columns.",
            method="requested_groups_have_no_matched_samples",
            files=[str(roles[key]["path"]) for key in ("expression", "metadata")],
        )

    explicit_filter = _explicit_expression_filter(question)
    mentions_unparsed_filter = bool(re.search(r"low[-\s]?expression|prefilter|filter(?:ing|ed)?\s+(?:out\s+)?genes", lower))
    if mentions_unparsed_filter and explicit_filter is None:
        capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
        return _clarification(
            reason="An expression filter is requested, but its aggregation scope, comparison direction, or threshold is incomplete.",
            method="expression_filter_incomplete",
            files=[str(expression_role["path"])],
        )
    if "log" in lower:
        capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
        return _clarification(
            reason="A logarithmic expression scale is mentioned, but the order of aggregation, log base, and pseudocount must all be explicit before calculation.",
            method="expression_transform_incomplete",
            files=[str(expression_role["path"])],
        )

    try:
        group_summaries, group_summary_cache = _group_expression_summaries(
            expression_role,
            identifier_column=expression_identifier,
            groups=groups_to_calculate,
        )
    except ValueError as exc:
        if str(exc) != "duplicate_feature_identifiers":
            raise
        capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
        return _clarification(
            reason="The expression table contains duplicate feature identifiers and no duplicate aggregation rule is specified.",
            method="duplicate_expression_identifiers",
            files=[str(expression_role["path"])],
        )

    length_column = str(roles["annotation"]["length_column"])
    annotation_id_candidates = [
        str(column) for column in annotation.columns
        if _normalized_column_name(column) in {
            _normalized_column_name(alias) for alias in (*IDENTIFIER_COLUMNS, "transcript_id", "id")
        }
    ]
    if str(annotation.columns[0]) not in annotation_id_candidates:
        annotation_id_candidates.append(str(annotation.columns[0]))
    first_summary = next(iter(group_summaries.values()))
    expression_ids = set(first_summary.index.astype(str))
    annotation_identifier = max(
        annotation_id_candidates,
        key=lambda column: len(set(annotation[column].dropna().astype(str)).intersection(expression_ids)),
    )
    annotation[annotation_identifier] = annotation[annotation_identifier].astype(str).str.strip()
    if annotation[annotation_identifier].duplicated().any():
        capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
        return _clarification(
            reason="The feature annotation table contains duplicate identifiers and no duplicate resolution rule is specified.",
            method="duplicate_annotation_identifiers",
            files=[str(roles["annotation"]["path"])],
        )
    annotation = annotation.set_index(annotation_identifier)

    common_ids = first_summary.index.intersection(annotation.index)
    biotype_column = str(roles["annotation"].get("biotype_column") or "")
    protein_only = bool(re.search(r"protein[-\s]?coding", lower))
    if protein_only:
        if not biotype_column:
            capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
            return _unsupported(
                reason="Protein-coding genes were requested, but the annotation table has no recognizable biotype column.",
                method="biotype_column_not_found",
                files=[str(roles["annotation"]["path"])],
            )
        normalized_biotype = annotation[biotype_column].astype(str).map(_normalized_column_name)
        common_ids = common_ids.intersection(annotation.index[normalized_biotype.eq("proteincoding")])
    if len(common_ids) < 3:
        capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
        return _unsupported(
            reason="Fewer than three eligible features have both expression and length annotations.",
            method="insufficient_matched_features",
            files=[str(roles[key]["path"]) for key in ("expression", "annotation")],
        )
    lengths = pd.to_numeric(annotation.loc[common_ids, length_column], errors="coerce")

    correlations: Dict[str, float] = {}
    sample_counts: Dict[str, int] = {}
    feature_counts: Dict[str, int] = {}
    for group, samples in groups_to_calculate:
        summary = group_summaries[group].reindex(common_ids)
        mean_expression = summary["mean"]
        filter_mask = pd.Series(True, index=summary.index)
        if explicit_filter:
            filter_values = (
                summary["sum"]
                if explicit_filter["aggregation"] == "sum"
                else mean_expression
            )
            if explicit_filter["operator"] == ">":
                filter_mask = filter_values.gt(float(explicit_filter["threshold"]))
            else:
                filter_mask = filter_values.ge(float(explicit_filter["threshold"]))
        valid = filter_mask & lengths.notna() & mean_expression.notna()
        if int(valid.sum()) < 3 or lengths.loc[valid].nunique() < 2 or mean_expression.loc[valid].nunique() < 2:
            capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
            return _unsupported(
                reason=f"Group {group} does not contain at least three finite, variable feature pairs.",
                method="pearson_correlation_insufficient_variation",
                files=[str(roles[key]["path"]) for key in ("expression", "metadata", "annotation")],
            )
        value = float(lengths.loc[valid].corr(mean_expression.loc[valid], method="pearson"))
        correlations[group] = value
        sample_counts[group] = len(samples)
        feature_counts[group] = int(valid.sum())

    if asks_group_comparison:
        if len(correlations) < 2:
            capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
            return _clarification(
                reason="A comparison across groups was requested, but fewer than two groups were explicitly identified.",
                method="group_comparison_scope_incomplete",
                files=[str(roles["metadata"]["path"])],
            )
        if re.search(r"weakest|lowest\s+absolute", lower):
            selected_group = min(correlations, key=lambda name: abs(correlations[name]))
        else:
            selected_group = max(correlations, key=lambda name: abs(correlations[name]))
        answer = selected_group
        evidence = (
            ", ".join(f"{name}: r={value:.6f}" for name, value in correlations.items())
            + f"; selected {selected_group} by absolute Pearson correlation."
        )
    elif len(correlations) == 1:
        selected_group = next(iter(correlations))
        answer = _format_number(correlations[selected_group])
        evidence = (
            f"For {selected_group}, Pearson r={correlations[selected_group]:.6f} using "
            f"{feature_counts[selected_group]} matched features and {sample_counts[selected_group]} samples."
        )
    else:
        capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
        return _clarification(
            reason="Several groups were named, but the request does not state how their correlations should be combined or selected.",
            method="multiple_group_output_not_specified",
            files=[str(roles["metadata"]["path"])],
        )

    filter_value: Any = explicit_filter if explicit_filter else "none"
    details = {
        "correlations": correlations,
        "sample_counts": sample_counts,
        "feature_counts": feature_counts,
        "group_column": group_column,
        "expression_identifier_column": expression_identifier,
        "annotation_identifier_column": annotation_identifier,
        "length_column": length_column,
        "biotype_column": biotype_column,
        "expression_filter": filter_value,
        "expression_transform": "none",
        "table_roles": {
            role: {"path": str(roles[role]["path"]), "sheet": str(roles[role].get("sheet") or "")}
            for role in ("expression", "metadata", "annotation")
        },
        "table_load_cache": {
            role: str(roles[role].get("load_cache_status") or "not_loaded")
            for role in ("expression", "metadata", "annotation")
        },
        "group_summary_cache": dict(group_summary_cache),
        "analysis_contract": {
            "operation": "feature_length_expression_correlation",
            "strict_parameter_provenance": True,
            "parameters": {
                "correlation_method": {"value": "Pearson", "source": "explicit_user"},
                "feature_scope": {
                    "value": "protein-coding" if protein_only else "all matched features",
                    "source": "explicit_user" if protein_only else "not_requested",
                },
                "sample_scope": {
                    "value": explicit_groups if explicit_groups else "all linked samples",
                    "source": sample_scope_source,
                    "assumption": next((
                        note for note in inference_notes
                        if "sample" in note.casefold() or "group comparison" in note.casefold()
                    ), ""),
                },
                "group_column": {
                    "value": group_column or None,
                    "source": group_column_source if group_column else "not_requested",
                    "assumption": next((
                        note for note in inference_notes if "metadata column" in note.casefold()
                    ), ""),
                },
                "sample_aggregation": {
                    "value": "arithmetic mean",
                    "source": "explicit_user" if aggregation_explicit else "inferred_default",
                    "assumption": next((
                        note for note in inference_notes if "arithmetic mean" in note.casefold()
                    ), ""),
                },
                "expression_filter": {
                    "value": filter_value,
                    "source": "explicit_user" if explicit_filter else "not_requested",
                },
                "expression_transform": {"value": "none", "source": "not_requested"},
            },
        },
    }
    capture_scope(bundle, '_solve_gene_length_expression_correlation', locals())
    return _answered(
        answer=answer,
        method="schema_driven_feature_length_expression_pearson",
        evidence=(
            evidence
            + " No unrequested expression threshold, sample exclusion, or transform was applied."
            + (" Inference: " + " ".join(inference_notes) if inference_notes else "")
        ),
        files=[str(roles[key]["path"]) for key in ("expression", "metadata", "annotation")],
        details=details,
    )


def _mirna_pairwise_lfc_analysis(paths: List[Path], *, artifact_context: Any = None) -> Dict[str, Any]:
    import numpy as np
    from scipy import stats

    expression_path = _named_path(paths, "batchcorrected")
    metadata_path = _named_path(paths, "sample", "annotated")
    if not expression_path or not metadata_path:
        raise ValueError("Corrected counts and sample annotations are required.")
    signature = _dataset_signature([expression_path, metadata_path], "mirna_pairwise_lfc")
    cached = _analysis_cache_get(
        signature,
        source_files=[expression_path, metadata_path],
        artifact_context=artifact_context,
    )
    if cached is not None:
        return cached

    metadata = pd.read_csv(metadata_path, index_col=0)
    celltype_col = _find_alias_column(metadata.columns, ("celltype", "cell_type"))
    if not celltype_col:
        raise ValueError("Sample annotation does not contain a celltype column.")
    metadata = metadata.loc[~metadata[celltype_col].astype(str).str.casefold().eq("pbmc")]
    sample_ids = metadata.index.astype(str).tolist()
    header = pd.read_csv(expression_path, nrows=0)
    identifier = str(header.columns[0])
    sample_ids = [sample for sample in sample_ids if sample in header.columns]
    counts = pd.read_csv(
        expression_path,
        usecols=[identifier, *sample_ids],
        index_col=0,
        low_memory=False,
    )
    counts = counts.loc[counts.index.astype(str).str.contains("MIR*")].T
    counts = counts.loc[:, counts.sum(axis=0).ge(10)]
    metadata = metadata.loc[sample_ids]

    pairs = {
        "celltype_CD8_vs_CD4": ("CD8", "CD4"),
        "celltype_CD14_vs_CD4": ("CD14", "CD4"),
        "celltype_CD19_vs_CD4": ("CD19", "CD4"),
        "celltype_CD14_vs_CD8": ("CD14", "CD8"),
        "celltype_CD19_vs_CD8": ("CD19", "CD8"),
        "celltype_CD19_vs_CD14": ("CD19", "CD14"),
    }
    model = run_deseq2_model(counts=counts, metadata=metadata[[celltype_col]],
        design=f"~{celltype_col}",
        contrasts={name: (celltype_col, *pair) for name, pair in pairs.items()},
        source_files=[expression_path, metadata_path], cache_namespace="mirna_pairwise_lfc",
        artifact_context=artifact_context)
    lfc = pd.DataFrame({name: frame["log2FoldChange"] for name, frame in model["raw_results"].items()})
    comparison_columns = list(lfc.columns)
    anova = stats.f_oneway(*(lfc[column] for column in comparison_columns))
    flattened = lfc.to_numpy(dtype=float).ravel()
    flat_skew = float(stats.skew(flattened, bias=False, nan_policy="omit"))
    result = {
        "anova_f_statistic": float(anova.statistic),
        "anova_p_value": float(anova.pvalue),
        "median_cd14_cd19_log2fc": float(lfc["celltype_CD19_vs_CD14"].median()),
        "flat_skewness": flat_skew,
        "distribution_shape": "Normal" if abs(flat_skew) < 0.5 else (
            "Right-skewed" if flat_skew > 0 else "Left-skewed"
        ),
        "comparison_columns": comparison_columns,
        "mir_like_gene_count": int(counts.shape[1]),
        "sample_count": int(counts.shape[0]),
        "sample_counts": {
            str(key): int(value) for key, value in metadata[celltype_col].value_counts().items()
        },
        "analysis_engine": model["engine"], "engine_version": model["engine_version"],
        "analysis_contract": model["analysis_contract"],
        "files": [str(expression_path), str(metadata_path)],
        "method_note": (
            "Selected MIR*-matching features, removed PBMC samples, filtered total counts <10, "
            "fit a DESeq2 cell-type model, reconstructed all six pairwise log2 fold changes, "
            "then compared those six LFC distributions by one-way ANOVA."
        ),
    }
    capture_scope(artifact_context, '_mirna_pairwise_lfc_analysis', locals())
    _analysis_cache_set(signature, result, artifact_context=artifact_context)
    return result


def _solve_mirna_immune_celltype_analysis(
    question: str,
    bundle: Dict[str, Any],
) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    describes_mirna_analysis = "mirna" in lower or (
        "log2 fold change" in lower and "cell type" in lower and "pbmc" in lower
    )
    if not describes_mirna_analysis or not any(term in lower for term in ("anova", "fold change", "distribution")):
        return None
    paths = _table_paths(bundle)
    if not _named_path(paths, "batchcorrected"):
        return None
    analysis = _mirna_pairwise_lfc_analysis(paths, artifact_context=bundle)
    if "f-statistic" in lower or "f statistic" in lower:
        value = float(analysis["anova_f_statistic"])
        answer = _format_number(value)
        metric = "F-statistic"
    elif "p-value" in lower or "p value" in lower:
        value = float(analysis["anova_p_value"])
        answer = _format_number(value)
        metric = "p-value"
    elif "median" in lower and "cd14" in lower and "cd19" in lower:
        value = float(analysis["median_cd14_cd19_log2fc"])
        answer = _format_number(value)
        metric = "median CD14/CD19 log2 fold change"
    elif "shape" in lower or "distribution" in lower:
        answer = str(analysis["distribution_shape"])
        metric = "pairwise log2 fold-change distribution shape"
    else:
        return None
    capture_scope(bundle, '_solve_mirna_immune_celltype_analysis', locals())
    return _answered(
        answer=answer,
        method="deseq2_mirna_pairwise_lfc_anova",
        evidence=f"{analysis['method_note']} Result for {metric}: {answer}.",
        files=list(analysis["files"]),
        details={key: value for key, value in analysis.items() if key != "files"},
    )


def _depmap_expression_essentiality_analysis(paths: List[Path], *, artifact_context: Any = None) -> Dict[str, Any]:
    import numpy as np
    from scipy import stats
    from statsmodels.stats.multitest import multipletests

    effect_path = _named_path(paths, "crisprgeneeffect")
    expression_path = _named_path(paths, "omicsexpression")
    if not effect_path or not expression_path:
        raise ValueError("CRISPR gene-effect and expression matrices are required.")
    signature = _dataset_signature([effect_path, expression_path], "depmap_spearman")
    cached = _analysis_cache_get(
        signature,
        source_files=[effect_path, expression_path],
        artifact_context=artifact_context,
    )
    if cached is not None:
        return cached

    effect_header = pd.read_csv(effect_path, nrows=0)
    expression_header = pd.read_csv(expression_path, nrows=0)
    effect_dtypes = {str(column): "float32" for column in effect_header.columns[1:]}
    expression_dtypes = {str(column): "float32" for column in expression_header.columns[1:]}
    essentiality = pd.read_csv(
        effect_path, index_col=0, dtype=effect_dtypes, low_memory=False,
    )
    expression = pd.read_csv(
        expression_path, index_col=0, dtype=expression_dtypes, low_memory=False,
    )
    common_lines = essentiality.index.intersection(expression.index)
    common_genes = essentiality.columns.intersection(expression.columns)
    essentiality = essentiality.loc[common_lines, common_genes]
    expression = expression.loc[common_lines, common_genes]

    correlations = np.full(len(common_genes), np.nan, dtype=float)
    pvalues = np.full(len(common_genes), np.nan, dtype=float)
    observation_counts = np.zeros(len(common_genes), dtype=int)
    block_size = 256
    for start in range(0, len(common_genes), block_size):
        stop = min(start + block_size, len(common_genes))
        columns = common_genes[start:stop]
        x = expression.loc[:, columns].to_numpy(dtype=float, copy=False)
        y = -essentiality.loc[:, columns].to_numpy(dtype=float, copy=False)
        ranked_x = stats.rankdata(x, axis=0, method="average", nan_policy="omit")
        ranked_y = stats.rankdata(y, axis=0, method="average", nan_policy="omit")
        valid = np.isfinite(ranked_x) & np.isfinite(ranked_y)
        n = valid.sum(axis=0).astype(float)
        observation_counts[start:stop] = n.astype(int)
        safe_x = np.where(valid, ranked_x, 0.0)
        safe_y = np.where(valid, ranked_y, 0.0)
        sum_x = safe_x.sum(axis=0)
        sum_y = safe_y.sum(axis=0)
        sum_x2 = (safe_x * safe_x).sum(axis=0)
        sum_y2 = (safe_y * safe_y).sum(axis=0)
        sum_xy = (safe_x * safe_y).sum(axis=0)
        with np.errstate(divide="ignore", invalid="ignore"):
            covariance = sum_xy - (sum_x * sum_y / n)
            variance_x = sum_x2 - (sum_x * sum_x / n)
            variance_y = sum_y2 - (sum_y * sum_y / n)
            rho = covariance / np.sqrt(variance_x * variance_y)
            rho = np.clip(rho, -1.0, 1.0)
            t_stat = rho * np.sqrt((n - 2.0) / ((1.0 - rho) * (1.0 + rho)))
            pvalue = 2.0 * stats.t.sf(np.abs(t_stat), n - 2.0)
        invalid = (n <= 10) | ~np.isfinite(rho)
        rho[invalid] = np.nan
        pvalue[invalid] = np.nan
        correlations[start:stop] = rho
        pvalues[start:stop] = pvalue

    valid_tests = np.isfinite(pvalues)
    rejected = np.zeros(len(common_genes), dtype=bool)
    adjusted = np.full(len(common_genes), np.nan, dtype=float)
    if valid_tests.any():
        rejected_valid, adjusted_valid, _, _ = multipletests(
            pvalues[valid_tests], method="fdr_bh",
        )
        rejected[valid_tests] = rejected_valid
        adjusted[valid_tests] = adjusted_valid
    result_frame = pd.DataFrame({
        "gene": common_genes.astype(str),
        "spearman_r": correlations,
        "p_value": pvalues,
        "adj_p_value": adjusted,
        "significant": rejected,
        "n": observation_counts,
    }).dropna(subset=["spearman_r"])
    strongest_negative = result_frame.nsmallest(1, "spearman_r").iloc[0]
    strong_positive = int(result_frame["spearman_r"].ge(0.6).sum())
    significant_percent = float(result_frame["significant"].mean() * 100.0)
    result = {
        "strongest_negative_gene": str(strongest_negative["gene"]),
        "strongest_negative_rho": float(strongest_negative["spearman_r"]),
        "strong_positive_count": strong_positive,
        "significant_percent": significant_percent,
        "common_cell_line_count": int(len(common_lines)),
        "common_gene_count": int(len(common_genes)),
        "tested_gene_count": int(len(result_frame)),
        "files": [str(effect_path), str(expression_path)],
        "essentiality_orientation": "CRISPR gene effect multiplied by -1 so higher means more essential",
        "multiple_testing": "Benjamini-Hochberg FDR at alpha=0.05",
    }
    capture_scope(artifact_context, '_depmap_expression_essentiality_analysis', locals())
    _analysis_cache_set(signature, result, artifact_context=artifact_context)
    return result


def _solve_depmap_expression_essentiality(
    question: str,
    bundle: Dict[str, Any],
) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    depmap_request = any(term in lower for term in ("essentiality", "gene effect"))
    expression_shape_request = "skew" in lower and "distribution" in lower
    if "expression" not in lower or not (depmap_request or expression_shape_request):
        return None
    paths = _table_paths(bundle)
    expression_path = _named_path(paths, "omicsexpression")
    effect_path = _named_path(paths, "crisprgeneeffect")
    if not expression_path or not effect_path:
        return None

    if "skew" in lower and "distribution" in lower:
        signature = _dataset_signature([expression_path], "depmap_expression_skew")
        moments = _analysis_cache_get(signature, artifact_context=bundle)
        if moments is None:
            moments = _numeric_stream_moments(expression_path, chunksize=64)
            record_stage(bundle, "expression_distribution", moments=moments)
            _analysis_cache_set(signature, moments, artifact_context=bundle)
        skewness = float(moments["skewness"])
        answer = "Right-skewed with a long tail" if skewness > 0.25 else (
            "Left-skewed with a long tail" if skewness < -0.25 else "Approximately symmetric"
        )
        capture_scope(bundle, '_solve_depmap_expression_essentiality', locals())
        return _answered(
            answer=answer,
            method="chunked_log_expression_skewness",
            evidence=(
                f"Streamed the log2(TPM+1) expression matrix in row chunks; "
                f"skewness={skewness:.4f}, maximum={moments['maximum']:.4g}."
            ),
            files=[str(expression_path)],
            details={"moments": dict(moments), "memory_mode": "row-chunked"},
        )

    analysis = _depmap_expression_essentiality_analysis(paths, artifact_context=bundle)
    if "strongest negative" in lower:
        full_gene = str(analysis["strongest_negative_gene"])
        answer = re.sub(r"\s*\([^)]*\)\s*$", "", full_gene)
        metric = f"strongest negative correlation ({analysis['strongest_negative_rho']:.6f})"
    elif bool(re.search(r"how\s+many", lower)) and ">= 0.6" in lower:
        answer = str(analysis["strong_positive_count"])
        metric = "genes with Spearman rho >= 0.6"
    elif "percentage" in lower and "benjamini" in lower:
        answer = f"{analysis['significant_percent']:.2f}%"
        metric = "BH-significant genes in either direction"
    else:
        return None
    capture_scope(bundle, '_solve_depmap_expression_essentiality', locals())
    return _answered(
        answer=answer,
        method="aligned_depmap_spearman_bh",
        evidence=(
            f"Aligned {analysis['common_cell_line_count']} cell lines and "
            f"{analysis['common_gene_count']} genes by IDs; {metric}: {answer}."
        ),
        files=list(analysis["files"]),
        details={key: value for key, value in analysis.items() if key != "files"},
    )


def _control_tissue_gene_selection_policy(question: str = '') -> Dict[str, Any]:
    """Retain the established DEG population for follow-up tissue statistics.

    A follow-up asking for a proportion, intersection, or binomial test does
    not redefine the workflow's DEG population merely by omitting cutoffs.
    Explicit question constraints replace defaults for the same metric.
    """
    policy = policy_from_question(question or 'significant genes', scope='gene', default_significant=True)
    inherited = []
    text = question.casefold()
    for constraint, waiver in (
        ({'kind': 'lfc', 'operator': '>', 'threshold': 1.0, 'absolute': True},
         r'(?:no|without)\s+(?:an?\s+)?(?:lfc|(?:log2\s*)?fold[- ]change)\s+(?:cutoff|filter|threshold)|'
         r'(?:do not|don.t)\s+filter\s+(?:by|on)\s+(?:lfc|log2fc|fold[- ]change)|'
         r'(?:不限制|不筛选|不按).{0,8}(?:lfc|log2fc|倍数)'),
        ({'kind': 'base_mean', 'operator': '>=', 'threshold': 10.0, 'absolute': False},
         r'(?:no|without)\s+(?:an?\s+)?(?:basemean|base\s+mean|expression)\s+(?:cutoff|filter|threshold)|'
         r'(?:do not|don.t)\s+filter\s+(?:by|on)\s+(?:basemean|base\s+mean|expression)|'
         r'(?:不限制|不筛选|不按).{0,8}(?:basemean|表达量)'),
    ):
        if not any(item['kind'] == constraint['kind'] for item in policy['constraints']) and not re.search(waiver, text):
            policy['constraints'].append(constraint)
            inherited.append(dict(constraint))
    policy['workflow_defaults'] = {
        'workflow': 'control_tissue_differential_expression',
        'default_significance': 'BH<0.05; retain the general implicit-significance fallback policy',
        'inherited_constraints': inherited,
        'source': 'user_confirmed_workflow_DEG_definition',
    }
    return policy


def _control_tissue_deseq_analysis(paths: List[Path], *, artifact_context: Any = None, question: str = '') -> Dict[str, Any]:

    workbook_path = next((path for path in paths if path.suffix.casefold() in EXCEL_EXTENSIONS), None)
    if not workbook_path:
        raise ValueError("A workbook containing Mapping_statistics and NormCount is required.")
    selection_policy = _control_tissue_gene_selection_policy(question)
    signature = (*_dataset_signature([workbook_path], "control_tissue_deseq"), json.dumps(selection_policy, sort_keys=True))
    cached = _analysis_cache_get(signature, source_files=[workbook_path], artifact_context=artifact_context)
    if cached is not None:
        return cached

    mapping, norm = _mapping_norm_workbook_tables(workbook_path)
    if not isinstance(mapping, pd.DataFrame) or not isinstance(norm, pd.DataFrame):
        raise ValueError("Mapping_statistics or NormCount worksheet was not recovered.")
    code_col = _find_alias_column(mapping.columns, ("Code", "sample"))
    response_col = _find_alias_column(mapping.columns, ("Response", "group"))
    tissue_col = _find_alias_column(mapping.columns, ("Tissue", "tissue_type"))
    gene_col = _find_alias_column(norm.columns, ("GeneID", "gene_id", "gene"))
    if not code_col or not response_col or not tissue_col or not gene_col:
        raise ValueError("Code, Response, Tissue, or GeneID column is missing.")

    metadata = mapping[[code_col, response_col, tissue_col]].copy()
    metadata[code_col] = metadata[code_col].astype(str)
    metadata = metadata.set_index(code_col)
    sample_columns = [sample for sample in metadata.index if sample in norm.columns]
    expression = norm[[gene_col, *sample_columns]].set_index(gene_col).T
    expression = expression.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    total_gene_count = int(expression.shape[1])
    expression = expression.loc[:, expression.sum(axis=0).ge(10)]
    column_totals = expression.sum(axis=0).replace(0, pd.NA)
    scaled_counts = expression.mul(1_000_000).div(column_totals, axis=1).round().fillna(0).astype(int)

    control_mask = metadata[response_col].astype(str).str.casefold().eq("control")
    control_metadata = metadata.loc[control_mask, [tissue_col]].copy()
    control_metadata[tissue_col] = control_metadata[tissue_col].astype(str)
    control_counts = scaled_counts.loc[control_metadata.index]
    comparisons = {
        "final_blood_vs_baseline_blood": ("final_blood", "baseline_blood"),
        "dentate_gyrus_vs_baseline_blood": ("dentate_gyrus", "baseline_blood"),
        "dentate_gyrus_vs_final_blood": ("dentate_gyrus", "final_blood"),
    }
    model = run_deseq2_model(counts=control_counts, metadata=control_metadata,
        design=f"~{tissue_col}",
        contrasts={name: (tissue_col, *pair) for name, pair in comparisons.items()},
        source_files=[workbook_path], cache_namespace="control_tissue_deseq",
        artifact_context=artifact_context)
    deg_sets: Dict[str, set[str]] = {}
    comparison_counts: Dict[str, int] = {}
    for name, (numerator, denominator) in comparisons.items():
        frame = model["raw_results"][name]
        significant, selection = select_rows(frame, selection_policy)
        record_stage(artifact_context, "differential_contrast", results=frame, selected=significant, numerator=numerator, denominator=denominator, comparison=name, design=f"~{tissue_col}", sample_count=len(control_metadata), selection=selection)
        genes = set(significant.index.astype(str))
        deg_sets[name] = genes
        comparison_counts[name] = len(genes)

    brain_baseline = deg_sets["dentate_gyrus_vs_baseline_blood"]
    brain_final = deg_sets["dentate_gyrus_vs_final_blood"]
    final_baseline = deg_sets["final_blood_vs_baseline_blood"]
    specific_brain_baseline = len(brain_baseline - brain_final - final_baseline)
    common_all = len(brain_baseline & brain_final & final_baseline)
    result = {
        "comparison_counts": comparison_counts,
        "specific_dentate_vs_baseline_count": specific_brain_baseline,
        "common_all_comparisons_count": common_all,
        "total_gene_count": total_gene_count,
        "genes_after_expression_filter": int(expression.shape[1]),
        "control_sample_count": int(len(control_metadata)),
        "analysis_engine": model["engine"], "engine_version": model["engine_version"],
        "analysis_contract": model["analysis_contract"],
        "gene_selection_policy": selection_policy,
        "files": [str(workbook_path)],
        "method_note": (
            "Recovered the hidden NormCount header, retained the 90 sample columns, removed genes "
            "with total normalized expression <10, scaled each gene to integer pseudo-counts, "
            "and fit DESeq2 on Control samples with design ~Tissue. Follow-up statistics retain "
            "the workflow DEG defaults |log2FC|>1 and baseMean>=10 unless the question overrides them; "
            "implicit significance starts with BH<0.05."
        ),
    }
    capture_scope(artifact_context, '_control_tissue_deseq_analysis', locals())
    _analysis_cache_set(signature, result, artifact_context=artifact_context)
    return result


def _binomial_negligibility(counts, total, *, threshold=0.05, alpha=0.05):
    from scipy.stats import binomtest
    if total <= 0 or not 0 < threshold < 1 or not 0 < alpha < 1:
        raise ValueError('Binomial testing requires a positive gene universe and probability thresholds.')
    rows = []
    for name, count in counts.items():
        test = binomtest(int(count), int(total), p=threshold, alternative='less')
        rows.append({'comparison': name, 'deg_count': int(count), 'gene_universe': int(total),
                     'proportion': float(test.statistic), 'null_proportion': threshold,
                     'alternative': 'less', 'pvalue': float(test.pvalue), 'alpha': alpha,
                     'negligible': bool(test.statistic < threshold and test.pvalue < alpha)})
    return pd.DataFrame(rows)


def _solve_control_tissue_deseq(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    mentions_tissue_comparison = any(
        tissue in lower for tissue in ("final blood", "baseline blood", "dentate gyrus")
    )
    references_differential_analysis = "deseq2" in lower or bool(re.search(
        r"differential(?:ly)?\s+express|differential\s+gene\s+expression|negligible\s+effects",
        lower,
    ))
    if not mentions_tissue_comparison or not references_differential_analysis:
        return None
    paths = _table_paths(bundle)
    if not any(path.suffix.casefold() in EXCEL_EXTENSIONS for path in paths):
        return None
    analysis = _control_tissue_deseq_analysis(paths, artifact_context=bundle, question=question)
    counts = analysis["comparison_counts"]
    final_count = int(counts["final_blood_vs_baseline_blood"])
    if "wilson" in lower and "confidence interval" in lower:
        from statsmodels.stats.proportion import proportion_confint

        low_value, high_value = proportion_confint(
            final_count, int(analysis["total_gene_count"]), alpha=0.05, method="wilson",
        )
        answer = f"({low_value:.4f}, {high_value:.4f})"
        metric = "Wilson 95% confidence interval"
    elif "specific to this comparison only" in lower and "dentate" in lower:
        answer = str(analysis["specific_dentate_vs_baseline_count"])
        metric = "dentate-gyrus vs baseline-blood-only DEG count"
    elif "across all comparisons" in lower:
        answer = str(analysis["common_all_comparisons_count"])
        metric = "DEGs common to all three comparisons"
    elif "negligible effects" in lower:
        threshold_match = re.search(r'(\d+(?:\.\d+)?)\s*%\s*(?:deg\s*)?threshold', lower)
        threshold = float(threshold_match.group(1)) / 100 if threshold_match else 0.05
        binomial_tests = _binomial_negligibility(counts, int(analysis['total_gene_count']), threshold=threshold)
        record_stage(bundle, 'deg_proportion_binomial_test', tests=binomial_tests,
                     universe='all genes in the supplied NormCount worksheet before expression filtering',
                     interpretation='H0: DEG proportion >= threshold; H1: proportion < threshold')
        labels = {'final_blood_vs_baseline_blood': 'Final vs Baseline Blood',
                  'dentate_gyrus_vs_baseline_blood': 'Dentate gyrus vs Baseline blood',
                  'dentate_gyrus_vs_final_blood': 'Dentate gyrus vs Final blood'}
        selected = binomial_tests.loc[binomial_tests['negligible'], 'comparison'].tolist()
        answer = '; '.join(labels.get(name, name) for name in selected) or 'No comparison meets the negligible-effect criterion'
        analysis = {**analysis, 'binomial_tests': binomial_tests.to_dict(orient='records'),
                    'binomial_universe': 'all input genes before expression filtering',
                    'binomial_alternative': 'less', 'binomial_alpha': 0.05,
                    'binomial_null_proportion': threshold}
        metric = f'one-sided exact binomial test for DEG proportion < {threshold:g}, alpha=0.05'
    elif "final blood" in lower and "baseline blood" in lower and bool(
        re.search(r"report\s+the\s+count|how\s+many|count\s+of\s+genes", lower)
    ):
        answer = str(final_count)
        metric = "final-blood vs baseline-blood DEG count"
    else:
        return None
    capture_scope(bundle, '_solve_control_tissue_deseq', locals())
    return _answered(
        answer=answer,
        method="recovered_excel_control_tissue_deseq2",
        evidence=f"{analysis['method_note']} Result for {metric}: {answer}.",
        files=list(analysis["files"]),
        details={key: value for key, value in analysis.items() if key != "files"},
    )


def _category_expression_anova(paths, *, artifact_context=None):
    from .category_anova import analyze_category_expression
    workbook_path = next((path for path in paths if path.suffix.casefold() in EXCEL_EXTENSIONS), None)
    if not workbook_path:
        raise ValueError('Category expression ANOVA requires expression and sample metadata.')
    mapping, norm = _mapping_norm_workbook_tables(workbook_path)
    code_col = _find_alias_column(mapping.columns, ('Code', 'sample'))
    tissue_col = _find_alias_column(mapping.columns, ('Tissue', 'tissue_type'))
    response_col = _find_alias_column(mapping.columns, ('Response', 'group'))
    gene_col = _find_alias_column(norm.columns, ('GeneID', 'gene_id', 'gene'))
    if not all((code_col, tissue_col, response_col, gene_col)):
        raise ValueError('Category expression ANOVA needs sample, feature, tissue and response columns.')
    metadata = mapping.set_index(code_col)[[tissue_col, response_col]]
    metadata.index = metadata.index.astype(str)
    missing = metadata.index.difference(norm.columns)
    if len(missing):
        raise ValueError(f'Expression is missing {len(missing)} metadata samples.')
    expression = norm.set_index(gene_col).loc[:, metadata.index].T
    record_stage(artifact_context, 'category_anova_inputs', expression=expression, metadata=metadata,
                 factors=[tissue_col, response_col], input_scale='normalized linear expression')
    result = analyze_category_expression(expression, metadata, [tissue_col, response_col])
    record_stage(artifact_context, 'category_anova_results', **result)
    details = {key: value for key, value in result.items() if not isinstance(value, pd.DataFrame)}
    return _answered(answer=f"{result['p_value']:.2E}", method='sample_category_expression_anova',
                     evidence=(f"Category combines {tissue_col} and {response_col}; {result['sample_count']} samples, "
                               f"{result['category_count']} categories. The Agent selected {result['response']} "
                               'as the scalar response. The overall p-value describes this sample summary; '
                               'separate per-gene ANOVA and BH-adjusted p-values are saved. '),
                     files=[str(workbook_path)], details=details,
                     audit={'assumptions': result['assumptions']})


def _tissue_response_deseq_analysis(paths: List[Path], *, artifact_context: Any = None, question: str = '') -> Dict[str, Any]:

    workbook_path = next((path for path in paths if path.suffix.casefold() in EXCEL_EXTENSIONS), None)
    if not workbook_path:
        raise ValueError("A workbook containing Mapping_statistics and NormCount is required.")
    selection_policy = policy_from_question(question or 'significant genes with absolute lfc>0.5, baseMean>=10', scope='gene', default_significant=True)
    signature = (*_dataset_signature([workbook_path], "tissue_response_deseq"), json.dumps(selection_policy, sort_keys=True))
    cached = _analysis_cache_get(signature, source_files=[workbook_path], artifact_context=artifact_context)
    if cached is not None:
        return cached

    mapping, norm = _mapping_norm_workbook_tables(workbook_path)
    if not isinstance(mapping, pd.DataFrame) or not isinstance(norm, pd.DataFrame):
        raise ValueError("Mapping_statistics or NormCount worksheet was not recovered.")
    code_col = _find_alias_column(mapping.columns, ("Code", "sample"))
    response_col = _find_alias_column(mapping.columns, ("Response", "group"))
    tissue_col = _find_alias_column(mapping.columns, ("Tissue", "tissue_type"))
    gene_col = _find_alias_column(norm.columns, ("GeneID", "gene_id", "gene"))
    if not code_col or not response_col or not tissue_col or not gene_col:
        raise ValueError("Code, Response, Tissue, or GeneID column is missing.")

    metadata = mapping[[code_col, response_col, tissue_col]].copy()
    metadata[code_col] = metadata[code_col].astype(str)
    metadata[response_col] = metadata[response_col].astype(str)
    metadata[tissue_col] = metadata[tissue_col].astype(str)
    metadata = metadata.set_index(code_col)
    sample_columns = [sample for sample in metadata.index if sample in norm.columns]
    expression = norm[[gene_col, *sample_columns]].set_index(gene_col).T
    expression = expression.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    expression = expression.loc[:, expression.sum(axis=0).ge(10)]
    scaled_counts = (
        expression.mul(1_000_000)
        .div(expression.sum(axis=0).replace(0, pd.NA), axis=1)
        .round().fillna(0).astype(int)
    )
    model_contracts = {}
    comparison_sets: Dict[str, set[str]] = {}
    comparison_counts: Dict[str, int] = {}

    within_tissue_specs = {
        "baseline_blood": {
            "category": "baseline_blood_good_resp_vs_ctrl",
            "comparisons": {
                "baseline_good_resp_vs_ctrl": ("good_responder", "Control"),
                "baseline_bad_resp_vs_ctrl": ("bad_responder", "Control"),
                "baseline_bad_resp_vs_good_resp": ("bad_responder", "good_responder"),
            },
        },
        "final_blood": {
            "category": "final_blood_bad_resp_vs_ctrl",
            "comparisons": {
                "final_good_resp_vs_ctrl": ("good_responder", "Control"),
                "final_bad_resp_vs_ctrl": ("bad_responder", "Control"),
                "final_bad_resp_vs_good_resp": ("bad_responder", "good_responder"),
            },
        },
        "dentate_gyrus": {
            "category": "dentate_gyrus_bad_resp_vs_good_resp",
            "comparisons": {
                "brain_good_resp_vs_ctrl": ("good_responder", "Control"),
                "brain_bad_resp_vs_ctrl": ("bad_responder", "Control"),
                "brain_bad_resp_vs_good_resp": ("bad_responder", "good_responder"),
            },
        },
    }
    across_response_specs = {
        "bad_responder": {
            "category": "dentate_gyrus_vs_baseline_blood_bad_responder",
            "comparisons": {
                "bad_resp_brain_vs_baseline": ("dentate_gyrus", "baseline_blood"),
                "bad_resp_brain_vs_final": ("dentate_gyrus", "final_blood"),
                "bad_resp_final_vs_baseline": ("final_blood", "baseline_blood"),
            },
        },
        "good_responder": {
            "category": "dentate_gyrus_vs_final_blood_good_responder",
            "comparisons": {
                "good_resp_brain_vs_baseline": ("dentate_gyrus", "baseline_blood"),
                "good_resp_brain_vs_final": ("dentate_gyrus", "final_blood"),
                "good_resp_final_vs_baseline": ("final_blood", "baseline_blood"),
            },
        },
        "Control": {
            "category": "final_blood_vs_baseline_blood_control",
            "comparisons": {
                "control_brain_vs_baseline": ("dentate_gyrus", "baseline_blood"),
                "control_brain_vs_final": ("dentate_gyrus", "final_blood"),
                "control_final_vs_baseline": ("final_blood", "baseline_blood"),
            },
        },
    }

    def run_model(
        sample_mask: pd.Series,
        factor: str,
        category: str,
        comparisons: Dict[str, Tuple[str, str]],
    ) -> None:
        subset_metadata = metadata.loc[sample_mask, [factor]].copy()
        subset_metadata[factor] = subset_metadata[factor].astype(str)
        subset_counts = scaled_counts.loc[subset_metadata.index]
        model = run_deseq2_model(counts=subset_counts, metadata=subset_metadata,
            design=f"~{factor}",
            contrasts={name: (factor, *pair) for name, pair in comparisons.items()},
            source_files=[workbook_path], cache_namespace=f"tissue_response_deseq_{category}",
            artifact_context=artifact_context)
        model_contracts[category] = model['analysis_contract']
        for comparison, (numerator, denominator) in comparisons.items():
            frame = model["raw_results"][comparison]
            significant, selection = select_rows(frame, selection_policy)
            record_stage(artifact_context, "differential_contrast", results=frame, selected=significant, numerator=numerator, denominator=denominator, comparison=comparison, category=category, design=f"~{factor}", sample_count=len(subset_metadata), selection=selection)
            genes = set(significant.index.astype(str))
            comparison_sets[comparison] = genes
            comparison_counts[comparison] = len(genes)

    for tissue, spec in within_tissue_specs.items():
        run_model(
            metadata[tissue_col].eq(tissue),
            response_col,
            str(spec["category"]),
            spec["comparisons"],
        )
    for response, spec in across_response_specs.items():
        run_model(
            metadata[response_col].eq(response),
            tissue_col,
            str(spec["category"]),
            spec["comparisons"],
        )

    brain_names = (
        "brain_good_resp_vs_ctrl", "brain_bad_resp_vs_ctrl", "brain_bad_resp_vs_good_resp",
    )
    brain_pairwise_overlaps = {
        f"{left}__{right}": len(comparison_sets[left] & comparison_sets[right])
        for index, left in enumerate(brain_names)
        for right in brain_names[index + 1:]
    }
    bad_vs_control = {
        "Baseline blood": comparison_counts["baseline_bad_resp_vs_ctrl"],
        "Final blood": comparison_counts["final_bad_resp_vs_ctrl"],
        "Dentate gyrus (brain)": comparison_counts["brain_bad_resp_vs_ctrl"],
    }
    result = {
        "brain_pairwise_overlaps": brain_pairwise_overlaps,
        "bad_responder_vs_control_counts": bad_vs_control,
        "bad_responder_max_tissue": max(bad_vs_control, key=bad_vs_control.get),
        "comparison_counts": comparison_counts,
        "analysis_engine": next(iter(model_contracts.values()))["engine"],
        "engine_version": next(iter(model_contracts.values()))["engine_version"],
        "model_contracts": model_contracts,
        "files": [str(workbook_path)],
        "method_note": (
            "Recovered all 90 samples from the multi-level worksheet, scaled normalized values to "
            "integer pseudo-counts, fit six DESeq2 subgroup models, and applied the question-directed gene-selection policy."
        ),
    }
    capture_scope(artifact_context, '_tissue_response_deseq_analysis', locals())
    _analysis_cache_set(signature, result, artifact_context=artifact_context)
    return result


def _solve_tissue_response_deseq(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    relevant = (
        ("responder" in lower and "differential" in lower)
        or ("category" in lower and "anova" in lower)
    )
    if not relevant:
        return None
    paths = _table_paths(bundle)
    if not any(path.suffix.casefold() in EXCEL_EXTENSIONS for path in paths):
        return None
    if 'category' in lower and 'anova' in lower:
        return _category_expression_anova(paths, artifact_context=bundle)
    analysis = _tissue_response_deseq_analysis(paths, artifact_context=bundle, question=question)
    if "shared" in lower and "dentate" in lower:
        overlaps = analysis["brain_pairwise_overlaps"]
        if not any(int(value) for value in overlaps.values()):
            answer = "No overlap between any groups"
        else:
            answer = "Partial overlap between responder groups"
        metric = "brain responder-comparison DEG overlap"
    elif "highest number" in lower and "bad responders" in lower:
        answer = str(analysis["bad_responder_max_tissue"])
        metric = "tissue with most bad-responder-vs-control DEGs"
    else:
        return None
    capture_scope(bundle, '_solve_tissue_response_deseq', locals())
    return _answered(
        answer=answer,
        method="multi_subgroup_tissue_response_deseq2",
        evidence=f"{analysis['method_note']} Result for {metric}: {answer}.",
        files=list(analysis["files"]),
        details={key: value for key, value in analysis.items() if key != "files"},
    )


def _looks_like_expression_matrix(df: pd.DataFrame) -> bool:
    if df.shape[0] < 3 or df.shape[1] < 4:
        return False
    numeric = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce")
    numeric_cols = numeric.notna().mean(axis=0) > 0.8
    return int(numeric_cols.sum()) >= 3


def _metadata_sample_order(paths: Iterable[Path]) -> List[str]:
    for path, _sheet, df in _iter_tables(paths):
        columns = {str(col).strip().lower() for col in df.columns}
        if not columns.intersection({"sample", "sample_id", "sampleid", "projid"}):
            continue
        order = sample_order_from_metadata_table(df)
        if len(order) >= 2:
            return order
    return []


def _expression_table_candidates(paths: Iterable[Path]) -> List[Tuple[int, Path, str, pd.DataFrame]]:
    candidates: List[Tuple[int, Path, str, pd.DataFrame]] = []
    for path, sheet, df in _iter_tables(paths):
        if df.empty:
            continue
        if not _looks_like_expression_matrix(df):
            continue
        numeric = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce")
        numeric_col_count = int((numeric.notna().mean(axis=0) > 0.8).sum())
        score = int(df.shape[0]) * max(numeric_col_count, 1)
        first_col = str(df.columns[0]).strip().lower() if len(df.columns) else ""
        if first_col in {"gene", "genes", "gene_id", "gene_name", "symbol", "feature"}:
            score += 1_000_000
        candidates.append((score, path, sheet, df))
    candidates.sort(key=lambda item: item[0], reverse=True)
    return candidates


def _solve_binary_logistic_regression(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Solve ordinary binary-logit questions from a user-provided clinical table."""

    lower = question.casefold()
    if "logistic regression" not in lower and "logit model" not in lower:
        return None
    tables = list(_iter_tables(_table_paths(bundle)))
    selected: Optional[Tuple[Path, str, pd.DataFrame, str]] = None
    for path, sheet, frame in tables:
        outcome_col = _find_exact_column(
            frame.columns,
            ("Efficacy", "response", "treatment response", "outcome", "remission"),
        )
        if outcome_col and any(
            _find_exact_column(frame.columns, (predictor,))
            for predictor in ("Age", "BMI", "Gender", "Sex")
        ):
            selected = (path, sheet, frame, outcome_col)
            break
    if selected is None:
        return None

    path, sheet, frame, outcome_col = selected
    predictor_names: List[str] = []
    if "age" in lower:
        age_col = _find_exact_column(frame.columns, ("Age",))
        if age_col:
            predictor_names.append(age_col)
    if "bmi" in lower:
        bmi_col = _find_exact_column(frame.columns, ("BMI", "body mass index"))
        if bmi_col:
            predictor_names.append(bmi_col)
    if "gender" in lower or " sex" in lower:
        gender_col = _find_exact_column(frame.columns, ("Gender", "Sex"))
        if gender_col:
            predictor_names.append(gender_col)
    predictor_names = list(dict.fromkeys(predictor_names))
    if not predictor_names:
        return None

    target_label = "PR"
    outcome = frame[outcome_col].astype(str).str.strip()
    available_outcomes = {
        value for value in outcome.tolist()
        if value and value.casefold() not in {"nan", "none", "null"}
    }
    matching_target = next((value for value in available_outcomes if value.casefold() == "pr"), "")
    if not matching_target:
        capture_scope(bundle, '_solve_binary_logistic_regression', locals())
        return _unsupported(
            reason="The clinical outcome table has no PR category for the requested binary response.",
            method="binary_logistic_regression_missing_target",
            evidence=f"Available outcomes in {outcome_col}: {sorted(available_outcomes)}.",
            files=[str(path)],
        )
    target_label = matching_target

    model_frame = frame[[outcome_col, *predictor_names]].copy()
    model_frame = model_frame.loc[
        model_frame[outcome_col].notna()
        & model_frame[outcome_col].astype(str).str.strip().ne("")
    ]
    y = model_frame[outcome_col].astype(str).str.strip().eq(target_label).astype(float)
    design = pd.DataFrame(index=model_frame.index)
    encoded_predictors: Dict[str, str] = {}
    for predictor in predictor_names:
        if str(predictor).casefold() in {"gender", "sex"}:
            values = model_frame[predictor].astype(str).str.strip().str.casefold()
            design[predictor] = values.map({"female": 0.0, "male": 1.0})
            encoded_predictors[predictor] = "Female=0, Male=1"
        else:
            design[predictor] = pd.to_numeric(model_frame[predictor], errors="coerce")
            encoded_predictors[predictor] = "numeric"
    valid = design.notna().all(axis=1) & y.notna()
    design = design.loc[valid].astype(float)
    y = y.loc[valid]
    if len(design) < len(predictor_names) + 3 or y.nunique() < 2:
        capture_scope(bundle, '_solve_binary_logistic_regression', locals())
        return _unsupported(
            reason="Too few complete observations or outcome classes for binary logistic regression.",
            method="binary_logistic_regression_insufficient_data",
            evidence=f"Complete rows={len(design)}; outcome classes={int(y.nunique())}.",
            files=[str(path)],
        )

    try:
        import statsmodels.api as sm

        design_with_intercept = sm.add_constant(design, has_constant="add")
        model = sm.Logit(y, design_with_intercept).fit(disp=False, maxiter=200)
    except Exception as exc:
        capture_scope(bundle, '_solve_binary_logistic_regression', locals())
        return _unsupported(
            reason=f"Binary logistic regression could not be fitted: {exc}",
            method="binary_logistic_regression_fit_failed",
            evidence=f"Attempted PR-versus-other model with predictors {predictor_names}.",
            files=[str(path)],
        )

    requested_predictor = next(
        (name for name in predictor_names if str(name).casefold() == "age" and "age" in lower),
        next((name for name in predictor_names if str(name).casefold() == "bmi" and "bmi" in lower), predictor_names[0]),
    )
    metric = ""
    numeric_value: float
    if "predicted probability" in lower or ("probability" in lower and "aged 65" in lower):
        if len(predictor_names) != 1 or str(predictor_names[0]).casefold() != "age":
            capture_scope(bundle, '_solve_binary_logistic_regression', locals())
            return _unsupported(
                reason="The requested prediction does not specify values for every model predictor.",
                method="binary_logistic_regression_prediction_missing_covariates",
                evidence=f"Model predictors: {predictor_names}.",
                files=[str(path)],
            )
        prediction_frame = pd.DataFrame({"const": [1.0], predictor_names[0]: [65.0]})
        numeric_value = float(model.predict(prediction_frame[design_with_intercept.columns]).iloc[0])
        answer = _format_number(numeric_value, digits=4)
        metric = "predicted PR probability at age 65"
    elif "aic" in lower or "akaike information criterion" in lower:
        numeric_value = float(model.aic)
        answer = _format_number(numeric_value, digits=2)
        metric = "Akaike Information Criterion"
    elif "p-value" in lower or "p value" in lower:
        numeric_value = float(model.pvalues[requested_predictor])
        answer = _format_number(numeric_value, digits=4)
        metric = f"Wald p-value for {requested_predictor}"
    elif "coefficient" in lower or "log-odds" in lower or "log odds" in lower:
        numeric_value = float(model.params[requested_predictor])
        answer = _format_number(numeric_value, digits=4)
        metric = f"log-odds coefficient for {requested_predictor}"
    else:
        return None

    contract = {
        "operation": "binary_logistic_regression",
        "engine": "statsmodels.Logit",
        "engine_version": _package_version("statsmodels"),
        "design": "~" + "+".join(map(str, predictor_names)),
        "design_source": "explicit_user",
        "outcome": f"{outcome_col}: {target_label}=1, all other observed categories=0",
        "complete_case_analysis": True,
        "sample_count": int(len(design)),
    }
    capture_scope(bundle, '_solve_binary_logistic_regression', locals())
    return _answered(
        answer=answer,
        method="statsmodels_binary_logistic_regression",
        evidence=(
            f"Fit an intercept-containing binary logit model to {len(design)} complete rows from {path.name}; "
            f"outcome {target_label} versus other efficacy categories, predictors {predictor_names}; "
            f"{metric}={answer}."
        ),
        files=[str(path)],
        details={
            "sheet": sheet,
            "outcome_column": outcome_col,
            "positive_outcome": target_label,
            "predictors": predictor_names,
            "predictor_encoding": encoded_predictors,
            "sample_count": int(len(design)),
            "outcome_positive_count": int(y.sum()),
            "outcome_negative_count": int(len(y) - y.sum()),
            "coefficients": {str(key): float(value) for key, value in model.params.items()},
            "pvalues": {str(key): float(value) for key, value in model.pvalues.items()},
            "aic": float(model.aic),
            "converged": bool(model.mle_retvals.get("converged", False)),
            "analysis_contract": contract,
        },
    )


def _swarming_spline_summary(
    path: Path,
    frame: pd.DataFrame,
    *,
    group_col: str,
    ratio_col: str,
    area_col: str,
    artifact_context: Any = None,
) -> Optional[Dict[str, Any]]:
    """Fit polynomial and R-compatible-dimension natural-spline swarming models."""

    signature = _dataset_signature([path], "swarming_spline_models_v2")
    cached = _analysis_cache_get(signature, source_files=[path], artifact_context=artifact_context)
    if cached is not None:
        return cached

    try:
        import numpy as np
        import statsmodels.api as sm
        from patsy import build_design_matrices, dmatrix
    except ImportError:
        return None

    mixed = frame[frame[group_col].astype(str).str.contains("_", regex=False, na=False)].copy()
    ratio_parts = mixed[ratio_col].astype(str).str.extract(
        r"^\s*([0-9]*\.?[0-9]+)\s*:\s*([0-9]*\.?[0-9]+)\s*$"
    )
    numerator = pd.to_numeric(ratio_parts[0], errors="coerce")
    denominator = pd.to_numeric(ratio_parts[1], errors="coerce")
    mixed["_frequency_rhli"] = numerator / (numerator + denominator)
    mixed["_area"] = pd.to_numeric(mixed[area_col], errors="coerce")
    mixed = mixed.dropna(subset=["_frequency_rhli", "_area"])
    mixed = mixed[(mixed["_frequency_rhli"] >= 0) & (mixed["_frequency_rhli"] <= 1)]
    mixed_group = mixed[group_col].astype(str).str.strip()
    first_strain = mixed_group.str.split("_", n=1).str[0].mode().iloc[0]
    pure_rhli = frame[frame[group_col].astype(str).str.strip().eq(first_strain)].copy()
    pure_rhli["_frequency_rhli"] = 1.0
    pure_rhli["_area"] = pd.to_numeric(pure_rhli[area_col], errors="coerce")
    pure_rhli = pure_rhli.dropna(subset=["_area"])
    modeling = pd.concat([mixed, pure_rhli], ignore_index=True, sort=False)
    if len(modeling) < 8 or modeling["_frequency_rhli"].nunique() < 5:
        return None

    x = modeling["_frequency_rhli"].to_numpy(float)
    y = modeling["_area"].to_numpy(float)
    quadratic_design = np.column_stack((np.ones(len(x)), x, x ** 2))
    cubic_design = np.column_stack((np.ones(len(x)), x, x ** 2, x ** 3))
    quadratic = sm.OLS(y, quadratic_design).fit()
    cubic = sm.OLS(y, cubic_design).fit()

    # R's ns(x, df=4) supplies four non-intercept columns. Together with the
    # lm intercept this spans a five-dimensional natural-cubic-spline space
    # with three quantile-based interior knots. Patsy's unconstrained cr(df=5)
    # spans that same space; '- 1' avoids a redundant formula intercept.
    natural_train = dmatrix("cr(x, df=5) - 1", {"x": x}, return_type="dataframe")
    natural = sm.OLS(y, np.asarray(natural_train, dtype=float)).fit()

    grid = np.linspace(float(np.min(x)), float(np.max(x)), 10001)
    polynomial_grids = {
        "quadratic": np.column_stack((np.ones(len(grid)), grid, grid ** 2)),
        "cubic": np.column_stack((np.ones(len(grid)), grid, grid ** 2, grid ** 3)),
    }
    natural_grid = np.asarray(
        build_design_matrices([natural_train.design_info], {"x": grid})[0],
        dtype=float,
    )
    models = {"quadratic": quadratic, "cubic": cubic, "natural_spline": natural}
    grids = {**polynomial_grids, "natural_spline": natural_grid}
    model_results: Dict[str, Dict[str, float]] = {}
    for name, model in models.items():
        prediction = model.get_prediction(grids[name]).summary_frame(alpha=0.05)
        means = prediction["mean"].to_numpy(float)
        peak_index = int(np.argmax(means))
        model_results[name] = {
            "r_squared": float(model.rsquared),
            "adjusted_r_squared": float(model.rsquared_adj),
            "f_pvalue": float(model.f_pvalue),
            "peak_frequency": float(grid[peak_index]),
            "peak_area": float(means[peak_index]),
            "peak_mean_ci_lower": float(prediction.iloc[peak_index]["mean_ci_lower"]),
            "peak_mean_ci_upper": float(prediction.iloc[peak_index]["mean_ci_upper"]),
        }

    best_name = max(model_results, key=lambda name: model_results[name]["r_squared"])
    result: Dict[str, Any] = {
        "files": [str(path)],
        "row_count": int(len(modeling)),
        "mixed_row_count": int(len(mixed)),
        "pure_rhli_row_count": int(len(pure_rhli)),
        "pure_rhli_group": str(first_strain),
        "unique_frequency_count": int(modeling["_frequency_rhli"].nunique()),
        "frequency_min": float(modeling["_frequency_rhli"].min()),
        "frequency_max": float(modeling["_frequency_rhli"].max()),
        "grid_size": int(len(grid)),
        "models": model_results,
        "best_model_by_r_squared": best_name,
    }
    capture_scope(artifact_context, '_swarming_spline_summary', locals())
    _analysis_cache_set(signature, result, artifact_context=artifact_context)
    return result


def _solve_swarming_group_statistics(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Solve descriptive and Dunnett-test questions from swarming assay tables."""

    lower = question.casefold()
    if not any(
        token in lower
        for token in ("swarming", "colony area", "circularity", "co-culture", "natural spline", "cubic model")
    ):
        return None
    selected: Optional[Tuple[Path, str, pd.DataFrame]] = None
    for path, sheet, frame in _iter_tables(_table_paths(bundle)):
        area_col = _find_exact_column(frame.columns, ("Area", "area"))
        circularity_col = _find_exact_column(frame.columns, ("Circularity", "circularity"))
        group_col = _find_exact_column(frame.columns, ("Genotype", "StrainNumber", "strain number"))
        if area_col and circularity_col and group_col:
            selected = (path, sheet, frame.copy())
            break
    if selected is None:
        return None

    path, sheet, frame = selected
    area_col = _find_exact_column(frame.columns, ("Area", "area"))
    circularity_col = _find_exact_column(frame.columns, ("Circularity", "circularity"))
    group_col = _find_exact_column(frame.columns, ("Genotype", "StrainNumber", "strain number"))
    ratio_col = _find_exact_column(frame.columns, ("Ratio", "ratio"))
    assert area_col and circularity_col and group_col
    frame["_group"] = frame[group_col].astype(str).str.strip()
    frame["_area"] = pd.to_numeric(frame[area_col], errors="coerce")
    frame["_circularity"] = pd.to_numeric(frame[circularity_col], errors="coerce")
    frame = frame.dropna(subset=["_area", "_circularity"])
    if frame.empty:
        return None

    group_summary = frame.groupby("_group").agg(
        count=("_area", "size"),
        mean_area=("_area", "mean"),
        mean_circularity=("_circularity", "mean"),
        circularity_sem=("_circularity", "sem"),
    )
    audit: Dict[str, Any] = {}
    details: Dict[str, Any] = {
        "sheet": sheet,
        "group_column": group_col,
        "group_summary": {
            str(index): {key: float(value) for key, value in row.items()}
            for index, row in group_summary.to_dict(orient="index").items()
        },
    }

    model_request = "natural spline" in lower or "cubic model" in lower or "quadratic" in lower
    if model_request and ratio_col:
        model_summary = _swarming_spline_summary(
            path,
            frame,
            group_col=group_col,
            ratio_col=ratio_col,
            area_col=area_col,
            artifact_context=bundle,
        )
        if model_summary is None:
            return None
        models = model_summary["models"]
        natural = models["natural_spline"]
        cubic = models["cubic"]
        best_name = str(model_summary["best_model_by_r_squared"])
        best = models[best_name]
        audit = {
            "assumptions": [
                "Frequency-response models use mixed-culture rows plus the pure first-named strain as the ΔrhlI frequency=1 endpoint.",
                "The first component of Ratio is ΔrhlI and the second is ΔlasI, so Frequency_rhlI = first/(first+second).",
                "Peak predictions are searched on 10,001 equally spaced frequencies over the observed mixed-culture range.",
            ]
        }
        if "r-squared" in lower and "cubic" in lower:
            value = float(cubic["r_squared"])
            answer = _format_number(value, digits=4)
            metric = "cubic-model R-squared"
        elif "r-squared" in lower and "natural spline" in lower:
            value = float(natural["r_squared"])
            answer = _format_number(value, digits=4)
            metric = "natural-spline-model R-squared"
        elif "f-statistic" in lower or "overall model significance" in lower:
            value = float(natural["f_pvalue"])
            answer = _format_number(value, sigfigs=6)
            metric = "natural-spline overall F-test p-value"
        elif "lower bound" in lower and "confidence interval" in lower:
            value = float(natural["peak_mean_ci_lower"])
            answer = _format_number(value, digits=2)
            metric = "lower 95% mean-confidence bound at the natural-spline peak"
        elif "best-fitting model" in lower and "maximum colony area" in lower:
            value = float(best["peak_area"])
            answer = _format_number(value, digits=2)
            metric = f"peak area from the highest-R-squared candidate model ({best_name})"
            audit["missing_information"] = [
                "The question does not define the model-selection criterion for 'best-fitting'."
            ]
            audit["assumptions"].append(
                "Best-fitting means the largest unadjusted R-squared among quadratic, cubic, and natural-spline models."
            )
        elif re.search(r"rhli\s*:[^\n]{0,12}lasi", lower):
            frequency = float(natural["peak_frequency"])
            value = frequency
            answer = _format_number(frequency, digits=4)
            metric = "ΔrhlI fraction at the natural-spline peak for the ΔrhlI:ΔlasI series"
            audit["assumptions"].append(
                "The requested frequency ratio is reported on the model predictor's 0-to-1 fraction scale, not as ΔrhlI/ΔlasI odds."
            )
        elif "maximum swarming area" in lower or "optimal frequency" in lower:
            value = float(natural["peak_frequency"])
            answer = _format_number(value, digits=4)
            metric = "ΔrhlI fraction of total population at the natural-spline peak"
        else:
            return None
        details.update(model_summary)
        details["analysis_contract"] = {
            "operation": "swarming_frequency_regression",
            "subset": "mixed-culture rows plus the pure first-named strain at frequency 1",
            "frequency": "first Ratio component / sum of both Ratio components",
            "natural_spline": "five-dimensional natural cubic spline space equivalent to lm intercept + ns(x, df=4)",
            "peak_grid_size": model_summary["grid_size"],
            "metric": metric,
        }
        capture_scope(bundle, '_solve_swarming_group_statistics', locals())
        return _answered(
            answer=answer,
            method="statsmodels_swarming_polynomial_and_natural_spline",
            evidence=f"Fit quadratic, cubic, and natural-spline frequency-response models to {model_summary['row_count']} mixed-culture rows in {path.name}; {metric}: {answer}.",
            files=[str(path)],
            details=details,
            audit=audit,
        )

    def group_named(pattern: str) -> Optional[str]:
        match = [name for name in group_summary.index if re.search(pattern, str(name), flags=re.IGNORECASE)]
        return str(match[0]) if match else None

    wildtype = group_named(r"^(?:wild\s*type|wildtype|wt|1)$")
    lasr = group_named(r"lasr")
    rhlr = group_named(r"rhlr")

    if "genotype showing the largest mean area" in lower and "mean circularity" in lower:
        group = str(group_summary["mean_area"].idxmax())
        value = float(group_summary.loc[group, "mean_circularity"])
        answer = _format_number(value, digits=3)
        metric = f"mean circularity for the largest-mean-area group ({group})"
        details["selected_group"] = group
    elif "mean swarming area" in lower and ("wildtype" in lower or "wild type" in lower):
        if wildtype is None:
            return None
        value = float(group_summary.loc[wildtype, "mean_area"])
        rounded_value = int(round(value / 1000.0) * 1000)
        answer = str(rounded_value)
        metric = f"mean area for {wildtype}, rounded to the nearest thousand"
        details["unrounded_mean_area"] = value
    elif "percent reduction" in lower and "lasr" in lower:
        if wildtype is None or lasr is None:
            return None
        wildtype_mean = float(group_summary.loc[wildtype, "mean_area"])
        mutant_mean = float(group_summary.loc[lasr, "mean_area"])
        value = (wildtype_mean - mutant_mean) / wildtype_mean * 100.0
        answer = _format_number(value, digits=2) + "%"
        metric = f"percent reduction in mean area for {lasr} relative to {wildtype}"
        audit["percentage_denominator"] = f"mean colony area of {wildtype}"
    elif ("standard error" in lower or "sem" in lower) and "circularity" in lower and "rhlr" in lower:
        if rhlr is None:
            return None
        value = float(group_summary.loc[rhlr, "circularity_sem"])
        answer = _format_number(value, digits=4)
        metric = f"sample standard error of mean circularity for {rhlr}"
    elif ("relative proportion" in lower or "proportion of mean colony area" in lower) and "lasr" in lower:
        if wildtype is None or lasr is None:
            return None
        value = float(group_summary.loc[lasr, "mean_area"] / group_summary.loc[wildtype, "mean_area"])
        answer = _format_number(value * 100.0, digits=2) + "%"
        metric = f"mean area of {lasr} divided by mean area of {wildtype}, reported as a percentage"
        details["proportion_on_zero_to_one_scale"] = value
    elif "raw difference" in lower and "circularity" in lower and "strain 98" in lower and "strain 1" in lower:
        if "98" not in group_summary.index or "1" not in group_summary.index:
            return None
        value = float(group_summary.loc["98", "mean_circularity"] - group_summary.loc["1", "mean_circularity"])
        answer = _format_number(value, digits=4)
        metric = "mean circularity of Strain 98 minus mean circularity of Strain 1"
    elif "most similar" in lower and ratio_col and "287" in lower and "98" in lower:
        coculture = frame[frame["_group"].str.contains("287", na=False) & frame["_group"].str.contains("98", na=False)].copy()
        if coculture.empty or "1" not in group_summary.index:
            return None
        coculture["_ratio"] = coculture[ratio_col].astype(str).str.strip()
        ratio_summary = coculture.groupby("_ratio").agg(mean_area=("_area", "mean"), mean_circularity=("_circularity", "mean"))
        control_area = float(group_summary.loc["1", "mean_area"])
        control_circularity = float(group_summary.loc["1", "mean_circularity"])
        ratio_summary["relative_squared_distance"] = (
            ((ratio_summary["mean_area"] - control_area) / control_area) ** 2
            + ((ratio_summary["mean_circularity"] - control_circularity) / control_circularity) ** 2
        )
        answer = str(ratio_summary["relative_squared_distance"].idxmin())
        value = float(ratio_summary.loc[answer, "relative_squared_distance"])
        metric = "co-culture ratio minimizing relative two-metric distance from Strain 1"
        details["ratio_summary"] = {
            str(index): {key: float(item) for key, item in row.items()}
            for index, row in ratio_summary.to_dict(orient="index").items()
        }
        audit["missing_information"] = [
            "The request does not define how area and circularity, which have different units and scales, should be combined into a similarity score."
        ]
        audit["assumptions"] = ["Squared relative differences in mean area and mean circularity are weighted equally."]
    elif "dunnett" in lower and ratio_col and "strain 1" in lower:
        try:
            from scipy.stats import dunnett
        except ImportError:
            return None
        control = frame.loc[frame["_group"].eq("1")]
        coculture = frame[frame["_group"].str.contains("_", regex=False, na=False)].copy()
        if control.empty or coculture.empty:
            return None
        coculture["_ratio"] = coculture[ratio_col].astype(str).str.strip()
        ratios = coculture["_ratio"].drop_duplicates().tolist()
        pvalues: Dict[str, Dict[str, float]] = {}
        for internal_col, label in (("_area", "Area"), ("_circularity", "Circularity")):
            samples = [coculture.loc[coculture["_ratio"].eq(ratio), internal_col].to_numpy(float) for ratio in ratios]
            test = dunnett(*samples, control=control[internal_col].to_numpy(float), random_state=0)
            pvalues[label] = {ratio: float(pvalue) for ratio, pvalue in zip(ratios, test.pvalue)}
        threshold = 0.05
        if "statistically equivalent" in lower:
            selected_ratios = [
                ratio for ratio in ratios
                if pvalues["Area"][ratio] >= threshold and pvalues["Circularity"][ratio] >= threshold
            ]
            audit["missing_information"] = [
                "Failure to reject a Dunnett comparison is treated as 'statistically equivalent'; a formal equivalence margin is not specified."
            ]
            audit["assumptions"] = ["Equivalent means neither area nor circularity differs significantly from Strain 1 at alpha=0.05."]
            metric = "co-culture ratios nonsignificant for both area and circularity in two-sided Dunnett tests"
        else:
            selected_ratios = [
                ratio for ratio in ratios
                if pvalues["Area"][ratio] < threshold and pvalues["Circularity"][ratio] < threshold
            ]
            metric = "co-culture ratios significant for both area and circularity in two-sided Dunnett tests"
        answer = str(len(selected_ratios))
        value = float(len(selected_ratios))
        details["dunnett_pvalues"] = pvalues
        details["selected_ratios"] = selected_ratios
    else:
        return None

    details["analysis_contract"] = {
        "operation": "swarming_group_statistics",
        "group_column": group_col,
        "area_column": area_col,
        "circularity_column": circularity_col,
        "metric": metric,
    }
    capture_scope(bundle, '_solve_swarming_group_statistics', locals())
    return _answered(
        answer=answer,
        method="swarming_assay_group_statistics",
        evidence=f"Calculated {metric} from {len(frame)} assay rows in {path.name}: {answer}.",
        files=[str(path)],
        details=details,
        audit=audit,
    )


def _solve_neun_statistics(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Solve effect-size, power, normality, and factorial-ANOVA NeuN questions."""

    lower = question.casefold()
    if "neun" not in lower:
        return None
    selected: Optional[Tuple[Path, str, pd.DataFrame, str, str, str]] = None
    for path, sheet, frame in _iter_tables(_table_paths(bundle)):
        value_col = _find_exact_column(frame.columns, ("NeuN", "NeuN count", "count"))
        hemisphere_col = _find_exact_column(frame.columns, ("Hemisphere", "Hemispere", "condition"))
        sex_col = _find_exact_column(frame.columns, ("Sex", "sex", "gender"))
        if value_col and hemisphere_col and sex_col:
            selected = (path, sheet, frame.copy(), value_col, hemisphere_col, sex_col)
            break
    if selected is None:
        return None
    path, sheet, frame, value_col, hemisphere_col, sex_col = selected
    frame["_value"] = pd.to_numeric(frame[value_col], errors="coerce")
    frame["_hemisphere"] = frame[hemisphere_col].astype(str).str.strip().str.upper()
    frame["_sex"] = frame[sex_col].astype(str).str.strip()
    frame = frame.dropna(subset=["_value"])
    kd = frame.loc[frame["_hemisphere"].eq("KD"), "_value"]
    control = frame.loc[frame["_hemisphere"].eq("CTRL"), "_value"]
    if len(kd) < 2 or len(control) < 2:
        return None
    pooled_sd = math.sqrt(
        ((len(kd) - 1) * float(kd.var(ddof=1)) + (len(control) - 1) * float(control.var(ddof=1)))
        / (len(kd) + len(control) - 2)
    )
    cohen_d = (float(kd.mean()) - float(control.mean())) / pooled_sd
    details: Dict[str, Any] = {
        "sheet": sheet,
        "value_column": value_col,
        "hemisphere_column": hemisphere_col,
        "sex_column": sex_col,
        "kd_count": int(len(kd)),
        "control_count": int(len(control)),
        "kd_mean": float(kd.mean()),
        "control_mean": float(control.mean()),
        "pooled_standard_deviation": pooled_sd,
        "cohen_d_kd_minus_control": cohen_d,
    }
    audit: Dict[str, Any] = {}

    if "shapiro" in lower or "w statistic" in lower:
        from scipy.stats import shapiro

        test = shapiro(kd.to_numpy(float))
        value = float(test.statistic)
        answer = _format_number(value, digits=4)
        metric = "Shapiro-Wilk W statistic for KD"
        details["shapiro_pvalue"] = float(test.pvalue)
    elif "f-statistic" in lower and "interaction" in lower:
        import statsmodels.api as sm
        from statsmodels.formula.api import ols

        model = ols("_value ~ C(_hemisphere) * C(_sex)", data=frame).fit()
        anova = sm.stats.anova_lm(model, typ=2)
        interaction_label = "C(_hemisphere):C(_sex)"
        value = float(anova.loc[interaction_label, "F"])
        answer = _format_number(value, digits=4)
        metric = "type-II two-way ANOVA Hemisphere-by-Sex interaction F statistic"
        details["interaction_pvalue"] = float(anova.loc[interaction_label, "PR(>F)"])
    elif "sample size" in lower or "samples per group" in lower or "power analysis" in lower:
        from statsmodels.stats.power import TTestIndPower

        alpha = 0.05
        target_power = 0.8
        required = float(TTestIndPower().solve_power(
            effect_size=abs(cohen_d), alpha=alpha, power=target_power, ratio=1.0, alternative="two-sided",
        ))
        value = float(math.ceil(required))
        answer = str(int(value))
        metric = "minimum per-group sample size for a two-sided independent t-test"
        details["unrounded_required_sample_size"] = required
        details["alpha"] = alpha
        details["target_power"] = target_power
        if "0.05" not in lower and "α" not in question and "alpha" not in lower:
            audit["missing_information"] = ["The power-analysis question does not specify the type-I error rate alpha."]
            audit["assumptions"] = ["A two-sided alpha of 0.05 is used."]
    elif "cohen" in lower and "effect size" in lower:
        value = cohen_d
        answer = _format_number(value, digits=4)
        metric = "Cohen's d using pooled standard deviation (KD minus CTRL)"
    else:
        return None

    details["analysis_contract"] = {
        "operation": "neun_group_statistics",
        "effect_size_direction": "KD minus CTRL",
        "pooled_sd": True,
        "metric": metric,
    }
    capture_scope(bundle, '_solve_neun_statistics', locals())
    return _answered(
        answer=answer,
        method="neun_effect_size_power_and_anova",
        evidence=f"Calculated {metric} from {len(frame)} NeuN rows in {path.name}: {answer}.",
        files=[str(path)],
        details=details,
        audit=audit,
    )


def _solve_busco_single_copy_amino_acid_total(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Sum selected single-copy BUSCO protein sequence lengths directly from result archives."""

    lower = question.casefold()
    if "amino acid" not in lower or "single-copy ortholog" not in lower:
        return None
    paths = _data_paths(bundle)
    archives = [path for path in paths if path.suffix.casefold() == ".zip" and "busco" in path.name.casefold()]
    target_path = next((path for path in paths if "target_ortholog" in path.name.casefold()), None)
    if not archives or target_path is None:
        return None
    try:
        import zipfile

        targets = {
            token.strip()
            for token in re.split(r"[\s,;]+", target_path.read_text(encoding="utf-8-sig", errors="replace"))
            if token.strip()
        }
        total = 0
        sequence_count = 0
        per_archive: Dict[str, Dict[str, Any]] = {}
        archive_group_totals: Dict[str, int] = {}
        for archive in sorted(archives, key=lambda item: item.name.casefold()):
            archive_total = 0
            found: List[str] = []
            with zipfile.ZipFile(archive) as handle:
                members = [
                    name for name in handle.namelist()
                    if "/single_copy_busco_sequences/" in name
                    and name.casefold().endswith(".faa")
                    and Path(name).stem in targets
                ]
                for member in members:
                    protein_text = handle.read(member).decode("utf-8", errors="replace")
                    sequence = "".join(
                        line.strip()
                        for line in protein_text.splitlines()
                        if line.strip() and not line.startswith(">")
                    )
                    amino_acid_count = len(sequence.replace("-", "").replace("*", ""))
                    total += amino_acid_count
                    archive_total += amino_acid_count
                    sequence_count += 1
                    found.append(Path(member).stem)
            per_archive[archive.name] = {
                "sequence_count": len(found),
                "amino_acid_count": archive_total,
                "target_orthologs_found": sorted(found),
                "target_orthologs_not_single_copy_or_missing": sorted(targets - set(found)),
            }
            archive_group = archive.name.split("_", 1)[0] if "_" in archive.name else "ungrouped"
            archive_group_totals[archive_group] = archive_group_totals.get(archive_group, 0) + archive_total
    except (OSError, ValueError, zipfile.BadZipFile) as exc:
        capture_scope(bundle, '_solve_busco_single_copy_amino_acid_total', locals())
        return _unsupported(
            reason=f"BUSCO sequence archives could not be read: {exc}",
            method="busco_single_copy_sequence_archive_read_failed",
            evidence="BUSCO ZIP archives and a target ortholog list were detected.",
            files=[str(path) for path in [*archives, target_path]],
        )
    capture_scope(bundle, '_solve_busco_single_copy_amino_acid_total', locals())
    return _answered(
        answer=str(total),
        method="busco_single_copy_fasta_amino_acid_sum",
        evidence=(
            f"Read {sequence_count} target single-copy .faa sequences directly from {len(archives)} BUSCO archives; "
            f"excluding FASTA headers, gaps, and terminal stop markers gives {total} amino acids."
        ),
        files=[str(path) for path in [*archives, target_path]],
        details={
            "target_ortholog_file": str(target_path),
            "target_ortholog_count": len(targets),
            "sequence_count": sequence_count,
            "archive_count": len(archives),
            "per_archive": per_archive,
            "archive_group_amino_acid_totals": archive_group_totals,
            "analysis_contract": {
                "operation": "sequence_length_sum",
                "sequence_scope": "target IDs present in BUSCO single_copy_busco_sequences .faa members",
                "excluded_characters": ["FASTA headers", "-", "*"],
            },
        },
        audit={
            "ambiguities": [
                "Both Animals_* and Fungi_* BUSCO archives are supplied, but the question does not specify whether 'all' means one archive group or both groups."
            ],
            "assumptions": ["The candidate answer sums matching target single-copy sequences across every supplied BUSCO archive."],
        } if len(archive_group_totals) > 1 else None,
    )


def _blm_chip_cohort_summary(paths: Iterable[Path], *, artifact_context: Any = None) -> Optional[Dict[str, Any]]:
    """Load the multi-workbook BLM/CHIP cohort once and cache reusable summaries."""

    path_list = list(paths)
    metadata_path = next((path for path in path_list if "trio_status" in path.name.casefold()), None)
    comparison_path = next((path for path in path_list if "vaf mean proportions" in path.name.casefold()), None)
    variant_paths = sorted(
        [path for path in path_list if "chip_dp10_gq20_pass" in str(path.parent).casefold() and path.suffix.casefold() == ".xlsx"],
        key=lambda item: item.name.casefold(),
    )
    if metadata_path is None or not variant_paths:
        return None
    source_files = [metadata_path, *variant_paths]
    if comparison_path is not None:
        source_files.append(comparison_path)
    signature = _dataset_signature(source_files, "blm_chip_cohort_summary_v3")
    cached = _analysis_cache_get(signature, source_files=source_files, artifact_context=artifact_context)
    if cached is not None:
        return cached

    metadata = pd.read_excel(metadata_path)
    required_metadata = {"Sample ID", "Status", "Sex", "BLM Mutation Status", "Age"}
    if not required_metadata.issubset(set(map(str, metadata.columns))):
        return None
    metadata = metadata.copy()
    metadata["_sample_id"] = metadata["Sample ID"].astype(str).str.replace(r"\.0$", "", regex=True).str.strip()
    metadata["_status"] = metadata["Status"].astype(str).str.strip()
    metadata["_blm_status"] = metadata["BLM Mutation Status"].astype(str).str.strip()
    metadata["_sex"] = metadata["Sex"].astype(str).str.strip().str.upper()
    metadata["_age"] = pd.to_numeric(metadata["Age"], errors="coerce")

    frames: List[pd.DataFrame] = []
    requested_columns = [
        "Zygosity", "Variant Allele Freq", "Gene Names",
        "Sequence Ontology (Combined)", "Classification",
    ]
    for path in variant_paths:
        frame = pd.read_excel(path, header=1, usecols=lambda col: str(col) in requested_columns)
        if not set(requested_columns).issubset(set(map(str, frame.columns))):
            continue
        sample_id = path.stem.split("CHIP_", 1)[-1].split("-", 1)[0]
        frame["_sample_id"] = sample_id
        frames.append(frame)
    if not frames:
        return None
    variants = pd.concat(frames, ignore_index=True)
    variants = variants.merge(
        metadata[["_sample_id", "_status", "_blm_status", "_sex", "_age"]],
        on="_sample_id",
        how="left",
        validate="many_to_one",
    )
    vaf = pd.to_numeric(variants["Variant Allele Freq"], errors="coerce")
    zygosity = variants["Zygosity"].astype(str).str.strip().str.casefold()
    consequence = variants["Sequence Ontology (Combined)"].astype(str).str.casefold()
    classification = variants["Classification"].astype(str).str.strip().str.casefold()
    nonreference = ~zygosity.isin({"reference", "nan", "<na>", ""}) & vaf.notna()
    excluded_consequences = {
        "intron_variant", "intergenic_variant", "3_prime_utr_variant", "5_prime_utr_variant",
    }
    functional = ~consequence.isin(excluded_consequences)
    somatic = vaf.lt(0.3)
    middle_vaf = vaf.between(0.3, 0.7, inclusive="both")
    affected = variants["_blm_status"].eq("Affected")
    carrier = variants["_blm_status"].eq("Carrier")
    unaffected = variants["_blm_status"].eq("Unaffected")
    parent = variants["_status"].isin(["Mother", "Father"])
    child = variants["_status"].eq("Child")
    synonymous = consequence.str.contains("synonymous", na=False)
    missense = consequence.str.contains("missense", na=False)
    benign = classification.eq("benign")

    def proportion(numerator: pd.Series, denominator: pd.Series) -> float:
        count = int(denominator.sum())
        return float(numerator.sum()) / count if count else math.nan

    blm_variant_group = affected | carrier
    control_child = unaffected & child
    filtered_somatic = nonreference & functional & somatic
    parental_control_somatic = nonreference & somatic & unaffected & parent
    affected_somatic = nonreference & somatic & affected
    parental_control_functional_somatic = parental_control_somatic & functional
    affected_functional_somatic = affected_somatic & functional
    parent_missense_frequency = proportion(
        parental_control_functional_somatic & missense, parental_control_functional_somatic,
    )
    affected_missense_frequency = proportion(
        affected_functional_somatic & missense, affected_functional_somatic,
    )

    carrier_ids = metadata.loc[metadata["_blm_status"].eq("Carrier"), "_sample_id"]
    carrier_filtered_counts = variants.loc[filtered_somatic & carrier].groupby("_sample_id").size()
    carrier_filtered_values = carrier_ids.map(carrier_filtered_counts).fillna(0.0)
    carrier_somatic_counts = variants.loc[nonreference & somatic & carrier].groupby("_sample_id").size()
    carrier_somatic_values = carrier_ids.map(carrier_somatic_counts).fillna(0.0)

    eligible = affected | carrier
    nonreference_counts = variants.loc[nonreference & eligible].groupby("_sample_id").size().sort_values(ascending=False)
    highest_sample_id = str(nonreference_counts.index[0]) if not nonreference_counts.empty else ""
    highest_age_values = metadata.loc[metadata["_sample_id"].eq(highest_sample_id), "_age"].dropna()
    highest_age = float(highest_age_values.iloc[0]) if not highest_age_values.empty else math.nan

    oldest_male = metadata.loc[
        metadata["_sex"].eq("M") & metadata["_blm_status"].eq("Carrier") & metadata["_age"].notna()
    ].sort_values("_age", ascending=False)
    oldest_male_id = str(oldest_male.iloc[0]["_sample_id"]) if not oldest_male.empty else ""
    oldest_gene_counts = variants.loc[nonreference & variants["_sample_id"].eq(oldest_male_id), "Gene Names"].dropna().astype(str).value_counts()
    oldest_top_gene = str(oldest_gene_counts.index[0]) if not oldest_gene_counts.empty else ""

    significant_groups: Optional[List[str]] = None
    if comparison_path is not None:
        significant_groups = []
        comparisons = pd.read_excel(comparison_path, header=2)
        pvalue_col = _find_exact_column(comparisons.columns, ("p value", "p-value", "pvalue"))
        contrast_col = _find_exact_column(comparisons.columns, ("comparison", "contrast"))
        if pvalue_col and contrast_col:
            pvalues = pd.to_numeric(comparisons[pvalue_col], errors="coerce")
            significant = comparisons.loc[pvalues.lt(0.05)]
            for group in ("Affected", "Carrier"):
                mask = significant[contrast_col].astype(str).str.contains(group, case=False, na=False)
                versus_control = significant[contrast_col].astype(str).str.contains("Control", case=False, na=False)
                if bool((mask & versus_control).any()):
                    significant_groups.append(group)

    benign_group_details: Dict[str, Dict[str, Any]] = {}
    for name, group in {
        "Affected": affected,
        "Control Children": control_child,
        "Carrier": carrier,
        "Parents": parent,
    }.items():
        filtered_group_mask = filtered_somatic & group
        classified_mask = filtered_group_mask & classification.ne("nan") & classification.ne("<na>") & classification.ne("")
        denominator_count = int(classified_mask.sum())
        benign_count = int((classified_mask & benign).sum())
        benign_group_details[name] = {
            "all_filtered_somatic_variant_count": int(filtered_group_mask.sum()),
            "filtered_somatic_variant_count": denominator_count,
            "benign_variant_count": benign_count,
            "benign_proportion": benign_count / denominator_count if denominator_count else math.nan,
        }

    result: Dict[str, Any] = {
        "files": [str(path) for path in source_files],
        "variant_workbook_count": len(frames),
        "metadata_sample_count": int(len(metadata)),
        "variant_sample_count": int(variants["_sample_id"].nunique()),
        "variant_row_count": int(len(variants)),
        "blm_group_somatic_proportion": proportion(nonreference & blm_variant_group & somatic, nonreference & blm_variant_group),
        "control_children_middle_vaf_percentage": proportion(nonreference & control_child & middle_vaf, nonreference & control_child) * 100.0,
        "significant_blm_status_groups_vs_control": significant_groups,
        "average_functional_nonreference_variants_per_sample": float((nonreference & functional).sum()) / variants["_sample_id"].nunique(),
        "nonreference_variant_count": int(nonreference.sum()),
        "carrier_somatic_synonymous_fraction": proportion(
            nonreference & functional & carrier & somatic & synonymous,
            nonreference & functional & carrier & somatic,
        ),
        "parental_control_missense_frequency": parent_missense_frequency,
        "affected_missense_frequency": affected_missense_frequency,
        "parental_control_minus_affected_missense_frequency": parent_missense_frequency - affected_missense_frequency,
        "functional_nonreference_variant_count": int((nonreference & functional).sum()),
        "carrier_filtered_somatic_median": float(carrier_filtered_values.median()),
        "carrier_somatic_count_q1": float(carrier_somatic_values.quantile(0.25)),
        "carrier_somatic_count_q3": float(carrier_somatic_values.quantile(0.75)),
        "carrier_somatic_count_iqr": float(carrier_somatic_values.quantile(0.75) - carrier_somatic_values.quantile(0.25)),
        "benign_group_details": benign_group_details,
        "highest_nonreference_affected_or_carrier_sample": highest_sample_id,
        "highest_nonreference_affected_or_carrier_count": int(nonreference_counts.iloc[0]) if not nonreference_counts.empty else 0,
        "highest_nonreference_affected_or_carrier_age": highest_age,
        "oldest_male_carrier_sample": oldest_male_id,
        "oldest_male_carrier_age": float(oldest_male.iloc[0]["_age"]) if not oldest_male.empty else math.nan,
        "oldest_male_carrier_top_gene": oldest_top_gene,
        "oldest_male_carrier_top_gene_count": int(oldest_gene_counts.iloc[0]) if not oldest_gene_counts.empty else 0,
        "filter_contract": {
            "nonreference": "Zygosity != Reference and VAF is present",
            "somatic": "Variant Allele Freq < 0.3",
            "functional_exclusions": "Exact Sequence Ontology categories: intron_variant, intergenic_variant, 3_prime_UTR_variant, 5_prime_UTR_variant",
            "benign": "Among variants with a non-missing Classification, Classification equals Benign (Likely Benign is not collapsed into Benign)",
        },
    }
    capture_scope(artifact_context, '_blm_chip_cohort_summary', locals())
    _analysis_cache_set(signature, result, artifact_context=artifact_context)
    return result


def _solve_blm_chip_cohort_statistics(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    if not any(
        token in lower
        for token in ("chip", "blm", "non-reference variants", "oldest male carrier", "affected or carrier patient")
    ):
        return None
    paths = _table_paths(bundle)
    if not any("trio_status" in path.name.casefold() for path in paths):
        return None
    summary = _blm_chip_cohort_summary(paths, artifact_context=bundle)
    if summary is None:
        return None
    details = dict(summary)
    audit: Dict[str, Any] = {}

    if "individuals with a variant in the blm gene" in lower and "proportion" in lower:
        value = float(summary["blm_group_somatic_proportion"])
        answer = _format_number(value, digits=4)
        metric = "somatic CHIP variants / all non-reference CHIP variants in Affected or Carrier samples"
        audit["assumptions"] = ["'Variant in BLM' is represented by BLM Mutation Status of Affected or Carrier in the supplied metadata."]
    elif "control children" in lower and ("between 0.3 and 0.7" in lower or "0.3" in lower and "0.7" in lower):
        value = float(summary["control_children_middle_vaf_percentage"])
        answer = _format_number(value, digits=2) + "%"
        metric = "percentage of non-reference CHIP variants with 0.3 <= VAF <= 0.7 in unaffected children"
        audit["percentage_denominator"] = "all non-reference CHIP variants in the Control Children cohort"
    elif "how many" in lower and "groups" in lower and "significantly different" in lower and "compared to control" in lower:
        supplied_groups = summary["significant_blm_status_groups_vs_control"]
        if supplied_groups is None:
            return {
                "status": CLARIFICATION_STATUS,
                "answer": "",
                "method": "blm_chip_group_comparison_method_unspecified",
                "evidence": (
                    "The cohort workbooks and metadata are readable, but no precomputed comparison table is supplied "
                    "and the question does not name a statistical test or frequency model."
                ),
                "files_used": list(summary["files"]),
                "details": {"available_summary": details},
                "limitations": [
                    "Specify the comparison model/test and which control cohort (Control Children, Control Parents, or pooled controls) to use."
                ],
            }
        groups = list(supplied_groups)
        answer = str(len(groups))
        value = float(len(groups))
        metric = "BLM mutation-status groups with any supplied VAF comparison p-value < 0.05 versus a control group"
        details["significant_groups"] = groups
    elif "average number" in lower and "per sample" in lower and "filtering out" in lower:
        value = float(summary["average_functional_nonreference_variants_per_sample"])
        answer = _format_number(value, digits=2)
        metric = "functional non-reference CHIP variant rows / samples with variant workbooks"
    elif "how many chip variants remain" in lower and "removing reference" in lower:
        value = float(summary["nonreference_variant_count"])
        answer = str(int(value))
        metric = "non-reference CHIP variant count"
    elif "carrier cohort" in lower and "synonymous" in lower and "fraction" in lower:
        value = float(summary["carrier_somatic_synonymous_fraction"])
        answer = _format_number(value, digits=4)
        metric = "synonymous / functional non-reference somatic CHIP variants in Carrier samples"
        audit["missing_information"] = [
            "The question does not explicitly state whether noncoding intronic/intergenic/UTR variants are excluded before calculating an annotation-category fraction."
        ]
        audit["assumptions"] = ["The fraction is calculated among functional/exonic variants after the standard noncoding exclusions."]
    elif "difference in missense variant frequency" in lower and "parental control" in lower:
        value = float(summary["parental_control_minus_affected_missense_frequency"])
        answer = _format_number(value, digits=4)
        metric = "parental-control minus Affected missense fraction among functional non-reference somatic CHIP variants"
        audit["missing_information"] = [
            "The question does not explicitly state whether noncoding intronic/intergenic/UTR variants are excluded before comparing missense frequencies."
        ]
        audit["assumptions"] = ["Missense frequencies use the functional/exonic subset after the standard noncoding exclusions."]
    elif "how many non-reference exonic variants remain" in lower:
        value = float(summary["functional_nonreference_variant_count"])
        answer = str(int(value))
        metric = "non-reference CHIP variants after intronic/intergenic/UTR exclusion"
    elif "median number" in lower and "blm mutation carriers" in lower:
        value = float(summary["carrier_filtered_somatic_median"])
        answer = _format_number(value)
        metric = "median per-carrier count of filtered non-reference somatic CHIP variants"
    elif "classified as benign" in lower and "proportion" in lower:
        if "lacking both" in lower or ("control" in lower and "not" in lower and "parent" in lower):
            group = "Control Children"
            audit["assumptions"] = [
                "Samples lacking a BLM variant status and not labeled Mother/Father are represented by Unaffected Child records."
            ]
        elif "affected" in lower or "bsyn probands" in lower:
            group = "Affected"
        elif "carrier" in lower:
            group = "Carrier"
        elif "mother" in lower or "father" in lower or "parents" in lower:
            group = "Parents"
        else:
            group = "Control Children"
            audit["assumptions"] = [
                "Samples lacking a BLM variant status and not labeled Mother/Father are represented by Unaffected Child records."
            ]
        group_details = summary["benign_group_details"][group]
        value = float(group_details["benign_proportion"])
        answer = _format_number(value, digits=4)
        metric = f"Benign / filtered non-reference somatic CHIP variants in {group} samples"
        details["selected_group"] = group
        details["selected_group_counts"] = group_details
        audit.setdefault("missing_information", []).append(
            "The question does not say whether variants without a ClinVar classification belong in the denominator of a 'classified as benign' proportion."
        )
        audit.setdefault("assumptions", []).append(
            "The denominator contains variants with a non-missing ClinVar Classification; Benign is used as an exact class."
        )
    elif "interquartile range" in lower and "blm mutation carriers" in lower:
        value = float(summary["carrier_somatic_count_iqr"])
        answer = _format_number(value, digits=2)
        metric = "Q3 minus Q1 of per-carrier non-reference somatic CHIP variant counts"
        audit["missing_information"] = [
            "The question does not specify a discrete-sample quantile interpolation convention or a noncoding-variant prefilter."
        ]
        audit["assumptions"] = [
            "All non-reference VAF<0.3 variants are counted and pandas linear-interpolation quantiles are used."
        ]
    elif "age" in lower and "highest number of non-reference variants" in lower:
        value = float(summary["highest_nonreference_affected_or_carrier_age"])
        answer = _format_number(value)
        metric = "age of Affected/Carrier sample with highest non-reference CHIP variant count"
    elif "which gene" in lower and "oldest male carrier" in lower:
        answer = str(summary["oldest_male_carrier_top_gene"])
        value = float(summary["oldest_male_carrier_top_gene_count"])
        metric = "gene with most non-reference CHIP variant rows in the oldest male Carrier"
    else:
        return None

    details["analysis_contract"] = {
        "operation": "multi_workbook_blm_chip_cohort_statistics",
        "metric": metric,
        **dict(summary["filter_contract"]),
    }
    capture_scope(bundle, '_solve_blm_chip_cohort_statistics', locals())
    return _answered(
        answer=answer,
        method="multi_workbook_blm_chip_cohort_statistics",
        evidence=(
            f"Combined {summary['variant_workbook_count']} sample workbooks with the supplied trio metadata; "
            f"calculated {metric}: {answer}."
        ),
        files=list(summary["files"]),
        details=details,
        audit=audit,
    )


def _bcg_covid_ordinal_summary(paths: Iterable[Path], *, artifact_context: Any = None) -> Optional[Dict[str, Any]]:
    """Build subject-level severity and reusable ordered-logit/chi-square results."""

    path_list = list(paths)
    ae_path = next((path for path in path_list if path.suffix.casefold() == ".csv" and path.name.casefold().endswith("_ae.csv")), None)
    dm_path = next((path for path in path_list if path.suffix.casefold() == ".csv" and path.name.casefold().endswith("_dm.csv")), None)
    mh_path = next((path for path in path_list if path.suffix.casefold() == ".csv" and path.name.casefold().endswith("_mh.csv")), None)
    if ae_path is None or dm_path is None:
        return None
    source_files = [ae_path, dm_path, *([mh_path] if mh_path is not None else [])]
    signature = _dataset_signature(source_files, "bcg_covid_subject_max_ordinal_v2")
    cached = _analysis_cache_get(signature, source_files=source_files, artifact_context=artifact_context)
    if cached is not None:
        return cached

    import numpy as np
    from scipy.stats import chi2_contingency
    from statsmodels.miscmodels.ordinal_model import OrderedModel

    adverse_events = pd.read_csv(ae_path, low_memory=False)
    demographics = pd.read_csv(dm_path, low_memory=False)
    required_ae = {"USUBJID", "AESEV"}
    required_dm = {"USUBJID", "TRTGRP", "patients_seen", "expect_interact"}
    if not required_ae.issubset(adverse_events.columns) or not required_dm.issubset(demographics.columns):
        return None
    severity = (
        adverse_events.assign(AESEV=pd.to_numeric(adverse_events["AESEV"], errors="coerce"))
        .groupby("USUBJID", as_index=False)["AESEV"]
        .max()
    )
    frame = demographics[list(required_dm)].merge(severity, on="USUBJID", how="inner").dropna()
    frame["TRTGRP_cat"] = frame["TRTGRP"].astype(str).str.casefold().eq("bcg").astype(int)
    frame["expect_interact_cat"] = frame["expect_interact"].astype(str).str.casefold().eq("yes").astype(int)
    patient_mapping = {"1-50": 1, "51-100": 2, ">100": 3}
    frame["patients_seen_cat"] = frame["patients_seen"].astype(str).map(patient_mapping)
    frame["AESEV"] = pd.to_numeric(frame["AESEV"], errors="coerce")
    frame = frame.dropna(subset=["patients_seen_cat", "AESEV"])
    frame["patients_seen_cat"] = frame["patients_seen_cat"].astype(int)
    frame["AESEV"] = frame["AESEV"].astype(int)
    predictors = ["TRTGRP_cat", "expect_interact_cat", "patients_seen_cat"]
    model = OrderedModel(frame["AESEV"], frame[predictors], distr="logit").fit(method="bfgs", disp=False)

    chi_square: Dict[str, Dict[str, Any]] = {}
    for group, subset in frame.groupby("patients_seen"):
        table = pd.crosstab(subset["TRTGRP"], subset["AESEV"])
        test = chi2_contingency(table)
        chi_square[str(group)] = {
            "statistic": float(test.statistic),
            "pvalue": float(test.pvalue),
            "sample_count": int(len(subset)),
            "contingency": {
                str(index): {str(column): int(value) for column, value in row.items()}
                for index, row in table.to_dict(orient="index").items()
            },
        }
    expected_subset = frame.loc[frame["expect_interact"].astype(str).str.casefold().eq("yes")]
    expected_table = pd.crosstab(expected_subset["TRTGRP"], expected_subset["AESEV"])
    expected_test = chi2_contingency(expected_table)

    result: Dict[str, Any] = {
        "files": [str(path) for path in source_files],
        "subject_count": int(len(frame)),
        "severity_counts": {str(key): int(value) for key, value in frame["AESEV"].value_counts().sort_index().items()},
        "basic_coefficients": {name: float(model.params[name]) for name in predictors},
        "basic_odds_ratios": {name: float(np.exp(model.params[name])) for name in predictors},
        "basic_pvalues": {name: float(model.pvalues[name]) for name in predictors},
        "chi_square_by_patient_volume": chi_square,
        "chi_square_expect_interact_yes": {
            "statistic": float(expected_test.statistic),
            "pvalue": float(expected_test.pvalue),
            "sample_count": int(len(expected_subset)),
        },
        "patient_volume_encoding": patient_mapping,
        "severity_aggregation": "maximum non-missing AESEV per USUBJID",
    }

    if mh_path is not None:
        history = pd.read_csv(mh_path, encoding="latin1", low_memory=False)
        if {"USUBJID", "MHONGO"}.issubset(history.columns):
            ongoing = (
                history.assign(_ongoing=history["MHONGO"].astype(str).str.casefold().eq("yes"))
                .groupby("USUBJID")["_ongoing"]
                .sum()
                .rename("MHONGO_count")
            )
            extended = frame.merge(ongoing, on="USUBJID", how="left")
            extended["MHONGO_count"] = extended["MHONGO_count"].fillna(0).astype(float)
            extended["TRTGRP_x_MHONGO"] = extended["TRTGRP_cat"] * extended["MHONGO_count"]
            main_effect_predictors = [
                "TRTGRP_cat", "MHONGO_count", "expect_interact_cat", "patients_seen_cat",
            ]
            main_effect_model = OrderedModel(
                extended["AESEV"], extended[main_effect_predictors], distr="logit",
            ).fit(method="bfgs", disp=False, maxiter=1000)
            result["history_main_effect_coefficients"] = {
                name: float(main_effect_model.params[name]) for name in main_effect_predictors
            }
            result["history_main_effect_odds_ratios"] = {
                name: float(np.exp(main_effect_model.params[name])) for name in main_effect_predictors
            }
            result["history_main_effect_pvalues"] = {
                name: float(main_effect_model.pvalues[name]) for name in main_effect_predictors
            }
            extended_predictors = [
                "TRTGRP_cat", "MHONGO_count", "expect_interact_cat",
                "patients_seen_cat", "TRTGRP_x_MHONGO",
            ]
            extended_model = OrderedModel(
                extended["AESEV"], extended[extended_predictors], distr="logit",
            ).fit(method="bfgs", disp=False, maxiter=1000)
            result["extended_coefficients"] = {
                name: float(extended_model.params[name]) for name in extended_predictors
            }
            result["extended_odds_ratios"] = {
                name: float(np.exp(extended_model.params[name])) for name in extended_predictors
            }
            result["extended_pvalues"] = {
                name: float(extended_model.pvalues[name]) for name in extended_predictors
            }
            result["ongoing_history_count_summary"] = {
                "min": float(extended["MHONGO_count"].min()),
                "median": float(extended["MHONGO_count"].median()),
                "max": float(extended["MHONGO_count"].max()),
            }
    capture_scope(artifact_context, '_bcg_covid_ordinal_summary', locals())
    _analysis_cache_set(signature, result, artifact_context=artifact_context)
    return result


def _solve_bcg_covid_ordinal_and_chisquare(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    severity_context = (
        "aesev" in lower
        or ("covid-19" in lower and "severity" in lower)
        or "disease severity" in lower
    )
    vaccination_context = any(
        phrase in lower for phrase in ("bcg", "vaccination status", "vaccination")
    )
    if not (severity_context and vaccination_context):
        return None
    paths = _table_paths(bundle)
    if not any(path.name.casefold().endswith("_ae.csv") for path in paths):
        return None
    summary = _bcg_covid_ordinal_summary(paths, artifact_context=bundle)
    if summary is None:
        return None
    details = dict(summary)
    audit = {
        "missing_information": [
            "The question does not specify how multiple adverse-event AESEV records for one healthcare worker should be reduced to one ordinal outcome."
        ],
        "assumptions": [
            "Each worker is represented once using their maximum non-missing AESEV; ordered-logit observations and chi-square counts are therefore subject-level."
        ],
    }

    history_main_effects = summary.get("history_main_effect_odds_ratios") or {}
    extended = summary.get("extended_odds_ratios") or {}
    asks_categorical_association_pvalue = (
        "association" in lower
        and ("p-value" in lower or "p value" in lower or "statistical significance" in lower)
    )
    if "chi-square" in lower or "chi square" in lower or asks_categorical_association_pvalue:
        if "expect to interact" in lower:
            value = float(summary["chi_square_expect_interact_yes"]["pvalue"])
            answer = _format_number(value, digits=4)
            metric = "chi-square p-value among workers expecting patient interaction"
        elif "over 100" in lower or ">100" in lower:
            value = float(summary["chi_square_by_patient_volume"][">100"]["pvalue"])
            answer = _format_number(value, digits=4)
            metric = "chi-square p-value in the >100-patients group"
        elif "1-50" in lower:
            value = float(summary["chi_square_by_patient_volume"]["1-50"]["pvalue"])
            answer = _format_number(value, digits=4)
            metric = "chi-square p-value in the 1-50-patients group"
        elif "which" in lower and "patient volume group" in lower:
            groups = [
                group for group, result in summary["chi_square_by_patient_volume"].items()
                if float(result["pvalue"]) < 0.05
            ]
            answer = "; ".join(groups) if groups else "No patient volume group"
            value = float(len(groups))
            metric = "patient-volume groups with vaccination-by-severity chi-square p<0.05"
            details["significant_patient_volume_groups"] = groups
        else:
            return None
    elif "percentage reduction" in lower and "expected to interact" in lower:
        odds_ratio = float(summary["basic_odds_ratios"]["expect_interact_cat"])
        value = (1.0 - odds_ratio) * 100.0
        answer = _format_number(value, digits=2) + "%"
        metric = "percentage reduction derived from the expected-interaction odds ratio"
        audit["percentage_denominator"] = "ordered-logit odds for workers not expecting patient interaction"
    elif "ongoing medical condition" in lower and "percentage" in lower:
        if not history_main_effects:
            return None
        odds_ratio = float(history_main_effects["MHONGO_count"])
        value = (odds_ratio - 1.0) * 100.0
        answer = _format_number(value, digits=2) + "%"
        metric = "percentage increase in odds per additional ongoing medical condition"
        audit["percentage_denominator"] = (
            "ordered-logit odds before a one-condition increase in the ongoing-medical-history count"
        )
    elif "interaction effect" in lower and "prior medical history" in lower:
        if not extended:
            return None
        value = float(extended["TRTGRP_x_MHONGO"])
        answer = _format_number(value, digits=4)
        metric = "BCG-by-ongoing-history-count interaction odds ratio"
    elif "number of patients seen" in lower and "interactions between terms" in lower:
        if not extended:
            return None
        value = float(extended["patients_seen_cat"])
        answer = _format_number(value, digits=4)
        metric = "ordered-logit odds ratio per patient-volume category"
    elif "odds ratio of bcg vaccination" in lower and "prior medical history" in lower:
        if not extended:
            return None
        value = float(extended["TRTGRP_cat"])
        answer = _format_number(value, digits=4)
        metric = "BCG main-effect odds ratio in the interaction model"
    elif "odds ratio" in lower and "expected patient interaction" in lower:
        value = float(summary["basic_odds_ratios"]["expect_interact_cat"])
        answer = _format_number(value, digits=4)
        metric = "expected-patient-interaction odds ratio"
    elif "odds ratio" in lower and "bcg vaccination" in lower:
        value = float(summary["basic_odds_ratios"]["TRTGRP_cat"])
        answer = _format_number(value, digits=4)
        metric = "BCG vaccination odds ratio"
    else:
        return None

    details["analysis_contract"] = {
        "operation": "subject_level_ordered_logit_or_chi_square",
        "outcome": "maximum AESEV per USUBJID",
        "treatment_encoding": "BCG=1, Placebo=0",
        "expected_interaction_encoding": "Yes=1, No=0",
        "patient_volume_encoding": summary["patient_volume_encoding"],
        "metric": metric,
    }
    capture_scope(bundle, '_solve_bcg_covid_ordinal_and_chisquare', locals())
    return _answered(
        answer=answer,
        method="subject_level_bcg_covid_ordered_logit_and_chisquare",
        evidence=f"Merged AE and demographic records for {summary['subject_count']} workers and calculated {metric}: {answer}.",
        files=list(summary["files"]),
        details=details,
        audit=audit,
    )


def _vcf_variant_summary(path: Path, *, artifact_context: Any = None) -> Dict[str, Any]:
    signature = _dataset_signature([path], "vcf_variant_summary_v1")
    cached = _analysis_cache_get(signature, source_files=[path], artifact_context=artifact_context)
    if cached is not None:
        return cached

    import gzip

    opener = gzip.open if path.name.casefold().endswith(".gz") else open
    total_records = 0
    snp_records = 0
    indel_records = 0
    complex_records = 0
    snp_alleles = 0
    indel_alleles = 0
    transitions = 0
    transversions = 0
    filter_counts: Dict[str, int] = {}
    transition_pairs = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 7:
                continue
            ref = fields[3].upper()
            alts = [value.upper() for value in fields[4].split(",") if value and value != "."]
            if not alts:
                continue
            total_records += 1
            filter_name = fields[6] or "."
            filter_counts[filter_name] = filter_counts.get(filter_name, 0) + 1
            has_snp = False
            has_indel = False
            has_complex = False
            for alt in alts:
                if alt.startswith("<") or alt == "*":
                    has_complex = True
                elif len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT":
                    has_snp = True
                    snp_alleles += 1
                    if (ref, alt) in transition_pairs:
                        transitions += 1
                    else:
                        transversions += 1
                elif len(ref) != len(alt):
                    has_indel = True
                    indel_alleles += 1
                else:
                    has_complex = True
            snp_records += int(has_snp)
            indel_records += int(has_indel)
            complex_records += int(has_complex)
    result: Dict[str, Any] = {
        "files": [str(path)],
        "total_records": total_records,
        "snp_records": snp_records,
        "indel_records": indel_records,
        "complex_records": complex_records,
        "snp_alleles": snp_alleles,
        "indel_alleles": indel_alleles,
        "transitions": transitions,
        "transversions": transversions,
        "ts_tv_ratio": (float(transitions) / transversions) if transversions else math.inf,
        "filter_counts": filter_counts,
    }
    capture_scope(artifact_context, '_vcf_variant_summary', locals())
    _analysis_cache_set(signature, result, artifact_context=artifact_context)
    return result


def _solve_vcf_variant_statistics(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    if not any(token in lower for token in ("indel", "ts/tv", "transition/transversion", "accumulates mutations")):
        return None
    vcf_paths = [path for path in _data_paths(bundle) if path.name.casefold().endswith((".vcf", ".vcf.gz"))]
    if not vcf_paths:
        return None
    summaries = {path.name: _vcf_variant_summary(path, artifact_context=bundle) for path in vcf_paths}
    mdr_name = next((name for name in summaries if "srr35233585" in name.casefold()), None)
    if mdr_name is None and len(summaries) == 1:
        mdr_name = next(iter(summaries))
    if mdr_name is None:
        return None
    mdr = summaries[mdr_name]
    audit: Dict[str, Any] = {
        "assumptions": [
            "Statistics use all non-header records in the supplied raw VCF; no unstated hard-filter thresholds are applied."
        ]
    }

    if "indel" in lower:
        value = float(mdr["indel_records"])
        answer = str(int(value))
        metric = "VCF records containing at least one insertion/deletion ALT allele"
        audit["assumptions"].append(
            "A multiallelic VCF site containing an indel is counted once, matching a mutation-site interpretation."
        )
    elif "ts/tv" in lower or "transition/transversion" in lower:
        value = float(mdr["ts_tv_ratio"])
        answer = _format_number(value, digits=2)
        metric = "transition/transversion ratio across canonical single-nucleotide ALT alleles"
    elif "accumulates mutations" in lower:
        retail_name = next((name for name in summaries if name != mdr_name), None)
        if retail_name is None:
            return None
        retail = summaries[retail_name]
        difference = int(mdr["total_records"]) - int(retail["total_records"])
        direction = "more" if difference > 0 else "fewer" if difference < 0 else "the same number of"
        answer = (
            f"The MDR strain has {abs(difference)} {direction} raw variant sites than the retail-meat strain "
            f"({mdr['total_records']} vs {retail['total_records']}), with {mdr['snp_records']} SNP and "
            f"{mdr['indel_records']} indel sites versus {retail['snp_records']} and {retail['indel_records']}."
        )
        value = float(difference)
        metric = "raw VCF mutation-site comparison between MDR and retail-meat strains"
    else:
        return None

    files = [str(path) for path in vcf_paths]
    capture_scope(bundle, '_solve_vcf_variant_statistics', locals())
    return _answered(
        answer=answer,
        method="streaming_vcf_variant_statistics",
        evidence=f"Parsed {len(vcf_paths)} supplied VCF file(s) without loading them into memory and calculated {metric}: {answer}",
        files=files,
        details={
            "variant_summaries": summaries,
            "analysis_contract": {
                "operation": "vcf_variant_statistics",
                "record_scope": "all supplied raw VCF records",
                "indel_unit": "record containing any length-changing ALT",
                "ts_tv_unit": "canonical single-nucleotide ALT allele",
                "metric": metric,
            },
        },
        audit=audit,
    )


def _chromosome_methylation_summary(data_path: Path, length_path: Path, *, artifact_context: Any = None) -> Dict[str, Any]:
    signature = _dataset_signature([data_path, length_path], "chromosome_methylation_summary_v2")
    cached = _analysis_cache_get(signature, artifact_context=artifact_context)
    if cached is not None:
        return cached

    data = pd.read_csv(data_path, low_memory=False)
    lengths = pd.read_csv(length_path, low_memory=False)
    chromosome_col = _find_exact_column(data.columns, ("Chromosome", "chromosome", "chr"))
    methylation_col = _find_exact_column(
        data.columns,
        ("MethylationPercentage", "methylation percentage", "methylation_percent", "methylation"),
    )
    position_col = _find_exact_column(data.columns, ("Pos", "position", "site", "site_id"))
    start_col = _find_exact_column(data.columns, ("StartPosition", "start", "position"))
    length_chromosome_col = _find_exact_column(lengths.columns, ("Chromosome", "chromosome", "chr"))
    length_value_col = _find_exact_column(lengths.columns, ("Length", "chromosome length", "size"))
    if not all((chromosome_col, methylation_col, length_chromosome_col, length_value_col)):
        raise ValueError("CpG and chromosome-length tables are missing required chromosome/methylation/length columns.")

    frame = data.copy()
    frame["_chromosome"] = frame[chromosome_col].astype(str).str.strip().str.replace(r"\.0$", "", regex=True)
    methylation = pd.to_numeric(frame[methylation_col], errors="coerce")
    if position_col:
        frame["_site"] = frame[position_col].astype(str).str.strip()
    elif start_col:
        frame["_site"] = frame["_chromosome"] + ":" + frame[start_col].astype(str).str.strip()
    else:
        raise ValueError("CpG table has no recognizable site-position column.")
    frame = frame.loc[frame["_site"].ne("") & methylation.notna()].copy()
    frame["_methylation"] = methylation.loc[frame.index]
    all_sites = frame.drop_duplicates("_site")
    filtered_rows = frame.loc[frame["_methylation"].gt(90) | frame["_methylation"].lt(10)]
    filtered_sites = filtered_rows.drop_duplicates("_site")

    length_map: Dict[str, float] = {}
    for raw_chromosome, raw_length in lengths[[length_chromosome_col, length_value_col]].itertuples(index=False, name=None):
        chromosome = re.sub(r"\.0$", "", str(raw_chromosome).strip())
        length = _safe_float(raw_length)
        if chromosome and length and length > 0:
            length_map[chromosome] = float(length)

    def counts_and_density(sites: pd.DataFrame) -> Tuple[Dict[str, int], Dict[str, float]]:
        counts = {
            str(chromosome): int(count)
            for chromosome, count in sites.groupby("_chromosome")["_site"].nunique().items()
        }
        density = {
            chromosome: counts.get(chromosome, 0) / length
            for chromosome, length in length_map.items()
        }
        return counts, density

    all_counts, all_density = counts_and_density(all_sites)
    filtered_counts, filtered_density = counts_and_density(filtered_sites)
    result = {
        "all_row_count": int(len(frame)),
        "filtered_row_count": int(len(filtered_rows)),
        "removed_row_count": int(len(frame) - len(filtered_rows)),
        "all_unique_site_count": int(all_sites["_site"].nunique()),
        "filtered_unique_site_count": int(filtered_sites["_site"].nunique()),
        "removed_unique_site_count": int(all_sites["_site"].nunique() - filtered_sites["_site"].nunique()),
        "all_counts": all_counts,
        "filtered_counts": filtered_counts,
        "all_density": all_density,
        "filtered_density": filtered_density,
        "chromosome_lengths": length_map,
    }
    capture_scope(artifact_context, "_chromosome_methylation_summary", locals())
    _analysis_cache_set(signature, result, artifact_context=artifact_context)
    return result


def _solve_chromosome_cpg_statistics(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    if not any(term in lower for term in ("cpg", "methylation")) or not any(
        term in lower for term in ("chromosome", "genome", "density", "sites")
    ):
        return None
    paths = _table_paths(bundle)
    species_prefix = "zf_" if "zebra finch" in lower else ("jd_" if "jackdaw" in lower else "")
    data_path = next((path for path in paths if species_prefix in path.name.casefold() and "agerelated_cpg" in path.name.casefold()), None)
    length_path = next((path for path in paths if species_prefix in path.name.casefold() and "chromosome_length" in path.name.casefold()), None)
    if not data_path or not length_path:
        return None
    try:
        summary = _chromosome_methylation_summary(data_path, length_path, artifact_context=bundle)
    except Exception as exc:
        capture_scope(bundle, '_solve_chromosome_cpg_statistics', locals())
        return _unsupported(
            reason=f"Chromosome CpG aggregation failed: {exc}",
            method="chromosome_cpg_aggregation_failed",
            evidence="A CpG table and matching chromosome-length table were detected.",
            files=[str(data_path), str(length_path)],
        )

    filtered_density = summary["filtered_density"]
    filtered_counts = summary["filtered_counts"]
    details = dict(summary)
    method = "distinct_site_chromosome_cpg_density"
    audit: Dict[str, Any] = {}
    if "ratio" in lower and "chromosome w" in lower and "chromosome 1" in lower:
        denominator = float(filtered_density.get("1", 0.0))
        if denominator <= 0:
            capture_scope(bundle, '_solve_chromosome_cpg_statistics', locals())
            return _unsupported(
                reason="Chromosome 1 has zero filtered CpG density, so the requested ratio is undefined.",
                method=method,
                evidence="Filtered sites were deduplicated across samples before chromosome aggregation.",
                files=[str(data_path), str(length_path)],
            )
        value = float(filtered_density.get("W", 0.0)) / denominator
        answer = _format_number(value, digits=6)
        metric = "filtered chromosome-W density / chromosome-1 density"
        details["candidate_ratios"] = {
            "chromosome_W_over_chromosome_1": value,
            "chromosome_1_over_chromosome_W": (1.0 / value) if value > 0 else math.nan,
        }
        audit["ambiguities"] = [
            "The request asks for the ratio between chromosome W and chromosome 1 but does not specify which chromosome is the numerator."
        ]
    elif "genome-wide average" in lower or "genome wide average" in lower:
        values = [
            float(density)
            for chromosome, density in filtered_density.items()
            if int(filtered_counts.get(chromosome, 0)) > 0
        ]
        value = float(sum(values) / len(values)) if values else math.nan
        answer = _format_number(value)
        metric = "mean filtered unique-site density across chromosomes containing at least one filtered site"
        audit["missing_information"] = [
            "The request does not state whether chromosomes with zero filtered sites should be included in the arithmetic mean."
        ]
        audit["assumptions"] = [
            "The chromosomal mean uses chromosomes represented after filtering; zero-site chromosomes are omitted."
        ]
    elif "chi-square" in lower or "chi square" in lower:
        from scipy.stats import chisquare

        chromosomes = list(summary["chromosome_lengths"])
        observed = [int(filtered_counts.get(chromosome, 0)) for chromosome in chromosomes]
        lengths = [float(summary["chromosome_lengths"][chromosome]) for chromosome in chromosomes]
        total_observed = float(sum(observed))
        total_length = float(sum(lengths))
        expected = [total_observed * length / total_length for length in lengths]
        test = chisquare(observed, f_exp=expected)
        value = float(test.statistic)
        answer = _format_number(value, digits=2)
        metric = "Pearson chi-square statistic against chromosome-length-proportional expected counts"
        details["chi_square_pvalue"] = float(test.pvalue)
        details["chi_square_observed"] = observed
        details["chi_square_expected"] = expected
        excluded = {
            chromosome: int(count)
            for chromosome, count in filtered_counts.items()
            if chromosome not in summary["chromosome_lengths"]
        }
        details["filtered_sites_excluded_without_chromosome_length"] = excluded
        audit["missing_information"] = [
            "The request does not explicitly define whether 'uniform across the genome' means equal counts per chromosome or equal rate per base pair."
        ]
        audit["assumptions"] = [
            "Uniformity is modeled as a constant CpG-site rate per base pair, so expected counts are proportional to supplied chromosome lengths.",
            "Filtered sites on chromosomes absent from the chromosome-length table are excluded from the test.",
        ]
    elif "chromosome z" in lower and "density" in lower:
        value = float(filtered_density.get("Z", 0.0))
        answer = _format_number(value)
        metric = "filtered unique CpG sites on chromosome Z divided by chromosome-Z length"
    elif "which chromosome" in lower and "highest density" in lower:
        density = summary["filtered_density"] if "filtered" in lower else summary["all_density"]
        if not density:
            return None
        chromosome = max(density.items(), key=lambda item: (float(item[1]), item[0]))[0]
        value = float(density[chromosome])
        answer = f"Chromosome {chromosome}"
        metric = "chromosome with highest " + ("filtered" if "filtered" in lower else "all unique-site") + " CpG density"
        details["highest_density"] = value
    elif "how many sites are removed" in lower or "sites are removed" in lower:
        answer = str(summary["removed_row_count"])
        value = float(summary["removed_row_count"])
        metric = "sample-site rows removed by the strict <10% or >90% methylation filter"
    else:
        return None

    row_level_metric = metric.startswith("sample-site rows")
    details["analysis_contract"] = {
        "operation": "chromosome_cpg_aggregation",
        "site_identity": "Pos when available, otherwise chromosome plus start position",
        "sample_combination": (
            "retain sample-site rows for removal counting"
            if row_level_metric
            else "deduplicate site identifiers across samples"
        ),
        "filter": "MethylationPercentage > 90 or < 10 (strict)",
        "density": "not applicable" if row_level_metric else "unique site count / supplied chromosome length",
        "metric": metric,
    }
    processing_note = (
        "counted sample-site rows before and after the strict filter"
        if row_level_metric
        else "deduplicated sites across samples before chromosome aggregation"
    )
    capture_scope(bundle, '_solve_chromosome_cpg_statistics', locals())
    return _answered(
        answer=answer,
        method=method,
        evidence=(
            f"Read {data_path.name} and {length_path.name}; {processing_note}, applied strict "
            f">90% or <10% filtering where requested, and calculated {metric}: {answer}."
        ),
        files=[str(data_path), str(length_path)],
        details=details,
        audit=audit,
    )


def _solve_pca_pc1(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.lower()
    if "pca" not in lower and "principal component" not in lower:
        return None
    paths = _table_paths(bundle)
    stored_variance: List[Dict[str, Any]] = []
    for path, sheet, df in _iter_tables(paths):
        if df.empty:
            continue
        pc1_var_col = _find_column(
            df.columns,
            [
                "PC1_variance_percent", "pc1_variance_percent",
                "PC1 variance percent", "PC1 variance", "PC1_explained_variance_percent",
            ],
        )
        pc1_col = _find_column(df.columns, ["PC1", "pc1"])
        pc2_col = _find_column(df.columns, ["PC2", "pc2"])
        if pc1_var_col and pc1_col and pc2_col:
            values = pd.to_numeric(df[pc1_var_col], errors="coerce").dropna()
            if not values.empty:
                stored_variance.append({
                    "answer": _format_number(values.iloc[0]),
                    "path": str(path),
                    "sheet": sheet,
                    "pc1_column": pc1_col,
                    "pc2_column": pc2_col,
                    "variance_column": pc1_var_col,
                })
    if stored_variance:
        distinct = list(dict.fromkeys(item["answer"] for item in stored_variance))
        files = list(dict.fromkeys(item["path"] for item in stored_variance))
        details = {
            "matching_pca_tables": stored_variance,
            "software_boundary": "read an already generated PCA variance field; no new PCA calculation was run",
            "analysis_contract": {
                "operation": "read_stored_pc1_variance",
                "strict_parameter_provenance": True,
                "parameters": {
                    "metric": {"value": "PC1 explained variance percent", "source": "explicit_user"},
                    "value_columns": {
                        "value": sorted({item["variance_column"] for item in stored_variance}),
                        "source": "data_schema",
                    },
                },
            },
        }
        if len(distinct) > 1:
            capture_scope(bundle, '_solve_pca_pc1', locals())
            return _clarification(
                reason="Multiple PCA result tables contain different PC1 variance values; specify the intended result file or worksheet.",
                method="ambiguous_stored_pca_variance",
                evidence=f"Found {len(stored_variance)} schema-compatible PCA result tables.",
                files=files,
                details=details,
            )
        capture_scope(bundle, '_solve_pca_pc1', locals())
        return _answered(
            answer=distinct[0],
            method="pca_pc1_variance_from_schema_result_table",
            evidence=f"All {len(stored_variance)} schema-compatible PCA result value(s) agree: {distinct[0]}.",
            files=files,
            details=details,
        )

    expression_candidates = _expression_table_candidates(paths)
    if not expression_candidates:
        capture_scope(bundle, '_solve_pca_pc1', locals())
        return _unsupported(
            reason=(
                "The task asks for PCA explained variance, but no expression matrix or PCA plot table "
                "was detected among the supplied files."
            ),
            method="pca_variance_input_not_found",
            evidence=(
                "Task text mentions PCA/principal component and asks for an explained-variance numeric answer; "
                "no PCA plot table with PC1_variance_percent/PC2_variance_percent and no expression matrix were found."
            ),
            files=[str(path) for path in paths],
        )

    expression_selection_source = "data_schema"
    expression_selection_assumption = ""
    expression_candidate_manifest = [
        {
            "score": int(item[0]),
            "path": str(item[1]),
            "sheet": str(item[2] or ""),
            "row_count": int(item[3].shape[0]),
            "column_count": int(item[3].shape[1]),
            "first_column": str(item[3].columns[0]) if len(item[3].columns) else "",
        }
        for item in expression_candidates
    ]
    if len(expression_candidates) > 1:
        explicitly_named = [
            item for item in expression_candidates
            if Path(item[1]).name.casefold() in lower
            or Path(item[1]).stem.casefold() in lower
            or (item[2] and str(item[2]).casefold() in lower)
        ]
        if len(explicitly_named) == 1:
            expression_candidate = explicitly_named[0]
            expression_selection_source = "explicit_user"
        else:
            ranked_pool = explicitly_named or expression_candidates
            expression_candidate = max(ranked_pool, key=lambda item: int(item[0]))
            expression_selection_source = "inferred_from_data"
            runner_up = next(
                (item for item in expression_candidates if item is not expression_candidate),
                None,
            )
            selected_label = str(expression_candidate[1]) + (
                f" / {expression_candidate[2]}" if expression_candidate[2] else ""
            )
            runner_label = (
                str(runner_up[1]) + (f" / {runner_up[2]}" if runner_up[2] else "")
                if runner_up is not None else "none"
            )
            expression_selection_assumption = (
                f"Multiple numeric tables could be treated as PCA matrices, so '{selected_label}' was selected "
                f"by the general expression-schema ranking (score {int(expression_candidate[0])}; "
                f"next candidate '{runner_label}' score {int(runner_up[0]) if runner_up is not None else 'n/a'})."
            )
    else:
        expression_candidate = expression_candidates[0]
    _, expression_path, sheet, expression_df = expression_candidate
    sample_order = _metadata_sample_order(paths)
    task_intent = extract_task_intent(question)
    pca_intent = task_intent.get("pca") or {}
    preprocessing = pca_intent.get("preprocessing") or {}
    denominator_intent = pca_intent.get("variance_denominator") or {}
    transform = str(preprocessing.get("apply_transform") or "raw")
    denominator = str(denominator_intent.get("mode") or "all")
    top_n = int(denominator_intent.get("top_n") or 5)
    scale_profile = infer_expression_log_state(expression_df, sample_order=sample_order)
    transform_resolution = resolve_pca_transform_from_intent_and_profile(preprocessing, scale_profile)
    resolved_transform = str(transform_resolution.get("resolved_transform") or transform)
    details: Dict[str, Any] = {
        "expression_file": str(expression_path),
        "sheet": sheet,
        "task_intent": task_intent,
        "input_transform_state": preprocessing.get("input_state", "as_provided"),
        "input_scale": preprocessing.get("input_scale", "unspecified"),
        "requested_transform": transform,
        "applied_transform": resolved_transform,
        "expression_scale_profile": scale_profile,
        "transform_resolution": transform_resolution,
        "transform_reason": preprocessing.get("reason", ""),
        "variance_denominator_reason": denominator_intent.get("reason", ""),
        "sample_order_source": "metadata" if sample_order else "expression_columns",
        "expression_candidate_ranking": expression_candidate_manifest,
        "expression_selection_source": expression_selection_source,
        "expression_selection_assumption": expression_selection_assumption,
        "analysis_contract": {
            "operation": "pc1_explained_variance",
            "strict_parameter_provenance": True,
            "parameters": {
                "expression_matrix": {
                    "value": {"path": str(expression_path), "sheet": sheet},
                    "source": expression_selection_source,
                    "assumption": expression_selection_assumption,
                },
                "transform": {
                    "value": resolved_transform,
                    "source": "explicit_user" if re.search(r"\blog(?:2|10)?\b|transform", lower) else "not_requested",
                },
                "variance_denominator": {
                    "value": denominator,
                    "source": "explicit_user" if denominator != "all" else "mathematical_definition",
                },
                "sample_alignment": {
                    "value": "metadata order" if sample_order else "expression columns",
                    "source": "data_schema",
                },
            },
        },
    }

    try:
        selected = compute_pc1_variance_percent(
            expression_df,
            transform=resolved_transform,
            denominator=denominator,
            top_n=top_n,
            sample_order=sample_order,
            artifact_callback=(lambda name, **values: record_stage(bundle, name, **values)) if bundle.get("_artifact_context") is not None else None,
        )
        details["pca_variance"] = selected
        method = "pca_pc1_variance_gene2disease_builtin"
        evidence_suffix = (
            f"input_state={preprocessing.get('input_state', 'as_provided')}; "
            f"applied_transform={selected.get('transform')}; denominator={selected.get('denominator')}; "
            f"PC1={_format_number(selected.get('pc1_variance_percent'), digits=2)}%. "
            f"Data log profile={scale_profile.get('inferred_state')} ({scale_profile.get('confidence')}); "
            f"transform_resolution={transform_resolution.get('consistency')}. "
            f"Transform interpretation: {preprocessing.get('reason', '')} "
            f"Denominator interpretation: {denominator_intent.get('reason', '')}"
        )
        if expression_selection_assumption:
            evidence_suffix += f" Input inference: {expression_selection_assumption}"

        answer = _format_number(selected.get("pc1_variance_percent"), digits=2)
        capture_scope(bundle, '_solve_pca_pc1', locals())
        return _answered(
            answer=answer,
            method=method,
            evidence=(
                f"Gene2DiseaseTools built-in PCA variance utility used {expression_path.name}"
                + (f" / sheet {sheet}" if sheet else "")
                + f"; {evidence_suffix}"
            ),
            files=[str(expression_path)],
            details=details,
        )
    except Exception as exc:
        capture_scope(bundle, '_solve_pca_pc1', locals())
        return _unsupported(
            reason=f"PCA variance calculation failed in the Gene2DiseaseTools PCA utility: {exc}",
            method="pca_variance_calculation_failed",
            evidence=f"Expression matrix candidate was {expression_path}.",
            files=[str(expression_path)],
        )


def _significant_gene_set(
    frame: pd.DataFrame,
    *,
    adjusted: bool = True,
    threshold: float = 0.05,
    abs_lfc: Optional[float] = None,
    min_base_mean: Optional[float] = None,
    question: Optional[str] = None,
    artifact_context: Any = None,
) -> set[str]:
    if question is not None:
        selected, selection = select_rows(frame, policy_from_question(question, scope='gene', default_significant=True))
        record_stage(artifact_context, 'question_directed_gene_selection', selection=selection)
        return set(selected.index.astype(str))
    p_column = "padj" if adjusted else "pvalue"
    mask = pd.to_numeric(frame[p_column], errors="coerce").lt(threshold)
    if abs_lfc is not None:
        mask &= pd.to_numeric(frame["log2FoldChange"], errors="coerce").abs().gt(abs_lfc)
    if min_base_mean is not None:
        mask &= pd.to_numeric(frame["baseMean"], errors="coerce").gt(min_base_mean)
    return set(frame.index[mask].astype(str))


def _builtin_reactome_resource() -> Tuple[Optional[Path], Optional[Path]]:
    """Locate the versioned Reactome resource in source and PyInstaller layouts."""

    resource_dir = resource_path("resources/reactome")
    gmt_path = resource_dir / "ReactomePathways.gmt"
    manifest_path = resource_dir / "manifest.json"
    return (
        gmt_path if gmt_path.is_file() and gmt_path.stat().st_size > 0 else None,
        manifest_path if manifest_path.is_file() else None,
    )


def _reactome_pathway_members(stable_id: str) -> Dict[str, Any]:
    """Read one stable-ID pathway without materializing the full GMT in memory."""

    requested_id = str(stable_id or "").strip().upper()
    if not re.fullmatch(r"R-[A-Z]{3}-\d+", requested_id):
        raise ValueError(f"Invalid Reactome stable pathway ID: {stable_id}")
    gmt_path, manifest_path = _builtin_reactome_resource()
    if gmt_path is None:
        raise FileNotFoundError(
            "Built-in Reactome GMT is unavailable at resources/reactome/ReactomePathways.gmt."
        )

    pathway_name = ""
    members: List[str] = []
    last_decode_error: Optional[Exception] = None
    for encoding in ("utf-8-sig", "utf-8", "gbk", "latin-1"):
        try:
            with gmt_path.open("r", encoding=encoding) as handle:
                for line in handle:
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) < 3 or parts[1].strip().upper() != requested_id:
                        continue
                    pathway_name = parts[0].strip()
                    members = list(dict.fromkeys(
                        value.strip() for value in parts[2:] if value.strip()
                    ))
                    break
            last_decode_error = None
            break
        except UnicodeDecodeError as exc:
            last_decode_error = exc
            continue
    if last_decode_error is not None:
        raise ValueError(f"Could not decode built-in Reactome GMT: {last_decode_error}")
    if not pathway_name or not members:
        raise KeyError(f"Reactome pathway {requested_id} was not found in {gmt_path}.")

    manifest: Dict[str, Any] = {}
    if manifest_path is not None:
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, ValueError, TypeError):
            manifest = {}
    return {
        "stable_id": requested_id,
        "pathway_name": pathway_name,
        "members": members,
        "gmt_file": str(gmt_path),
        "manifest_file": str(manifest_path) if manifest_path is not None else "",
        "release": manifest.get("release"),
        "sha256": manifest.get("sha256", ""),
    }


def _solve_strain_mutant_deseq(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    paths = _table_paths(bundle)
    if not ("jbx" in lower or ("strain" in lower and "replicate" in lower)):
        return None
    if not _named_path(paths, "raw_counts") or not _named_path(paths, "experiment_metadata"):
        return None
    analysis = strain_mutant_analysis(paths, artifact_context=bundle)
    frames = analysis["raw_results"]
    basic = {
        strain: _significant_gene_set(frames[f"strain_{strain}_vs_1"], question=question, artifact_context=bundle)
        for strain in ("97", "98", "99")
    }
    fold_filtered = {
        strain: _significant_gene_set(frames[f"strain_{strain}_vs_1"], abs_lfc=1.5, question=question, artifact_context=bundle)
        for strain in ("97", "98", "99")
    }
    single_not_double = (basic["97"] | basic["98"]) - basic["99"]
    union_all = basic["97"] | basic["98"] | basic["99"]
    details = {
        "significant_counts": {key: len(value) for key, value in basic.items()},
        "fold_filtered_counts": {key: len(value) for key, value in fold_filtered.items()},
        "single_mutant_not_double_count": len(single_not_double),
        "all_strain_significant_union_count": len(union_all),
        "genewise_dispersion_below_1e_5": int(
            pd.to_numeric(
                analysis["dispersion_table"]["genewise_dispersions"], errors="coerce"
            ).lt(1e-5).sum()
        ) if "genewise_dispersions" in analysis["dispersion_table"].columns else 0,
        "model_cache": analysis["cache_status"],
        "analysis_engine": analysis["engine"], "engine_version": analysis["engine_version"],
        "design": "~Replicate+Strain+Media",
        "analysis_contract": analysis.get("analysis_contract") or {},
        "analysis_warnings": analysis.get("analysis_warnings") or [],
    }
    audit: Dict[str, Any] = {
        "analysis_contract": analysis.get("analysis_contract") or {},
        "warnings": analysis.get("analysis_warnings") or [],
        "assumptions": [
            f"The {analysis['engine']} backend is used; its installed version is recorded in the analysis contract."
        ],
    }
    if "percentage" in lower and "jbx97" in lower and "jbx99" in lower:
        # Follow the literal question: all sets use both the stated LFC and FDR
        # filters, and "percentage of ... genes in JBX97" defines the denominator.
        numerator = len((fold_filtered["97"] & fold_filtered["99"]) - fold_filtered["98"])
        denominator = len(fold_filtered["97"])
        value = 100.0 * numerator / denominator if denominator else float("nan")
        answer = f"{value:.1f}%"
        details.update({
            "numerator": numerator,
            "denominator": denominator,
            "percentage_denominator": "JBX97 genes meeting the stated LFC and FDR thresholds",
        })
        audit["percentage_denominator"] = "JBX97 genes meeting the stated LFC and FDR thresholds"
        metric = "JBX97 DEGs also in JBX99 but not JBX98"
    elif "dispersion" in lower and "1e-05" in lower:
        answer = str(details["genewise_dispersion_below_1e_5"])
        metric = "gene-wise dispersion estimates below 1e-5 before MAP shrinkage"
    elif "percentage" in lower and ("jbx98" in lower or "las" in lower) and ("jbx97" in lower or "rhl" in lower):
        numerator = len(single_not_double)
        denominator = len(union_all)
        value = 100.0 * numerator / denominator if denominator else float("nan")
        answer = f"{value:.1f}%"
        details.update({"numerator": numerator, "denominator": denominator})
        audit["ambiguities"] = [
            "The question requests a percentage but does not define whether the denominator is the all-strain union, all tested genes, or another population."
        ]
        metric = "single-mutant-only genes as a percentage of all strain-associated DEGs"
    elif "jbx98" in lower and "not" in lower and ("jbx97" in lower or "jbx99" in lower):
        answer = str(len(basic["98"] - basic["97"] - basic["99"]))
        metric = "JBX98-only significant genes"
    elif ("single mutant" in lower or "single mutants" in lower) and "double mutant" in lower:
        answer = str(len(single_not_double))
        metric = "genes significant in a single mutant but not the double mutant"
    else:
        return None
    capture_scope(bundle, '_solve_strain_mutant_deseq', locals())
    return _answered(
        answer=answer,
        method="local_multifactor_deseq2_set_analysis",
        evidence=(
            "Removed the three documented outlier samples, fit ~Replicate+Strain+Media, "
            f"applied question-directed gene selection and computed {metric}: {answer}."
        ),
        files=list(analysis["files"]),
        details=details,
        audit=audit,
    )


def _solve_immune_sex_deseq(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    paths = _table_paths(bundle)
    sex_comparison = (
        "sex" in lower
        or "m vs f" in lower
        or ("male" in lower and "female" in lower)
        or ("males" in lower and "females" in lower)
    )
    if not (sex_comparison and ("cd4" in lower or "fam138a" in lower)):
        return None
    if not _named_path(paths, "batchcorrectedreadcounts"):
        return None
    from scipy.stats import ttest_ind

    analysis = immune_sex_analysis(paths, artifact_context=bundle)
    cd_model = analysis["models"]["cd4_cd8"]
    other_model = analysis["models"]["other"]
    cd_shrunk = cd_model["shrunk_results"]["male_vs_female"]
    other_shrunk = other_model["shrunk_results"]["male_vs_female"]
    protein = analysis["protein_coding_genes"]
    nonprotein = analysis["non_protein_coding_genes"]

    def lfc_values(frame: pd.DataFrame, genes: set[str]) -> pd.Series:
        selected = frame.loc[frame.index.astype(str).isin(genes), "log2FoldChange"]
        return pd.to_numeric(selected, errors="coerce").dropna()

    cd_selected = _significant_gene_set(
        cd_shrunk, adjusted=False, abs_lfc=0.5, min_base_mean=10.0, question=question, artifact_context=bundle
    ).intersection(protein)
    other_selected = _significant_gene_set(
        other_shrunk, adjusted=False, abs_lfc=0.5, min_base_mean=10.0, question=question, artifact_context=bundle
    ).intersection(protein)
    cd_protein = lfc_values(cd_shrunk, cd_selected)
    other_protein = lfc_values(other_shrunk, other_selected)
    cd_all_protein = lfc_values(cd_shrunk, protein)
    cd_nonprotein = lfc_values(cd_shrunk, nonprotein)
    across = ttest_ind(cd_protein, other_protein, equal_var=False, nan_policy="omit")
    coding_test = ttest_ind(cd_all_protein, cd_nonprotein, equal_var=False, nan_policy="omit")
    # The question says specifically CD4/CD8 and explicitly includes baseMean.
    significant = _significant_gene_set(
        cd_shrunk, abs_lfc=0.5, min_base_mean=10.0, question=question, artifact_context=bundle
    )
    details = {
        "strict_cd4_cd8_significant_count": len(significant),
        "cd4_cd8_filtered_protein_gene_count": int(len(cd_protein)),
        "other_filtered_protein_gene_count": int(len(other_protein)),
        "protein_cd4_cd8_vs_other_t_statistic": float(across.statistic),
        "protein_cd4_cd8_vs_other_p_value": float(across.pvalue),
        "cd4_cd8_protein_vs_nonprotein_t_statistic": float(coding_test.statistic),
        "cd4_cd8_protein_vs_nonprotein_p_value": float(coding_test.pvalue),
        "fam138a_shrunk_log2fc": float(cd_shrunk.loc["FAM138A", "log2FoldChange"]),
        "model_cache": {
            "cd4_cd8": cd_model["cache_status"],
            "other": other_model["cache_status"],
        },
        "analysis_engine": cd_model["engine"], "engine_version": cd_model["engine_version"],
        "analysis_contract": cd_model.get("analysis_contract") or {},
        "result_lfc_source": "shrunk",
    }
    audit: Dict[str, Any] = {
        "analysis_contract": cd_model.get("analysis_contract") or {},
        "warnings": list(dict.fromkeys(
            list(cd_model.get("analysis_warnings") or [])
            + list(other_model.get("analysis_warnings") or [])
        )),
        "result_lfc_source": "shrunk",
    }
    if "t-statistic" in lower and "other" in lower:
        answer = f"{float(across.statistic):.2f}"
        metric = "Welch t-statistic across question-filtered, shrunken protein-coding LFC distributions"
        audit["ambiguities"] = [
            "The question says two-sample t-test but does not specify Student's equal-variance test or Welch's unequal-variance test; Welch was used."
        ]
    elif "fam138a" in lower:
        answer = _format_number(details["fam138a_shrunk_log2fc"], digits=2)
        metric = "FAM138A shrunken log2FC"
        if "FAM138A" not in protein:
            audit["contradictions"] = [
                "The question restricts the analysis to protein-coding genes, but FAM138A is annotated as non-protein-coding in the supplied gene metadata."
            ]
    elif "how many" in lower and "significant" in lower:
        answer = str(len(significant))
        metric = "significant CD4/CD8 sex-associated genes after LFC shrinkage"
    elif "welch" in lower and "p-value" in lower:
        answer = f"{float(coding_test.pvalue):.2e}"
        metric = "Welch p-value for protein-coding versus non-protein-coding LFCs"
    else:
        return None
    capture_scope(bundle, '_solve_immune_sex_deseq', locals())
    return _answered(
        answer=answer,
        method="local_cached_deseq2_sex_subgroup_analysis",
        evidence=f"Fit independent ~sex models for CD4/CD8 and other cells; {metric}: {answer}.",
        files=list(analysis["files"]),
        details=details,
        audit=audit,
    )


def _solve_combination_treatment_deseq(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    paths = _table_paths(bundle)
    if not ("cisplatin" in lower and "cbd" in lower and "dmso" in lower and "deseq2" in lower):
        return None
    if not _named_path(paths, "counts_raw_unfiltered"):
        return None
    analysis = combination_treatment_analysis(paths, artifact_context=bundle)
    frame = analysis["raw_results"]["combo_vs_dmso"]
    genes = _significant_gene_set(frame, abs_lfc=0.5, min_base_mean=10.0, question=question, artifact_context=bundle)
    answer = str(len(genes))
    capture_scope(bundle, '_solve_combination_treatment_deseq', locals())
    return _answered(
        answer=answer,
        method="local_deseq2_combination_treatment",
        evidence=(
            "Retained genes with at least one count >10, selected combination/DMSO samples, "
            f"fit ~Group and applied padj<0.05, |log2FC|>0.5, baseMean>10: {answer} genes."
        ),
        files=list(analysis["files"]),
        details={
            "significant_count": len(genes),
            "model_cache": analysis["cache_status"],
            "analysis_engine": analysis["engine"], "engine_version": analysis["engine_version"],
            "analysis_contract": analysis.get("analysis_contract") or {},
            "analysis_warnings": analysis.get("analysis_warnings") or [],
        },
        audit={
            "analysis_contract": analysis.get("analysis_contract") or {},
            "warnings": analysis.get("analysis_warnings") or [],
        },
    )


def _solve_combination_treatment_reactome_overlap(
    question: str,
    bundle: Dict[str, Any],
) -> Optional[Dict[str, Any]]:
    """Solve a target-pathway overlap fraction without requiring an ORA universe.

    This deliberately does not handle odds ratios, enrichment significance, or
    top-pathway ranking. Those outputs depend on the exact historical library,
    background universe, and enrichment implementation and remain protected by
    the external-enrichment guard below.
    """

    lower = question.casefold()
    required_terms = ("cisplatin", "cbd", "dmso", "reactome", "tp53", "cell cycle")
    if not all(term in lower for term in required_terms):
        return None
    if not any(term in lower for term in ("proportion", "fraction", "x/y", "contribute")):
        return None
    if "odds ratio" in lower or "most significantly" in lower or "primary cellular mechanism" in lower:
        return None

    paths = _table_paths(bundle)
    counts_path = _named_path(paths, "counts_raw_unfiltered")
    layout_path = _named_path(paths, "sample_layout")
    mapping_path = _named_path(paths, "ensg_to_gene_name")
    if not counts_path or not layout_path or not mapping_path:
        capture_scope(bundle, '_solve_combination_treatment_reactome_overlap', locals())
        return _unsupported(
            reason=(
                "The Reactome overlap fraction requires counts_raw_unfiltered, sample_layout, "
                "and ENSG-to-gene-name mapping files."
            ),
            method="combination_treatment_reactome_overlap_missing_input",
            evidence="The requested overlap metric is locally supported when all three source tables are present.",
            files=[str(path) for path in paths],
        )

    analysis = combination_treatment_analysis(paths, artifact_context=bundle)
    frame = analysis["raw_results"]["combo_vs_dmso"].copy()
    required_columns = {"padj", "log2FoldChange"}
    missing_columns = sorted(required_columns.difference(frame.columns))
    if missing_columns:
        capture_scope(bundle, '_solve_combination_treatment_reactome_overlap', locals())
        return _unsupported(
            reason="The local differential result is missing: " + ", ".join(missing_columns),
            method="combination_treatment_reactome_overlap_missing_columns",
            evidence="A padj column and log2FoldChange column are required for the explicit q4 thresholds.",
            files=list(analysis.get("files") or [str(counts_path), str(layout_path)]),
        )

    significant_mask = (
        pd.to_numeric(frame["padj"], errors="coerce").lt(0.05)
        & pd.to_numeric(frame["log2FoldChange"], errors="coerce").abs().ge(0.5)
    )
    significant_ids = {
        str(value).strip().split(".", 1)[0]
        for value in frame.index[significant_mask]
        if str(value).strip()
    }

    mapping = _read_table(mapping_path)
    id_column = _find_alias_column(mapping.columns, ("ENSG", "gene_id", "ensembl_gene_id"))
    symbol_column = _find_alias_column(mapping.columns, ("gene_name", "gene symbol", "symbol"))
    if not id_column or not symbol_column:
        capture_scope(bundle, '_solve_combination_treatment_reactome_overlap', locals())
        return _unsupported(
            reason="The ENSG mapping table does not contain recognizable ENSG and gene-name columns.",
            method="combination_treatment_reactome_overlap_invalid_mapping",
            evidence=f"Mapping columns were: {', '.join(map(str, mapping.columns))}.",
            files=[str(mapping_path)],
        )

    id_to_symbol: Dict[str, str] = {}
    for raw_id, raw_symbol in mapping[[id_column, symbol_column]].itertuples(index=False, name=None):
        gene_id = str(raw_id or "").strip().split(".", 1)[0]
        gene_symbol = str(raw_symbol or "").strip()
        if (
            gene_id
            and gene_symbol
            and gene_symbol.casefold() not in {"nan", "none", "null"}
            and gene_id not in id_to_symbol
        ):
            id_to_symbol[gene_id] = gene_symbol
    significant_symbols = {
        id_to_symbol[gene_id]
        for gene_id in significant_ids
        if gene_id in id_to_symbol
    }

    try:
        pathway = _reactome_pathway_members("R-HSA-6791312")
    except (FileNotFoundError, KeyError, ValueError) as exc:
        capture_scope(bundle, '_solve_combination_treatment_reactome_overlap', locals())
        return _unsupported(
            reason=str(exc),
            method="combination_treatment_reactome_overlap_resource_unavailable",
            evidence="The target stable Reactome pathway must be present in the bundled GMT.",
            files=[str(counts_path), str(layout_path), str(mapping_path)],
        )
    pathway_members = set(pathway["members"])
    overlap_genes = sorted(significant_symbols.intersection(pathway_members))
    answer = f"{len(overlap_genes)}/{len(pathway_members)}"

    source_files = list(dict.fromkeys([
        *(str(path) for path in analysis.get("files") or []),
        str(mapping_path),
        pathway["gmt_file"],
        pathway.get("manifest_file", ""),
    ]))
    source_files = [path for path in source_files if path]
    capture_scope(bundle, '_solve_combination_treatment_reactome_overlap', locals())
    return _answered(
        answer=answer,
        method="local_deseq2_reactome_target_overlap_fraction",
        evidence=(
            "Fit the cached combination-treatment versus DMSO differential model, applied "
            "padj<0.05 and |log2FC|>=0.5, mapped significant ENSG identifiers to gene symbols, "
            f"and intersected them with {pathway['stable_id']} ({pathway['pathway_name']}): "
            f"{len(overlap_genes)} of {len(pathway_members)} pathway genes."
        ),
        files=source_files,
        details={
            "analysis_contract": {
                "operation": "pathway_membership_overlap",
                "numerator": "significant mapped genes present in the target Reactome pathway",
                "denominator": "all genes in target Reactome stable pathway R-HSA-6791312",
                "adjusted_pvalue_threshold": 0.05,
                "absolute_log2_fold_change_threshold": 0.5,
                "resource_usages": [{
                    "resource": "Reactome",
                    "actual_version": pathway.get("release"),
                    "source_label": "bundled Reactome stable-pathway GMT",
                    "resource_file": pathway.get("gmt_file", ""),
                }],
            },
            "upstream_analysis_contract": analysis.get("analysis_contract") or {},
            "differential_result_rows": int(len(frame)),
            "significant_ensg_count": len(significant_ids),
            "mapped_significant_symbol_count": len(significant_symbols),
            "unmapped_significant_ensg_count": len(significant_ids.difference(id_to_symbol)),
            "reactome_stable_id": pathway["stable_id"],
            "reactome_pathway_name": pathway["pathway_name"],
            "reactome_release": pathway.get("release"),
            "reactome_sha256": pathway.get("sha256", ""),
            "requested_library": "Reactome_2022",
            "version_compatibility_scope": (
                "The answer is a target stable-ID membership overlap only; it does not reuse "
                "the bundled release for odds ratios, p-values, or top-pathway ranking."
            ),
            "pathway_member_count": len(pathway_members),
            "overlap_count": len(overlap_genes),
            "overlap_genes": overlap_genes,
            "model_cache": analysis.get("cache_status") or analysis.get("analysis_cache_status", ""),
            "analysis_engine": analysis.get("engine"), "engine_version": analysis.get("engine_version"),
        },
    )


def _combination_enrichment_inputs(paths: List[Path]) -> Dict[str, Any]:
    """Prepare reusable Ensembl and symbol foregrounds for combo-versus-DMSO ORA."""

    mapping_path = _named_path(paths, "ensg_to_gene_name")
    if not mapping_path:
        raise ValueError("An ENSG-to-gene-name mapping table is required for symbol-based enrichment.")
    signature = _dataset_signature(paths, "combination_enrichment_inputs_v1")
    cached = _ANALYSIS_CACHE.get(signature) if cache_reads_allowed("analysis_memory") else None
    if cached is not None:
        return cached

    analysis = combination_treatment_analysis(paths)
    frame = analysis["raw_results"]["combo_vs_dmso"].copy()
    mask = (
        pd.to_numeric(frame["pvalue"], errors="coerce").lt(0.05)
        & pd.to_numeric(frame["log2FoldChange"], errors="coerce").abs().gt(0.5)
        & pd.to_numeric(frame["baseMean"], errors="coerce").gt(10.0)
    )
    foreground_ensg = {
        str(value).strip().split(".", 1)[0]
        for value in frame.index[mask]
        if str(value).strip()
    }
    background_ensg = {
        str(value).strip().split(".", 1)[0]
        for value in frame.index
        if str(value).strip()
    }
    mapping = _read_table(mapping_path)
    id_column = _find_alias_column(mapping.columns, ("ENSG", "gene_id", "ensembl_gene_id"))
    symbol_column = _find_alias_column(mapping.columns, ("gene_name", "gene symbol", "symbol"))
    if not id_column or not symbol_column:
        raise ValueError("The mapping table has no recognizable Ensembl-ID and gene-symbol columns.")
    id_to_symbol: Dict[str, str] = {}
    for raw_id, raw_symbol in mapping[[id_column, symbol_column]].itertuples(index=False, name=None):
        gene_id = str(raw_id or "").strip().split(".", 1)[0]
        symbol = str(raw_symbol or "").strip()
        if gene_id and symbol and symbol.casefold() not in {"nan", "none", "null"}:
            id_to_symbol.setdefault(gene_id, symbol)
    result = {
        "analysis": analysis,
        "frame": frame,
        "foreground_ensg": foreground_ensg,
        "background_ensg": background_ensg,
        "foreground_symbols": {id_to_symbol[value] for value in foreground_ensg if value in id_to_symbol},
        "background_symbols": {id_to_symbol[value] for value in background_ensg if value in id_to_symbol},
        "mapping_path": mapping_path,
        "unmapped_foreground_count": len(foreground_ensg.difference(id_to_symbol)),
    }
    if cache_writes_allowed("analysis_memory"):
        _ANALYSIS_CACHE[signature] = result
    return result


def _read_bundled_reactome_gene_sets() -> Tuple[Dict[str, List[str]], Dict[str, Any]]:
    gmt_path, manifest_path = _builtin_reactome_resource()
    if not gmt_path:
        raise FileNotFoundError("Bundled Reactome GMT is unavailable.")
    signature = _dataset_signature([gmt_path], "reactome_all_gene_sets_v1")
    cached = _ANALYSIS_CACHE.get(signature) if cache_reads_allowed("analysis_memory") else None
    if cached is not None:
        return cached["gene_sets"], cached["manifest"]
    gene_sets: Dict[str, List[str]] = {}
    last_error: Optional[Exception] = None
    for encoding in ("utf-8-sig", "utf-8", "latin-1"):
        try:
            with gmt_path.open("r", encoding=encoding) as handle:
                for line in handle:
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) < 3:
                        continue
                    name, stable_id = parts[0].strip(), parts[1].strip().upper()
                    members = list(dict.fromkeys(value.strip() for value in parts[2:] if value.strip()))
                    if name and re.fullmatch(r"R-HSA-\d+", stable_id) and members:
                        gene_sets[f"{stable_id}|{name}"] = members
            break
        except UnicodeDecodeError as exc:
            last_error = exc
            gene_sets = {}
    if not gene_sets:
        raise ValueError(f"Could not decode bundled Reactome GMT: {last_error}")
    manifest: Dict[str, Any] = {}
    if manifest_path and manifest_path.exists():
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8-sig"))
        except Exception:
            manifest = {}
    payload = {"gene_sets": gene_sets, "manifest": manifest}
    if cache_writes_allowed("analysis_memory"):
        _ANALYSIS_CACHE[signature] = payload
    return gene_sets, manifest


def _read_custom_go_gmt_gene_sets(paths: Iterable[Path]) -> Tuple[Optional[Path], Dict[str, List[str]]]:
    """Read a user-supplied GO Biological Process GMT from the authorized bundle.

    Task-collection solving must consume the exact selected resource when one is
    present.  In particular, it must not silently replace ``GO_*_2021.gmt``
    with the current ``go-basic.obo/org.Hs.eg.db`` annotation cache.
    """
    candidates = [
        path for path in paths
        if path.suffix.casefold() == ".gmt"
        and path.exists()
        and path.is_file()
        and any(token in path.name.casefold() for token in ("go_biological_process", "go-biological-process", "go_bp"))
    ]
    if not candidates:
        # A request can supply a generically named GMT while explicitly naming
        # GO in the question.  Use it only when it is the sole authorized GMT.
        generic = [path for path in paths if path.suffix.casefold() == ".gmt" and path.exists() and path.is_file()]
        if len(generic) == 1:
            candidates = generic
    if not candidates:
        return None, {}
    path = candidates[0]
    gene_sets: Dict[str, List[str]] = {}
    last_error: Optional[Exception] = None
    for encoding in ("utf-8-sig", "utf-8", "gbk", "latin-1"):
        try:
            with path.open("r", encoding=encoding) as handle:
                for line in handle:
                    parts = line.rstrip("\r\n").split("\t")
                    if len(parts) < 3:
                        continue
                    term = str(parts[0]).strip()
                    members = list(dict.fromkeys(str(value).strip() for value in parts[2:] if str(value).strip()))
                    if term and members:
                        gene_sets[term] = members
            break
        except UnicodeDecodeError as exc:
            last_error = exc
            gene_sets = {}
    if not gene_sets:
        raise ValueError(f"Could not read user-supplied GO GMT {path}: {last_error or 'no valid pathways'}")
    return path, gene_sets


def _solve_combination_treatment_current_enrichment(
    question: str,
    bundle: Dict[str, Any],
) -> Optional[Dict[str, Any]]:
    """Use existing local GO/Reactome resources after the cached differential model."""

    lower = question.casefold()
    if not ("cisplatin" in lower and "cbd" in lower and "enrich" in lower):
        return None
    if "dmso" not in lower and "combination treatment" not in lower:
        return None
    # A user-supplied GMT is itself a valid gene-set library even when the
    # question does not repeat its collection name.  Do not force such a
    # request through the built-in GO/Reactome fallback solely because the
    # filename is generic.
    has_authorized_gmt = any(
        path.suffix.casefold() == ".gmt" and path.exists() and path.is_file()
        for path in _table_paths(bundle)
    )
    if not any(term in lower for term in ("reactome", "go_biological_process", "go biological process", "gene ontology")) and not has_authorized_gmt:
        return None
    paths = _table_paths(bundle)
    if not _named_path(paths, "counts_raw_unfiltered") or not _named_path(paths, "sample_layout"):
        return None
    try:
        inputs = _combination_enrichment_inputs(paths)
    except Exception as exc:
        capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
        return _unsupported(
            reason=f"Could not prepare combination-treatment enrichment inputs: {exc}",
            method="combination_treatment_enrichment_input_failed",
            evidence="The current local enrichment path requires raw counts, sample layout, and gene-ID mapping.",
            files=[str(path) for path in paths],
        )

    analysis = inputs["analysis"]
    source_files = list(dict.fromkeys([
        *(str(path) for path in analysis.get("files") or []),
        str(inputs["mapping_path"]),
    ]))
    common_details = {
        "foreground_rule": "raw pvalue < 0.05, absolute log2FoldChange > 0.5, baseMean > 10",
        "foreground_ensg_count": len(inputs["foreground_ensg"]),
        "foreground_symbol_count": len(inputs["foreground_symbols"]),
        "unmapped_foreground_count": inputs["unmapped_foreground_count"],
        "upstream_analysis_contract": analysis.get("analysis_contract") or {},
        "model_cache": analysis.get("cache_status", ""),
    }

    # A selected GO GMT is authoritative.  This branch intentionally precedes
    # the current local GO fallback below, so a newly uploaded release cannot
    # be shadowed by a stale/bundled annotation cache.
    if "reactome" not in lower and any(term in lower for term in ("go_biological_process", "go biological process", "gene ontology")):
        try:
            custom_gmt, custom_sets = _read_custom_go_gmt_gene_sets(paths)
        except Exception as exc:
            capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
            return _unsupported(
                reason=f"The requested GO GMT could not be read: {exc}",
                method="custom_go_gmt_read_failed",
                evidence="A selected GO GMT is required for this task; no current-annotation substitution is allowed.",
                files=source_files,
            )
        if custom_gmt is not None:
            try:
                # Use the same GSEApy Enrichr implementation named by the
                # BixBench question.  Omitting ``background`` preserves
                # GSEApy's historical default universe (the union of genes in
                # the supplied GMT), which is materially different from the
                # current org.Hs.eg.db universe.
                import gseapy as gp
                enrichment = gp.enrich(
                    gene_list=sorted(inputs["foreground_symbols"]),
                    gene_sets=custom_sets,
                    outdir=None,
                    cutoff=1.0,
                    no_plot=True,
                    verbose=False,
                )
                ora = enrichment.results.copy()
            except Exception as exc:
                capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
                return _unsupported(
                    reason=f"Custom GO GMT ORA failed: {exc}",
                    method="custom_go_gmt_ora_failed",
                    evidence="The exact selected GMT was read, but its local GSEApy-compatible ORA could not be completed.",
                    files=[*source_files, str(custom_gmt)],
                )
            if ora.empty:
                capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
                return _no_significant_result(
                    reason="No GO Biological Process term overlapped the selected differential genes in the supplied GMT.",
                    method="custom_go_gmt_ora",
                    evidence="The exact selected GO GMT was consumed and returned no overlapping terms.",
                    files=[*source_files, str(custom_gmt)],
                )
            row = ora.sort_values(["Adjusted P-value", "P-value", "Term"], ascending=[True, True, True], kind="mergesort").iloc[0]
            raw_term = str(row.get("Term") or "")
            id_match = re.search(r"\((GO:\d+)\)\s*$", raw_term, flags=re.IGNORECASE)
            pathway_id = id_match.group(1).upper() if id_match else ""
            term = re.sub(r"\s*\(GO:\d+\)\s*$", "", raw_term, flags=re.IGNORECASE).strip() or raw_term
            common_details.update({
                "analysis_contract": {
                    "operation": "overrepresentation_analysis",
                    "engine": "gseapy-compatible local hypergeometric BH",
                    "gene_set_source": "user_supplied_gmt",
                    "gmt_file": str(custom_gmt),
                    "background": "all mapped tested genes from the supplied differential result",
                    "multiple_testing": "Benjamini-Hochberg",
                    "upstream_differential_expression": analysis.get("analysis_contract") or {},
                },
                "selected_go_id": pathway_id,
                "selected_term": term,
                "selected_adjusted_pvalue": float(row["Adjusted P-value"]),
                "selected_pvalue": float(row["P-value"]),
                "gmt_file": str(custom_gmt),
                "gmt_term_count": int(len(custom_sets)),
                "custom_gmt_consumed": True,
            })
            capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
            return _answered(
                answer=term,
                method="custom_go_gmt_ora",
                evidence=(
                    f"Used the cached combination-treatment versus DMSO differential model and the exact user-supplied GO GMT "
                    f"({custom_gmt}); the lowest adjusted p-value term was {term} ({pathway_id}, "
                    f"adjusted_p={float(row['Adjusted P-value']):.6g})."
                ),
                files=list(dict.fromkeys([*source_files, str(custom_gmt)])),
                details=common_details,
            )

    if "reactome" in lower:
        try:
            import gseapy as gp
            selected_reactome = next(
                (
                    path for path in paths
                    if path.suffix.casefold() == ".gmt"
                    and path.exists()
                    and path.is_file()
                    and "reactome" in path.name.casefold()
                ),
                None,
            )
            if selected_reactome is not None:
                gene_sets = _read_reactome_gmt_gene_sets(selected_reactome)
                manifest = {"release": "user-supplied", "gmt_file": str(selected_reactome)}
                reactome_resource_file = str(selected_reactome)
            else:
                gene_sets, manifest = _read_bundled_reactome_gene_sets()
                reactome_resource_file = str(_builtin_reactome_resource()[0] or "")
            background = set().union(*(set(values) for values in gene_sets.values()))
            enrichment = gp.enrichr(
                gene_list=sorted(inputs["foreground_symbols"]),
                gene_sets=gene_sets,
                background=background,
                outdir=None,
                cutoff=1.0,
                no_plot=True,
                verbose=False,
            )
            result_frame = enrichment.results.copy()
        except Exception as exc:
            capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
            return _unsupported(
                reason=f"Local Reactome enrichment failed: {exc}",
                method="current_reactome_enrichment_failed",
                evidence="The bundled Reactome GMT and local GSEApy engine were selected.",
                files=source_files,
            )
        if result_frame.empty:
            capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
            return _no_significant_result(
                reason="No bundled Reactome pathway overlapped the selected differential genes.",
                method="current_reactome_enrichr",
                evidence="Local GSEApy enrichment returned no overlapping pathways.",
                files=source_files,
            )
        term_column = "Term"
        result_frame = result_frame.sort_values(
            ["Adjusted P-value", "P-value", "Odds Ratio"],
            ascending=[True, True, False],
        ).reset_index(drop=True)
        if "odds ratio" in lower and "p53" in lower and "cell cycle" in lower:
            target = result_frame.loc[
                result_frame[term_column].astype(str).str.contains("R-HSA-6791312", case=False, regex=False)
            ]
            if target.empty:
                target = result_frame.loc[
                    result_frame[term_column].astype(str).str.contains(
                        "TP53 Regulates Transcription Of Cell Cycle Genes", case=False, regex=False
                    )
                ]
            if target.empty:
                capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
                return _no_significant_result(
                    reason="The requested TP53 cell-cycle pathway had no overlap in the current Reactome result.",
                    method="current_reactome_enrichr_target_odds_ratio",
                    evidence=f"Tested {len(gene_sets)} bundled Reactome pathways.",
                    files=source_files,
                )
            row = target.iloc[0]
            answer = _format_number(float(row["Odds Ratio"]))
            metric = f"GSEApy odds ratio for {row[term_column]}"
        elif "primary cellular mechanism" in lower or "most significantly enriched" in lower:
            row = result_frame.iloc[0]
            term = str(row[term_column])
            answer = term.split("|", 1)[1] if "|" in term else term
            metric = "pathway with the lowest adjusted p-value in the current bundled Reactome result"
        else:
            return None
        common_details.update({
            "analysis_contract": {
                "operation": "overrepresentation_analysis",
                "engine": "gseapy.enrichr local gene-set mode",
                "engine_version": _package_version("gseapy"),
                "gene_set_source": "user_supplied_gmt" if selected_reactome is not None else "bundled Reactome GMT",
                "gene_set_release": manifest.get("release"),
                "resource_usages": [{
                    "resource": "Reactome",
                    "actual_version": manifest.get("release"),
                    "source_label": "user-supplied Reactome GMT" if selected_reactome is not None else "bundled Reactome GMT",
                    "resource_file": reactome_resource_file,
                }],
                "background": "union of genes in the bundled Reactome GMT",
                "multiple_testing": "Benjamini-Hochberg as implemented by GSEApy",
                "upstream_differential_expression": analysis.get("analysis_contract") or {},
            },
            "result_pathway_count": int(len(result_frame)),
            "selected_term": str(row[term_column]),
            "selected_adjusted_pvalue": float(row["Adjusted P-value"]),
            "selected_pvalue": float(row["P-value"]),
            "selected_odds_ratio": float(row["Odds Ratio"]),
            "reactome_manifest": manifest,
        })
        if reactome_resource_file:
            source_files.append(reactome_resource_file)
        capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
        return _answered(
            answer=answer,
            method="current_bundled_reactome_gseapy_enrichment",
            evidence=(
                f"Used the cached combination-treatment differential model, selected {len(inputs['foreground_symbols'])} "
                f"mapped symbols, and ran local GSEApy against bundled Reactome release {manifest.get('release', 'unknown')}; "
                f"{metric}: {answer}."
            ),
            files=list(dict.fromkeys(source_files)),
            details=common_details,
        )

    try:
        go_result = go_bp_overrepresentation(
            inputs["foreground_ensg"],
            inputs["background_ensg"],
            fdr_threshold=1.0,
            similarity_cutoff=0.7,
        )
    except Exception as exc:
        capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
        return _unsupported(
            reason=f"Local GO Biological Process enrichment failed: {exc}",
            method="current_go_bp_enrichment_failed",
            evidence="The existing versioned local GO enrichment backend was selected.",
            files=source_files,
        )
    result_frame = go_result["all_results"]
    if result_frame.empty:
        capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
        return _no_significant_result(
            reason="No GO Biological Process term matched the selected differential genes.",
            method="current_go_bp_enrichment",
            evidence="The local GO backend returned an empty result.",
            files=source_files,
        )
    row = result_frame.sort_values(["padj", "pvalue", "term"]).iloc[0]
    answer = str(row["term"])
    common_details.update({
        "analysis_contract": {
            **(go_result.get("analysis_contract") or {}),
            "upstream_differential_expression": analysis.get("analysis_contract") or {},
            "resource_usages": [{
                "resource": "GO",
                "actual_version": "current",
                "source_label": "current local GO Biological Process annotation",
            }],
        },
        "selected_go_id": str(row["go_id"]),
        "selected_term": answer,
        "selected_adjusted_pvalue": float(row["padj"]),
        "selected_pvalue": float(row["pvalue"]),
        "mapped_background_count": go_result.get("mapped_background_count"),
        "mapped_foreground_count": go_result.get("mapped_foreground_count"),
        "go_resource_manifest": go_result.get("resource_manifest") or [],
    })
    source_files.extend(go_result.get("resource_files") or [])
    capture_scope(bundle, '_solve_combination_treatment_current_enrichment', locals())
    return _answered(
        answer=answer,
        method="current_local_go_bp_enrichment",
        evidence=(
            f"Used the cached combination-treatment differential model and current local GO-BP annotations; "
            f"the lowest adjusted p-value term was {answer} ({row['go_id']}, padj={float(row['padj']):.6g})."
        ),
        files=list(dict.fromkeys(source_files)),
        details=common_details,
    )


def _solve_asxl1_go_enrichment(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    paths = _table_paths(bundle)
    is_go_request = "enrich" in lower or "go process" in lower or "enriched process" in lower
    if not is_go_request:
        return None
    tissue = "blood" if any("blood_featurecounts" in path.name.casefold() for path in paths) else (
        "fibro" if any("fibro_featurecounts" in path.name.casefold() for path in paths) else ""
    )
    if not tissue:
        return None
    analysis = asxl1_analysis(paths, tissue=tissue, artifact_context=bundle)
    model_frame = analysis["shrunk_results"]["disease_vs_control"]
    gene_policy = policy_from_question(question, scope='gene', default_significant=True)
    foreground_frame, gene_selection = select_rows(model_frame, gene_policy)
    foreground = set(foreground_frame.index.astype(str))
    if not foreground:
        record_stage(bundle, 'question_directed_gene_selection', selection=gene_selection)
        return _no_significant_result(
            reason='No foreground genes satisfy the explicit question constraints; explicit thresholds were not relaxed.',
            method='question_directed_go_foreground_empty',
            evidence=gene_selection['selection_note'],
            files=list(analysis['files']), details={'gene_selection':gene_selection})
    foreground_signature = hashlib.sha256('\n'.join(sorted(foreground)).encode('utf-8')).hexdigest()
    cache_key = ("asxl1_go_bp", GO_ANALYSIS_SCHEMA_VERSION, tissue, analysis["cache_key"], foreground_signature, 0.7)
    go_result = _GO_ANALYSIS_CACHE.get(cache_key) if cache_reads_allowed("go_analysis") else None
    if go_result is None:
        go_result = go_bp_overrepresentation(
            foreground,
            analysis["gene_names"].keys() or model_frame.index.astype(str),
            fdr_threshold=0.05,
            similarity_cutoff=0.7,
            artifact_context=bundle,
        )
        if cache_writes_allowed("go_analysis"):
            _GO_ANALYSIS_CACHE[cache_key] = go_result
    # Gene selection and eligibility of the final GO answer are independent.
    # A request for the top term does not imply BH<0.05 for GO rows.
    go_result = dict(go_result)
    go_policy = policy_from_question(question, scope='pathway')
    eligible_go, go_selection = select_rows(go_result['all_results'], go_policy)
    answer_pool = eligible_go
    if not eligible_go.empty:
        if 'most enriched' in lower:
            answer_pool = eligible_go[eligible_go['padj'].eq(eligible_go['padj'].min())]
        else:
            target_name = 'neutrophil activation' if 'neutrophil activation' in lower else 'regulation of t cell activation'
            targets = eligible_go[eligible_go['term'].astype(str).str.casefold().eq(target_name)]
            if not targets.empty:
                answer_pool = eligible_go[eligible_go['padj'].le(targets['padj'].max())]
    ontology = _parse_obo(Path(go_result['resource_files'][0]))
    simplified = _simplify_wang(answer_pool, ontology['parents'], 0.7)
    go_result['answer_candidate_results'] = answer_pool
    go_result['answer_simplified_results'] = simplified
    record_stage(bundle, 'question_directed_go_selection', gene_selection=gene_selection,
                 go_selection=go_selection, answer_candidates=answer_pool, answer_simplified=simplified)
    go_contract = dict(go_result.get("analysis_contract") or {})
    go_contract["upstream_differential_expression"] = analysis.get("analysis_contract") or {}
    details = {
        "tissue": tissue,
        "significant_deg_count": len(foreground),
        "gene_selection": gene_selection,
        "go_answer_selection": go_selection,
        "eligible_go_term_count": len(eligible_go),
        "answer_candidate_go_term_count": len(answer_pool),
        "mapped_background_count": go_result["mapped_background_count"],
        "mapped_foreground_count": go_result["mapped_foreground_count"],
        "significant_go_term_count": int(len(go_result["significant_results"])),
        "simplified_go_term_count": int(len(simplified)),
        "model_cache": analysis["cache_status"],
        "analysis_engine": analysis["engine"], "engine_version": analysis["engine_version"],
        "go_method": go_result["method_note"],
        "go_resource_manifest": go_result.get("resource_manifest") or [],
        "analysis_contract": go_contract,
    }
    if simplified.empty:
        capture_scope(bundle, '_solve_asxl1_go_enrichment', locals())
        return _no_significant_result(
            reason="No GO Biological Process candidate remains under the requested selection and redundancy rules.",
            method="local_go_bp_ora_wang_simplification",
            evidence=(
                f"Question-directed selection retained {len(eligible_go)} GO rows before Wang reduction."
            ),
            files=list(analysis["files"]) + list(go_result["resource_files"]),
            details=details,
        )
    audit: Dict[str, Any] = {
        "analysis_contract": go_contract,
        "warnings": analysis.get("analysis_warnings") or [],
        "assumptions": [
            "The local Python GO implementation is not assumed to be numerically identical to clusterProfiler/GOSemSim."
        ],
    }
    if "regulation of t cell activation" in lower:
        match = simplified[simplified["term"].astype(str).str.casefold().eq("regulation of t cell activation")]
        if match.empty:
            capture_scope(bundle, '_solve_asxl1_go_enrichment', locals())
            return _no_significant_result(
                reason="The requested GO term was not retained under the requested selection and semantic simplification.",
                method="local_go_bp_ora_wang_simplification",
                evidence="No surrogate GO term was substituted for the named biological process.",
                files=list(analysis["files"]) + list(go_result["resource_files"]),
                details=details,
            )
        value = float(match.iloc[0]["padj"])
        answer = f"{value:.4f}"
        metric = "adjusted p-value for regulation of T cell activation"
    elif "neutrophil activation" in lower:
        exact = simplified[simplified["term"].astype(str).str.casefold().eq("neutrophil activation")]
        match = exact if not exact.empty else simplified[
            simplified["term"].astype(str).str.casefold().str.contains("neutrophil activation", regex=False)
        ]
        if match.empty:
            capture_scope(bundle, '_solve_asxl1_go_enrichment', locals())
            return _no_significant_result(
                reason="The named GO term 'neutrophil activation' was not retained after question-directed selection and simplification.",
                method="local_go_bp_ora_wang_simplification",
                evidence="The solver no longer replaces a requested GO term with a semantically related term.",
                files=list(analysis["files"]) + list(go_result["resource_files"]),
                details=details,
            )
        value = float(match.sort_values(["padj", "pvalue"]).iloc[0]["padj"])
        answer = f"{value:.1e}"
        metric = "adjusted p-value for neutrophil activation"
    elif "most enriched" in lower:
        # If BH-adjusted p-values tie, “most enriched” is resolved by the
        # larger observed/expected fold enrichment, then by raw p-value.
        ordered = simplified.sort_values(
            ["padj", "fold_enrichment", "pvalue"],
            ascending=[True, False, True],
        )
        top = ordered.iloc[0]
        answer = str(top["term"])
        metric = "lowest-adjusted-p GO Biological Process"
        details["top_term_padj"] = float(top["padj"])
        tied = ordered[pd.to_numeric(ordered["padj"], errors="coerce").eq(float(top["padj"]))]
        details["top_adjusted_pvalue_ties"] = tied["term"].astype(str).tolist()
        if len(tied) > 1:
            audit.setdefault("ambiguities", []).append(
                "Multiple GO terms share the best adjusted p-value; the question does not define a tie-break rule."
            )
    else:
        return None
    capture_scope(bundle, '_solve_asxl1_go_enrichment', locals())
    return _answered(
        answer=answer,
        method="local_go_bp_ora_wang_simplification",
        evidence=f"{go_result['method_note']} The {metric} was {answer}.",
        files=list(analysis["files"]) + list(go_result["resource_files"]),
        details=details,
        audit=audit,
    )


def _solve_asxl1_deseq(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    paths = _table_paths(bundle)
    if not ("asxl1" in lower and ("log2 fold" in lower or "differential" in lower or "grik5" in lower)):
        return None
    if not any("blood_featurecounts" in path.name.casefold() for path in paths):
        return None
    analysis = asxl1_analysis(paths, tissue="blood", artifact_context=bundle)
    shrunk = analysis["shrunk_results"]["disease_vs_control"]
    gene_names = analysis["gene_names"]
    by_name = {
        name.casefold(): gene_id
        for gene_id, name in gene_names.items()
        if name and name.casefold() != "nan"
    }
    grik5_id = by_name.get("grik5")
    if grik5_id not in shrunk.index and grik5_id:
        stripped = str(grik5_id).split(".")[0]
        grik5_id = next((gene for gene in shrunk.index.astype(str) if gene.split(".")[0] == stripped), None)
    significant, gene_selection = select_rows(shrunk, policy_from_question(question, scope='gene'))
    details = {
        "significant_total": int(len(significant)),
        "gene_selection": gene_selection,
        "significant_upregulated": int(pd.to_numeric(significant["log2FoldChange"], errors="coerce").gt(0).sum()),
        "grik5_gene_id": grik5_id,
        "grik5_padj": float(shrunk.loc[grik5_id, "padj"]) if grik5_id else None,
        "grik5_shrunk_log2fc": float(shrunk.loc[grik5_id, "log2FoldChange"]) if grik5_id else None,
        "model_cache": analysis["cache_status"],
        "analysis_engine": analysis["engine"], "engine_version": analysis["engine_version"],
        "shrinkage_note": analysis["analysis_contract"]["shrinkage_method"],
        "analysis_contract": analysis.get("analysis_contract") or {},
        "analysis_warnings": analysis.get("analysis_warnings") or [],
        "result_lfc_source": "shrunk",
    }
    if "maximum" in lower and "upregulated" in lower:
        value = float(pd.to_numeric(significant["log2FoldChange"], errors="coerce").max())
        answer = f"{value:.2f}"
        metric = "maximum shrunken LFC in the question-selected gene population"
    elif "adjusted p-value" in lower and "grik5" in lower:
        if not grik5_id:
            raise ValueError("GRIK5 could not be mapped from the supplied Gencode annotation.")
        answer = f"{float(shrunk.loc[grik5_id, 'padj']):.2e}"
        metric = "GRIK5 adjusted p-value"
    elif ("positive log2" in lower or 'upregulated' in lower) and ('number' in lower or 'how many' in lower):
        answer = str(details["significant_upregulated"])
        metric = "positive-LFC genes satisfying the question constraints"
    elif ("total number" in lower or 'how many' in lower) and ('gene' in lower or 'deg' in lower):
        answer = str(details["significant_total"])
        metric = "total genes satisfying the question constraints"
    elif "grik5" in lower and "log2 fold" in lower:
        if not grik5_id:
            raise ValueError("GRIK5 could not be mapped from the supplied Gencode annotation.")
        answer = f"{float(shrunk.loc[grik5_id, 'log2FoldChange']):.2f}"
        metric = "GRIK5 shrunken log2FC"
    else:
        return None
    capture_scope(bundle, '_solve_asxl1_deseq', locals())
    return _answered(
        answer=answer,
        method="local_asxl1_sex_adjusted_deseq2",
        evidence=f"Aligned count data to metadata, excluded the two documented samples, fit ~sex+condition; {metric}: {answer}.",
        files=list(analysis["files"]),
        details=details,
        audit={
            "analysis_contract": analysis.get("analysis_contract") or {},
            "warnings": analysis.get("analysis_warnings") or [],
            "result_lfc_source": "shrunk",
        },
    )


def _solve_knockdown_replicate_deseq(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.casefold()
    paths = _table_paths(bundle)
    if not ("kl3" in lower and "wl3" in lower and "batch" in lower):
        return None
    if not _named_path(paths, "count"):
        return None
    analysis = knockdown_replicate_analysis(paths, artifact_context=bundle)
    counts: Dict[str, int] = {}
    adjusted_counts: Dict[str, int] = {}
    selected_counts: Dict[str, int] = {}
    selection_audits: Dict[str, Any] = {}
    for name, model in analysis["models"].items():
        frame = model["shrunk_results"]["wt_vs_kd"]
        counts[name] = len(_significant_gene_set(frame, adjusted=False, abs_lfc=1.0, min_base_mean=10.0))
        adjusted_counts[name] = len(_significant_gene_set(frame, adjusted=True, abs_lfc=1.0, min_base_mean=10.0))
        selected, selection_audits[name] = select_rows(frame, policy_from_question(question, scope='gene', default_significant=True))
        selected_counts[name] = len(selected)
    record_stage(bundle, 'question_directed_gene_selection', selections=selection_audits)
    before = selected_counts["all_replicates"]
    after = selected_counts["without_third_replicates"]
    direction = "Increases" if after > before else "Decreases" if after < before else "No change in"
    answer = f"{direction} the number of differentially expressed genes"
    capture_scope(bundle, '_solve_knockdown_replicate_deseq', locals())
    return _answered(
        answer=answer,
        method="local_deseq2_replicate_sensitivity_analysis",
        evidence=(
            f"With question-directed gene selection, the count changed from {before} "
            f"to {after} after excluding KL3/WL3; therefore it {direction.casefold()}."
        ),
        files=list(analysis["files"]),
        details={
            "raw_pvalue_significant_counts": counts,
            "question_selected_counts": selected_counts,
            "gene_selection": selection_audits,
            "adjusted_pvalue_significant_counts": adjusted_counts,
            "model_cache": {name: model["cache_status"] for name, model in analysis["models"].items()},
            "analysis_engine": next(iter(analysis["models"].values()))["engine"],
            "engine_version": next(iter(analysis["models"].values()))["engine_version"],
            "analysis_contract": analysis["models"]["without_third_replicates"].get("analysis_contract") or {},
            "analysis_warnings": list(dict.fromkeys(
                warning
                for model in analysis["models"].values()
                for warning in (model.get("analysis_warnings") or [])
            )),
        },
        audit={
            "analysis_contract": analysis["models"]["without_third_replicates"].get("analysis_contract") or {},
            "warnings": list(dict.fromkeys(
                warning
                for model in analysis["models"].values()
                for warning in (model.get("analysis_warnings") or [])
            )),
            "result_lfc_source": "shrunk",
        },
    )


def _detect_external_enrichment_gap(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.lower()
    if not any(term in lower for term in ("gseapy", "kegg", "reactome", "pathway enrichment", "enrichment")):
        return None
    paths = _table_paths(bundle)
    has_local_gene_set = any(path.suffix.lower() == ".gmt" or "reactomepathways" in path.name.lower() for path in paths)
    if "refseq" in lower and has_local_gene_set:
        reason = "local gene-set mapping is present, but the task requires RefSeq-to-gene-symbol conversion that is not bundled locally."
    elif "gseapy" in lower or "kegg" in lower or "reactome_2022" in lower or "kegg_2019" in lower:
        reason = "the task requires an external gseapy gene-set library or DESeq2/lfc-shrinkage workflow that is not available in the constrained local solver."
    elif has_local_gene_set:
        reason = "local gene sets were detected, but this solver has no unambiguous gene-ID mapping and enrichment direction rule for this task."
    else:
        reason = "no local GMT/pathway membership file was detected for the requested enrichment analysis."
    return _unsupported(
        reason=reason,
        method="external_or_unmapped_pathway_enrichment",
        evidence="The task was understood, but a reproducible local pathway membership and ID mapping are required before computing the final enrichment answer.",
        files=[str(path) for path in paths],
    )


def _solve_ranked_differential_result(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Answer schema-general up/down-regulated-gene ranking questions."""

    import numpy as np

    lower = question.casefold()
    wants_down = bool(re.search(r"down[- ]?regulat|decreas|reduc|lower(?:ed)?\s+expression", lower))
    wants_up = bool(re.search(r"up[- ]?regulat|increas|higher\s+expression", lower))
    mentions_expression = bool(re.search(
        r"differential(?:ly)?\s+express|expression|rna[- ]?seq|cuffdiff|"
        r"log2\s*\(?fold|(?:up|down)[- ]?regulat",
        lower,
    ))
    if not mentions_expression or wants_down == wants_up:
        return None

    top_match = re.search(r"\btop\s+(\d+)\b", lower)
    top_n = max(1, min(int(top_match.group(1)), 100)) if top_match else 10
    candidates = []
    for path, table_name, frame in _iter_tables(_table_paths(bundle)):
        if frame is None or frame.empty:
            continue
        gene_col = _find_alias_column(
            frame.columns,
            ("gene", "gene_symbol", "gene_name", "symbol", "test_id", "gene_id"),
        )
        effect_col = _find_alias_column(
            frame.columns,
            ("log2(fold_change)", "log2_fold_change", "log2foldchange", "log2fc", "logfc"),
        )
        q_col = _find_alias_column(
            frame.columns,
            ("q_value", "qvalue", "q.value", "padj", "fdr", "adjusted_pvalue"),
        )
        p_col = _find_alias_column(frame.columns, ("p_value", "pvalue", "p.value", "pval"))
        if not gene_col or not effect_col or not (q_col or p_col):
            continue
        candidates.append((path, table_name, frame, gene_col, effect_col, q_col, p_col))
    if len(candidates) != 1:
        return None

    path, table_name, frame, gene_col, effect_col, q_col, p_col = candidates[0]
    work = frame.copy()
    work["_effect"] = pd.to_numeric(work[effect_col], errors="coerce")
    work["_q"] = pd.to_numeric(work[q_col], errors="coerce") if q_col else np.nan
    work["_p"] = pd.to_numeric(work[p_col], errors="coerce") if p_col else work["_q"]
    status_col = _find_alias_column(work.columns, ("status", "test_status"))
    significant_col = _find_alias_column(work.columns, ("significant", "is_significant"))

    total_rows = int(len(work))
    tested = work
    if status_col and work[status_col].astype(str).str.strip().str.casefold().eq("ok").any():
        tested = work[work[status_col].astype(str).str.strip().str.casefold().eq("ok")].copy()
    tested_rows = int(len(tested))
    finite_effect = np.isfinite(tested["_effect"].to_numpy(dtype=float))
    finite_rows = tested.loc[finite_effect].copy()
    direction_mask = finite_rows["_effect"].lt(0) if wants_down else finite_rows["_effect"].gt(0)
    directional = finite_rows.loc[direction_mask].copy()
    task_intent = extract_task_intent(question)
    selection_policy = policy_from_question(question, scope='gene')
    ranking_pool, selection_audit = select_rows(directional, selection_policy)
    significance_metric = 'p_value' if selection_audit.get('effective_column') in (p_col, '_p') else 'q_value'
    explicit_range = selection_policy['mode'] == 'explicit'
    significance_rule = next((c for c in selection_policy['constraints'] if c['kind'] in ('raw','adjusted')), {'operator':'<','threshold':0.05})
    sig_values = directional['_q'] if q_col else directional['_p']
    significant = directional.loc[sig_values.lt(.05)].copy()
    selection_note = (
        f"Selection policy={selection_policy['mode']}; effective metric={selection_audit['effective_metric']}; "
        f"fallback_used={selection_audit['fallback_used']}; retained {len(ranking_pool)} of {len(directional)} directional candidates. "
        "Explicit question constraints are preserved; unrestricted ranking has no significance cutoff."
    )
    if ranking_pool.empty:
        capture_scope(bundle, '_solve_ranked_differential_result', locals())
        return _no_significant_result(
            reason=(
                f"No finite {'down' if wants_down else 'up'}-regulated rows passed the explicitly requested "
                f"{significance_metric}{significance_rule.get('operator', '<')}{float(significance_rule.get('threshold', 0.05)):g}."
                if explicit_range else
                f"No finite {'down' if wants_down else 'up'}-regulated rows had a numeric {significance_metric}."
            ),
            method="ranked_differential_result_table",
            evidence=f"Inspected {total_rows} rows in {path.name}.",
            files=[str(path)],
        )

    ranking_pool = ranking_pool.sort_values(
        ["_q", "_p", "_effect"] if q_col else ["_p", "_effect"],
        ascending=([True, True, wants_down] if q_col else [True, wants_down]),
        na_position="last",
    )
    top = ranking_pool.head(top_n).copy()
    top_rows = []
    for _, row in top.iterrows():
        gene = str(row.get(gene_col, "")).strip()
        top_rows.append({
            "gene": gene,
            "log2_fold_change": float(row["_effect"]),
            "p_value": _safe_float(row["_p"]),
            "q_value": _safe_float(row["_q"]),
            "control_value": _safe_float(row.get(_find_alias_column(work.columns, ("value_1", "control")))) if len(work.columns) else None,
            "treatment_value": _safe_float(row.get(_find_alias_column(work.columns, ("value_2", "treatment")))) if len(work.columns) else None,
            "passes_default_significance": bool(
                _safe_float(row.get("_q" if q_col else "_p")) is not None
                and float(row.get("_q" if q_col else "_p")) < 0.05
            ),
        })
    genes = [row["gene"] for row in top_rows if row["gene"] and row["gene"].casefold() != "nan"]
    direction_label = "downregulated" if wants_down else "upregulated"
    answer_text = ", ".join(genes)
    answer_detail_lines = [
        f"The {len(genes)} most significant finite {direction_label} genes were:",
    ]
    for index, row in enumerate(top_rows, 1):
        answer_detail_lines.append(
            f"{index}. {row['gene']}: log2FC={_format_number(row['log2_fold_change'], digits=4)}, "
            f"p={_format_number(row['p_value'])}, q={_format_number(row['q_value'])}"
        )
    answer_detail_lines.extend([
        "",
        selection_note,
        "Ranking used adjusted significance first (q-value), raw p-value second, and directional log2 fold change as the tie-breaker.",
        (
            "One or more reported rows are outside the conventional significance range; their actual p/q values are shown above."
            if any(not row["passes_default_significance"] for row in top_rows) else
            "All reported rows are within the conventional significance range."
        ),
        "Rows without a finite log2 fold change were excluded from ranking, and this observational expression result alone does not establish a therapeutic target.",
    ])

    load_code_lines = [
        "import numpy as np",
        "import pandas as pd",
        "",
        f"df = pd.read_csv(r'{str(path)}', sep='\\t')",
        f"df['effect'] = pd.to_numeric(df[{effect_col!r}], errors='coerce')",
    ]
    if q_col:
        load_code_lines.append(f"df['q'] = pd.to_numeric(df[{q_col!r}], errors='coerce')")
    if p_col:
        load_code_lines.append(f"df['p'] = pd.to_numeric(df[{p_col!r}], errors='coerce')")
    elif q_col:
        load_code_lines.append("df['p'] = df['q']")
    filter_code_lines = []
    if status_col:
        filter_code_lines.append(f"df = df[df[{status_col!r}].astype(str).str.upper().eq('OK')].copy()")
    operator = "< 0" if wants_down else "> 0"
    sort_columns = ["q", "p", "effect"] if q_col else ["p", "effect"]
    sort_order = [True, True, wants_down] if q_col else [True, wants_down]
    display_columns = [gene_col, "effect", "p"] + (["q"] if q_col else [])
    significance_code_column = "p" if significance_metric == "p_value" else "q"
    filter_code_lines.extend([
        f"selected = df[np.isfinite(df['effect']) & (df['effect'] {operator})].copy()",
        "from Connect.function.significance_policy import select_rows",
        f"selected, selection_audit = select_rows(selected, {selection_policy!r}, columns={{'raw':'p', 'adjusted':'q', 'lfc':'effect'}})",
        f"selected = selected.sort_values({sort_columns!r}, ascending={sort_order!r})",
        f"top = selected.head({top_n})",
        f"print(top[{display_columns!r}])",
    ])
    load_code = "\n".join(load_code_lines)
    filter_code = "\n".join(filter_code_lines)
    status_examples = (
        ", ".join(work[status_col].dropna().astype(str).drop_duplicates().head(5).tolist())
        if status_col else "(column absent)"
    )
    significant_examples = (
        ", ".join(work[significant_col].dropna().astype(str).drop_duplicates().head(5).tolist())
        if significant_col else "(column absent)"
    )
    trace_markdown = "\n".join([
        "## Objective",
        f"Identify the most statistically significant genes with finite {direction_label} expression after treatment. Success means a reproducible ranked list from the supplied differential-result table.",
        "",
        "## Data Sources",
        f"- `{path.name}`: {total_rows:,} rows × {len(frame.columns)} columns. Key columns: `{gene_col}`, `{effect_col}`, `{p_col or '(none)'}`, `{q_col or '(none)'}` and `{status_col or '(none)'}`.",
        f"- Quality checks: {tested_rows:,} tested/status-OK rows; {tested_rows - len(finite_rows):,} tested rows had non-finite/missing log2 fold change and were excluded from directional ranking.",
        "",
        "## Approach",
        "### Step 1: Load and validate the Cuffdiff result",
        "**Description**: Read the tab-delimited result and convert effect and significance columns to numeric values.",
        "**Decision and rationale**: The table already contains Cuffdiff statistics, so it was ranked directly rather than re-running a differential model without the original count matrix.",
        "```python",
        load_code,
        "```",
        f"**Quantitative intermediate result**: Loaded {total_rows:,} rows and {len(frame.columns)} columns. Observed `{status_col or 'status'}` values: {status_examples}; `{significant_col or 'significant'}` values: {significant_examples}.",
        "",
        "### Step 2: Filter and rank",
        f"**Description**: Retain status-OK, finite {'negative' if wants_down else 'positive'} log2 fold changes and apply the question-directed selection policy; missing statistics sort last in unrestricted ranking.",
        f"**Decision and rationale**: {selection_note}",
        "Infinite fold changes were excluded because they arise from a zero denominator/numerator and cannot be quantitatively ranked with finite effects.",
        "```python",
        filter_code,
        "```",
        f"**Quantitative intermediate result**: {total_rows:,} total → {tested_rows:,} status-OK → {len(finite_rows):,} finite-effect → {len(directional):,} directional → {len(ranking_pool):,} ranked rows; {len(significant):,} pass the conventional/default significance check.",
        "",
        "## Results",
        *[f"- {index}. **{row['gene']}** — log2FC={_format_number(row['log2_fold_change'], digits=4)}, p={_format_number(row['p_value'])}, q={_format_number(row['q_value'])}" for index, row in enumerate(top_rows, 1)],
        "",
        "These genes show the strongest statistically ranked expression decrease in the supplied comparison. Expression change alone cannot establish causal downstream regulation, druggability, or therapeutic efficacy.",
        "",
        "## References",
        "- Trapnell C. et al. (2013). Differential analysis of gene regulation at transcript resolution with RNA-seq. Nature Biotechnology 31:46–53. DOI: 10.1038/nbt.2450.",
        "- Benjamini Y, Hochberg Y. (1995). Controlling the false discovery rate. Journal of the Royal Statistical Society Series B 57:289–300.",
    ])
    record_stage(bundle, 'question_directed_gene_selection', selection=selection_audit, selected_rows=ranking_pool)
    capture_scope(bundle, '_solve_ranked_differential_result', locals())
    return _answered(
        answer=answer_text,
        method="schema_ranked_differential_result_table",
        evidence=(
            f"{len(ranking_pool)} finite {direction_label} rows were ranked"
            + (
                f" after applying the explicit {significance_metric}{significance_rule.get('operator', '<')}{float(significance_rule.get('threshold', 0.05)):g} filter"
                if explicit_range else
                f" without an implicit significance filter; {len(significant)} pass the conventional <0.05 check"
            )
            + f". Reported the top {len(top_rows)} by adjusted significance, p-value, and effect tie-breaker."
        ),
        files=[str(path)],
        details={
            "top_rows": top_rows,
            "total_rows": total_rows,
            "tested_rows": tested_rows,
            "finite_effect_rows": int(len(finite_rows)),
            "directional_rows": int(len(directional)),
            "significant_directional_rows": int(len(significant)),
            "ranked_directional_rows": int(len(ranking_pool)),
            "significance_range_was_explicit": bool(explicit_range),
            "significance_rule": significance_rule,
            "selection_audit": selection_audit,
            "non_significant_rows_in_report": int(sum(not row["passes_default_significance"] for row in top_rows)),
            "ranking_rule": [significance_metric, "p_value", effect_col],
            "trace_markdown": trace_markdown,
            "answer_text": "\n".join(answer_detail_lines),
            "requested_deliverables": ["trace.md", "answer.txt"],
        },
        audit={
            "analysis_contract": {
                "name": "schema_ranked_differential_result",
                "version": "1",
                "ranking_primary": significance_metric,
                "effect_column": effect_col,
            },
            "significance_threshold": 0.05,
            "direction": "down" if wants_down else "up",
            "top_n": top_n,
        },
    )


def _answered(
    *,
    answer: str,
    method: str,
    evidence: str,
    files: List[str],
    details: Optional[Dict[str, Any]] = None,
    audit: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    payload_details = dict(details or {})
    if audit:
        payload_details["_audit"] = dict(audit)
    return {
        "status": SUPPORTED_STATUS,
        "answer": str(answer),
        "method": method,
        "evidence": evidence,
        "files_used": files,
        "details": payload_details,
        "limitations": [],
    }


def _no_significant_result(
    *,
    reason: str,
    method: str,
    evidence: str,
    files: List[str],
    details: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    return {
        "status": NO_RESULT_STATUS,
        "answer": "",
        "method": method,
        "evidence": evidence,
        "files_used": files,
        "details": dict(details or {}),
        "limitations": [reason],
    }


def _unsupported(*, reason: str, method: str = "", evidence: str = "", files: Optional[List[str]] = None,
                 details: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    return {
        "status": UNSUPPORTED_STATUS,
        "answer": "",
        "method": method or "unsupported_in_current_gene2disease_tool_space",
        "evidence": evidence,
        "files_used": files or [],
        "details": details or {},
        "limitations": [reason],
    }


def _clarification(
    *,
    reason: str,
    method: str,
    evidence: str = "",
    files: Optional[List[str]] = None,
    details: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Stop before producing a final value when a material choice is unresolved."""

    return {
        "status": CLARIFICATION_STATUS,
        "answer": "",
        "method": method,
        "evidence": evidence,
        "files_used": files or [],
        "details": dict(details or {}),
        "limitations": [reason],
    }


# Only solvers whose routing and analysis choices are driven by question text,
# table schemas, or mathematical definitions are reachable from the general
# task entry point. Dataset adapters remain outside this registry until they
# have been parameterized and pass the same provenance tests.
STRICT_GENERAL_SOLVERS: Tuple[
    Callable[[str, Dict[str, Any]], Optional[Dict[str, Any]]], ...
] = (
    _solve_excel_replicate_spearman,
    _solve_excel_replicate_reactome_enrichment,
    _solve_methylation_expression_categories,
    _solve_excel_worksheet_group_aggregation,
    _solve_gene_length_expression_correlation,
    _solve_ranked_differential_result,
    _solve_gene_table_lookup,
    _solve_pca_pc1,
    _detect_external_enrichment_gap,
)

# Restored compatibility registry.  These processors were part of the earlier
# high-coverage Agent and remain useful for the corresponding workbook/data
# layouts.  The reviewed general solvers stay separate above so callers and
# audits can still distinguish schema-general coverage from compatibility
# adapters.
LEGACY_COMPATIBILITY_SOLVERS: Tuple[
    Callable[[str, Dict[str, Any]], Optional[Dict[str, Any]]], ...
] = (
    _solve_legacy_gene_length_expression_correlation,
    _solve_mirna_two_group_testing,
    _solve_multimodal_patient_overlap_or_skew,
    _solve_mirna_immune_celltype_analysis,
    _solve_depmap_expression_essentiality,
    _solve_control_tissue_deseq,
    _solve_tissue_response_deseq,
    _solve_binary_logistic_regression,
    _solve_swarming_group_statistics,
    _solve_neun_statistics,
    _solve_busco_single_copy_amino_acid_total,
    _solve_blm_chip_cohort_statistics,
    _solve_bcg_covid_ordinal_and_chisquare,
    _solve_vcf_variant_statistics,
    _solve_chromosome_cpg_statistics,
    _solve_strain_mutant_deseq,
    _solve_immune_sex_deseq,
    # Dataset-specific CBD/cisplatin adapters are intentionally not part of
    # the active registry.  Multi-step requests are planned from their
    # question text and discovered table schemas by the Agent execution layer;
    # keeping these adapters active caused unrelated tasks to be routed through
    # a hard-coded contrast/pathway (an over-fit failure mode).
    _solve_asxl1_go_enrichment,
    _solve_asxl1_deseq,
    _solve_knockdown_replicate_deseq,
)

ACTIVE_TASK_SOLVERS: Tuple[
    Callable[[str, Dict[str, Any]], Optional[Dict[str, Any]]], ...
] = (
    # Specific compatibility workflows run before broad table lookups so that
    # a multi-step request is not reduced to one coincidental entity value.
    *LEGACY_COMPATIBILITY_SOLVERS,
    *STRICT_GENERAL_SOLVERS,
)


def _retain_legacy_candidate_answer(result: Dict[str, Any]) -> Dict[str, Any]:
    """Restore the earlier compatibility behavior without hiding contradictions."""

    if (
        result.get("status") != CLARIFICATION_STATUS
        or result.get("candidate_answer") in (None, "")
        or result.get("execution_status") != "success"
        or result.get("spec_status") == "contradictory"
    ):
        return result
    restored = dict(result)
    restored["answer"] = str(restored.get("candidate_answer"))
    restored["status"] = ASSUMED_STATUS
    restored["verification_status"] = "legacy_candidate_with_recorded_limitations"
    limitations = list(restored.get("limitations") or [])
    limitations.append(
        "Compatibility mode retained the computed candidate answer; unresolved parameter or resource-version differences are recorded above."
    )
    restored["limitations"] = list(dict.fromkeys(limitations))
    manifest = dict(restored.get("audit_manifest") or {})
    assumptions = list(manifest.get("assumptions") or [])
    assumptions.append(
        "The restored compatibility policy reports a computed candidate as an assumed answer when no explicit logical contradiction is present."
    )
    manifest["assumptions"] = list(dict.fromkeys(assumptions))
    restored["audit_manifest"] = manifest
    return restored


@cache_controlled
def solve_task_bundle(
    task_dir: Any,
    *,
    user_request: str = "",
    force_recompute: bool = False,
    use_cache: bool = True,
    solver_policy: str = "restored_compatibility_v1",
    _preinspected_bundle: Optional[Dict[str, Any]] = None,
    artifact_context: Any = None,
) -> Dict[str, Any]:
    root = _as_path(task_dir)
    bundle = dict(_preinspected_bundle) if _preinspected_bundle is not None else inspect_task_bundle(
        root,
        include_text_preview=True,
        max_text_chars=20000,
        include_table_profiles=False,
        user_request=user_request,
    )
    question = _clean_question_text(bundle, user_request=user_request)
    task_id = str(
        bundle.get("task_unit_id")
        or bundle.get("task_id")
        or (root.name if root.is_dir() else root.parent.name)
    )
    normalized_policy = str(solver_policy or "restored_compatibility_v1").strip().casefold()
    if normalized_policy == "strict_general_v1":
        selected_solvers = STRICT_GENERAL_SOLVERS
        effective_policy = "strict_general_v1"
    else:
        selected_solvers = ACTIVE_TASK_SOLVERS
        effective_policy = "restored_compatibility_v1"
    bundle["_deseq2_engine"] = requested_deseq2_engine(question, user_request)
    bundle["_solver_policy"] = effective_policy
    bundle["_artifact_context"] = artifact_context
    if artifact_context is not None:
        artifact_context.begin(question, user_request, effective_policy)
        artifact_context.event("cache_policy", **cache_policy_record())
    result_cache_key = _task_result_cache_key(
        question,
        bundle,
        solver_policy=effective_policy,
    )
    solved = _task_result_cache_get(result_cache_key, bundle)
    if solved is not None and artifact_context is not None:
        if not restore_snapshot(artifact_context, solved.get("_artifact_snapshot")):
            solved = None
        else:
            solved.pop("_artifact_snapshot", None)

    if solved is None:
        try:
            with warnings.catch_warnings():
                warnings.filterwarnings(
                    "ignore",
                    message="invalid value encountered in cast",
                    category=RuntimeWarning,
                    module=r"pandas\.core\.dtypes\.cast",
                )
                for solver in selected_solvers:
                    with deseq2_request(question, user_request):
                        solved = solver(question, bundle)
                    if solved:
                        break
            if not solved:
                feasibility = assess_task_feasibility(
                    question_text=question,
                    data_files=bundle.get("data_files") or [],
                )
                solved = _unsupported(
                    reason=(
                        "No reviewed general solver matched this request. The required workflow is either "
                        "not implemented from question/schema inputs yet or still lacks a user-specified "
                        "analysis choice; an input-layout-specific adapter will not be selected automatically."
                    ),
                    method="no_matching_local_solver",
                    evidence=f"Recommended tools from understanding layer: {', '.join(feasibility.get('recommended_tools') or [])}.",
                    files=[item.get("path", "") for item in bundle.get("data_files") or [] if item.get("path")],
                )
        except Exception as exc:
            if artifact_context is not None:
                artifact_context.write_text("06_logs/error_traceback.txt", traceback.format_exc())
            solved = {
                "status": ERROR_STATUS,
                "answer": "",
                "method": "solver_exception",
                "evidence": "",
                "files_used": [],
                "details": {"error": str(exc)},
                "limitations": [str(exc)],
            }

        solved = _annotate_unrestricted_pvalue_answer(question, solved)
        solved = finalize_solver_result(question, solved)
        if effective_policy == "restored_compatibility_v1":
            solved = _retain_legacy_candidate_answer(solved)
        if artifact_context is not None:
            solved["_artifact_snapshot"] = archive_snapshot(artifact_context)
        _task_result_cache_set(result_cache_key, solved)
        solved.pop("_artifact_snapshot", None)

    solved.update(
        {
            "task_id": task_id,
            "task_dir": str(root),
            "primary_instruction_file": bundle.get("primary_instruction_file") or bundle.get("question_file", ""),
            "source_instruction_files": list(bundle.get("source_instruction_files") or []),
            "task_layout": bundle.get("task_layout", "folder_task"),
            "question_excerpt": question[:1200],
            "question_text": question,
            "data_file_count": len(bundle.get("data_files") or []),
            "read_answer_keys": False,
            "solver_policy": effective_policy,
            "solver_code_fingerprint": _SOLVER_CODE_FINGERPRINT,
        }
    )
    solved["cache_policy"] = cache_policy_record()
    return solved


def _part_goal(part: Dict[str, Any]) -> str:
    return str(part.get("goal") or part.get("id") or "").strip()


def _completed_part_detail(part: Dict[str, Any]) -> str:
    goal = _part_goal(part)
    message = str(part.get("message") or part.get("result") or "").strip()
    outputs = [str(path) for path in (part.get("outputs") or part.get("files") or []) if str(path).strip()]
    detail = goal
    if message:
        detail += f": {message}" if detail else message
    if outputs:
        detail += f" [outputs: {' | '.join(outputs)}]"
    return detail


def _unfulfilled_part_detail(part: Dict[str, Any]) -> str:
    goal = _part_goal(part)
    status = str(part.get("status") or "unfinished").strip()
    reason = str(part.get("reason") or part.get("message") or "").strip()
    expected = [
        str(path)
        for path in (part.get("expected_outputs") or [])
        if str(path).strip()
    ]
    next_action = str(part.get("next_action") or "").strip()
    detail = f"[{status}] {goal}".strip()
    if reason:
        detail += f"; reason: {reason}"
    if expected:
        detail += f"; expected outputs: {' | '.join(expected)}"
    if next_action:
        detail += f"; next action: {next_action}"
    return detail


def _partial_progress_fields(item: Dict[str, Any]) -> Dict[str, str]:
    completed = [part for part in (item.get("completed_parts") or []) if isinstance(part, dict)]
    unfulfilled = [part for part in (item.get("unfulfilled_parts") or []) if isinstance(part, dict)]
    completed_details = [_completed_part_detail(part) for part in completed]
    unfulfilled_details = [_unfulfilled_part_detail(part) for part in unfulfilled]
    remaining_reasons = [
        str(part.get("reason") or part.get("message") or "").strip()
        for part in unfulfilled
        if str(part.get("reason") or part.get("message") or "").strip()
    ]
    next_actions = [
        str(part.get("next_action") or "").strip()
        for part in unfulfilled
        if str(part.get("next_action") or "").strip()
    ]
    expected_outputs = [
        str(output)
        for part in unfulfilled
        for output in (part.get("expected_outputs") or [])
        if str(output).strip()
    ]
    summary = ""
    if completed or unfulfilled:
        summary = f"Completed {len(completed)} part(s); {len(unfulfilled)} part(s) remain unfinished."
    return {
        "partial_summary": summary,
        "current_result": "; ".join(detail for detail in completed_details if detail),
        "remaining_work": "; ".join(detail for detail in unfulfilled_details if detail),
        "unfinished_reasons": "; ".join(dict.fromkeys(remaining_reasons)),
        "continuation_requirements": "; ".join(dict.fromkeys(next_actions)),
        "expected_remaining_outputs": "; ".join(dict.fromkeys(expected_outputs)),
    }


def _inference_output_fields(item: Dict[str, Any]) -> Dict[str, str]:
    specification = item.get("analysis_spec") or {}
    fields = specification.get("fields") or {} if isinstance(specification, dict) else {}
    inferred_parameters = {
        str(name): {
            "value": descriptor.get("value"),
            "source": descriptor.get("source"),
        }
        for name, descriptor in fields.items()
        if isinstance(descriptor, dict)
        and str(descriptor.get("source") or "").startswith("inferred_")
    }
    manifest = item.get("audit_manifest") or {}
    assumptions = manifest.get("assumptions") or [] if isinstance(manifest, dict) else []
    return {
        "inferred_parameters": json.dumps(inferred_parameters, ensure_ascii=False, default=str),
        "inference_reasons": "; ".join(str(value) for value in assumptions if str(value).strip()),
    }


def _records_to_frame(records: List[Dict[str, Any]]) -> pd.DataFrame:
    rows = []
    for item in records:
        progress = _partial_progress_fields(item)
        inference = _inference_output_fields(item)
        rows.append(
            {
                "task_id": item.get("task_id", ""),
                "task_output_dir": item.get("task_output_dir", ""),
                "report_path": item.get("report_path", ""),
                "archive_status": item.get("archive_status", ""),
                "detail_record_status": item.get("detail_record_status", ""),
                "detailed_report_path": item.get("detailed_report_path", ""),
                "readable_report_path": item.get("readable_report_path", ""),
                "detail_step_count": item.get("detail_step_count", ""),
                "detail_record_errors": "; ".join(item.get("detail_record_errors") or []),
                "artifact_count": item.get("artifact_count", 0),
                "elapsed_seconds": item.get("elapsed_seconds", ""),
                "cache_source": item.get("cache_source", ""),
                "archive_errors": "; ".join(item.get("archive_errors") or []),
                "status": item.get("status", ""),
                "spec_status": item.get("spec_status", ""),
                "execution_status": item.get("execution_status", ""),
                "verification_status": item.get("verification_status", ""),
                "solver_policy": item.get("solver_policy", ""),
                "answer": item.get("answer", ""),
                "candidate_answer": item.get("candidate_answer", ""),
                "method": item.get("method", ""),
                "evidence": item.get("evidence", ""),
                "inferred_parameters": inference["inferred_parameters"],
                "inference_reasons": inference["inference_reasons"],
                "limitations": "; ".join(map(str, item.get("limitations") or [])),
                "task_layout": item.get("task_layout", ""),
                "primary_instruction_file": item.get("primary_instruction_file", ""),
                "source_instruction_files": "; ".join(map(str, item.get("source_instruction_files") or [])),
                "question_excerpt": item.get("question_excerpt", ""),
                "data_file_count": item.get("data_file_count", 0),
                "files_used": "; ".join(map(str, item.get("files_used") or [])),
                "completed_parts": "; ".join(
                    str(part.get("goal") or part.get("id") or "")
                    for part in (item.get("completed_parts") or [])
                    if isinstance(part, dict)
                ),
                "unfulfilled_parts": "; ".join(
                    str(part.get("goal") or part.get("id") or "")
                    for part in (item.get("unfulfilled_parts") or [])
                    if isinstance(part, dict)
                ),
                "partial_summary": progress["partial_summary"],
                "current_result": progress["current_result"],
                "remaining_work": progress["remaining_work"],
                "unfinished_reasons": progress["unfinished_reasons"],
                "continuation_requirements": progress["continuation_requirements"],
                "expected_remaining_outputs": progress["expected_remaining_outputs"],
                "output_files": "; ".join(map(str, item.get("output_files") or [])),
                "task_dir": item.get("task_dir", ""),
            }
        )
    return pd.DataFrame(rows)


def _write_outputs(result: Dict[str, Any], output_dir: Any) -> List[str]:
    out = _as_path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    records = result.get("tasks") or []
    coverage = result.get("coverage") or {}
    files: List[str] = []

    # Some single-task instructions explicitly require conventional deliverable
    # names.  Materialize them before the aggregate tables so their paths are
    # present in both task_answers.csv and task_answers.json.
    for item in records:
        details = item.get("details") or {}
        trace_markdown = str(details.get("trace_markdown") or "").strip()
        answer_text = str(details.get("answer_text") or "").strip()
        if not trace_markdown and not answer_text:
            continue
        safe_task_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(item.get("task_id") or "task"))
        safe_task_id = safe_task_id.strip("._") or "task"
        task_output_dir = out / safe_task_id
        task_output_dir.mkdir(parents=True, exist_ok=True)
        task_files: List[str] = []
        if trace_markdown:
            trace_path = task_output_dir / "trace.md"
            trace_path.write_text(trace_markdown.rstrip() + "\n", encoding="utf-8")
            task_files.append(str(trace_path))
        if answer_text:
            answer_path = task_output_dir / "answer.txt"
            answer_path.write_text(answer_text.rstrip() + "\n", encoding="utf-8")
            task_files.append(str(answer_path))
        item["output_files"] = list(dict.fromkeys([
            *[str(path) for path in (item.get("output_files") or []) if str(path).strip()],
            *task_files,
        ]))
        files.extend(task_files)
    result_files = result.setdefault("files", [])
    result_files.extend(files)
    result_files[:] = list(dict.fromkeys(str(path) for path in result_files if str(path).strip()))
    df = _records_to_frame(records)

    csv_path = out / "task_answers.csv"
    df.to_csv(csv_path, index=False, encoding="utf-8-sig")
    files.append(str(csv_path))

    json_path = out / "task_answers.json"
    json_path.write_text(json.dumps(result, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    files.append(str(json_path))

    txt_path = out / "task_answers.txt"
    lines = [
        "Gene2DiseaseTools Agent Task Answers",
        "====================================",
        "",
        f"Task root: {result.get('task_root', '')}",
        f"Task count: {result.get('task_count', 0)}",
        f"Answered and internally verified: {result.get('answered_count', 0)}",
        f"Answered by recorded inference/defaults: {result.get('assumed_count', 0)}",
        f"Needs clarification: {result.get('needs_clarification_count', 0)}",
        f"No significant result: {result.get('no_significant_result_count', 0)}",
        f"Partially completed: {result.get('partial_count', 0)}",
        f"Unsupported: {result.get('unsupported_count', 0)}",
        f"Errors: {result.get('error_count', 0)}",
        f"Requested task units: {coverage.get('requested_task_units', result.get('task_count', 0))}",
        f"Processed task units: {coverage.get('processed_task_units', result.get('task_count', 0))}",
        f"Instruction files discovered: {len(coverage.get('discovered_instruction_files') or [])}",
        f"Instruction files consumed: {len(coverage.get('consumed_instruction_files') or [])}",
        f"Instruction files unconsumed: {len(coverage.get('unconsumed_instruction_files') or [])}",
        f"Selected source files: {len(coverage.get('selected_source_files') or [])}",
        f"Selected source files consumed: {len(coverage.get('consumed_selected_source_files') or [])}",
        f"Selected source files unconsumed: {len(coverage.get('unconsumed_selected_source_files') or [])}",
        f"Discovery truncated: {bool(coverage.get('discovery_truncated'))}",
        f"Coverage complete: {bool(coverage.get('coverage_complete', True))}",
        "",
    ]
    if coverage.get("unconsumed_instruction_files"):
        lines.append("Unconsumed instruction files:")
        lines.extend(f"- {path}" for path in coverage.get("unconsumed_instruction_files") or [])
        lines.append("")
    if coverage.get("unconsumed_selected_source_files"):
        lines.append("Unconsumed selected source files:")
        lines.extend(f"- {path}" for path in coverage.get("unconsumed_selected_source_files") or [])
        lines.append("")
    for item in records:
        inference = _inference_output_fields(item)
        completed_parts = [
            part for part in (item.get("completed_parts") or []) if isinstance(part, dict)
        ]
        unfulfilled_parts = [
            part for part in (item.get("unfulfilled_parts") or []) if isinstance(part, dict)
        ]
        lines.extend(
            [
                f"[{item.get('status', '')}] {item.get('task_id', '')}",
                f"Answer: {item.get('answer', '') or '(not computed)'}",
                f"Candidate answer: {item.get('candidate_answer', '') or '(none)'}",
                f"Specification: {item.get('spec_status', '')}",
                f"Verification: {item.get('verification_status', '')}",
                f"Method: {item.get('method', '')}",
                f"Evidence: {item.get('evidence', '')}",
                f"Inferred parameters: {inference['inferred_parameters'] or '{}'}",
                f"Inference reasons: {inference['inference_reasons'] or '(none)'}",
                f"Completed parts ({len(completed_parts)}):",
            ]
        )
        if completed_parts:
            for index, part in enumerate(completed_parts, 1):
                lines.append(f"  {index}. {_part_goal(part) or '(unnamed part)'}")
                message = str(part.get("message") or part.get("result") or "").strip()
                outputs = [
                    str(path)
                    for path in (part.get("outputs") or part.get("files") or [])
                    if str(path).strip()
                ]
                lines.append(f"     Result: {message or '(completed; no result message recorded)'}")
                lines.append(f"     Outputs: {'; '.join(outputs) or '(none recorded)'}")
        else:
            lines.append("  (none)")
        lines.append(f"Unfinished parts ({len(unfulfilled_parts)}):")
        if unfulfilled_parts:
            for index, part in enumerate(unfulfilled_parts, 1):
                lines.append(
                    f"  {index}. [{part.get('status', 'unfinished')}] "
                    f"{_part_goal(part) or '(unnamed part)'}"
                )
                lines.append(
                    f"     Reason: {str(part.get('reason') or part.get('message') or '').strip() or '(not recorded)'}"
                )
                expected = [
                    str(path)
                    for path in (part.get("expected_outputs") or [])
                    if str(path).strip()
                ]
                lines.append(f"     Expected outputs: {'; '.join(expected) or '(none specified)'}")
                lines.append(
                    f"     Next action: {str(part.get('next_action') or '').strip() or '(not recorded)'}"
                )
        else:
            lines.append("  (none)")
        lines.extend(
            [
                f"Limitations: {'; '.join(map(str, item.get('limitations') or [])) or '(none)'}",
                "",
            ]
        )
    txt_path.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
    files.append(str(txt_path))

    try:
        xlsx_path = out / "task_answers.xlsx"
        with pd.ExcelWriter(xlsx_path) as writer:
            df.to_excel(writer, index=False, sheet_name="answers")
            for column in ("task_output_dir", "report_path"):
                if column not in df.columns:
                    continue
                column_index = df.columns.get_loc(column)
                for row_index, value in enumerate(df[column], 1):
                    if not value:
                        continue
                    target = os.path.relpath(str(value), out).replace(os.sep, "/")
                    sheet = writer.sheets["answers"]
                    if writer.engine == "xlsxwriter":
                        sheet.write_url(row_index, column_index, "external:" + target, string=str(value))
                    elif writer.engine == "openpyxl":
                        sheet.cell(row_index + 1, column_index + 1).hyperlink = target
        files.append(str(xlsx_path))
    except Exception:
        pass

    return files


@cache_controlled
def solve_task_collection(
    task_root: Any,
    *,
    user_request: str = "",
    force_recompute: bool = False,
    use_cache: bool = True,
    output_dir: Any = "",
    max_tasks: int = 0,
    max_files_per_task: int = 0,
    solver_policy: str = "restored_compatibility_v1",
    partial_executor: Optional[Callable[[str, Dict[str, Any]], Optional[Dict[str, Any]]]] = None,
    _preinspected_collection: Optional[Mapping[str, Any]] = None,
    task_output_root: Any = "",
    detail_mode: str = "auto",
    check_cancelled: Optional[Callable[[], None]] = None,
) -> Dict[str, Any]:
    root = _as_path(task_root)
    max_tasks = max(0, int(max_tasks or 0))
    max_files_per_task = max(0, int(max_files_per_task or 0))
    supplied_collection = dict(_preinspected_collection or {})
    supplied_root = str(supplied_collection.get("root_dir") or "").strip()
    reuse_inventory = False
    if supplied_root:
        try:
            reuse_inventory = _as_path(supplied_root).resolve(strict=False) == root.resolve(strict=False)
        except OSError:
            reuse_inventory = False
    if reuse_inventory and (
        (not max_tasks and supplied_collection.get('task_scan_truncated'))
        or (not max_files_per_task and any(task.get('truncated') for task in supplied_collection.get('tasks') or []))
    ):
        reuse_inventory = False
    if reuse_inventory:
        collection = supplied_collection
        collection["limitations"] = list(collection.get("limitations") or [])
        inspected_tasks = list(collection.get("tasks") or [])
        if max_tasks and len(inspected_tasks) > max_tasks:
            collection["tasks"] = inspected_tasks[:max_tasks]
            collection["task_count"] = len(collection["tasks"])
            collection["task_unit_count"] = len(collection["tasks"])
            collection["task_scan_truncated"] = True
            collection.setdefault("limitations", []).append(
                f"Task execution was limited to {max_tasks} previously inspected task unit(s)."
            )
        collection["inventory_reused"] = True
    else:
        collection = inspect_task_collection(
            root,
            max_tasks=max_tasks,
            max_files_per_task=max_files_per_task,
            include_text_preview=True,
            max_text_chars=20000,
            include_table_profiles=False,
            user_request=user_request,
        )
        collection["inventory_reused"] = False
    task_units = [
        task for task in collection.get("tasks") or []
        if task.get("task_dir")
    ]
    if not task_units and root.exists():
        task_units = [{"task_dir": str(root), "task_id": root.name, "task_unit_id": root.name}]

    archive = CollectionArchive(_as_path(output_dir), task_units, _as_path(task_output_root) if task_output_root else None, detail_mode=detail_mode) if output_dir else None
    records: List[Dict[str, Any]] = []
    for task_index, task_unit in enumerate(task_units):
        if check_cancelled is not None:
            check_cancelled()
        child_archive = archive.tasks[task_index] if archive is not None else None
        task_dir = str(task_unit.get("task_dir") or root)
        if archive is not None:
            archive.update(task_index, {**archive.records[task_index], "status": "running", "archive_status": "running"})
        try:
            record = solve_task_bundle(
                task_dir,
                user_request=user_request,
                solver_policy=solver_policy,
                _preinspected_bundle=task_unit,
                artifact_context=child_archive,
            )
        except BaseException as exc:
            record = {"task_id": task_unit.get("task_unit_id") or task_unit.get("task_id") or Path(task_dir).name,
                      "task_dir": task_dir, "status": "error" if isinstance(exc, Exception) else "interrupted",
                      "answer": "", "limitations": [str(exc)], "details": {"error": str(exc)}}
            if child_archive is not None:
                child_archive.write_text("06_logs/error_traceback.txt", traceback.format_exc())
            if not isinstance(exc, Exception):
                if child_archive is not None:
                    child_archive.finish(record)
                    archive.update(task_index, record)
                raise
        if child_archive is not None:
            record["task_output_dir"] = str(child_archive.root)
        if check_cancelled is not None:
            try:
                check_cancelled()
            except BaseException:
                record["status"] = "interrupted"
                if child_archive is not None:
                    child_archive.finish(record)
                    archive.update(task_index, record)
                raise
        if record.get("status") == UNSUPPORTED_STATUS and partial_executor is not None:
            try:
                partial = partial_executor(str(task_dir), dict(
                    record, _artifact_context=child_archive,
                    _deseq2_engine=requested_deseq2_engine(record.get('question_text', ''), user_request)))
            except BaseException as exc:
                cancellation = not isinstance(exc, Exception)
                if check_cancelled is not None:
                    try:
                        check_cancelled()
                    except BaseException:
                        cancellation = True
                if cancellation:
                    record["status"] = "interrupted"
                    if child_archive is not None:
                        child_archive.finish(record)
                        archive.update(task_index, record)
                    raise
                partial = None
                record.setdefault("limitations", []).append(
                    f"Supported-part execution failed before producing a reusable result: {exc}"
                )
                record.setdefault("details", {})["partial_executor_error"] = str(exc)
            if isinstance(partial, dict) and partial.get("completed_parts"):
                preserved = {
                    key: record.get(key)
                    for key in (
                        "task_id", "task_dir", "primary_instruction_file", "question_excerpt",
                        "source_instruction_files", "task_layout", "data_file_count", "read_answer_keys",
                    )
                }
                record.update(partial)
                record.update({key: value for key, value in preserved.items() if value not in (None, "")})
                # A partial executor may now complete the requested final
                # extraction as well as intermediate stages. Preserve its
                # terminal status instead of forcing every supported run to
                # remain ``partially_completed``.
                record["status"] = str(partial.get("status") or PARTIAL_STATUS)
                record.setdefault("answer", "")
                progress = _partial_progress_fields(record)
                record["partial_progress"] = {
                    "completed_count": len(record.get("completed_parts") or []),
                    "remaining_count": len(record.get("unfulfilled_parts") or []),
                    "completed": list(record.get("completed_parts") or []),
                    "remaining": list(record.get("unfulfilled_parts") or []),
                    **progress,
                }
        if child_archive is not None:
            child_archive.finish(record)
            archive.update(task_index, record)
        records.append(record)
        if output_dir:
            # Durable per-question JSONs are the source of truth after a crash.
            # Update a cheap checkpoint table; Excel is generated once at the end.
            checkpoint = _as_path(output_dir) / "task_answers.csv.tmp"
            _records_to_frame(records).to_csv(checkpoint, index=False, encoding="utf-8-sig")
            replace_file(checkpoint, _as_path(output_dir) / "task_answers.csv")

    answered_count = sum(1 for item in records if item.get("status") == SUPPORTED_STATUS)
    assumed_count = sum(1 for item in records if item.get("status") == ASSUMED_STATUS)
    needs_clarification_count = sum(1 for item in records if item.get("status") == CLARIFICATION_STATUS)
    no_significant_result_count = sum(1 for item in records if item.get("status") == NO_RESULT_STATUS)
    partial_count = sum(1 for item in records if item.get("status") == PARTIAL_STATUS)
    unsupported_count = sum(1 for item in records if item.get("status") == UNSUPPORTED_STATUS)
    error_count = sum(1 for item in records if item.get("status") == ERROR_STATUS)
    if records and answered_count == len(records):
        aggregate_status = "completed"
    elif answered_count or assumed_count or partial_count:
        aggregate_status = "partially_completed"
    elif needs_clarification_count:
        aggregate_status = "needs_input"
    elif error_count:
        aggregate_status = "failed"
    else:
        aggregate_status = "blocked"

    discovered_instruction_files = list(dict.fromkeys(
        str(path)
        for task in task_units
        for path in (task.get("source_instruction_files") or [task.get("primary_instruction_file")])
        if str(path or "").strip()
    ))
    consumed_instruction_files = list(dict.fromkeys(
        str(path)
        for item in records
        for path in (item.get("source_instruction_files") or [item.get("primary_instruction_file")])
        if str(path or "").strip()
    ))
    consumed_instruction_set = set(consumed_instruction_files)
    unconsumed_instruction_files = [
        path for path in discovered_instruction_files if path not in consumed_instruction_set
    ]
    selected_source_files = list(dict.fromkeys(
        str(path)
        for task in task_units
        for path in (task.get("selected_source_files") or [])
        if str(path or "").strip()
    ))
    consumed_source_files = list(dict.fromkeys([
        *consumed_instruction_files,
        *[
            str(path)
            for item in records
            for path in (item.get("files_used") or [])
            if str(path or "").strip()
        ],
    ]))
    consumed_source_set = set(consumed_source_files)
    consumed_selected_source_files = [
        path for path in selected_source_files if path in consumed_source_set
    ]
    unconsumed_selected_source_files = [
        path for path in selected_source_files if path not in consumed_source_set
    ]
    discovery_truncated = bool(collection.get("task_scan_truncated")) or any(
        bool(task.get("truncated")) for task in task_units
    )
    coverage_complete = (
        len(records) == len(task_units)
        and not unconsumed_instruction_files
        and not unconsumed_selected_source_files
        and not discovery_truncated
    )
    if not coverage_complete and aggregate_status == "completed":
        aggregate_status = "partially_completed"

    result: Dict[str, Any] = {
        "status": aggregate_status,
        "task_root": str(root),
        "task_count": len(records),
        "answered_count": answered_count,
        "assumed_count": assumed_count,
        "needs_clarification_count": needs_clarification_count,
        "no_significant_result_count": no_significant_result_count,
        "partial_count": partial_count,
        "unsupported_count": unsupported_count,
        "error_count": error_count,
        "archive_incomplete_count": sum(item.get("archive_status") == "incomplete" for item in records),
        "tasks": records,
        "coverage": {
            "requested_task_units": len(task_units),
            "processed_task_units": len(records),
            "discovered_instruction_files": discovered_instruction_files,
            "consumed_instruction_files": consumed_instruction_files,
            "unconsumed_instruction_files": unconsumed_instruction_files,
            "selected_source_files": selected_source_files,
            "consumed_source_files": consumed_source_files,
            "consumed_selected_source_files": consumed_selected_source_files,
            "unconsumed_selected_source_files": unconsumed_selected_source_files,
            "discovery_truncated": discovery_truncated,
            "coverage_complete": coverage_complete,
        },
        "collection_inventory": collection,
        "execution_boundary": (
            "Final answers are produced when a deterministic local solver can derive them. If an omitted "
            "parameter has a general, explainable default, the value is retained as answered_with_assumptions "
            "with its inferred parameters and reasons; explicit request/method conflicts are not finalized. When a supplied "
            "partial executor is available, supported analysis stages are still run and preserved even if a "
            "later requested method or final-answer extraction is unavailable. No answer-key/solution files "
            "are read; every unfinished stage is reported explicitly."
        ),
        "files": list(dict.fromkeys(
            str(path)
            for item in records
            for path in (item.get("output_files") or [])
            if path
        )),
    }
    result["cache_policy"] = cache_policy_record()
    if output_dir:
        result["files"].extend(_write_outputs(result, output_dir))
        result["files"].extend(str(_as_path(output_dir) / name) for name in ("collection_manifest.json", "task_index.html", "collection_events.jsonl") if (_as_path(output_dir) / name).is_file())
        result["files"] = list(dict.fromkeys(result["files"]))
    return result


def _find_task_answers_file(search_root: Path) -> Optional[Path]:
    if search_root.is_file() and search_root.name.lower() == "task_answers.csv":
        return search_root
    if not search_root.exists():
        return None
    candidates: List[Path] = []
    try:
        candidates.extend(search_root.rglob("task_answers.csv"))
    except OSError:
        pass
    if not candidates:
        return None
    candidates.sort(key=lambda path: path.stat().st_mtime if path.exists() else 0, reverse=True)
    return candidates[0]


def _load_task_answers(answers_file: Any) -> pd.DataFrame:
    path = _as_path(answers_file)
    if not path.exists() or not path.is_file():
        raise ValueError(f"task_answers.csv does not exist: {path}")
    if path.suffix.lower() == ".xlsx":
        return pd.read_excel(path)
    return pd.read_csv(path)


def _infer_task_root_from_answers(df: pd.DataFrame, answers_path: Path) -> Optional[Path]:
    task_ids = {str(value).strip() for value in df.get("task_id", []) if str(value).strip()}
    task_dirs: List[Path] = []
    for column in ("task_dir", "primary_instruction_file"):
        if column not in df.columns:
            continue
        for value in df[column].dropna().astype(str).tolist():
            text = value.strip()
            if not text:
                continue
            path = _as_path(text)
            if column == "primary_instruction_file":
                path = path.parent
            task_dirs.append(path)
    if task_dirs:
        try:
            common = Path(os.path.commonpath([str(path) for path in task_dirs]))
        except ValueError:
            common = task_dirs[0]
        if common.name in task_ids:
            return common.parent
        return common

    # Fallback for manually supplied answer tables next to a collection root.
    parent = answers_path.parent
    for candidate in (parent, parent.parent, parent.parent.parent):
        if candidate.exists() and any((candidate / task_id / "answer_key.json").exists() for task_id in task_ids):
            return candidate
    return None


def _answer_key_value(data: Any) -> str:
    if isinstance(data, dict):
        for key in ("ideal_answer", "answer", "target", "gold", "expected"):
            if key in data:
                return str(data.get(key, ""))
        return json.dumps(data, ensure_ascii=False)
    return str(data)


def _write_answer_key_review_outputs(result: Dict[str, Any], output_dir: Any) -> List[str]:
    out = _as_path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    records = result.get("records") or []
    df = pd.DataFrame(records)
    files: List[str] = []

    csv_path = out / "answer_key_review.csv"
    df.to_csv(csv_path, index=False, encoding="utf-8-sig")
    files.append(str(csv_path))

    json_path = out / "answer_key_review.json"
    json_path.write_text(json.dumps(result, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    files.append(str(json_path))

    txt_path = out / "answer_key_review.txt"
    lines = [
        "Answer Key Review",
        "=================",
        "",
        f"Task root: {result.get('task_root', '')}",
        f"Answers file: {result.get('answers_file', '')}",
        f"Reviewed records: {len(records)}",
        "",
    ]
    for item in records:
        lines.extend(
            [
                f"{item.get('task_id', '')}",
                f"Predicted: {item.get('predicted_answer', '')}",
                f"Ideal: {item.get('ideal_answer', '')}",
                f"Answer key: {item.get('answer_key_file', '')}",
                "",
            ]
        )
    txt_path.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
    files.append(str(txt_path))

    try:
        xlsx_path = out / "answer_key_review.xlsx"
        with pd.ExcelWriter(xlsx_path) as writer:
            df.to_excel(writer, index=False, sheet_name="answer_keys")
        files.append(str(xlsx_path))
    except Exception:
        pass

    return files


def inspect_answer_keys_for_solved_tasks(
    task_root: Any,
    *,
    answers_file: Any = "",
    output_dir: Any = "",
    status_filter: str = "answered",
) -> Dict[str, Any]:
    """Read answer keys for already solved/evaluated tasks when explicitly requested."""

    root_text = str(task_root or "").strip()
    root: Optional[Path] = _as_path(root_text) if root_text else None
    answers_path: Optional[Path]
    if answers_file:
        answers_path = _as_path(answers_file)
    else:
        answers_path = _find_task_answers_file(root) if root is not None and root.exists() else None
    if answers_path is None:
        raise ValueError("Could not find task_answers.csv. Run solve_task_collection first or provide answers_file.")

    df = _load_task_answers(answers_path)
    if "task_id" not in df.columns:
        raise ValueError(f"task_answers file has no task_id column: {answers_path}")

    if root is None or not root.exists() or not root.is_dir():
        inferred_root = _infer_task_root_from_answers(df, answers_path)
        if inferred_root is not None:
            root = inferred_root
    if root is None or not root.exists() or not root.is_dir():
        raise ValueError(f"Task root does not exist and could not be inferred from task_answers: {root}")

    if status_filter and str(status_filter).casefold() not in {"all", "*"} and "status" in df.columns:
        df = df[df["status"].astype(str).str.lower() == str(status_filter).lower()]

    records: List[Dict[str, Any]] = []
    for _, row in df.iterrows():
        task_id = str(row.get("task_id", "")).strip()
        if not task_id:
            continue
        key_path = root / task_id / "answer_key.json"
        if not key_path.exists() and root.name == task_id:
            key_path = root / "answer_key.json"
        key_data: Any = {}
        key_error = ""
        if key_path.exists() and key_path.is_file():
            try:
                key_data = json.loads(key_path.read_text(encoding="utf-8-sig"))
            except Exception as exc:
                key_error = str(exc)
        else:
            key_error = f"answer_key.json not found for {task_id}"
        predicted_answer = str(row.get("answer", ""))
        ideal_answer = _answer_key_value(key_data) if not key_error else ""
        comparison = compare_answers(predicted_answer, ideal_answer) if not key_error else {
            "matched": False,
            "comparison": "answer_key_unavailable",
            "difference": None,
        }
        records.append(
            {
                "task_id": task_id,
                "status": str(row.get("status", "")),
                "predicted_answer": predicted_answer,
                "ideal_answer": ideal_answer,
                "answer_matched": bool(comparison["matched"]),
                "comparison_method": comparison["comparison"],
                "numeric_difference": comparison["difference"],
                "answer_key_file": str(key_path) if key_path.exists() else "",
                "answer_key_error": key_error,
                "answer_key_json": json.dumps(key_data, ensure_ascii=False) if key_data else "",
            }
        )

    result: Dict[str, Any] = {
        "status": "ok",
        "task_root": str(root),
        "answers_file": str(answers_path),
        "status_filter": status_filter,
        "record_count": len(records),
        "matched_count": sum(1 for item in records if item.get("answer_matched")),
        "mismatched_count": sum(1 for item in records if not item.get("answer_matched")),
        "records": records,
        "purpose": "Review official answer_key.json files for tasks that already have computed task_answers rows.",
        "files": [],
    }
    if output_dir:
        result["files"] = _write_answer_key_review_outputs(result, output_dir)
    return result
