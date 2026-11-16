"""Read-only task-understanding helpers for Gene2DiseaseTools Agent.

These helpers intentionally do not execute analysis code, run shell commands,
write to user data folders, or read hidden answer keys. They only read
user-provided task text and list nearby data files so the Agent can choose
existing Gene2DiseaseTools workflows more reliably.
"""

from __future__ import annotations

import json
import hashlib
import fnmatch
import os
import re
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional

from .requirement_parser import (
    parse_requirement_spec,
    requirement_spec_to_legacy_intent,
    strip_optional_companion_references,
)
from .source_resolver import resolve_input_sources
from .table_inspection import inspect_tabular_file, read_tabular_tables, select_tabular_table


TEXT_EXTENSIONS = {
    ".txt", ".md", ".markdown", ".rst", ".json", ".jsonl",
    ".yaml", ".yml", ".toml", ".ini", ".cfg", ".conf", ".log",
}
TABLE_EXTENSIONS = {".csv", ".tsv", ".xlsx", ".xls", ".xlxs", ".gmt"}
STRUCTURED_DATA_EXTENSIONS = {
    ".zip", ".gz", ".bz2", ".xz", ".tar",
    ".fa", ".faa", ".fna", ".fasta", ".fastq", ".fq",
    ".bam", ".sam", ".vcf", ".bcf", ".bed", ".gff", ".gff3", ".gtf",
    ".rds", ".rda", ".rdata", ".parquet", ".feather", ".h5", ".hdf5", ".h5ad",
    ".tree", ".treefile", ".nwk", ".newick",
}
TASK_TEXT_NAMES = {
    "question.txt",
    "question.md",
    "questions.txt",
    "questions.md",
    "readme.txt",
    "readme.md",
    "prompt.txt",
    "prompt.md",
    "prompts.txt",
    "prompts.md",
    "task.txt",
    "task.md",
    "tasks.txt",
    "tasks.md",
    "instructions.txt",
    "instructions.md",
    "instruction.txt",
    "instruction.md",
    "description.txt",
    "description.md",
    "objective.txt",
    "objective.md",
    "request.txt",
    "request.md",
    "requirements.txt",
    "requirements.md",
    "problem.txt",
    "problem.md",
    "analysis.txt",
    "analysis.md",
    "notes.txt",
    "notes.md",
    "brief.txt",
    "brief.md",
}
TASK_TEXT_STEM_PRIORITY = (
    "question", "questions", "prompt", "prompts", "task", "tasks",
    "instruction", "instructions", "request", "requirements", "objective",
    "problem", "description", "readme", "brief", "analysis", "notes",
)
TASK_TEXT_HINTS = {
    "question", "prompt", "task", "instruction", "description", "objective",
    "request", "requirement", "problem", "analysis", "readme", "note", "brief",
    "todo", "goal", "spec",
}
ANSWER_KEY_NAMES = {
    "answer.md", "answer.txt", "answer.json",
    "answer_key.json", "answers.json", "solution.json", "target.json",
}
ANSWER_KEY_HINTS = {
    "answer_key", "answer-key", "answers", "solution", "solutions",
    "target", "gold", "ground_truth", "ground-truth", "expected",
}
OUTPUT_DIR_NAMES = {
    "01_inputs", "02_results", "03_figures", "04_parameters",
    "05_reports", "06_logs", "07_tasks", "99_other", "__pycache__",
    ".git", ".idea", ".vscode", ".pytest_cache", ".mypy_cache",
    "node_modules", "_biomedagent_runs", "tests", "test", "__tests__",
}
DEFAULT_MAX_TEXT_CHARS = 20000
DEFAULT_MAX_BUNDLE_FILES = 0  # zero means inventory all selected files
DEFAULT_MAX_COLLECTION_TASKS = 0  # zero means discover all selected tasks
DEFAULT_MAX_PROFILE_FILES = 100
GENE2DISEASE_EXECUTION_TOOLS = {
    "inspect_table_columns",
    "query_result_table",
    "auto_analyze_dataset",
    "run_pvalue_analysis",
    "run_gene_cox_analysis",
    "run_joint_pca_analysis",
    "run_robust_rank_aggregation",
    "combine_differential_pvalues",
    "meta_analyze_differential_results",
    "run_rna_protein_spearman",
    "integrate_multiomics_results",
    "run_pathway_enrichment",
    "run_pathway_crosstalk",
    "run_metabolite_msea",
    "query_reactome",
    "query_gene_list",
    "search_single_gene",
    "generate_visualization_plot",
    "compose_figure_panels",
    "create_custom_plot_template",
}


def _as_path(value: Any) -> Path:
    if value in (None, ""):
        raise ValueError("A file or directory path is required.")
    text = str(value).strip().strip('"').strip("'")
    if text.lower().startswith("file:"):
        text = text.split(":", 1)[1].strip().strip('"').strip("'")
    return Path(os.path.normpath(text))


def normalize_path_list(value: Any) -> List[str]:
    if value in (None, ""):
        return []
    if isinstance(value, (list, tuple, set)):
        paths: List[str] = []
        for item in value:
            paths.extend(normalize_path_list(item))
        return paths

    raw = str(value).replace("\r\n", "\n").replace("\r", "\n")
    paths = []
    seen = set()
    for part in raw.replace("\n", ";").split(";"):
        cleaned = part.strip().strip('"').strip("'")
        if cleaned.lower().startswith("file:"):
            cleaned = cleaned.split(":", 1)[1].strip().strip('"').strip("'")
        if not cleaned:
            continue
        path = os.path.normpath(cleaned)
        key = os.path.normcase(os.path.abspath(path))
        if key not in seen:
            paths.append(path)
            seen.add(key)
    return paths


def _normalized_name_parts(name: str) -> List[str]:
    stem = Path(str(name or "")).stem.lower()
    return [part for part in re.split(r"[^a-z0-9\u4e00-\u9fff]+", stem) if part]


def _is_answer_key_name(name: str) -> bool:
    lower = str(name or "").lower()
    stem = Path(lower).stem
    if lower in ANSWER_KEY_NAMES:
        return True
    if stem in {"answer", "reference_answer", "reference-answer", "gold_answer", "gold-answer"}:
        return True
    strong_hints = ANSWER_KEY_HINTS - {"target"}
    if any(hint in stem for hint in strong_hints):
        return True
    if re.fullmatch(r"target(?:[-_ ]?(?:answer|answers|value|values|output|outputs))?", stem):
        return True
    return False


def _is_instruction_like_name(name: str) -> bool:
    lower = str(name or "").lower()
    if lower in TASK_TEXT_NAMES:
        return True
    if re.fullmatch(
        r"(?:question|questions|task|tasks|prompt|prompts|request|requests|problem|problems|instruction|instructions)[-_ ]*\d+",
        Path(lower).stem,
    ):
        return True
    parts = set(_normalized_name_parts(lower))
    if parts.intersection(TASK_TEXT_HINTS):
        return True
    if any(hint in lower for hint in ("readme", "说明", "任务", "问题", "需求", "提示", "描述")):
        return True
    return False


def _looks_like_decodable_text(path: Path, *, max_bytes: int = 4096) -> bool:
    try:
        raw = path.read_bytes()[:max_bytes]
    except OSError:
        return False
    if not raw:
        return True
    if b"\x00" in raw:
        return False
    text, _ = _decode_text(raw)
    if not text:
        return False
    control_count = sum(1 for ch in text if ord(ch) < 32 and ch not in "\r\n\t")
    return control_count / max(len(text), 1) < 0.05


def _looks_like_delimited_text_table(path: Path, *, max_lines: int = 8) -> bool:
    if path.suffix.lower() not in {".txt", ".tsv", ".csv"}:
        return False
    try:
        raw = path.read_bytes()[:32768]
    except OSError:
        return False
    if not raw or b"\x00" in raw:
        return False
    text, _ = _decode_text(raw)
    lines = [line for line in text.splitlines() if line.strip()][:max_lines]
    if len(lines) < 2:
        return False
    for delim in ("\t", ",", ";"):
        counts = [len(line.split(delim)) for line in lines if delim in line]
        if len(counts) >= 2 and min(counts) >= 2 and max(counts) - min(counts) <= 1:
            return True
    # Some count matrices are exported as fixed-width/aligned text with two
    # or more spaces between fields instead of tabs.  Treat them as tables
    # only when several rows have a stable field count, which avoids
    # classifying ordinary prose as a matrix.
    if any(re.search(r"\s{2,}", line) for line in lines):
        whitespace_counts = [len(re.split(r"\s+", line.strip())) for line in lines]
        if (
            len(whitespace_counts) >= 2
            and min(whitespace_counts) >= 2
            and max(whitespace_counts) - min(whitespace_counts) <= 1
        ):
            return True
    return False


def is_answer_key_path(path: Any) -> bool:
    return _is_answer_key_name(_as_path(path).name)


def is_task_text_path(path: Any) -> bool:
    p = _as_path(path)
    if is_answer_key_path(p):
        return False
    if p.suffix.lower() in TEXT_EXTENSIONS and _is_instruction_like_name(p.name):
        return True
    if p.suffix.lower() in TEXT_EXTENSIONS and any(parent.name.casefold() == "data" for parent in p.parents):
        return False
    if p.suffix.lower() in TEXT_EXTENSIONS and not _looks_like_delimited_text_table(p):
        return True
    return False


def is_table_like_path(path: Any) -> bool:
    p = _as_path(path)
    ext = p.suffix.lower()
    if ext in TABLE_EXTENSIONS:
        return True
    if ext == ".txt" and not is_task_text_path(p):
        return _looks_like_delimited_text_table(p)
    return False


def _decode_text(raw: bytes) -> tuple[str, str]:
    for encoding in ("utf-8-sig", "utf-8", "gb18030", "cp1252"):
        try:
            return raw.decode(encoding), encoding
        except UnicodeDecodeError:
            continue
    return raw.decode("utf-8", errors="replace"), "utf-8-replace"


def read_text_file(
    file_path: Any,
    *,
    max_chars: int = DEFAULT_MAX_TEXT_CHARS,
    start: int = 0,
) -> Dict[str, Any]:
    path = _as_path(file_path)
    if not path.exists() or not path.is_file():
        raise ValueError(f"Text file does not exist: {path}")
    if is_answer_key_path(path):
        raise ValueError("Refusing to read answer key files during task execution.")
    if path.suffix.lower() not in TEXT_EXTENSIONS and not _looks_like_decodable_text(path):
        raise ValueError(
            f"read_text_file only reads decodable text/instruction files. Received: {path.suffix or '(no extension)'}"
        )

    max_chars = max(1, min(int(max_chars or DEFAULT_MAX_TEXT_CHARS), 200000))
    start = max(0, int(start or 0))
    raw = path.read_bytes()
    text, encoding = _decode_text(raw)
    end = min(len(text), start + max_chars)
    content = text[start:end]
    return {
        "file_path": str(path),
        "file_name": path.name,
        "extension": path.suffix.lower(),
        "size_bytes": path.stat().st_size,
        "encoding": encoding,
        "start": start,
        "max_chars": max_chars,
        "returned_chars": len(content),
        "total_chars": len(text),
        "line_count_total": text.count("\n") + (1 if text else 0),
        "truncated": end < len(text),
        "content": content,
        "content_hash_sha256": hashlib.sha256(raw).hexdigest(),
        "full_content_read": True,
        "read_only": True,
    }


def read_text_files(
    file_paths: Any,
    *,
    pattern: str = "*.txt",
    recursive: bool = False,
    per_file_max_chars: int = DEFAULT_MAX_TEXT_CHARS,
    total_context_budget: int = 80000,
    source_bindings: Optional[Iterable[Mapping[str, Any]]] = None,
) -> Dict[str, Any]:
    """Read every selected text source and report file-level coverage.

    The complete byte stream is decoded locally for every file.  ``content`` is
    bounded for model context, while total size, line count, hash, and truncation
    status make it impossible to confuse a preview with a complete payload.
    """

    requested_inputs = normalize_path_list(file_paths)
    candidates: List[Path] = []
    seen = set()

    def add(path: Path) -> None:
        try:
            key = os.path.normcase(os.path.abspath(str(path)))
        except OSError:
            key = os.path.normcase(str(path))
        if key in seen:
            return
        seen.add(key)
        candidates.append(path)

    for value in requested_inputs:
        path = _as_path(value)
        if path.is_dir():
            iterator = path.rglob(pattern or "*.txt") if recursive else path.glob(pattern or "*.txt")
            try:
                for child in iterator:
                    if not child.is_file():
                        continue
                    try:
                        relative_parts = child.relative_to(path).parts[:-1]
                    except ValueError:
                        relative_parts = ()
                    if any(str(part).casefold() in OUTPUT_DIR_NAMES for part in relative_parts):
                        continue
                    add(child)
            except OSError:
                continue
        else:
            add(path)

    candidates.sort(key=lambda item: _natural_sort_key(str(item)))
    total_context_budget = max(0, int(total_context_budget or 0))
    remaining_context = total_context_budget
    bindings_by_path: Dict[str, List[Dict[str, Any]]] = {}
    for binding in source_bindings or []:
        if not isinstance(binding, Mapping):
            continue
        bound_path = str(binding.get("resolved_path") or "").strip()
        if not bound_path:
            continue
        key = os.path.normcase(os.path.abspath(os.path.normpath(bound_path)))
        bindings_by_path.setdefault(key, []).append(dict(binding))
    documents: List[Dict[str, Any]] = []
    failures: List[Dict[str, Any]] = []
    consumed_paths: List[str] = []
    for path in candidates:
        try:
            result = read_text_file(path, max_chars=per_file_max_chars)
            content = str(result.get("content") or "")
            context_content = content[:remaining_context] if remaining_context else ""
            remaining_context = max(0, remaining_context - len(context_content))
            result["content"] = context_content
            result["content_in_context_chars"] = len(context_content)
            result["context_truncated"] = len(context_content) < int(result.get("returned_chars") or 0)
            result["read_status"] = "complete"
            binding_key = os.path.normcase(os.path.abspath(os.path.normpath(str(path))))
            result["source_bindings"] = bindings_by_path.get(binding_key, [])
            result["declared_roles"] = list(dict.fromkeys(
                str(binding.get("role") or "custom")
                for binding in result["source_bindings"]
            ))
            documents.append(result)
            consumed_paths.append(str(path))
        except Exception as exc:
            failures.append({"file_path": str(path), "status": "failed", "error": str(exc)})

    requested_count = len(candidates)
    read_count = len(documents)
    coverage_complete = requested_count == read_count and not failures
    return {
        "requested_inputs": requested_inputs,
        "pattern": pattern or "*.txt",
        "recursive": bool(recursive),
        "requested_count": requested_count,
        "read_count": read_count,
        "failed_count": len(failures),
        "coverage_complete": coverage_complete,
        "consumed_paths": consumed_paths,
        "documents": documents,
        "failures": failures,
        "source_bindings": [dict(binding) for binding in source_bindings or [] if isinstance(binding, Mapping)],
        "context_budget": total_context_budget,
        "context_chars_used": total_context_budget - remaining_context,
        "read_only": True,
    }


def classify_input_file(path: Any) -> Dict[str, Any]:
    p = _as_path(path)
    ext = p.suffix.lower()
    name = p.name.lower()
    if p.is_dir():
        kind = "directory"
        readable_by = ["inspect_task_collection", "inspect_task_bundle"]
        role = "task_bundle_or_collection_directory"
    elif _is_answer_key_name(name):
        kind = "answer_key_excluded"
        readable_by = []
        role = "excluded_answer_key"
    elif is_task_text_path(p):
        kind = "task_text"
        readable_by = ["read_text_file"]
        role = "instruction_or_readme"
    elif ext in TABLE_EXTENSIONS or is_table_like_path(p):
        kind = "table_data"
        readable_by = ["inspect_table_columns", "auto_analyze_dataset"]
        role = "data_table"
    elif ext in STRUCTURED_DATA_EXTENSIONS or (
        ext in TEXT_EXTENSIONS and any(parent.name.casefold() == "data" for parent in p.parents)
    ):
        kind = "structured_data"
        readable_by = ["format_specific_read_only_adapter"]
        role = "non_tabular_scientific_data"
    elif ext in TEXT_EXTENSIONS or _looks_like_decodable_text(p):
        kind = "task_text"
        readable_by = ["read_text_file"]
        role = "text_document"
    else:
        kind = "unsupported"
        readable_by = []
        role = "unknown"

    return {
        "path": str(p),
        "name": p.name,
        "extension": ext,
        "exists": p.exists(),
        "is_file": p.is_file(),
        "is_dir": p.is_dir(),
        "size_bytes": p.stat().st_size if p.exists() and p.is_file() else None,
        "kind": kind,
        "role": role,
        "readable_by": readable_by,
    }


def _file_info_key(item: Dict[str, Any]) -> str:
    path = str(item.get("path") or "")
    return os.path.normcase(os.path.abspath(path)) if path else ""


def _dedupe_file_infos(items: Iterable[Dict[str, Any]]) -> List[Dict[str, Any]]:
    output: List[Dict[str, Any]] = []
    seen = set()
    for item in items:
        if not isinstance(item, dict):
            continue
        key = _file_info_key(item) or f"anonymous:{len(output)}"
        if key in seen:
            continue
        seen.add(key)
        output.append(item)
    return output


def _profile_text_file_info(item: Dict[str, Any], *, max_chars: int = 4000) -> Dict[str, Any]:
    enriched = dict(item)
    try:
        result = read_text_file(enriched.get("path"), max_chars=max_chars)
        content = result.get("content", "")
        headings = []
        for line in content.splitlines():
            stripped = line.strip()
            if not stripped:
                continue
            if stripped.startswith("#") or stripped.endswith(":") or stripped.endswith("："):
                headings.append(stripped[:200])
            if len(headings) >= 20:
                break
        enriched["content_profile"] = {
            "encoding": result.get("encoding", ""),
            "line_count_total": result.get("line_count_total", 0),
            "total_chars": result.get("total_chars", 0),
            "returned_chars": result.get("returned_chars", 0),
            "truncated": bool(result.get("truncated")),
            "content_preview": content,
            "headings": headings,
            "task_signals": _question_terms(content),
            "useful_information": (
                "Instruction text can define the analysis goal, expected output, "
                "filters, grouping, identifiers, and method constraints."
            ),
            "read_only": True,
        }
    except Exception as exc:
        enriched["content_profile_error"] = str(exc)
    return enriched


def _profile_table_file_infos(
    items: Iterable[Dict[str, Any]],
    *,
    user_request: str = "",
    max_files: int = DEFAULT_MAX_PROFILE_FILES,
    max_preview_rows: int = 5,
) -> tuple[List[Dict[str, Any]], List[Dict[str, Any]], bool]:
    """Attach bounded but all-table content profiles to table file metadata."""

    max_files = max(1, min(int(max_files or DEFAULT_MAX_PROFILE_FILES), 2000))
    profiles: List[Dict[str, Any]] = []
    errors: List[Dict[str, Any]] = []
    cache: Dict[str, Dict[str, Any]] = {}
    table_items = [dict(item) for item in _dedupe_file_infos(items)]
    truncated = len(table_items) > max_files
    for index, item in enumerate(table_items):
        if index >= max_files:
            item["content_profile_skipped"] = "profile_file_limit_reached"
            profiles.append(item)
            continue
        path = item.get("path", "")
        key = _file_info_key(item)
        try:
            profile = item.get("content_profile") or cache.get(key)
            if profile is None:
                profile = inspect_tabular_file(
                    path,
                    user_request=user_request,
                    max_preview_rows=max_preview_rows,
                )
                cache[key] = profile
            item["content_profile"] = profile
            item["table_count"] = profile.get("table_count", 0)
            item["worksheet_count"] = profile.get("worksheet_count", 0)
            item["worksheet_names"] = profile.get("worksheet_names") or []
            item["recommended_table"] = profile.get("recommended_table") or {}
            item["useful_information"] = profile.get("useful_information") or []
        except Exception as exc:
            error = {"path": str(path), "error": str(exc)}
            item["content_profile_error"] = str(exc)
            errors.append(error)
        profiles.append(item)
    return profiles, errors, truncated


def _summarize_content_understanding(
    table_files: Iterable[Dict[str, Any]],
    task_text_files: Iterable[Dict[str, Any]],
) -> Dict[str, Any]:
    unique_table_files = _dedupe_file_infos(table_files)
    table_count = 0
    worksheet_count = 0
    inferred_types: Dict[str, int] = {}
    useful: List[Dict[str, Any]] = []
    recommended_tables: List[Dict[str, Any]] = []
    profile_errors: List[Dict[str, Any]] = []
    for item in unique_table_files:
        profile = item.get("content_profile") or {}
        table_count += int(profile.get("table_count") or 0)
        worksheet_count += int(profile.get("worksheet_count") or 0)
        if item.get("content_profile_error"):
            profile_errors.append({"path": item.get("path", ""), "error": item.get("content_profile_error")})
        if profile.get("recommended_table"):
            recommended_tables.append({
                "file_path": item.get("path", ""),
                **profile.get("recommended_table", {}),
            })
        for table in profile.get("tables") or []:
            for table_type in table.get("inferred_table_types") or []:
                inferred_types[table_type] = inferred_types.get(table_type, 0) + 1
            if table.get("useful_columns") or table.get("leading_notes"):
                useful.append({
                    "file_path": item.get("path", ""),
                    "table_name": table.get("table_name", ""),
                    "sheet_name": table.get("sheet_name", ""),
                    "inferred_table_types": table.get("inferred_table_types") or [],
                    "useful_columns": table.get("useful_columns") or [],
                    "leading_notes": table.get("leading_notes") or [],
                })
    text_profiles = [
        {
            "file_path": item.get("path", ""),
            "headings": (item.get("content_profile") or {}).get("headings") or [],
            "task_signals": (item.get("content_profile") or {}).get("task_signals") or {},
        }
        for item in _dedupe_file_infos(task_text_files)
        if item.get("content_profile")
    ]
    return {
        "profiled_file_count": sum(
            1 for item in unique_table_files if item.get("content_profile")
        ) + len(text_profiles),
        "table_count": table_count,
        "worksheet_count": worksheet_count,
        "inferred_table_type_counts": inferred_types,
        "recommended_tables": recommended_tables,
        "useful_information": useful,
        "text_file_insights": text_profiles,
        "profile_errors": profile_errors,
        "all_detected_tables_profiled": (
            not profile_errors
            and not any(item.get("content_profile_skipped") for item in unique_table_files)
            and all(bool(item.get("content_profile")) for item in unique_table_files)
        ),
    }


def _find_first_existing(root: Path, names: Iterable[str]) -> Optional[Path]:
    for name in names:
        direct = root / name
        if direct.exists() and direct.is_file():
            return direct
    lower_names = {name.lower() for name in names}
    try:
        for child in root.iterdir():
            if child.is_file() and child.name.lower() in lower_names:
                return child
    except OSError:
        return None
    return None


def _find_answer_key_file(root: Path) -> Optional[Path]:
    try:
        for child in root.iterdir():
            if child.is_file() and _is_answer_key_name(child.name):
                return child
    except OSError:
        return None
    try:
        for child in root.rglob("*"):
            if child.is_file() and _is_answer_key_name(child.name):
                return child
    except OSError:
        return None
    return None


def find_task_instruction_files(root: Any, *, max_files: int = 0) -> List[str]:
    """Find likely task/user-instruction files without assuming collection-specific names."""

    path = _as_path(root)
    if path.is_file():
        return [str(path)] if is_task_text_path(path) else []
    if not path.exists() or not path.is_dir():
        return []

    max_files = max(0, int(max_files or 0))
    candidates: List[tuple[int, Path]] = []
    seen = set()

    def add(candidate: Path, priority: int) -> None:
        if not candidate.is_file() or _is_answer_key_name(candidate.name):
            return
        if not is_task_text_path(candidate):
            return
        key = os.path.normcase(os.path.abspath(str(candidate)))
        if key in seen:
            return
        seen.add(key)
        candidates.append((priority, candidate))

    stem_priority = {name: index for index, name in enumerate(TASK_TEXT_STEM_PRIORITY)}
    extension_priority = {".txt": 0, ".md": 1}
    exact_names = tuple(sorted(
        TASK_TEXT_NAMES,
        key=lambda name: (
            stem_priority.get(Path(name).stem.casefold(), len(stem_priority)),
            extension_priority.get(Path(name).suffix.casefold(), len(extension_priority)),
            name.casefold(),
        ),
    ))
    first = _find_first_existing(path, exact_names)
    has_named_primary = bool(first)
    if first:
        add(first, 0)

    try:
        direct_files = sorted((child for child in path.iterdir() if child.is_file()), key=lambda item: _natural_sort_key(item.name))
    except OSError:
        direct_files = []

    for child in direct_files:
        if has_named_primary and not _is_instruction_like_name(child.name):
            continue
        priority = 1 if _is_instruction_like_name(child.name) else 3
        add(child, priority)

    if not max_files or len(candidates) < max_files:
        try:
            for child in sorted(path.rglob("*"), key=lambda item: _natural_sort_key(item)):
                if max_files and len(candidates) >= max_files:
                    break
                if not child.is_file():
                    continue
                if any(part.lower() in OUTPUT_DIR_NAMES for part in child.relative_to(path).parts[:-1]):
                    continue
                if has_named_primary and not _is_instruction_like_name(child.name):
                    continue
                priority = 2 if _is_instruction_like_name(child.name) else 4
                add(child, priority)
        except OSError:
            pass

    candidates.sort(key=lambda pair: (pair[0], _natural_sort_key(_relative_to_root(pair[1], path))))
    return [str(candidate) for _, candidate in candidates[:max_files or None]]


def has_task_instruction_file(root: Any) -> bool:
    return bool(find_task_instruction_files(root, max_files=1))


def _iter_relevant_task_files(root: Path, *, max_files: int) -> tuple[List[Dict[str, Any]], bool]:
    """List relevant files across a task folder, not only a hard-coded data/ dir."""

    files: List[Dict[str, Any]] = []
    truncated = False
    try:
        iterator = sorted(root.rglob("*"), key=lambda item: _natural_sort_key(_relative_to_root(item, root)))
    except OSError as exc:
        raise ValueError(f"Could not list task directory: {root}: {exc}") from exc

    for child in iterator:
        if not child.is_file():
            continue
        try:
            rel_parts = child.relative_to(root).parts[:-1]
        except ValueError:
            rel_parts = ()
        if any(str(part).lower() in OUTPUT_DIR_NAMES for part in rel_parts):
            continue
        if _is_answer_key_name(child.name):
            continue
        if max_files and len(files) >= max_files:
            truncated = True
            break
        info = classify_input_file(child)
        info["relative_path"] = _relative_to_root(child, root)
        files.append(info)
    return files, truncated


def _preview_instruction_files(paths: Iterable[Any], *, max_text_chars: int) -> str:
    previews: List[str] = []
    remaining = max(1, int(max_text_chars or 6000))
    for item in paths:
        if remaining <= 0:
            break
        try:
            text_result = read_text_file(item, max_chars=remaining)
        except Exception:
            continue
        content = text_result.get("content", "")
        if not content:
            continue
        label = text_result.get("file_name") or os.path.basename(str(item))
        previews.append(f"[{label}]\n{content}")
        remaining -= len(content)
    return "\n\n".join(previews)


def _relative_to_root(path: Path, root: Path) -> str:
    try:
        return str(path.relative_to(root))
    except ValueError:
        return str(path)


def _natural_sort_key(value: Any) -> List[Any]:
    text = str(value)
    parts = re.split(r"(\d+)", text.lower())
    return [int(part) if part.isdigit() else part for part in parts]


def _is_task_directory(path: Path) -> bool:
    if not path.exists() or not path.is_dir():
        return False
    if path.name.casefold() in OUTPUT_DIR_NAMES:
        return False
    return has_task_instruction_file(path)


def _directory_has_supported_data(path: Path, *, max_scan_files: int = 80) -> bool:
    if not path.exists() or not path.is_dir():
        return False
    scanned = 0
    try:
        for child in path.rglob("*"):
            if not child.is_file():
                continue
            scanned += 1
            if scanned > max_scan_files:
                return False
            if _is_answer_key_name(child.name):
                continue
            try:
                rel_parts = child.relative_to(path).parts[:-1]
            except ValueError:
                rel_parts = ()
            if any(str(part).lower() in OUTPUT_DIR_NAMES for part in rel_parts):
                continue
            if classify_input_file(child).get("kind") in {"table_data", "structured_data"}:
                return True
    except OSError:
        return False
    return False


def _find_task_directories(root: Path, max_tasks: int) -> tuple[List[Path], bool]:
    """Find task folders without reading answer keys or executing analysis."""

    max_tasks = max(0, int(max_tasks or 0))
    task_dirs: List[Path] = []
    seen = set()
    truncated = False

    def add(path: Path) -> bool:
        nonlocal truncated
        key = os.path.normcase(os.path.abspath(str(path)))
        if key in seen:
            return True
        if max_tasks and len(task_dirs) >= max_tasks:
            truncated = True
            return False
        task_dirs.append(path)
        seen.add(key)
        return True

    # A canonical instruction directly under the selected root defines a
    # single folder task. Prefer it before child folders so validation
    # fixtures such as tests/rubric.txt cannot replace the real task.
    direct_primary_names = TASK_TEXT_NAMES.difference({
        "readme.txt", "readme.md", "notes.txt", "notes.md",
        "analysis.txt", "analysis.md",
    })
    try:
        has_direct_primary = any(
            child.is_file() and child.name.casefold() in direct_primary_names
            for child in root.iterdir()
        )
    except OSError:
        has_direct_primary = False
    if has_direct_primary and _is_task_directory(root):
        add(root)
        return task_dirs, truncated

    try:
        children = sorted(
            (
                child for child in root.iterdir()
                if child.is_dir() and child.name.casefold() not in OUTPUT_DIR_NAMES
            ),
            key=lambda item: _natural_sort_key(item.name),
        )
    except OSError:
        return task_dirs, truncated

    for child in children:
        if _is_task_directory(child) and not add(child):
            return task_dirs, truncated

    if task_dirs:
        return task_dirs, truncated

    if _is_task_directory(root):
        add(root)
        return task_dirs, truncated

    try:
        for child in sorted(root.rglob("*"), key=lambda item: _natural_sort_key(item)):
            if not child.is_file() or _is_answer_key_name(child.name) or not is_task_text_path(child):
                continue
            if any(part.casefold() in OUTPUT_DIR_NAMES for part in child.relative_to(root).parts[:-1]):
                continue
            if not add(child.parent):
                break
    except OSError:
        pass
    if task_dirs:
        return task_dirs, truncated

    try:
        children = sorted(
            (
                child for child in root.iterdir()
                if child.is_dir() and child.name.casefold() not in OUTPUT_DIR_NAMES
            ),
            key=lambda item: _natural_sort_key(item.name),
        )
    except OSError:
        children = []
    for child in children:
        if _directory_has_supported_data(child) and not add(child):
            return task_dirs, truncated
    return task_dirs, truncated


def inspect_task_bundle(
    task_dir: Any,
    *,
    max_files: int = DEFAULT_MAX_BUNDLE_FILES,
    include_text_preview: bool = True,
    max_text_chars: int = 6000,
    include_table_profiles: bool = True,
    max_profile_files: int = DEFAULT_MAX_PROFILE_FILES,
    max_preview_rows: int = 5,
    user_request: str = "",
) -> Dict[str, Any]:
    root = _as_path(task_dir)
    if root.is_file():
        root = root.parent
    if not root.exists() or not root.is_dir():
        raise ValueError(f"Task directory does not exist: {root}")

    max_files = max(0, int(max_files or 0))
    instruction_file_paths = find_task_instruction_files(root, max_files=max_files)
    instruction_files = [Path(path) for path in instruction_file_paths]
    question_file = instruction_files[0] if instruction_files else None
    readme_file = _find_first_existing(root, ("README.txt", "README.md", "readme.txt", "readme.md"))
    answer_key_file = _find_answer_key_file(root)
    data_dir = root / "data"
    if not data_dir.exists() or not data_dir.is_dir():
        data_dir = root

    files, truncated = _iter_relevant_task_files(root, max_files=max_files)

    question_preview = ""
    if include_text_preview and instruction_files:
        question_preview = _preview_instruction_files(instruction_files, max_text_chars=max_text_chars)

    data_files = [item for item in files if item["kind"] in {"table_data", "structured_data"}]
    table_data_files = [item for item in data_files if item["kind"] == "table_data"]
    task_text_files = [item for item in files if item["kind"] == "task_text"]
    task_text_files = [
        _profile_text_file_info(item, max_chars=min(max_text_chars, 4000))
        for item in task_text_files
    ]
    profile_errors: List[Dict[str, Any]] = []
    table_profiles_truncated = False
    if include_table_profiles and table_data_files:
        profiled_tables, profile_errors, table_profiles_truncated = _profile_table_file_infos(
            table_data_files,
            user_request="\n".join(part for part in (user_request, question_preview) if part),
            max_files=max_profile_files,
            max_preview_rows=max_preview_rows,
        )
        profiled_by_path = {str(item.get("path", "")).casefold(): item for item in profiled_tables}
        data_files = [profiled_by_path.get(str(item.get("path", "")).casefold(), item) for item in data_files]
    unsupported_files = [item for item in files if item["kind"] == "unsupported"]
    extensions: Dict[str, int] = {}
    for item in files:
        ext = item.get("extension") or "(none)"
        extensions[ext] = extensions.get(ext, 0) + 1

    return {
        "task_dir": str(root),
        "data_dir": str(data_dir),
        "question_file": str(question_file) if question_file else "",
        "primary_instruction_file": str(question_file) if question_file else "",
        "instruction_files": [
            {
                "path": str(path),
                "name": path.name,
                "relative_path": _relative_to_root(path, root),
                "extension": path.suffix.lower(),
            }
            for path in instruction_files
        ],
        "readme_file": str(readme_file) if readme_file else "",
        "answer_key_present": bool(answer_key_file),
        "answer_key_note": "Answer key files are detected but intentionally not read by this task-understanding layer.",
        "question_preview": question_preview,
        "task_text_preview": question_preview,
        "files": files,
        "data_files": data_files,
        "task_text_files": task_text_files,
        "unsupported_files": unsupported_files,
        "content_understanding": _summarize_content_understanding(data_files, task_text_files),
        "table_profile_errors": profile_errors,
        "table_profiles_truncated": table_profiles_truncated,
        "include_table_profiles": bool(include_table_profiles),
        "extension_counts": extensions,
        "file_count": len(files),
        "truncated": truncated,
        "read_only": True,
    }


def inspect_selected_task_files(
    selected_files: Iterable[Any],
    *,
    include_text_preview: bool = True,
    max_text_chars: int = 6000,
    include_table_profiles: bool = True,
    max_profile_files: int = DEFAULT_MAX_PROFILE_FILES,
    max_preview_rows: int = 5,
    user_request: str = "",
) -> Dict[str, Any]:
    """Build one task bundle from exactly the user-selected files.

    Unlike :func:`inspect_task_bundle`, this function never expands a selected
    file to its parent directory.  It therefore cannot accidentally consume a
    sibling tests/rubric.txt or unrelated downloads.
    """

    paths = [
        _as_path(path).resolve(strict=False)
        for path in normalize_path_list(selected_files)
    ]
    paths = list(dict.fromkeys(paths))
    missing = [str(path) for path in paths if not path.exists() or not path.is_file()]
    if missing:
        raise ValueError("Selected task source does not exist or is not a file: " + "; ".join(missing))
    if not paths:
        raise ValueError("At least one selected task file is required.")

    file_infos = []
    for path in paths:
        info = classify_input_file(path)
        if info.get("kind") == "answer_key_excluded":
            continue
        file_infos.append(info)
    instruction_paths = [
        path for path in paths
        if not _is_answer_key_name(path.name) and is_task_text_path(path)
    ]
    stem_priority = {name: index for index, name in enumerate(TASK_TEXT_STEM_PRIORITY)}
    instruction_paths.sort(key=lambda path: (
        stem_priority.get(path.stem.casefold(), len(stem_priority)),
        _natural_sort_key(path.name),
    ))
    primary = instruction_paths[0] if instruction_paths else None
    root = primary.parent if primary is not None else paths[0].parent

    question_preview = ""
    if include_text_preview and instruction_paths:
        question_preview = _preview_instruction_files(instruction_paths, max_text_chars=max_text_chars)

    data_files = [
        info for info in file_infos
        if info.get("kind") in {"table_data", "structured_data"}
    ]
    table_data_files = [info for info in data_files if info.get("kind") == "table_data"]
    profile_errors: List[Dict[str, Any]] = []
    table_profiles_truncated = False
    if include_table_profiles and table_data_files:
        profiled_tables, profile_errors, table_profiles_truncated = _profile_table_file_infos(
            table_data_files,
            user_request="\n".join(part for part in (user_request, question_preview) if part),
            max_files=max_profile_files,
            max_preview_rows=max_preview_rows,
        )
        profiled_by_path = {str(item.get("path", "")).casefold(): item for item in profiled_tables}
        data_files = [profiled_by_path.get(str(item.get("path", "")).casefold(), item) for item in data_files]

    task_text_files = [
        _profile_text_file_info(info, max_chars=min(max_text_chars, 4000))
        for info in file_infos if info.get("kind") == "task_text"
    ]
    unsupported_files = [info for info in file_infos if info.get("kind") == "unsupported"]
    extensions: Dict[str, int] = {}
    for info in file_infos:
        extension = info.get("extension") or "(none)"
        extensions[extension] = extensions.get(extension, 0) + 1

    task_id = root.name
    if primary is not None:
        try:
            task_id_text = read_text_file(primary, max_chars=2000).get("content", "")
            task_id_match = re.search(r"TASK_ID\s*:\s*([A-Za-z0-9_.-]+)", task_id_text, flags=re.IGNORECASE)
            if task_id_match:
                task_id = task_id_match.group(1)
        except Exception:
            pass
    data_parents = [Path(str(info.get("path"))).parent for info in data_files if info.get("path")]
    if data_parents:
        try:
            data_dir = Path(os.path.commonpath([str(path) for path in data_parents]))
        except ValueError:
            data_dir = data_parents[0]
    else:
        data_dir = root

    for info in file_infos:
        if info.get("path"):
            info["relative_path"] = _relative_to_root(Path(str(info["path"])), root)
    return {
        "task_id": task_id,
        "task_unit_id": task_id,
        "task_layout": "selected_files_task",
        "task_dir": str(root),
        "data_dir": str(data_dir),
        "question_file": str(primary) if primary else "",
        "primary_instruction_file": str(primary) if primary else "",
        "instruction_files": [
            {
                "path": str(path),
                "name": path.name,
                "relative_path": _relative_to_root(path, root),
                "extension": path.suffix.lower(),
            }
            for path in instruction_paths
        ],
        "source_instruction_files": [str(path) for path in instruction_paths],
        "selected_source_files": [str(path) for path in paths],
        "explicit_source_scope": True,
        "readme_file": "",
        "answer_key_present": False,
        "answer_key_note": "Answer-key/solution files are excluded from selected task sources.",
        "question_preview": question_preview,
        "task_text_preview": question_preview,
        "files": file_infos,
        "data_files": data_files,
        "task_text_files": task_text_files,
        "unsupported_files": unsupported_files,
        "content_understanding": _summarize_content_understanding(data_files, task_text_files),
        "table_profile_errors": profile_errors,
        "table_profiles_truncated": table_profiles_truncated,
        "include_table_profiles": bool(include_table_profiles),
        "extension_counts": extensions,
        "file_count": len(file_infos),
        "truncated": False,
        "read_only": True,
    }


def _numbered_task_instruction(path: Path) -> bool:
    return bool(re.fullmatch(
        r"(?:question|questions|task|tasks|prompt|prompts|request|requests|problem|problems|instruction|instructions)[-_ ]*\d+",
        path.stem,
        flags=re.IGNORECASE,
    ))


def build_task_units_from_bundle(
    bundle: Dict[str, Any],
    *,
    user_request: str = "",
    max_text_chars: int = 20000,
) -> List[Dict[str, Any]]:
    """Convert one folder bundle into stable file-level work units when requested."""

    root = _as_path(bundle.get("task_dir"))
    instruction_paths = [
        _as_path(item.get("path"))
        for item in bundle.get("instruction_files") or []
        if isinstance(item, dict) and item.get("path")
    ]
    requirement = parse_requirement_spec(user_request)
    selection = requirement.source_selection or {}
    work_unit = requirement.work_unit or {}
    scope = str(selection.get("scope") or "auto")
    explicit_paths = [str(value).replace("\\", "/").casefold() for value in selection.get("explicit_paths") or []]
    include_patterns = [str(value).casefold() for value in selection.get("include_patterns") or []]
    exclude_patterns = [str(value).casefold() for value in selection.get("exclude_patterns") or []]

    selected = list(instruction_paths)
    if scope == "listed":
        selected = [
            path for path in instruction_paths
            if any(
                path.name.casefold() == Path(value).name.casefold()
                or str(path).replace("\\", "/").casefold().endswith("/" + value)
                for value in explicit_paths
            )
        ]
    elif include_patterns:
        selected = [
            path for path in instruction_paths
            if any(fnmatch.fnmatchcase(path.name.casefold(), pattern) for pattern in include_patterns)
        ]
    if exclude_patterns:
        selected = [
            path for path in selected
            if not any(fnmatch.fnmatchcase(path.name.casefold(), pattern) for pattern in exclude_patterns)
        ]
    selected = sorted(dict.fromkeys(selected), key=lambda item: _natural_sort_key(_relative_to_root(item, root)))

    selector = selection.get("selector") if isinstance(selection.get("selector"), Mapping) else {}
    selector_mode = str((selector or {}).get("mode") or "all").casefold()
    if selector_mode in {"first", "first_n", "count", "range", "index", "indices"}:
        requested_indices = []
        for value in (selector or {}).get("indices") or []:
            try:
                position = int(value)
            except (TypeError, ValueError):
                continue
            if position >= 1 and position not in requested_indices:
                requested_indices.append(position)
        selected = [
            selected[position - 1]
            for position in requested_indices
            if position <= len(selected)
        ]
        if not selected:
            return []

    numbered = [path for path in selected if _numbered_task_instruction(path)]
    # A flat task export often contains question1.txt ... questionN.txt plus a
    # README or notes file.  The README remains available to the batch reader,
    # but it must not become an extra question merely because the user asked to
    # read all text files.  An explicit listed selection is authoritative.
    if len(numbered) >= 2 and scope != "listed":
        selected = numbered
    has_canonical_folder_instruction = any(path.name.casefold() in TASK_TEXT_NAMES for path in selected)
    split_per_file = (
        len(numbered) >= 2
        or (scope == "listed" and len(selected) >= 2)
        or (
            str(work_unit.get("mode") or "auto") == "per_file"
            and not has_canonical_folder_instruction
        )
    )
    if str(work_unit.get("mode") or "auto") == "combined" and selected:
        combined = dict(bundle)
        combined["task_id"] = root.name
        combined["task_unit_id"] = root.name
        combined["task_layout"] = "combined_instruction_files"
        combined["primary_instruction_file"] = ""
        combined["question_file"] = ""
        combined["instruction_files"] = [
            {
                "path": str(path),
                "name": path.name,
                "relative_path": _relative_to_root(path, root),
                "extension": path.suffix.lower(),
            }
            for path in selected
        ]
        preview = _preview_instruction_files(selected, max_text_chars=max_text_chars)
        combined["question_preview"] = preview
        combined["task_text_preview"] = preview
        combined["source_instruction_files"] = [str(path) for path in selected]
        return [combined]

    if not split_per_file or len(selected) <= 1:
        single = dict(bundle)
        single.setdefault("task_id", root.name)
        single.setdefault("task_unit_id", root.name)
        single.setdefault("task_layout", "folder_task")
        primary = str(single.get("primary_instruction_file") or single.get("question_file") or "").strip()
        single["source_instruction_files"] = [primary] if primary else [
            str(item.get("path")) for item in single.get("instruction_files") or []
            if isinstance(item, dict) and item.get("path")
        ][:1]
        return [single]

    units: List[Dict[str, Any]] = []
    used_ids = set()
    for index, path in enumerate(selected, 1):
        unit = dict(bundle)
        base_id = path.stem or f"task_{index}"
        task_id = base_id
        suffix = 2
        while task_id.casefold() in used_ids:
            task_id = f"{base_id}_{suffix}"
            suffix += 1
        used_ids.add(task_id.casefold())
        preview = _preview_instruction_files([path], max_text_chars=max_text_chars)
        instruction_info = {
            "path": str(path),
            "name": path.name,
            "relative_path": _relative_to_root(path, root),
            "extension": path.suffix.lower(),
        }
        unit.update({
            "task_id": task_id,
            "task_unit_id": task_id,
            "task_layout": "flat_instruction_files",
            "question_file": str(path),
            "primary_instruction_file": str(path),
            "instruction_files": [instruction_info],
            "source_instruction_files": [str(path)],
            "question_preview": preview,
            "task_text_preview": preview,
            "shared_data_files": list(bundle.get("data_files") or []),
        })
        units.append(unit)
    return units


def build_source_resolution_execution_report(source_resolution: Optional[Mapping[str, Any]]) -> Dict[str, Any]:
    """Convert source selection/binding resolution into uniform coverage items."""

    resolution = dict(source_resolution or {})
    selection = dict(resolution.get("selection_manifest") or {})
    bindings = dict(resolution.get("binding_manifest") or {})
    unmet: List[Dict[str, Any]] = []

    for index, missing in enumerate(selection.get("missing_explicit_sources") or [], 1):
        unmet.append({
            "id": f"missing_source_{index}",
            "goal": f"Resolve explicitly requested source {missing}",
            "status": "failed",
            "reason_code": "explicit_source_missing",
            "reason": "The explicitly requested source was not found in the authorized input set.",
        })
    for index, ambiguous in enumerate(selection.get("ambiguous_explicit_sources") or [], 1):
        unmet.append({
            "id": f"ambiguous_source_{index}",
            "goal": f"Resolve {ambiguous.get('declared_value', '')}",
            "status": "needs_input",
            "reason_code": "explicit_source_ambiguous",
            "reason": "The explicitly requested source matched more than one authorized file.",
        })
    for index, position in enumerate(selection.get("out_of_range_indices") or [], 1):
        unmet.append({
            "id": f"file_position_out_of_range_{index}",
            "goal": f"Resolve file at one-based position {position}",
            "status": "failed",
            "reason_code": "source_index_out_of_range",
            "reason": "The requested file position is outside the naturally sorted candidate set.",
        })
    for index, binding in enumerate(bindings.get("missing_bindings") or [], 1):
        unmet.append({
            "id": f"missing_binding_{index}",
            "goal": f"Bind {binding.get('source_hint', '')} as {binding.get('role', 'custom')}",
            "status": "failed",
            "reason_code": "source_binding_missing",
            "reason": "The file named in the user-declared role binding was not found.",
        })
    for index, binding in enumerate(bindings.get("ambiguous_bindings") or [], 1):
        unmet.append({
            "id": f"ambiguous_binding_{index}",
            "goal": f"Bind {binding.get('source_hint', '')} as {binding.get('role', 'custom')}",
            "status": "needs_input",
            "reason_code": "source_binding_ambiguous",
            "reason": "The file named in the user-declared role binding matched multiple files.",
        })

    inventory_truncated = bool(resolution.get("summary", {}).get("inventory_truncated"))
    if inventory_truncated:
        unmet.append({
            "id": "source_discovery_truncated",
            "goal": "Discover every source in the user-selected scope",
            "status": "failed",
            "reason_code": "source_discovery_truncated",
            "reason": "Source discovery reached its configured candidate limit before the directory inventory was complete.",
            "next_action": "Raise max_source_candidates or narrow the requested source pattern, then rerun.",
        })

    selection_required = bool(selection.get("enforce_coverage"))
    binding_required = bool(bindings.get("binding_count"))
    inventory_complete = not inventory_truncated
    selection_complete = bool(selection.get("selection_complete", True)) if selection_required else True
    binding_complete = bool(bindings.get("binding_complete", True)) if binding_required else True
    coverage_complete = selection_complete and binding_complete and inventory_complete
    return {
        "coverage": {
            "requested_source_count": int(selection.get("expected_count") or selection.get("selected_count") or 0),
            "selected_source_count": int(selection.get("selected_count") or 0),
            "selected_paths": list(selection.get("selected_paths") or []),
            "selection_scope": str(selection.get("scope") or ""),
            "selection_assumptions": list(selection.get("selection_assumptions") or []),
            "selection_complete": selection_complete,
            "resolved_binding_count": int(bindings.get("resolved_count") or 0),
            "required_binding_count": int(bindings.get("binding_count") or 0),
            "binding_complete": binding_complete,
            "inventory_complete": inventory_complete,
            "coverage_complete": coverage_complete,
        },
        "unmet_items": unmet,
    }


def _task_recommended_tools(question_text: str, data_files: List[Dict[str, Any]]) -> List[str]:
    terms = _question_terms(question_text)
    lower = str(question_text or "").casefold()
    tools = ["read_text_file"]
    if data_files:
        tools.append("inspect_table_columns")
    if terms["mentions_meta_analysis"] and len(data_files) >= 2:
        tools.append("meta_analyze_differential_results")
    elif terms["mentions_fisher_combination"] and len(data_files) >= 2:
        tools.append("combine_differential_pvalues")
    if (
        terms["mentions_differential_expression"]
        and data_files
        and not terms["mentions_fisher_combination"]
        and not terms["mentions_meta_analysis"]
    ):
        tools.append("auto_analyze_dataset")
    if (
        len(data_files) >= 2
        and _contains_any(lower, ("pca", "principal component", "主成分"))
        and _contains_any(lower, ("joint", "combined", "together", "same plot", "联合", "合并", "一起", "同一张"))
    ):
        tools.append("run_joint_pca_analysis")
    if terms["mentions_pathway_enrichment"] and data_files:
        tools.append("run_pathway_enrichment")
        if "msea" in question_text.casefold():
            tools.append("run_metabolite_msea")
    if _mentions_reactome_query(question_text):
        tools.append("query_reactome")
    if terms["mentions_gene_list"] and data_files:
        tools.append("query_gene_list")
    if terms["mentions_visualization"] and data_files:
        tools.append("generate_visualization_plot")
    if (
        data_files
        and "spearman" in lower
        and _contains_any(lower, ("rna", "mrna", "转录", "transcript"))
        and _contains_any(lower, ("protein", "proteome", "蛋白"))
    ):
        tools.append("run_rna_protein_spearman")
    return _dedupe(tools)


def inspect_selected_task_collection(
    selected_files: Iterable[Any],
    *,
    include_text_preview: bool = True,
    max_text_chars: int = 2500,
    include_table_profiles: bool = True,
    max_profile_files_per_task: int = DEFAULT_MAX_PROFILE_FILES,
    max_preview_rows: int = 5,
    user_request: str = "",
) -> Dict[str, Any]:
    """Inspect exactly selected files as one task collection with one unit."""

    bundle = inspect_selected_task_files(
        selected_files,
        include_text_preview=include_text_preview,
        max_text_chars=max_text_chars,
        include_table_profiles=include_table_profiles,
        max_profile_files=max_profile_files_per_task,
        max_preview_rows=max_preview_rows,
        user_request=user_request,
    )
    task_text = bundle.get("question_preview") or ""
    task = {
        "task_id": bundle.get("task_id") or Path(bundle["task_dir"]).name,
        "task_unit_id": bundle.get("task_unit_id") or bundle.get("task_id") or Path(bundle["task_dir"]).name,
        "task_layout": "selected_files_task",
        "task_dir": bundle["task_dir"],
        "relative_task_dir": ".",
        "question_file": bundle.get("question_file", ""),
        "primary_instruction_file": bundle.get("primary_instruction_file", ""),
        "instruction_files": bundle.get("instruction_files") or [],
        "source_instruction_files": bundle.get("source_instruction_files") or [],
        "selected_source_files": bundle.get("selected_source_files") or [],
        "explicit_source_scope": True,
        "readme_file": "",
        "data_dir": bundle.get("data_dir", ""),
        "question_preview": task_text,
        "task_text_preview": task_text,
        "question_signals": _question_terms(task_text),
        "files": bundle.get("files") or [],
        "data_files": bundle.get("data_files") or [],
        "shared_data_files": [],
        "task_text_files": bundle.get("task_text_files") or [],
        "supported_data_count": len(bundle.get("data_files") or []),
        "unsupported_files": bundle.get("unsupported_files") or [],
        "unsupported_file_count": len(bundle.get("unsupported_files") or []),
        "answer_key_present": False,
        "answer_key_note": bundle.get("answer_key_note", ""),
        "extension_counts": bundle.get("extension_counts") or {},
        "file_count": bundle.get("file_count", 0),
        "truncated": False,
        "recommended_tools": _task_recommended_tools(task_text, bundle.get("data_files") or []),
        "content_understanding": bundle.get("content_understanding") or {},
        "table_profile_errors": bundle.get("table_profile_errors") or [],
        "table_profiles_truncated": bool(bundle.get("table_profiles_truncated")),
    }
    return {
        "root_dir": bundle["task_dir"],
        "input_type": "single_task",
        "task_count": 1,
        "task_unit_count": 1,
        "task_directory_count": 1,
        "max_tasks": 1,
        "task_scan_truncated": False,
        "tasks": [task],
        "errors": [],
        "supported_data_count": len(bundle.get("data_files") or []),
        "unsupported_file_count": len(bundle.get("unsupported_files") or []),
        "answer_key_task_count": 0,
        "extension_counts": bundle.get("extension_counts") or {},
        "content_understanding": bundle.get("content_understanding") or {},
        "include_table_profiles": bool(include_table_profiles),
        "limitations": [],
        "selected_source_files": bundle.get("selected_source_files") or [],
        "explicit_source_scope": True,
        "recommended_sequence": [
            "understand_user_request",
            "consume the exact selected instruction and data files",
            "run only the analysis requested by the selected instruction",
        ],
        "execution_boundary": (
            "This read-only inventory is restricted to the explicitly selected files; "
            "sibling folders and tests are not scanned."
        ),
    }


def inspect_task_collection(
    task_root: Any,
    *,
    max_tasks: int = DEFAULT_MAX_COLLECTION_TASKS,
    max_files_per_task: int = DEFAULT_MAX_BUNDLE_FILES,
    include_text_preview: bool = True,
    max_text_chars: int = 2500,
    include_table_profiles: bool = True,
    max_profile_files_per_task: int = DEFAULT_MAX_PROFILE_FILES,
    max_preview_rows: int = 5,
    user_request: str = "",
) -> Dict[str, Any]:
    """Inspect a root containing one or many task folders in read-only mode."""

    root = _as_path(task_root)
    if root.is_file():
        root = root.parent
    if not root.exists() or not root.is_dir():
        raise ValueError(f"Task collection root does not exist: {root}")

    max_tasks = max(0, int(max_tasks or 0))
    max_files_per_task = max(0, int(max_files_per_task or 0))
    task_dirs, task_scan_truncated = _find_task_directories(root, max_tasks=max_tasks)

    tasks: List[Dict[str, Any]] = []
    errors: List[Dict[str, Any]] = []
    extension_counts: Dict[str, int] = {}
    supported_data_count = 0
    unsupported_file_count = 0
    answer_key_task_count = 0

    for task_dir in task_dirs:
        try:
            bundle = inspect_task_bundle(
                task_dir,
                max_files=max_files_per_task,
                include_text_preview=include_text_preview,
                max_text_chars=max_text_chars,
                include_table_profiles=include_table_profiles,
                max_profile_files=max_profile_files_per_task,
                max_preview_rows=max_preview_rows,
                user_request=user_request,
            )
        except Exception as exc:  # keep collection inspection useful when one task is malformed
            errors.append({"task_dir": str(task_dir), "error": str(exc)})
            continue

        data_files = bundle.get("data_files") or []
        unsupported_files = bundle.get("unsupported_files") or []
        supported_data_count += len(data_files)
        unsupported_file_count += len(unsupported_files)
        if bundle.get("answer_key_present"):
            answer_key_task_count += 1
        for ext, count in (bundle.get("extension_counts") or {}).items():
            extension_counts[ext] = extension_counts.get(ext, 0) + int(count or 0)

        task_units = build_task_units_from_bundle(
            bundle,
            user_request=user_request,
            max_text_chars=max_text_chars,
        )
        remaining_task_slots = max(0, max_tasks - len(tasks)) if max_tasks else len(task_units)
        if max_tasks and len(task_units) > remaining_task_slots:
            task_units = task_units[:remaining_task_slots]
            task_scan_truncated = True
        for unit in task_units:
            task_text = unit.get("question_preview") or ""
            unit_data_files = unit.get("data_files") or data_files
            task_info = {
                "task_id": unit.get("task_id") or task_dir.name,
                "task_unit_id": unit.get("task_unit_id") or unit.get("task_id") or task_dir.name,
                "task_layout": unit.get("task_layout") or "folder_task",
                "task_dir": str(task_dir),
                "relative_task_dir": _relative_to_root(task_dir, root),
                "question_file": unit.get("question_file", ""),
                "primary_instruction_file": unit.get("primary_instruction_file", ""),
                "instruction_files": unit.get("instruction_files") or [],
                "source_instruction_files": unit.get("source_instruction_files") or [],
                "readme_file": unit.get("readme_file", ""),
                "data_dir": unit.get("data_dir", ""),
                "question_preview": task_text,
                "task_text_preview": task_text,
                "question_signals": _question_terms(task_text),
                "files": unit.get("files") or [],
                "data_files": unit_data_files,
                "shared_data_files": unit.get("shared_data_files") or [],
                "task_text_files": unit.get("task_text_files") or [],
                "supported_data_count": len(unit_data_files),
                "unsupported_files": unsupported_files,
                "unsupported_file_count": len(unsupported_files),
                "answer_key_present": bool(unit.get("answer_key_present")),
                "answer_key_note": unit.get("answer_key_note", ""),
                "extension_counts": unit.get("extension_counts") or {},
                "file_count": unit.get("file_count", 0),
                "truncated": bool(unit.get("truncated")),
                "recommended_tools": _task_recommended_tools(task_text, unit_data_files),
                "content_understanding": unit.get("content_understanding") or {},
                "table_profile_errors": unit.get("table_profile_errors") or [],
                "table_profiles_truncated": bool(unit.get("table_profiles_truncated")),
            }
            tasks.append(task_info)
        if max_tasks and len(tasks) >= max_tasks:
            break

    input_type = "task_collection" if len(tasks) > 1 else ("single_task" if tasks else "directory_without_tasks")
    limitations = []
    if task_scan_truncated:
        limitations.append(f"Task discovery was truncated at {max_tasks} task unit(s).")
    if unsupported_file_count:
        limitations.append(f"{unsupported_file_count} file(s) use formats outside current table/visualization support.")
    if answer_key_task_count:
        limitations.append("Answer-key/solution files were detected in one or more tasks and intentionally not read.")
    if not tasks:
        limitations.append("No child folder with a recognizable instruction text file was detected.")

    return {
        "root_dir": str(root),
        "input_type": input_type,
        "task_count": len(tasks),
        "task_unit_count": len(tasks),
        "task_directory_count": len(task_dirs),
        "max_tasks": max_tasks,
        "task_scan_truncated": task_scan_truncated,
        "tasks": tasks,
        "errors": errors,
        "supported_data_count": supported_data_count,
        "unsupported_file_count": unsupported_file_count,
        "answer_key_task_count": answer_key_task_count,
        "extension_counts": extension_counts,
        "content_understanding": _summarize_content_understanding(
            [item for task in tasks for item in (task.get("data_files") or [])],
            [item for task in tasks for item in (task.get("task_text_files") or [])],
        ),
        "include_table_profiles": bool(include_table_profiles),
        "limitations": limitations,
        "recommended_sequence": [
            "understand_user_request",
            "inspect_task_collection",
            "For each selected task unit: consume its exact primary instruction file, assess feasibility, then use only Gene2DiseaseTools white-listed analysis/plotting tools. Use read_text_files when more than one instruction is selected.",
        ],
        "execution_boundary": (
            "This collection scan is read-only. It lists task folders, instruction text, and data files; "
            "it does not process data, run statistics, generate plots, execute arbitrary code, or read answer keys."
        ),
        "read_only": True,
    }


def _question_terms(text: str) -> Dict[str, bool]:
    import re

    lower = (text or "").lower()
    explicit_meta_analysis = any(term in lower for term in (
        "meta-analysis", "meta analysis", "meta分析", "meta 分析", "荟萃分析",
        "效应量合并", "跨队列合并", "跨研究合并",
        "same-omics meta", "same omics meta", "同组学meta", "同组学 meta",
    ))
    effect_model_mentioned = any(term in lower for term in (
        "random effect", "random-effect", "fixed effect", "fixed-effect",
        "随机效应", "固定效应",
    ))
    pooling_context = any(term in lower for term in (
        "合并", "汇总", "combine", "pool", "跨队列", "跨研究",
        "同组学", "same-omics", "same omics", "差异结果", "differential result",
    ))
    mentions_meta_analysis = bool(
        explicit_meta_analysis or (effect_model_mentioned and pooling_context)
    )
    # A treatment phrase such as "combination treatment" is not a request to
    # combine p-values.  In addition, task folders often contain historical
    # logs whose text must not override an explicit user prohibition such as
    # "不要使用 Fisher".  Treat a prohibition as authoritative for routing.
    fisher_disabled = bool(re.search(
        r"(?:不要|不使用|不调用|禁止|不得|不允许|不可|无需|不)\s*"
        r"(?:使用|调用|运行|执行|采用|用)?[\s\S]{0,300}"
        r"(?:\bfisher\b|费舍尔|\bcombine_differential_pvalues\b)",
        lower,
        flags=re.IGNORECASE,
    ) or re.search(
        r"(?:do\s+not|don't|never|without)\s*"
        r"(?:use|call|run|execute)?\s*"
        r"(?:\bfisher\b|\bcombine_differential_pvalues\b)",
        lower,
        flags=re.IGNORECASE,
    ))
    explicit_fisher = ("fisher" in lower or "费舍尔" in lower)
    explicit_combiner = bool(re.search(r"\bcombine_differential_pvalues\b", lower))
    raw_pvalue_terms = ("p值", "p 值", "p-value", "p value", "pvalue")
    pooling_terms = ("合并", "汇总", "combine", "pool")
    # A prohibition is not an operation request. In particular, the drag-file
    # UpSet instructions say "不合并原始矩阵" and mention a pvalue column.
    # The old global substring pair silently replaced that task with Fisher.
    positive_pooling = any(
        not re.search(
            r"(?:不|不要|禁止|不得|无需|不允许|do\s+not|don't|never|without)\s*"
            r"(?:(?:进行|执行|使用|再|重新)\s*)?$",
            lower[max(0, hit.start() - 40):hit.start()], flags=re.IGNORECASE,
        )
        for hit in re.finditer(r"合并|汇总|\bcombine\b|\bpool\b", lower)
    )
    mentions_fisher_combination = bool(
        not mentions_meta_analysis
        and not fisher_disabled
        and (
            explicit_fisher
            or explicit_combiner
            or (
                any(term in lower for term in raw_pvalue_terms)
                and positive_pooling
            )
        )
    )
    return {
        "mentions_pca": "pca" in lower or "principal component" in lower,
        "mentions_differential_expression": any(term in lower for term in ("differential", "log2fc", "deg", "degs", "fold change", "\u5dee\u5f02", "\u8868\u8fbe")),
        "mentions_pathway_enrichment": any(term in lower for term in ("enrichment", "gsea", "gsva", "kegg", "pathway", "\u5bcc\u96c6", "\u901a\u8def")),
        "mentions_gene_list": any(term in lower for term in ("gene list", "genes contributing", "candidate genes", "\u57fa\u56e0\u5217\u8868")),
        "mentions_visualization": any(term in lower for term in ("plot", "figure", "visualization", "heatmap", "volcano", "bubble", "\u753b\u56fe", "\u51fa\u56fe", "\u53ef\u89c6\u5316", "\u56fe")),
        "mentions_exact_answer": any(term in lower for term in ("how many", "what proportion", "which", "what percent", "fold change", "\u591a\u5c11", "\u54ea\u4e9b", "\u6bd4\u4f8b", "\u767e\u5206\u6bd4")),
        "mentions_fisher_combination": mentions_fisher_combination,
        "mentions_meta_analysis": mentions_meta_analysis,
    }


def _contains_any(text: str, terms: Iterable[str]) -> bool:
    lower = (text or "").lower()
    return any(term.lower() in lower for term in terms)


def _mentions_reactome_query(text: str) -> bool:
    """Distinguish a current Reactome lookup/API request from local enrichment."""

    lower = str(text or "").lower()
    if "reactome" not in lower:
        return False
    if re.search(r"\br-[a-z]{3}-\d+", lower):
        return True
    return _contains_any(
        lower,
        (
            "reactome api", "content service", "analysis service", "stable id",
            "query", "search", "lookup", "retrieve", "current release", "database version",
            "\u67e5\u8be2", "\u641c\u7d22", "\u68c0\u7d22", "\u67e5\u627e", "\u63a5\u5165", "\u7248\u672c",
        ),
    )


def user_request_wants_task_collection_handling(user_request: str = "") -> bool:
    """Return True only when the user explicitly wants task-folder handling."""

    lower = (user_request or "").lower()
    if not lower.strip():
        return False
    explicit_terms = (
        "bixbench", "benchmark task", "task collection", "task folder", "task folders",
        "child task", "child tasks", "all tasks", "every task", "each task",
        "all txt", "every txt", "each txt", "all text files", "every text file",
        "question.txt", "question.md", "answer_key", "answer key", "answer-key",
        "solve_task_collection", "inspect_task_collection",
        "\u4efb\u52a1\u96c6\u5408", "\u4efb\u52a1\u96c6", "\u5b50\u4efb\u52a1",
        "\u6bcf\u4e2a\u4efb\u52a1", "\u6240\u6709\u4efb\u52a1", "\u5168\u90e8\u4efb\u52a1",
        "\u6bcf\u4e2a\u5b50\u6587\u4ef6\u5939", "\u6240\u6709\u5b50\u6587\u4ef6\u5939",
        "\u5168\u90e8txt", "\u6240\u6709txt", "\u6bcf\u4e2atxt", "\u9010\u4e2atxt",
        "\u8bfb\u53d6\u5168\u90e8", "\u8bfb\u53d6\u6240\u6709",
        "\u6807\u51c6\u7b54\u6848", "\u5b98\u65b9\u7b54\u6848", "\u7b54\u6848\u8868",
    )
    if any(term in lower for term in explicit_terms):
        return True
    if "\u95ee\u9898" in lower and "\u6570\u636e\u6e05\u5355" in lower:
        return True
    if "data" in lower and "\u6587\u4ef6\u6e05\u5355" in lower and "\u4efb\u52a1" in lower:
        return True
    if re.search(r"\b(?:question|task|prompt|request)[-_ ]?\d+\.(?:txt|md)\b", lower):
        return True
    return False


def _semantic_gene_candidates(text: str) -> List[str]:
    upper = str(text or "").upper()
    upper = re.sub(r"[A-Z]:[\\/][^\s`]+", " ", upper)
    upper = re.sub(r"`[^`]*`", " ", upper)
    tokens = re.findall(r"\b[A-Z][A-Z0-9]{1,9}\b", upper)
    skip = {
        "PCA", "PC", "PC1", "PC2", "KEGG", "GSEA", "GSVA", "DEG", "DEGS",
        "RNA", "DNA", "FC", "FDR", "LOG2", "LOG10", "TASK", "BIXBENCH",
        "WHAT", "WHICH", "HOW", "WHY", "WHEN", "WHERE", "IS", "ARE", "THE",
        "FOR", "AND", "OR", "OF", "TO", "IN", "ON", "BY", "WITH", "AS",
        "FROM", "AFTER", "USING", "USE", "USED", "DATA", "DIRECTORY",
        "USER", "USERS", "REN", "SAMPLE", "SAMPLES", "NORMAL", "TUMOR", "PROTEIN", "PROTEOMIC",
        "BETWEEN", "VALUE", "VALUES", "LEVEL", "LEVELS", "ABUNDANCE",
        "DIFFERENTIAL", "ADJUSTED", "PVAL", "PVALUE",
    }
    candidates: List[Tuple[int, int, str]] = []
    for index, token in enumerate(tokens):
        if token in skip or token.startswith("BIX") or re.fullmatch(r"Q\d+", token):
            continue
        if len(re.sub(r"[^A-Z]", "", token)) < 2:
            continue
        score = 0
        if any(ch.isdigit() for ch in token):
            score += 6
        if len(token) <= 6:
            score += 2
        if re.search(rf"\b{re.escape(token)}'S\b", upper):
            score += 3
        if token.endswith(("ASE", "IN", "OR")):
            score += 1
        candidates.append((score, index, token))
    seen = set()
    output: List[str] = []
    for _score, _index, token in sorted(candidates, key=lambda item: (-item[0], item[1])):
        if token not in seen:
            output.append(token)
            seen.add(token)
    return output


def _metric_candidate(name: str, score: int, reason: str, column_aliases: Iterable[str]) -> Dict[str, Any]:
    return {"name": name, "score": score, "reason": reason, "column_aliases": list(column_aliases)}


def _extract_pca_semantics(text: str) -> Dict[str, Any]:
    """Interpret PCA preprocessing state and explained-variance denominator."""
    lower = str(text or "").lower()
    pseudocount_match = re.search(r"\bpseudocount(?:\s+of|\s*=|\s*:)?\s*([0-9]+(?:\.[0-9]+)?)", lower)
    pseudocount = float(pseudocount_match.group(1)) if pseudocount_match else None

    pretransformed_log10 = bool(
        re.search(r"\b(?:already|previously|pre)[-\s]+log\s*10[-\s]?transformed\b", lower)
        or re.search(r"\b(?:input|supplied|provided|stored)\s+(?:matrix|data|values?)\s+(?:is|are|was|were)\s+log\s*10[-\s]?transformed\b", lower)
        or re.search(r"\blog[-\s]?transformed\b[^.?!;]{0,40}\bbase\s*10\b", lower)
        or re.search(r"\blog\s*10\s*(?:转换|轉換|转化|轉化)后", lower)
    )
    pretransformed_log2 = bool(
        re.search(r"\b(?:already|previously|pre)[-\s]+log\s*2[-\s]?transformed\b", lower)
        or re.search(r"\b(?:input|supplied|provided|stored)\s+(?:matrix|data|values?)\s+(?:is|are|was|were)\s+log\s*2[-\s]?transformed\b", lower)
        or re.search(r"\blog[-\s]?transformed\b[^.?!;]{0,40}\bbase\s*2\b", lower)
        or re.search(r"\blog\s*2\s*(?:转换|轉換|转化|轉化)后", lower)
    )
    pretransformed_log_generic = bool(
        re.search(r"\b(?:already\s+)?log[-\s]?transformed\b", lower)
        or re.search(r"(?:已|已经|已經).{0,12}\blog.{0,8}(?:转换|轉換|转化|轉化)", lower)
        or re.search(r"\blog.{0,8}(?:转换|轉換|转化|轉化)后", lower)
    )
    explicit_log10_action = bool(
        re.search(r"\b(?:apply|perform|run|use)\b[^.?!;]{0,60}\blog\s*10\b", lower)
        or re.search(r"\blog\s*10[-\s]?transform(?:ing)?\b", lower)
        or re.search(r"\b(?:pca|principal\s+component\s+analysis)\b[^.?!;]{0,80}\bon\s+(?:the\s+)?log\s*10[-\s]?transformed\b", lower)
        or re.search(r"\btransform\b[^.?!;]{0,60}\b(?:using|with)\s+log\s*10\b", lower)
        or re.search(r"(?:进行|執行|执行|应用|套用|apply).{0,20}\blog\s*10", lower)
    )
    explicit_log2_action = bool(
        re.search(r"\b(?:apply|perform|run|use)\b[^.?!;]{0,60}\blog\s*2\b", lower)
        or re.search(r"\blog\s*2[-\s]?transform(?:ing)?\b", lower)
        or re.search(r"\b(?:pca|principal\s+component\s+analysis)\b[^.?!;]{0,80}\bon\s+(?:the\s+)?log\s*2[-\s]?transformed\b", lower)
        or re.search(r"\btransform\b[^.?!;]{0,60}\b(?:using|with)\s+log\s*2\b", lower)
        or re.search(r"(?:进行|執行|执行|应用|套用|apply).{0,20}\blog\s*2", lower)
    )
    explicit_log_generic_action = bool(
        re.search(r"\b(?:apply|perform|run|use)\b[^.?!;]{0,60}\blog\b", lower)
        or re.search(r"(?:进行|執行|执行|应用|套用|apply).{0,20}\blog.{0,8}(?:转换|轉換|转化|轉化)", lower)
    )

    if pretransformed_log10 and not explicit_log10_action:
        preprocessing = {
            "input_state": "already_transformed",
            "input_scale": "log10",
            "apply_transform": "raw",
            "pseudocount": pseudocount,
            "reason": (
                "The wording describes a log10-transformed matrix as the PCA input, so the "
                "stored values are used directly and log10 is not applied a second time."
            ),
        }
    elif pretransformed_log2 and not explicit_log2_action:
        preprocessing = {
            "input_state": "already_transformed",
            "input_scale": "log2",
            "apply_transform": "raw",
            "pseudocount": pseudocount,
            "reason": (
                "The wording describes a log2-transformed matrix as the PCA input, so the "
                "stored values are used directly and log2 is not applied a second time."
            ),
        }
    elif pretransformed_log_generic and not explicit_log_generic_action:
        preprocessing = {
            "input_state": "already_transformed",
            "input_scale": "log",
            "apply_transform": "raw",
            "pseudocount": pseudocount,
            "reason": (
                "The wording describes an already log-transformed matrix as the PCA input, so "
                "the stored values are used directly and no additional log transform is applied."
            ),
        }
    elif explicit_log10_action:
        preprocessing = {
            "input_state": "requires_transform",
            "input_scale": "raw",
            "apply_transform": "log10p1",
            "pseudocount": 1.0 if pseudocount is None else pseudocount,
            "reason": "The wording explicitly instructs the workflow to apply a log10 transformation before PCA.",
        }
    elif explicit_log2_action:
        preprocessing = {
            "input_state": "requires_transform",
            "input_scale": "raw",
            "apply_transform": "log2p1",
            "pseudocount": 1.0 if pseudocount is None else pseudocount,
            "reason": "The wording explicitly instructs the workflow to apply a log2 transformation before PCA.",
        }
    elif explicit_log_generic_action:
        preprocessing = {
            "input_state": "requires_transform",
            "input_scale": "raw",
            "apply_transform": "log1p",
            "pseudocount": 1.0 if pseudocount is None else pseudocount,
            "reason": "The wording explicitly instructs the workflow to apply a log transformation before PCA, but no base is specified.",
        }
    else:
        preprocessing = {
            "input_state": "as_provided",
            "input_scale": "unspecified",
            "apply_transform": "raw",
            "pseudocount": pseudocount,
            "reason": "No explicit preprocessing action was requested; PCA uses the supplied matrix values.",
        }

    top_n_match = re.search(
        r"\b(?:top|leading|first)\s+(\d+)\s+(?:principal\s+components|pcs?)\b",
        lower,
    )
    if top_n_match:
        top_n = max(1, int(top_n_match.group(1)))
        denominator = {
            "mode": "top_n",
            "top_n": top_n,
            "reason": f"The request explicitly limits the variance denominator to the first {top_n} components.",
        }
    else:
        denominator = {
            "mode": "all",
            "top_n": None,
            "reason": (
                "Total dataset variance means the sum across all available principal components."
                if re.search(r"\btotal\s+variance\b|\bvariance\s+in\s+the\s+(?:data|dataset|matrix)\b", lower)
                else "No truncated-component denominator was requested; all available components are used."
            ),
        }

    preprocessing["requires_data_scale_profile"] = bool(
        re.search(r"\blog\b|\blog\s*2\b|\blog\s*10\b|转换|轉換|转化|轉化|transformed|transform", lower)
    )

    return {"preprocessing": preprocessing, "variance_denominator": denominator}


def _extract_task_intent_legacy(question_text: str = "", user_request: str = "") -> Dict[str, Any]:
    """Read the full request into a structured intent before choosing columns."""
    text = "\n".join(part.strip() for part in (question_text or "", user_request or "") if part and str(part).strip())
    lower = text.lower()
    metrics: List[Dict[str, Any]] = []

    adjusted_p = bool(re.search(r"\badjusted\s+p[-\s]?value\b|\badj\.?\s*p\b|\bpadj\b|\bfdr\b|\bq[-\s]?value\b", lower))
    any_p = bool(re.search(r"\bp[-\s]?value\b|\bpvalue\b|\bp\.?\s*val\b|\bpval\b", lower))
    if adjusted_p:
        metrics.append(_metric_candidate("adjusted_pvalue", 100, "The request explicitly asks for adjusted p-value/FDR/q-value; group words are contrast context.", ["adj.Pval", "adj.P.Val", "adj.P.Value", "adjusted p-value", "padj", "FDR", "qvalue", "q.value"]))
    elif any_p:
        metrics.append(_metric_candidate("pvalue", 95, "The request asks for a p-value and does not specify adjusted/FDR.", ["p.value", "P.Value", "pvalue", "PValue", "p-value", "pval"]))
    if re.search(r"\blog2\s*(fold\s*change|fc)\b|\blog2fc\b|\blogfc\b", lower):
        metrics.append(_metric_candidate("log2_fold_change", 90, "The request asks for log2 fold change/log2FC.", ["log2FC", "log2 fold change", "log2_fold_change", "logFC"]))
    if re.search(r"\bfold\s*change\b|\bratio\b|\bfc\b", lower) and not re.search(r"\blog2", lower):
        metrics.append(_metric_candidate("fold_change", 80, "The request asks for fold change/ratio.", ["FC", "fold change", "Ratio", "ratio"]))

    normal_context = bool(re.search(r"\bbetween\s+[^.?!;]*\bnormal\b|\bnormal\s+(samples?|group|condition)\b", lower))
    if re.search(r"\b(normal|baseline|basal|control)\b", lower) and re.search(r"\b(level|levels|abundance|amount|expression)\b", lower):
        score = 45 if normal_context and metrics else 75
        reason = "Normal/control level is the requested output." if score >= 75 else "Normal appears in the comparison context and should not override a stronger requested metric."
        metrics.append(_metric_candidate("normal_level", score, reason, ["Normal", "normal", "base normal", "control"]))
    if re.search(r"\b(tumou?r)\b", lower) and re.search(r"\b(level|levels|abundance|amount|expression)\b", lower):
        metrics.append(_metric_candidate("tumor_level", 45 if metrics else 70, "Tumor level appears in the request; lower priority when another statistic is explicit.", ["Tumor", "tumor", "case", "disease"]))
    if re.search(r"\b(first\s+principal\s+component|pc1)\b", lower) and re.search(r"\bvariance\b|\bexplained\b", lower):
        metrics.append(_metric_candidate("pca_pc1_variance_percent", 100, "The request asks for percentage of total variance explained by PC1.", ["PC1 variance", "explained variance ratio", "variance_percent"]))

    metrics.sort(key=lambda item: int(item.get("score", 0)), reverse=True)
    primary = metrics[0] if metrics else _metric_candidate("unspecified", 0, "No single requested metric could be determined from the full question.", [])
    modality = "protein" if re.search(r"\bprotein\b|\bproteomic\b|\bproteomics\b", lower) else ("transcriptome" if re.search(r"\brna\b|\btranscript|\bgene expression\b|\bmrna\b", lower) else "unspecified")
    contrast: Dict[str, str] = {}
    between = re.search(r"\bbetween\s+([^?.;]+?)\s+and\s+([^?.;]+?)(?:\s+samples?|\s+groups?|\s+conditions?)?\b", lower)
    if between:
        contrast = {"left": between.group(1).strip(), "right": between.group(2).strip(), "type": "between"}

    pca_semantics = _extract_pca_semantics(text) if primary.get("name") == "pca_pc1_variance_percent" else {}
    return {
        "raw_text": text,
        "operation": "pca" if primary.get("name") == "pca_pc1_variance_percent" else ("unknown" if primary.get("name") == "unspecified" else "table_lookup"),
        "primary_metric": primary,
        "metric_candidates": metrics,
        "target_entities": {"genes_or_proteins": _semantic_gene_candidates(text)},
        "contrast": contrast,
        "modality": modality,
        "pca": pca_semantics,
        "interpretation_warnings": [
            "Multiple measurement terms were found; lower-priority terms are treated as context."
        ] if len(metrics) > 1 else [],
        "read_strategy": "Read the whole question first, identify the requested output metric, then use comparison/group words only as context unless they are themselves the requested output.",
    }


def extract_task_intent(
    question_text: str = "",
    user_request: str = "",
    requirement_spec: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Return the normalized requirement while preserving legacy intent keys."""

    spec = parse_requirement_spec(
        user_request,
        task_text=question_text,
        model_spec=requirement_spec,
    )
    intent = requirement_spec_to_legacy_intent(spec)
    if (intent.get("primary_metric") or {}).get("name") == "pca_pc1_variance_percent":
        intent["pca"] = _extract_pca_semantics(spec.raw_request)
    return intent


def _dedupe(values: Iterable[str]) -> List[str]:
    seen = set()
    output = []
    for value in values:
        if not value:
            continue
        key = str(value)
        if key not in seen:
            output.append(key)
            seen.add(key)
    return output


def _classify_user_request(user_request: str, task_text: str = "") -> Dict[str, Any]:
    text = "\n".join(part for part in (user_request or "", task_text or "") if part)
    lower = text.lower()
    task_intent = extract_task_intent(task_text, user_request=user_request)
    source_selection = task_intent.get("source_selection") or {}
    explicit_source_count = len(source_selection.get("explicit_paths") or [])
    requests_set_intersection = bool(
        re.search(r"(?:upset|venn).{0,16}(?:交集|intersection|overlap)", lower)
        or re.search(r"(?:交集|intersection|overlap).{0,16}(?:upset|venn)", lower)
    )
    requests_direction_heatmap = bool(
        re.search(r"(?:热图|heatmap).{0,20}(?:上下调|方向|up.?down|direction)", lower)
        or re.search(r"(?:上下调|方向|up.?down|direction).{0,20}(?:热图|heatmap)", lower)
        or re.search(r"(?:交集|intersection).{0,16}(?:热图|heatmap)", lower)
    )
    requests_multi_dataset_intersection = bool(
        explicit_source_count >= 2
        and (requests_set_intersection or requests_direction_heatmap)
    )
    requests_clustered_bubble_matrix = bool(
        re.search(
            r"(?:聚类气泡矩阵|气泡矩阵|气泡热图|clustered\s+bubble\s+matrix|bubble\s+matrix)",
            lower,
        )
    )
    requests_gene_pathway_bubble_pair = bool(
        requests_clustered_bubble_matrix
        and _contains_any(lower, ("基因", "gene"))
        and _contains_any(lower, ("通路", "pathway", "kegg", "gsea"))
    )
    requests_rna_protein_spearman = bool(
        "spearman" in lower
        and _contains_any(lower, ("rna", "mrna", "转录", "transcript"))
        and _contains_any(lower, ("protein", "proteome", "蛋白"))
        and _contains_any(lower, ("correlation", "scatter", "density", "相关", "散点", "密度"))
    )
    requests_fisher_combination = _question_terms(text)["mentions_fisher_combination"]
    requests_meta_analysis = _question_terms(text)["mentions_meta_analysis"]
    requests_joint_pca = bool(
        _contains_any(lower, ("pca", "principal component", "主成分"))
        and _contains_any(lower, ("joint", "combined", "together", "same plot", "联合", "合并", "一起", "同一张"))
    )
    requests_gene_cox = bool(
        _contains_any(lower, ("cox", "coxph", "proportional hazard", "比例风险"))
    )
    requests_pathway_crosstalk = bool(
        _contains_any(
            lower, ("crosstalk", "cross-talk", "通路串扰", "通路交互", "通路互作")
        )
    )

    intents = []
    requested_outputs = []
    recommended_tools = []
    missing_info = []
    constraints = [
        "Analysis and plotting must stay inside Gene2DiseaseTools white-listed software tools.",
        "Do not execute arbitrary Python/R/shell code.",
        "Do not read answer-key, solution, or target-answer files while solving tasks.",
    ]
    reactome_query = _mentions_reactome_query(text)
    if reactome_query:
        intents.append("reactome_query")
        requested_outputs.append("current Reactome query result table")
        recommended_tools.append("query_reactome")

    if requests_rna_protein_spearman:
        intents.extend(["rna_protein_spearman_correlation", "visualization"])
        requested_outputs.extend([
            "sample-wise RNA-protein Spearman correlation density figure",
            "gene-wise group correlation comparison table",
            "paired group scatter-grid figure",
            "one paired scatter figure per selected gene",
        ])
        recommended_tools.append("run_rna_protein_spearman")

    if requests_joint_pca:
        intents.extend(["joint_sample_pca", "visualization"])
        requested_outputs.extend([
            "one joint PCA coordinate table across compatible datasets",
            "Dataset × Group PCA figure",
            "common-feature and preprocessing audit tables",
        ])
        recommended_tools.append("run_joint_pca_analysis")

    if requests_gene_cox:
        intents.append("gene_cox_survival")
        requested_outputs.extend([
            "gene-wise univariable Cox result table",
            "gene-wise covariate-adjusted Cox result table when covariates are supplied",
            "HR, 95% confidence interval, p-value, adjusted p-value, and fit audit",
            "optional independent-cohort log-HR meta-analysis table",
        ])
        recommended_tools.append("run_gene_cox_analysis")
        constraints.append(
            "Preserve censoring: event must be encoded 0=censored and 1=event; do not replace Cox with survival-time correlation."
        )

    if requests_pathway_crosstalk:
        intents.append("pathway_crosstalk")
        requested_outputs.extend([
            "cross-dataset gene-pathway evidence table",
            "retained gene-pathway pair table",
            "gene-level pathway crosstalk score table",
            "pathway-level crosstalk summary",
        ])
        recommended_tools.append("run_pathway_crosstalk")
        constraints.append(
            "Treat crosstalk score as repeated enrichment evidence, not causal or physical interaction evidence."
        )

    if requests_fisher_combination:
        intents.append("fisher_pvalue_combination")
        requested_outputs.extend([
            "gene-aligned Fisher combined p-value table",
            "BH/BY-adjusted Fisher result table",
            "input-column and missingness audit",
            "direction-consistency audit when log2FC is available",
        ])
        recommended_tools.append("combine_differential_pvalues")

    if requests_meta_analysis:
        intents.append("same_omics_meta_analysis")
        requested_outputs.extend([
            "feature-aligned fixed and random-effects meta-analysis table",
            "Q, I-squared, and tau-squared heterogeneity audit",
            "BH/BY-adjusted primary meta-analysis result table",
            "two-study limited/conflicting evidence audit",
            "strong/moderate/limited/conflicting feature evidence grades",
            "Fisher and signed Stouffer sensitivity summaries when raw p-values are available",
        ])
        recommended_tools.append("meta_analyze_differential_results")
        constraints.extend([
            "Run meta-analysis only with at least two independent same-omics differential-result tables.",
            "Require an explicit or safely inferred omics type before execution.",
            "Require a common contrast direction and common-scale unshrunk effect plus standard error.",
            "Do not choose fixed versus random effects from the Q-test result; Q/I-squared are descriptive heterogeneity evidence.",
            "Two-study results cannot enter the high-confidence concordant output.",
        ])

    if _contains_any(lower, ("batch", "each subfolder", "all subfolders", "all tasks", "\u6279\u91cf", "\u6bcf\u4e2a\u5b50\u6587\u4ef6\u5939", "\u5168\u90e8\u4efb\u52a1", "\u6240\u6709\u4efb\u52a1")):
        intents.append("batch_task_collection")
        requested_outputs.append("per-task inventory and supported workflow plan")
    if _contains_any(lower, ("\u67e5\u770b", "\u8bfb\u53d6", "\u5217\u51fa", "\u8bc6\u522b", "\u6587\u4ef6", "\u76ee\u5f55", "\u5b50\u6587\u4ef6\u5939")):
        intents.append("inspect_input_structure")
        requested_outputs.append("table/profile preview")
        recommended_tools.append("inspect_table_columns")
    if not requests_fisher_combination and not requests_meta_analysis and not requests_gene_cox and not requests_pathway_crosstalk and _contains_any(lower, ("complete", "run", "\u5b8c\u6210", "\u6267\u884c", "\u5904\u7406", "\u5206\u6790", "\u4efb\u52a1", "\u5168\u9762", "\u5b8c\u6574")):
        intents.append("data_analysis")
        requested_outputs.append("supported analysis outputs")
        recommended_tools.append("auto_analyze_dataset")
    if not requests_fisher_combination and not requests_meta_analysis and not requests_gene_cox and not requests_pathway_crosstalk and _contains_any(lower, ("\u5dee\u5f02", "\u8868\u8fbe", "\u8868\u8fbe\u91cf", "p\u503c")):
        intents.append("differential_expression")
        requested_outputs.extend(["p-value result table", "differential result table"])
        recommended_tools.append("run_pvalue_analysis")
    if _contains_any(lower, ("\u5bcc\u96c6", "\u901a\u8def")):
        intents.append("pathway_enrichment")
        requested_outputs.extend(["pathway enrichment table", "pathway plot-ready table"])
        recommended_tools.append("run_pathway_enrichment")
        if "msea" in lower:
            recommended_tools.append("run_metabolite_msea")
    if _contains_any(lower, ("\u57fa\u56e0\u5217\u8868", "\u5355\u57fa\u56e0", "\u75be\u75c5", "\u6ce8\u91ca")):
        intents.append("gene_or_disease_annotation")
        requested_outputs.extend(["gene-disease association table", "pathway mapping table"])
        recommended_tools.append("query_gene_list")
    if requests_multi_dataset_intersection or _contains_any(lower, ("\u591a\u7ec4\u5b66", "\u86cb\u767d\u7ec4", "\u4ee3\u8c22\u7ec4", "\u8f6c\u5f55\u7ec4", "\u6574\u5408", "\u4ea4\u96c6\u57fa\u56e0", "\u4ea4\u96c6\u901a\u8def", "\u4ea4\u96c6\u70ed\u56fe", "upset\u56fe\u4ea4\u96c6")):
        intents.append("multiomics_integration")
        requested_outputs.extend(["multi-omics candidate table", "multi-omics plot-ready files"])
        recommended_tools.append("integrate_multiomics_results")
    if _contains_any(lower, ("\u51fa\u56fe", "\u753b\u56fe", "\u53ef\u89c6\u5316", "\u70ed\u56fe", "\u706b\u5c71\u56fe", "\u7f51\u7edc")):
        intents.append("visualization")
        requested_outputs.append("built-in Scientific Visualization figure")
        recommended_tools.append("generate_visualization_plot")

    if _contains_any(lower, ("inspect", "preview", "columns", "格式", "列名", "预览", "检查")):
        intents.append("inspect_input_structure")
        requested_outputs.append("table/profile preview")
        recommended_tools.append("inspect_table_columns")
    if not requests_fisher_combination and not requests_meta_analysis and not requests_gene_cox and not requests_pathway_crosstalk and _contains_any(lower, ("analyze", "analysis", "process", "处理", "分析", "完整", "全面")):
        intents.append("data_analysis")
        requested_outputs.append("supported analysis outputs")
        recommended_tools.append("auto_analyze_dataset")
    if not requests_fisher_combination and not requests_meta_analysis and not requests_gene_cox and not requests_pathway_crosstalk and _contains_any(lower, ("differential", "log2fc", "fold change", "p-value", "p value", "pvalue", "差异", "p值", "表达")):
        intents.append("differential_expression")
        requested_outputs.extend(["p-value result table", "differential result table"])
        recommended_tools.append("run_pvalue_analysis")
        if not _contains_any(lower, ("conditions=", "control", "treatment", "case", "group", "分组", "对照", "处理组")):
            missing_info.append("sample grouping/contrast may be needed before differential analysis")
        if not _contains_any(lower, ("data_scale=", "raw_count", "log2", "normalized", "is_log2", "原始count", "标准化")):
            missing_info.append("expression scale may be needed before p-value analysis")
    if _contains_any(lower, ("pathway", "enrichment", "gsea", "gsva", "kegg", "通路", "富集")):
        intents.append("pathway_enrichment")
        requested_outputs.extend(["pathway enrichment table", "pathway plot-ready table"])
        recommended_tools.append("run_pathway_enrichment")
        if "msea" in lower:
            recommended_tools.append("run_metabolite_msea")
    if _contains_any(lower, ("gene list", "single gene", "disease", "annotation", "基因列表", "单基因", "疾病", "注释")):
        intents.append("gene_or_disease_annotation")
        requested_outputs.extend(["gene-disease association table", "pathway mapping table"])
        recommended_tools.append("query_gene_list")
    if requests_multi_dataset_intersection or requests_gene_pathway_bubble_pair or _contains_any(lower, ("multi-omics", "multiomics", "proteome", "metabolome", "transcriptome", "shared gene", "shared pathway", "intersection heatmap", "multi-set intersection", "多组学", "蛋白组", "代谢组", "转录组", "整合", "交集基因", "交集通路", "交集热图", "upset图交集", "upset 图交集")):
        intents.append("multiomics_integration")
        requested_outputs.extend([
            "multi-omics candidate table",
            "multi-omics plot-ready files",
            "UpSet intersection plot" if requests_set_intersection else "",
            "intersection gene direction heatmap" if requests_direction_heatmap else "",
            "feature intersection audit tables" if requests_multi_dataset_intersection else "",
        ])
        recommended_tools.append("integrate_multiomics_results")
    if requests_clustered_bubble_matrix:
        intents.extend(["clustered_bubble_matrix", "visualization"])
        requested_outputs.append("clustered bubble matrix with signed effect color and significance bubble size")
        recommended_tools.append("generate_visualization_plot")
    if requests_gene_pathway_bubble_pair:
        requested_outputs.extend([
            "gene clustered bubble matrix",
            "pathway clustered bubble matrix",
            "clustered bubble display and row-order audit tables",
        ])
        recommended_tools.extend([
            "integrate_multiomics_results",
            "run_pathway_enrichment",
            "generate_visualization_plot",
        ])
    if _contains_any(lower, ("plot", "figure", "visual", "heatmap", "volcano", "pca", "venn", "upset", "network", "出图", "画图", "可视化", "热图", "火山图", "网络")):
        intents.append("visualization")
        requested_outputs.append("built-in Scientific Visualization figure")
        recommended_tools.append("generate_visualization_plot")
    if _contains_any(lower, ("compose", "panel", "figure composer", "拼图", "组合图", "面板图")):
        intents.append("figure_composition")
        requested_outputs.append("composed panel figure")
        recommended_tools.append("compose_figure_panels")
    if _contains_any(lower, ("custom plot", "自定义图", "模板")):
        intents.append("custom_plot_template")
        requested_outputs.append("reviewable custom plot template")
        recommended_tools.append("create_custom_plot_template")

    if not intents:
        intents.append("general_question_or_unclear_request")
        missing_info.append("clarify whether the user wants inspection, analysis, visualization, annotation, or a report")

    if requests_multi_dataset_intersection or requests_gene_pathway_bubble_pair:
        intents = ["multiomics_integration", "visualization"] + intents
        recommended_tools = [
            "integrate_multiomics_results", "generate_visualization_plot"
        ] + recommended_tools
        missing_info = [
            item for item in missing_info
            if item not in (
                "sample grouping/contrast may be needed before differential analysis",
                "expression scale may be needed before p-value analysis",
            )
        ]

    if requests_fisher_combination:
        intents = ["fisher_pvalue_combination"] + intents
        recommended_tools = ["combine_differential_pvalues"] + [
            tool for tool in recommended_tools
            if tool not in {"run_pvalue_analysis", "auto_analyze_dataset"}
        ]
        missing_info = [
            item for item in missing_info
            if item not in {
                "sample grouping/contrast may be needed before differential analysis",
                "expression scale may be needed before p-value analysis",
            }
        ]

    if requests_meta_analysis:
        intents = ["same_omics_meta_analysis"] + intents
        recommended_tools = ["meta_analyze_differential_results"] + [
            tool for tool in recommended_tools
            if tool not in {
                "run_pvalue_analysis", "auto_analyze_dataset",
                "combine_differential_pvalues", "integrate_multiomics_results",
            }
        ]
        missing_info = [
            item for item in missing_info
            if item not in {
                "sample grouping/contrast may be needed before differential analysis",
                "expression scale may be needed before p-value analysis",
            }
        ]

    if requests_rna_protein_spearman:
        intents = ["rna_protein_spearman_correlation", "visualization"] + intents
        recommended_tools = ["run_rna_protein_spearman"] + [
            tool for tool in recommended_tools
            if tool not in {
                "run_pvalue_analysis", "auto_analyze_dataset",
                "integrate_multiomics_results", "generate_visualization_plot",
            }
        ]
        missing_info = [
            item for item in missing_info
            if item not in {
                "sample grouping/contrast may be needed before differential analysis",
                "expression scale may be needed before p-value analysis",
            }
        ]

    if requests_gene_cox:
        intents = ["gene_cox_survival"] + intents
        recommended_tools = ["run_gene_cox_analysis"] + [
            tool for tool in recommended_tools
            if tool not in {"run_pvalue_analysis", "auto_analyze_dataset"}
        ]

    if requests_pathway_crosstalk:
        intents = ["pathway_crosstalk"] + intents
        recommended_tools = ["run_pathway_crosstalk"] + [
            tool for tool in recommended_tools
            if tool not in {"run_pathway_enrichment", "auto_analyze_dataset"}
        ]

    return {
        "raw_request": user_request or "",
        "task_text_used": bool(task_text),
        "primary_intent": intents[0],
        "intents": _dedupe(intents),
        "requested_outputs": _dedupe(requested_outputs),
        "recommended_tools": _dedupe(tool for tool in recommended_tools if tool in GENE2DISEASE_EXECUTION_TOOLS),
        "structured_task_intent": task_intent,
        "missing_or_ambiguous_info": _dedupe(missing_info),
        "constraints": constraints,
        "mentions_short_answer": _contains_any(lower, ("answer", "short answer", "最终答案", "答案", "只输出")),
        "mentions_complete_workflow": _contains_any(lower, ("complete", "full", "comprehensive", "完整", "全面", "全流程")),
    }


def _collect_input_context(
    input_files: Optional[Iterable[Any]] = None,
    task_dir: Any = "",
    *,
    user_request: str = "",
    scan_task_context: Optional[bool] = None,
    include_content_profiles: bool = True,
    max_profile_files: int = DEFAULT_MAX_PROFILE_FILES,
    max_preview_rows: int = 5,
) -> Dict[str, Any]:
    files = []
    bundles = []
    collections = []
    unsupported = []
    paths = normalize_path_list(input_files or [])
    if task_dir:
        paths.insert(0, str(task_dir))
    if scan_task_context is None:
        scan_task_context = user_request_wants_task_collection_handling(user_request)

    for path in _dedupe(paths):
        info = classify_input_file(path)
        files.append(info)
        if info["kind"] == "directory":
            if scan_task_context:
                try:
                    collection = inspect_task_collection(
                        path,
                        max_files_per_task=0,
                        include_text_preview=True,
                        include_table_profiles=include_content_profiles,
                        max_profile_files_per_task=max_profile_files,
                        max_preview_rows=max_preview_rows,
                        user_request=user_request,
                    )
                    if collection.get("task_count"):
                        collections.append(collection)
                        for task in collection.get("tasks") or []:
                            bundles.append(task)
                            unsupported.extend(task.get("unsupported_files") or [])
                    else:
                        bundle = inspect_task_bundle(
                            path,
                            max_files=0,
                            include_text_preview=True,
                            include_table_profiles=include_content_profiles,
                            max_profile_files=max_profile_files,
                            max_preview_rows=max_preview_rows,
                            user_request=user_request,
                        )
                        bundles.append(bundle)
                        unsupported.extend(bundle.get("unsupported_files") or [])
                except Exception as exc:  # keep requirement understanding non-blocking
                    unsupported.append({"path": path, "kind": "directory_scan_failed", "error": str(exc)})
            else:
                try:
                    dir_files, _truncated = _iter_relevant_task_files(_as_path(path), max_files=DEFAULT_MAX_BUNDLE_FILES)
                    files.extend(dir_files)
                    unsupported.extend(item for item in dir_files if item.get("kind") == "unsupported")
                except Exception as exc:
                    unsupported.append({"path": path, "kind": "directory_inventory_failed", "error": str(exc)})
        elif info["kind"] == "unsupported":
            unsupported.append(info)

    table_files = [item for item in files if item.get("kind") == "table_data"]
    task_text_files = [item for item in files if item.get("kind") == "task_text"]
    answer_key_files = [item for item in files if item.get("kind") == "answer_key_excluded"]
    for bundle in bundles:
        table_files.extend(bundle.get("data_files") or [])
        task_text_files.extend(bundle.get("task_text_files") or [])

    table_files = _dedupe_file_infos(table_files)
    task_text_files = _dedupe_file_infos(task_text_files)
    profile_errors: List[Dict[str, Any]] = []
    table_profiles_truncated = False
    if include_content_profiles and table_files:
        table_files, profile_errors, table_profiles_truncated = _profile_table_file_infos(
            table_files,
            user_request=user_request,
            max_files=max_profile_files,
            max_preview_rows=max_preview_rows,
        )
    if include_content_profiles:
        task_text_files = [
            item if item.get("content_profile") else _profile_text_file_info(item)
            for item in task_text_files
        ]

    return {
        "input_files": files,
        "task_bundles": bundles,
        "task_collections": collections,
        "table_files": table_files,
        "task_text_files": task_text_files,
        "answer_key_files_excluded": answer_key_files,
        "unsupported_files": unsupported,
        "content_understanding": _summarize_content_understanding(table_files, task_text_files),
        "table_profile_errors": profile_errors,
        "table_profiles_truncated": table_profiles_truncated,
        "include_content_profiles": bool(include_content_profiles),
    }


def understand_user_request(
    *,
    user_request: str = "",
    input_files: Optional[Iterable[Any]] = None,
    task_dir: Any = "",
    task_text: str = "",
    requirement_spec: Optional[Dict[str, Any]] = None,
    authorized_roots: Optional[Iterable[Any]] = None,
    resolve_source_references: bool = True,
    max_source_candidates: int = 0,
    include_content_profiles: bool = True,
    max_profile_files: int = DEFAULT_MAX_PROFILE_FILES,
    max_preview_rows: int = 5,
) -> Dict[str, Any]:
    """Understand user intent and tool boundaries before any data processing."""

    preliminary_requirement = parse_requirement_spec(user_request, model_spec=requirement_spec)
    preliminary_selection = preliminary_requirement.source_selection or {}
    selects_instruction_text = any(
        str(pattern).casefold().endswith((".txt", ".md"))
        for pattern in preliminary_selection.get("include_patterns") or []
    ) or any(
        str(path).casefold().endswith((".txt", ".md"))
        for path in preliminary_selection.get("explicit_paths") or []
    )
    wants_task_context = (
        user_request_wants_task_collection_handling(user_request)
        or bool(task_dir)
        or bool(selects_instruction_text)
    )
    input_context = _collect_input_context(
        input_files=input_files,
        task_dir=task_dir,
        user_request=user_request,
        scan_task_context=wants_task_context,
        include_content_profiles=include_content_profiles,
        max_profile_files=max_profile_files,
        max_preview_rows=max_preview_rows,
    )
    if not task_text:
        collections = input_context.get("task_collections") or []
        if wants_task_context:
            for collection in collections:
                excerpts = []
                for task in (collection.get("tasks") or [])[:25]:
                    preview = task.get("question_preview") or ""
                    if preview:
                        excerpts.append(f"{task.get('task_id', 'task')}:\n{preview}")
                if excerpts:
                    task_text = "\n\n".join(excerpts)
                    break
    if not task_text and wants_task_context:
        for bundle in input_context.get("task_bundles") or []:
            if bundle.get("question_preview"):
                task_text = bundle.get("question_preview", "")
                break
    if not task_text and wants_task_context:
        text_file_paths = [
            item.get("path", "")
            for item in (input_context.get("task_text_files") or [])[:10]
            if item.get("path")
        ]
        if text_file_paths:
            task_text = _preview_instruction_files(text_file_paths, max_text_chars=4000)
    if not task_text:
        for item in input_context.get("task_text_files") or []:
            preview = (item.get("content_profile") or {}).get("content_preview") or ""
            if preview:
                task_text = preview
                break

    normalized_requirement = parse_requirement_spec(
        user_request,
        task_text=task_text,
        model_spec=requirement_spec,
    )
    request = _classify_user_request(user_request=user_request, task_text=task_text)
    structured_task_intent = requirement_spec_to_legacy_intent(normalized_requirement)
    if (structured_task_intent.get("primary_metric") or {}).get("name") == "pca_pc1_variance_percent":
        structured_task_intent["pca"] = _extract_pca_semantics(normalized_requirement.raw_request)
    request["structured_task_intent"] = structured_task_intent
    request["requirement_spec"] = normalized_requirement.to_dict()

    resolution_request = strip_optional_companion_references(user_request)
    source_resolution = resolve_input_sources(
        input_files=input_files,
        task_dir=task_dir,
        task_text="\n".join(
            part for part in (resolution_request, task_text) if str(part or "").strip()
        ),
        authorized_roots=authorized_roots,
        inspect_references=bool(resolve_source_references),
        max_candidates=max_source_candidates,
        source_selection=normalized_requirement.source_selection,
        source_bindings=normalized_requirement.source_bindings,
    )
    input_context["source_resolution_summary"] = source_resolution.get("summary") or {}
    table_files = input_context.get("table_files") or []
    unsupported_files = input_context.get("unsupported_files") or []
    answer_key_files = input_context.get("answer_key_files_excluded") or []
    task_collections = input_context.get("task_collections") or []

    limitations = []
    if unsupported_files:
        limitations.append(f"{len(unsupported_files)} input file(s) are outside current table/visualization support.")
    if input_context.get("table_profile_errors"):
        limitations.append(
            f"{len(input_context.get('table_profile_errors') or [])} table file(s) could not be content-profiled."
        )
    if input_context.get("table_profiles_truncated"):
        limitations.append(
            f"Content profiling stopped at the configured limit of {max_profile_files} table file(s); all files remain inventoried."
        )
    if answer_key_files:
        limitations.append("Answer-key/solution files were excluded from understanding and execution.")
    if any((collection.get("answer_key_task_count") or 0) for collection in task_collections):
        limitations.append("Answer-key/solution files were detected inside task folders and intentionally not read.")
    limitations.extend(source_resolution.get("limitations") or [])
    selection_manifest = source_resolution.get("selection_manifest") or {}
    if selection_manifest.get("enforce_coverage") and not selection_manifest.get("selection_complete"):
        limitations.append("The explicit input-source selection is incomplete and must not be reported as fully processed.")
    binding_manifest = source_resolution.get("binding_manifest") or {}
    if binding_manifest.get("binding_count") and not binding_manifest.get("binding_complete"):
        limitations.append("One or more user-declared file roles could not be resolved uniquely and remain unfinished.")
    if not table_files and any(
        intent in request["intents"]
        for intent in ("data_analysis", "differential_expression", "pathway_enrichment", "visualization", "multiomics_integration")
    ):
        limitations.append("No supported data table was identified for downstream Gene2DiseaseTools execution.")

    needs_user_confirmation = bool(request["missing_or_ambiguous_info"])
    if request["primary_intent"] == "general_question_or_unclear_request":
        needs_user_confirmation = True

    recommended_sequence = ["understand_user_request"]
    if wants_task_context and any((collection.get("task_count") or 0) > 1 for collection in task_collections):
        recommended_sequence.extend(["inspect_task_collection", "read_text_files"])
    elif wants_task_context and input_context.get("task_bundles"):
        recommended_sequence.extend(["inspect_task_bundle", "read_text_file", "assess_task_feasibility"])
    elif wants_task_context and input_context.get("task_text_files"):
        recommended_sequence.extend(["read_text_file", "assess_task_feasibility"])
    if table_files:
        recommended_sequence.extend(request["recommended_tools"] or ["inspect_table_columns"])

    content_understanding = input_context.get("content_understanding") or {}
    directly_matching_tables = []
    for item in content_understanding.get("useful_information") or []:
        matched_columns = [
            column
            for column in item.get("useful_columns") or []
            if column.get("matches_user_request")
        ]
        if matched_columns:
            directly_matching_tables.append({
                "file_path": item.get("file_path", ""),
                "table_name": item.get("table_name", ""),
                "sheet_name": item.get("sheet_name", ""),
                "matched_columns": matched_columns,
                "inferred_table_types": item.get("inferred_table_types") or [],
            })
    multi_table_files = [
        item.get("path", "")
        for item in table_files
        if int((item.get("content_profile") or {}).get("table_count") or 0) > 1
    ]
    requirement_data_alignment = {
        "source_selection": source_resolution.get("selection_manifest") or {},
        "source_bindings": source_resolution.get("binding_manifest") or {},
        "directly_matching_tables": directly_matching_tables,
        "recommended_tables": content_understanding.get("recommended_tables") or [],
        "multi_table_files": multi_table_files,
        "explicit_table_selection_may_be_needed": bool(multi_table_files),
        "selection_guidance": (
            "Use sheet_name, table_name, or zero-based table_index for downstream analysis after reviewing all table profiles."
            if multi_table_files else
            "Each profiled file has at most one detected logical table."
        ),
    }

    return {
        "schema_version": normalized_requirement.schema_version,
        "user_request": user_request or "",
        "task_text_excerpt": task_text[:4000] if task_text else "",
        "intent_summary": request,
        "requirement_spec": normalized_requirement.to_dict(),
        "structured_task_intent": structured_task_intent,
        "source_resolution": source_resolution,
        "input_context": input_context,
        "requirement_data_alignment": requirement_data_alignment,
        "recommended_sequence": _dedupe(recommended_sequence),
        "needs_user_confirmation": needs_user_confirmation,
        "limitations": _dedupe(limitations),
        "execution_boundary": (
            "This layer only understands requirements and routes work. It does not process data, "
            "run statistics, generate plots, execute arbitrary code, or read answer keys. "
            "Any later analysis/plotting must use Gene2DiseaseTools white-listed tools."
        ),
        "read_only": True,
    }


def assess_task_feasibility(
    *,
    question_text: str = "",
    task_dir: Any = "",
    data_files: Optional[Iterable[Any]] = None,
) -> Dict[str, Any]:
    bundle: Dict[str, Any] = {}
    if task_dir:
        collection = inspect_task_collection(
            task_dir,
            include_text_preview=False,
            include_table_profiles=False,
        )
        if (collection.get("task_count") or 0) > 1:
            return {
                "can_run": False,
                "status": "task_collection",
                "question_signals": {},
                "recommended_tools": ["inspect_task_collection"],
                "task_collection": {
                    "root_dir": collection.get("root_dir", ""),
                    "task_count": collection.get("task_count", 0),
                    "supported_data_count": collection.get("supported_data_count", 0),
                    "tasks": [
                        {
                            "task_id": task.get("task_id", ""),
                            "task_dir": task.get("task_dir", ""),
                            "supported_data_count": task.get("supported_data_count", 0),
                            "recommended_tools": task.get("recommended_tools", []),
                        }
                        for task in collection.get("tasks") or []
                    ],
                },
                "supported_data_files": [],
                "unsupported_files": [],
                "limitations": [
                    "This path is a task collection root. Inspect the collection first, then assess or run selected child tasks one at a time."
                ],
                "execution_boundary": (
                    "Read-only task understanding only. This assessment does not run analysis, "
                    "generate plots, execute code, or read answer keys."
                ),
                "read_only": True,
            }
        bundle = inspect_task_bundle(
            task_dir,
            include_text_preview=not bool(question_text),
            include_table_profiles=False,
        )
        if not question_text:
            question_text = bundle.get("question_preview", "")

    files = []
    if data_files:
        for item in data_files:
            if isinstance(item, dict) and item.get("path"):
                files.append(classify_input_file(item["path"]))
            else:
                files.append(classify_input_file(item))
    elif bundle:
        files = list(bundle.get("data_files") or [])

    table_files = [item for item in files if item.get("kind") == "table_data"]
    unsupported_files = [item for item in files if item.get("kind") == "unsupported"]
    terms = _question_terms(question_text)
    task_intent = extract_task_intent(question_text)
    recommended_tools: List[str] = []
    limitations: List[str] = []

    if bundle:
        recommended_tools.append("inspect_task_bundle")
    if question_text:
        recommended_tools.append("read_text_file")
    if table_files:
        recommended_tools.append("inspect_table_columns")

    if terms["mentions_meta_analysis"] and len(table_files) >= 2:
        recommended_tools.append("meta_analyze_differential_results")
    elif terms["mentions_fisher_combination"] and len(table_files) >= 2:
        recommended_tools.append("combine_differential_pvalues")
    if (
        terms["mentions_differential_expression"]
        and table_files
        and not terms["mentions_fisher_combination"]
        and not terms["mentions_meta_analysis"]
    ):
        recommended_tools.append("auto_analyze_dataset")
    if terms["mentions_pathway_enrichment"] and table_files:
        recommended_tools.append("run_pathway_enrichment")
        if "msea" in question_text.casefold():
            recommended_tools.append("run_metabolite_msea")
    reactome_query = _mentions_reactome_query(question_text)
    if reactome_query:
        recommended_tools.append("query_reactome")
    if terms["mentions_visualization"] and table_files:
        recommended_tools.append("generate_visualization_plot")
    if terms["mentions_gene_list"] and table_files:
        recommended_tools.append("query_gene_list")

    if unsupported_files:
        limitations.append(
            f"{len(unsupported_files)} file(s) have unsupported formats for current table/visualization tools."
        )
    if terms["mentions_fisher_combination"] and len(table_files) < 2:
        limitations.append(
            "Fisher combination needs at least two supported differential-result tables containing a gene identifier and raw/nominal p-value column."
        )
    if terms["mentions_meta_analysis"] and len(table_files) < 2:
        limitations.append(
            "Same-omics meta-analysis needs at least two supported differential-result tables containing aligned feature, effect, and standard-error columns."
        )
    if not question_text:
        limitations.append("No task instruction text was available; provide or read a text instruction file such as question, prompt, task, README, description, or request text.")
    if not table_files and not reactome_query:
        limitations.append("No supported table/spreadsheet data files were found for analysis tools.")

    deduped_tools: List[str] = []
    for tool in recommended_tools:
        if tool not in deduped_tools:
            deduped_tools.append(tool)

    can_run_any = bool(question_text and (table_files or reactome_query))
    fisher_inputs_ready = not terms["mentions_fisher_combination"] or len(table_files) >= 2
    meta_inputs_ready = not terms["mentions_meta_analysis"] or len(table_files) >= 2
    can_complete_all = bool(
        can_run_any and not unsupported_files and fisher_inputs_ready and meta_inputs_ready
    )
    if can_run_any and unsupported_files:
        status = "partial"
    elif can_complete_all:
        status = "yes"
    elif question_text or table_files:
        status = "needs_more_information"
    else:
        status = "no"

    return {
        # ``can_run`` remains as a compatibility alias, but now truthfully
        # means that at least one useful local operation can run.  Callers that
        # need all-or-nothing behavior should use ``can_complete_all``.
        "can_run": can_run_any,
        "can_run_any": can_run_any,
        "can_complete_all": can_complete_all,
        "status": status,
        "question_signals": terms,
        "structured_task_intent": task_intent,
        "recommended_tools": deduped_tools,
        "supported_data_files": table_files,
        "unsupported_files": unsupported_files,
        "limitations": limitations,
        "execution_boundary": (
            "Read-only task understanding only. This assessment does not run analysis, "
            "generate plots, execute code, or read answer keys."
        ),
        "read_only": True,
    }


def dumps_pretty(data: Dict[str, Any]) -> str:
    return json.dumps(data, ensure_ascii=False, indent=2, default=str)
