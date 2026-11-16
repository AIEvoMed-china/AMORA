"""Permission-aware, read-only input source discovery and resolution.

This module stops at locating and classifying sources.  It does not deserialize
R objects, extract archives, open workbooks, or interpret scientific values;
those responsibilities belong to the next reader-registry stage.
"""

from __future__ import annotations

import configparser
import fnmatch
import hashlib
import json
import os
import re
from pathlib import Path
from typing import Any, Dict, Iterable, Iterator, List, Mapping, Optional, Sequence, Tuple
from urllib.parse import urlparse

from .data_contracts import SourceRecord, UNDERSTANDING_SCHEMA_VERSION


REFERENCE_TEXT_EXTENSIONS = {
    ".txt", ".md", ".markdown", ".rst", ".json", ".jsonl", ".yaml", ".yml",
    ".toml", ".ini", ".cfg", ".conf",
}
KNOWN_SOURCE_EXTENSIONS = {
    ".csv", ".tsv", ".txt", ".xlsx", ".xls", ".xlsm", ".xlsb", ".xlxs",
    ".rds", ".rda", ".rdata", ".json", ".jsonl", ".yaml", ".yml", ".toml",
    ".parquet", ".feather", ".arrow", ".h5", ".hdf5", ".h5ad", ".loom",
    ".gmt", ".vcf", ".bcf", ".bam", ".sam", ".fasta", ".fa", ".fastq",
    ".fq", ".zip", ".gz", ".bz2", ".xz", ".tar", ".pdf", ".docx",
}
ANSWER_KEY_NAMES = {"answer_key.json", "answers.json", "solution.json", "target.json"}
ANSWER_KEY_HINTS = {
    "answer_key", "answer-key", "answers", "solution", "solutions", "target",
    "gold", "ground_truth", "ground-truth", "expected_answer", "reference_answer",
}
OUTPUT_DIR_NAMES = {
    "01_inputs", "02_results", "03_figures", "04_parameters", "05_reports",
    "06_logs", "07_tasks", "99_other", "__pycache__", ".git", ".idea", ".vscode",
    ".pytest_cache", ".mypy_cache", "node_modules", "_biomedagent_runs",
    "tests", "test", "__tests__",
}
PATH_KEY_HINTS = {
    "file", "files", "filename", "filenames", "path", "paths", "dir", "directory",
    "folder", "input", "inputs", "data", "dataset", "datasets", "source", "sources",
    "archive", "manifest", "resource", "resources", "attachment", "attachments",
    "local_data_dir", "data_folder", "input_file", "input_files", "data_file", "data_files",
}
REMOTE_SCHEMES = {"http", "https", "ftp", "s3", "gs", "az", "doi"}
DEFAULT_MAX_REFERENCE_BYTES = 2 * 1024 * 1024


def normalize_source_inputs(value: Any) -> List[str]:
    if value in (None, ""):
        return []
    if isinstance(value, (list, tuple, set)):
        raw: List[str] = []
        for item in value:
            raw.extend(normalize_source_inputs(item))
    else:
        raw = []
        text = str(value).replace("\r\n", "\n").replace("\r", "\n")
        for part in text.replace("\n", ";").split(";"):
            cleaned = part.strip().strip('"').strip("'")
            if cleaned.lower().startswith("file:") and not cleaned.lower().startswith("file://"):
                cleaned = cleaned.split(":", 1)[1].strip().strip('"').strip("'")
            if cleaned:
                raw.append(cleaned)
    output: List[str] = []
    seen = set()
    for item in raw:
        key = os.path.normcase(os.path.abspath(os.path.normpath(item))) if not _is_remote_reference(item) else item.casefold()
        if key not in seen:
            output.append(item)
            seen.add(key)
    return output


def _is_remote_reference(value: str) -> bool:
    parsed = urlparse(str(value).strip())
    return parsed.scheme.lower() in REMOTE_SCHEMES


def _is_answer_key(path: Path) -> bool:
    name = path.name.casefold()
    stem = path.stem.casefold()
    return name in ANSWER_KEY_NAMES or any(hint in stem for hint in ANSWER_KEY_HINTS)


def _is_under(path: Path, roots: Sequence[Path]) -> bool:
    candidate = path.expanduser().resolve(strict=False)
    for root in roots:
        root_path = root.expanduser().resolve(strict=False)
        try:
            if os.path.commonpath([str(candidate), str(root_path)]) == str(root_path):
                return True
        except ValueError:
            continue
    return False


def _format_from_extension(path: Path) -> str:
    name = path.name.casefold()
    if name.endswith(".csv.gz"):
        return "csv_gzip"
    if name.endswith(".tsv.gz"):
        return "tsv_gzip"
    extension = path.suffix.casefold()
    mapping = {
        ".csv": "csv", ".tsv": "tsv", ".xlsx": "excel_ooxml", ".xlsm": "excel_ooxml_macro",
        ".xls": "excel_binary", ".xlsb": "excel_binary", ".xlxs": "excel_possible_typo",
        ".rds": "r_serialized_single_object", ".rda": "r_workspace", ".rdata": "r_workspace",
        ".json": "json", ".jsonl": "json_lines", ".yaml": "yaml", ".yml": "yaml",
        ".toml": "toml", ".parquet": "parquet", ".feather": "arrow_feather",
        ".arrow": "arrow", ".h5": "hdf5", ".hdf5": "hdf5", ".h5ad": "anndata_hdf5",
        ".loom": "loom_hdf5", ".gmt": "gene_matrix_transposed", ".vcf": "vcf",
        ".bcf": "bcf", ".bam": "bam", ".sam": "sam", ".fasta": "fasta",
        ".fa": "fasta", ".fastq": "fastq", ".fq": "fastq", ".zip": "zip_archive",
        ".gz": "gzip_archive", ".bz2": "bzip2_archive", ".xz": "xz_archive",
        ".tar": "tar_archive", ".pdf": "pdf", ".docx": "word_ooxml", ".txt": "plain_text",
        ".md": "markdown", ".markdown": "markdown", ".rst": "restructured_text",
        ".ini": "ini", ".cfg": "config", ".conf": "config",
    }
    return mapping.get(extension, "unknown")


def _detect_format(path: Path, extension_format: str) -> Tuple[str, List[str]]:
    warnings: List[str] = []
    try:
        with path.open("rb") as handle:
            signature = handle.read(8)
    except (OSError, PermissionError) as exc:
        return extension_format, [f"Could not read the file signature: {exc}"]
    signature_format = ""
    if signature.startswith(b"\x89HDF\r\n\x1a\n"):
        signature_format = "hdf5"
    elif signature.startswith(b"PAR1"):
        signature_format = "parquet"
    elif signature.startswith(b"PK\x03\x04"):
        signature_format = "zip_container"
    elif signature.startswith(b"\x1f\x8b"):
        signature_format = "gzip_container"
    elif signature.startswith((b"RDX2\n", b"RDX3\n", b"RDA2\n", b"RDA3\n")):
        signature_format = "r_workspace"
    elif signature[:2] in {b"X\n", b"A\n", b"B\n"} and extension_format == "r_serialized_single_object":
        signature_format = "r_serialized_single_object"
    if extension_format.startswith("excel_ooxml") and signature_format == "zip_container":
        return extension_format, warnings
    if extension_format == "word_ooxml" and signature_format == "zip_container":
        return extension_format, warnings
    if extension_format in {"r_serialized_single_object", "r_workspace", "csv_gzip", "tsv_gzip"} and signature_format == "gzip_container":
        return extension_format, warnings
    if extension_format in {"anndata_hdf5", "loom_hdf5"} and signature_format == "hdf5":
        return extension_format, warnings
    if signature_format and extension_format not in {"unknown", signature_format}:
        warnings.append(f"File signature suggests {signature_format}, while the extension suggests {extension_format}.")
        return signature_format, warnings
    return signature_format or extension_format, warnings


def _source_id(path_or_uri: str) -> str:
    normalized = os.path.normcase(os.path.abspath(os.path.normpath(path_or_uri))) if not _is_remote_reference(path_or_uri) else path_or_uri.casefold()
    return "src_" + hashlib.sha1(normalized.encode("utf-8", errors="replace")).hexdigest()[:16]


def _record_for_path(
    declared_value: str,
    path: Path,
    *,
    origin: str,
    roots: Sequence[Path],
    reference_file: str = "",
    reference_key: str = "",
    reference_line: Optional[int] = None,
) -> SourceRecord:
    resolved = path.expanduser().resolve(strict=False)
    inside = _is_under(resolved, roots)
    extension = resolved.suffix.casefold()
    detected_format = _format_from_extension(resolved)
    warnings: List[str] = []
    errors: List[str] = []
    exists = False
    readable = False
    size_bytes: Optional[int] = None
    source_type = "directory" if not extension else "file"

    if not inside:
        status = "outside_authorized_root"
        warnings.append("The path was not probed because it is outside the authorized read roots.")
    else:
        try:
            exists = resolved.exists()
            if exists:
                source_type = "directory" if resolved.is_dir() else "file"
                readable = os.access(str(resolved), os.R_OK)
                if resolved.is_file():
                    size_bytes = resolved.stat().st_size
                    if readable:
                        detected_format, signature_warnings = _detect_format(resolved, detected_format)
                        warnings.extend(signature_warnings)
                status = "resolved" if readable else "not_readable"
            else:
                status = "missing"
        except OSError as exc:
            status = "metadata_error"
            errors.append(str(exc))
    if _is_answer_key(resolved):
        readable = False
        status = "excluded_by_policy"
        warnings.append("Answer-key/solution content is excluded from source understanding.")
    return SourceRecord(
        source_id=_source_id(str(resolved)),
        declared_value=str(declared_value),
        resolved_path=str(resolved),
        source_origin=origin,
        source_type=source_type,
        extension=extension,
        detected_format=detected_format,
        exists=exists,
        readable=readable,
        inside_authorized_root=inside,
        status=status,
        size_bytes=size_bytes,
        reference_file=reference_file,
        reference_key=reference_key,
        reference_line=reference_line,
        warnings=warnings,
        errors=errors,
    )


def _remote_record(value: str, *, origin: str, reference_file: str = "", reference_key: str = "") -> SourceRecord:
    parsed = urlparse(value)
    extension = Path(parsed.path).suffix.casefold()
    return SourceRecord(
        source_id=_source_id(value),
        declared_value=value,
        resolved_path=value,
        source_origin=origin,
        source_type="remote_uri",
        extension=extension,
        detected_format=_format_from_extension(Path(parsed.path)),
        exists=False,
        readable=False,
        inside_authorized_root=False,
        status="remote_reference_not_fetched",
        warnings=["Remote sources are only reported at this stage; no network request was made."],
        reference_file=reference_file,
        reference_key=reference_key,
    )


def _looks_path_like(value: str, key: str = "") -> bool:
    text = value.strip().strip('"').strip("'")
    if not text or len(text) > 2048:
        return False
    if _is_remote_reference(text):
        return True
    key_tokens = set(re.split(r"[^a-z0-9]+", key.casefold()))
    if key.casefold() in PATH_KEY_HINTS or key_tokens.intersection(PATH_KEY_HINTS):
        return True
    lower = text.casefold()
    if any(lower.endswith(extension) for extension in KNOWN_SOURCE_EXTENSIONS):
        return True
    if re.match(r"^[A-Za-z]:[\\/]", text) or text.startswith(("./", "../", ".\\", "..\\")):
        return True
    return False


def _walk_mapping(value: Any, key_path: str = "") -> Iterator[Dict[str, Any]]:
    if isinstance(value, Mapping):
        for key, child in value.items():
            child_key = f"{key_path}.{key}" if key_path else str(key)
            yield from _walk_mapping(child, child_key)
    elif isinstance(value, (list, tuple)):
        for index, child in enumerate(value):
            child_key = f"{key_path}[{index}]"
            yield from _walk_mapping(child, child_key)
    elif isinstance(value, str) and _looks_path_like(value, key_path.rsplit(".", 1)[-1].split("[", 1)[0]):
        yield {"declared_value": value, "reference_key": key_path, "reference_line": None}


def _extract_text_references(text: str) -> List[Dict[str, Any]]:
    references: List[Dict[str, Any]] = []
    extension_group = "|".join(re.escape(item.lstrip(".")) for item in sorted(KNOWN_SOURCE_EXTENSIONS, key=len, reverse=True))
    path_regexes = (
        rf"[`'\"](?P<path>[^`'\"\n]+\.(?:{extension_group}))[`'\"]",
        rf"(?P<path>[A-Za-z]:[\\/][^\n\r<>|?*\"']+?\.(?:{extension_group}))",
        rf"(?<![\w.-])(?P<path>(?:\.{0,2}[\\/])?[A-Za-z0-9_.()\[\]-]+(?:[\\/][A-Za-z0-9_.()\[\]-]+)+\.(?:{extension_group}))(?![\w])",
        rf"(?<![\w./\\\-\[])(?P<path>[A-Za-z0-9_][A-Za-z0-9_.()\[\]-]*\.(?:{extension_group}))(?![\w\]])",
    )
    output_heading_pattern = re.compile(
        r"(?:^|\b)(?:required\s+outputs?|output\s+files?|files?\s+to\s+save|save)\s*[:：]?\s*$|"
        r"^(?:保存|输出|输出文件|结果文件|必须输出|需要输出)\s*[:：]?\s*$|"
        r"(?:只有|仅当)?.{0,30}(?:以下|下列).{0,20}(?:文件|结果)"
        r".{0,30}(?:生成|输出|保存).{0,30}(?:完成|报告)",
        flags=re.IGNORECASE,
    )
    file_only_pattern = re.compile(
        rf"(?:[-*•]|\d+[.)、])?\s*[`\"']?[^\n`\"']+\."
        rf"(?:{extension_group})[`\"']?\s*[,，;；]?\s*$",
        flags=re.IGNORECASE,
    )
    output_list_mode = False
    for line_number, line in enumerate(text.splitlines(), 1):
        stripped_line = line.strip()
        if output_heading_pattern.search(stripped_line):
            output_list_mode = True
        elif stripped_line and output_list_mode and not file_only_pattern.fullmatch(stripped_line):
            output_list_mode = False
        key_match = re.match(r"\s*[-*]?\s*([\w .-]{2,80}?)\s*[:=]\s*(.+?)\s*$", line)
        if (
            key_match
            and not output_list_mode
            and _looks_path_like(key_match.group(2), key_match.group(1).strip().replace(" ", "_"))
        ):
            references.append({
                "declared_value": key_match.group(2).strip().strip('`"\''),
                "reference_key": key_match.group(1).strip(),
                "reference_line": line_number,
            })
        occupied_spans: List[Tuple[int, int]] = []
        for pattern in path_regexes:
            for match in re.finditer(pattern, line, flags=re.IGNORECASE):
                if any(match.start() < end and match.end() > start for start, end in occupied_spans):
                    continue
                value = match.group("path")
                normalized_value = value.strip(" `\"'.,，。;；")
                is_bare_name = not re.search(r"[\\/]", normalized_value)
                reference_context = re.split(
                    r"[\n;；。!?！？]", line[:match.start()]
                )[-1]
                output_context = re.search(
                    r"(?:required\s+outputs?|output\s+files?|create|generate|write|save|"
                    r"produce|return|deliver|final\s+answer|生成|创建|写入|输出|"
                    r"保存|返回|回传|交付|最终答案)[^\n;]{0,140}$",
                    reference_context,
                    flags=re.IGNORECASE,
                )
                input_context = re.search(
                    r"(?:input|source|read|load|from|use|file_path|secondary_file|"
                    r"输入|数据来源|读取|加载|来自|使用)[^\n;]{0,140}$",
                    reference_context,
                    flags=re.IGNORECASE,
                )
                if output_list_mode and not input_context:
                    continue
                if is_bare_name and output_context and not input_context:
                    continue
                references.append({
                    "declared_value": normalized_value,
                    "reference_key": "text_reference",
                    "reference_line": line_number,
                })
                occupied_spans.append(match.span())
    deduped: List[Dict[str, Any]] = []
    seen = set()
    for item in references:
        identity = (str(item.get("declared_value", "")).casefold(), item.get("reference_line"))
        if item.get("declared_value") and identity not in seen:
            deduped.append(item)
            seen.add(identity)
    return deduped


def extract_source_references(file_path: Any, *, max_bytes: int = DEFAULT_MAX_REFERENCE_BYTES) -> Dict[str, Any]:
    """Extract path-like declarations from one small manifest/instruction file."""

    path = Path(str(file_path)).expanduser().resolve(strict=False)
    result: Dict[str, Any] = {"file_path": str(path), "references": [], "warnings": [], "errors": []}
    if _is_answer_key(path):
        result["warnings"].append("Answer-key/solution content was not read.")
        return result
    if path.suffix.casefold() not in REFERENCE_TEXT_EXTENSIONS:
        result["warnings"].append("The file type is not treated as a source-reference manifest.")
        return result
    try:
        size = path.stat().st_size
        if size > max_bytes:
            result["warnings"].append(f"Reference extraction skipped because the file exceeds {max_bytes} bytes.")
            return result
        text = path.read_text(encoding="utf-8-sig", errors="replace")
    except OSError as exc:
        result["errors"].append(str(exc))
        return result

    extension = path.suffix.casefold()
    structured: Any = None
    try:
        if extension == ".json":
            structured = json.loads(text)
        elif extension == ".jsonl":
            structured = [json.loads(line) for line in text.splitlines() if line.strip()]
        elif extension == ".toml":
            try:
                import tomllib
            except ImportError:  # pragma: no cover - Python < 3.11 fallback
                try:
                    import tomli as tomllib
                except ImportError:
                    tomllib = None
            if tomllib is not None:
                structured = tomllib.loads(text)
        elif extension in {".ini", ".cfg", ".conf"}:
            parser = configparser.ConfigParser()
            parser.read_string(text)
            structured = {section: dict(parser.items(section)) for section in parser.sections()}
    except (ValueError, configparser.Error) as exc:
        result["warnings"].append(f"Structured parsing failed; text patterns were used instead: {exc}")

    references = list(_walk_mapping(structured)) if structured is not None else _extract_text_references(text)
    deduped: List[Dict[str, Any]] = []
    seen = set()
    for item in references:
        identity = (str(item.get("declared_value", "")).strip().casefold(), str(item.get("reference_key", "")).casefold())
        if item.get("declared_value") and identity not in seen:
            deduped.append(item)
            seen.add(identity)
    result["references"] = deduped
    return result


def _inventory_directory(root: Path, *, max_depth: int, max_candidates: int) -> Tuple[List[Path], bool]:
    output: List[Path] = []
    truncated = False
    root_depth = len(root.parts)
    try:
        walker = os.walk(str(root))
        for current, dirs, files in walker:
            current_path = Path(current)
            depth = len(current_path.parts) - root_depth
            dirs[:] = sorted(
                name for name in dirs
                if name.casefold() not in OUTPUT_DIR_NAMES and (max_depth < 0 or depth < max_depth)
            )
            for name in sorted(files):
                output.append(current_path / name)
                if max_candidates and len(output) >= max_candidates:
                    truncated = True
                    return output, truncated
    except OSError:
        return output, truncated
    return output, truncated


def _resolve_declared_reference(value: str, base_dir: Path) -> Tuple[Optional[Path], Optional[str]]:
    cleaned = str(value).strip().strip('`"').strip("'")
    if _is_remote_reference(cleaned):
        return None, cleaned
    if re.search(r"[%$]\{?[A-Za-z_][A-Za-z0-9_]*\}?", cleaned):
        return None, None
    candidate = Path(os.path.normpath(cleaned)).expanduser()
    if not candidate.is_absolute():
        candidate = base_dir / candidate
    return candidate.resolve(strict=False), None


def _selection_sort_key(value: Any) -> List[Any]:
    return [int(part) if part.isdigit() else part for part in re.split(r"(\d+)", str(value).casefold())]


def _build_selection_manifest(
    records: List[Dict[str, Any]],
    source_selection: Optional[Mapping[str, Any]],
) -> Dict[str, Any]:
    selection = dict(source_selection or {})
    scope = str(selection.get("scope") or "auto").strip().casefold()
    include_patterns = [str(value).strip() for value in selection.get("include_patterns") or [] if str(value).strip()]
    exclude_patterns = [str(value).strip() for value in selection.get("exclude_patterns") or [] if str(value).strip()]
    explicit_paths = [str(value).strip() for value in selection.get("explicit_paths") or [] if str(value).strip()]
    selector = dict(selection.get("selector") or {}) if isinstance(selection.get("selector"), Mapping) else {}
    enforce_coverage = bool(selection.get("enforce_coverage"))

    candidates = sorted(
        [
            record for record in records
            if record.get("status") == "resolved"
            and record.get("source_type") == "file"
            and record.get("inside_authorized_root", True)
        ],
        key=lambda item: _selection_sort_key(item.get("resolved_path") or item.get("declared_value") or ""),
    )
    direct_directory_roots = [
        Path(str(record.get("resolved_path") or "")).resolve(strict=False)
        for record in records
        if record.get("status") == "resolved"
        and record.get("source_type") == "directory"
        and record.get("source_origin") == "direct"
    ]
    if scope in {"all", "each", "pattern", "first", "first_n", "range", "index", "indices", "count"} and not bool(selection.get("recursive")) and direct_directory_roots:
        candidates = [
            record for record in candidates
            if record.get("source_origin") == "direct"
            or any(
                Path(str(record.get("resolved_path") or "")).resolve(strict=False).parent == root
                for root in direct_directory_roots
            )
        ]
    selected_ids: List[str] = []
    missing: List[str] = []
    ambiguous: List[Dict[str, Any]] = []
    selected_by: Dict[str, List[str]] = {}

    def record_names(record: Mapping[str, Any]) -> Tuple[str, str]:
        resolved = str(record.get("resolved_path") or "")
        normalized = resolved.replace("\\", "/").casefold()
        return Path(resolved).name.casefold(), normalized

    def unique_path_matches(items: Iterable[Mapping[str, Any]]) -> List[Dict[str, Any]]:
        """Deduplicate resolver records that point at the same physical path."""

        by_path: Dict[str, Dict[str, Any]] = {}
        for item in items:
            record = dict(item)
            normalized = record_names(record)[1]
            current = by_path.get(normalized)
            if current is None or (
                current.get("source_origin") != "direct"
                and record.get("source_origin") == "direct"
            ):
                by_path[normalized] = record
        return list(by_path.values())

    def include_record(record: Mapping[str, Any], reason: str) -> None:
        source_id = str(record.get("source_id") or "")
        if source_id and source_id not in selected_ids:
            selected_ids.append(source_id)
        if source_id:
            selected_by.setdefault(source_id, []).append(reason)

    if scope == "first":
        if candidates:
            include_record(candidates[0], "explicit_first")
    elif scope == "listed":
        for declared in explicit_paths:
            cleaned = declared.strip().strip('`"').strip("'").replace("\\", "/").casefold()
            declared_name = Path(cleaned).name.casefold()
            exact_matches = unique_path_matches(
                record for record in candidates
                if record_names(record)[1] == cleaned
            )
            suffix_matches = unique_path_matches(
                record for record in candidates
                if record_names(record)[1].endswith("/" + cleaned)
            )
            basename_matches = unique_path_matches(
                record for record in candidates
                if record_names(record)[0] == declared_name
            )
            # A user-supplied absolute or directory-qualified path is
            # authoritative. Fall back to basename matching only when no
            # path-qualified match exists.
            matches = exact_matches or suffix_matches or basename_matches
            if len(matches) == 1:
                include_record(matches[0], f"explicit_path:{declared}")
            elif not matches:
                missing.append(declared)
            else:
                ambiguous.append({
                    "declared_value": declared,
                    "matches": [str(item.get("resolved_path") or "") for item in matches],
                })
    elif scope in {"all", "each", "pattern", "first_n", "range", "index", "indices", "count"}:
        for record in candidates:
            name, normalized = record_names(record)
            if include_patterns and not any(
                fnmatch.fnmatchcase(name, pattern.casefold())
                or fnmatch.fnmatchcase(normalized, pattern.replace("\\", "/").casefold())
                for pattern in include_patterns
            ):
                continue
            include_record(record, "include_pattern" if include_patterns else f"explicit_{scope}")
    else:
        for record in candidates:
            if record.get("source_origin") == "direct":
                include_record(record, "direct_input")

    excluded_ids: List[str] = []
    if exclude_patterns:
        for record in candidates:
            source_id = str(record.get("source_id") or "")
            if source_id not in selected_ids:
                continue
            name, normalized = record_names(record)
            if any(
                fnmatch.fnmatchcase(name, pattern.casefold())
                or fnmatch.fnmatchcase(normalized, pattern.replace("\\", "/").casefold())
                for pattern in exclude_patterns
            ):
                selected_ids.remove(source_id)
                excluded_ids.append(source_id)
                selected_by.setdefault(source_id, []).append("exclude_pattern")

    selector_mode = str(selector.get("mode") or "all").strip().casefold()
    requested_indices: List[int] = []
    for value in selector.get("indices") or []:
        try:
            position = int(value)
        except (TypeError, ValueError):
            continue
        if position >= 1 and position not in requested_indices:
            requested_indices.append(position)
    if selector_mode == "first" and not requested_indices:
        requested_indices = [1]
    elif selector_mode in {"first_n", "count"} and not requested_indices:
        try:
            count = max(1, int(selector.get("count") or 1))
        except (TypeError, ValueError):
            count = 1
        requested_indices = list(range(1, count + 1))
    elif selector_mode == "range" and not requested_indices:
        try:
            start = max(1, int(selector.get("start") or 1))
            end = max(start, int(selector.get("end") or start))
            requested_indices = list(range(start, end + 1))
        except (TypeError, ValueError):
            requested_indices = []

    out_of_range_indices: List[int] = []
    if selector_mode in {"first", "first_n", "count", "range", "index", "indices"}:
        available_ids = list(selected_ids)
        selected_ids = []
        for position in requested_indices:
            if position <= len(available_ids):
                source_id = available_ids[position - 1]
                if source_id not in selected_ids:
                    selected_ids.append(source_id)
                selected_by.setdefault(source_id, []).append(f"one_based_index:{position}")
            else:
                out_of_range_indices.append(position)

    selected_id_set = set(selected_ids)
    excluded_id_set = set(excluded_ids)
    for record in records:
        source_id = str(record.get("source_id") or "")
        record["selected"] = source_id in selected_id_set
        record["selected_by"] = selected_by.get(source_id, [])
        if source_id in excluded_id_set:
            record["selection_status"] = "excluded_by_user_selector"
        elif source_id in selected_id_set:
            record["selection_status"] = "selected"
        else:
            record["selection_status"] = "not_selected"

    expected_count = selection.get("expected_count")
    try:
        expected_count = int(expected_count) if expected_count not in (None, "") else None
    except (TypeError, ValueError):
        expected_count = None
    selection_complete = not missing and not ambiguous
    selection_complete = selection_complete and not out_of_range_indices
    if expected_count is not None:
        selection_complete = selection_complete and len(selected_ids) == expected_count
    if enforce_coverage and scope in {"all", "each", "pattern"} and not selected_ids:
        selection_complete = False

    record_by_id = {
        str(record.get("source_id") or ""): record for record in candidates
    }

    return {
        "scope": scope,
        "include_patterns": include_patterns,
        "exclude_patterns": exclude_patterns,
        "explicit_paths": explicit_paths,
        "selector": selector,
        "recursive": bool(selection.get("recursive")),
        "enforce_coverage": enforce_coverage,
        "candidate_file_count": len(candidates),
        "selected_count": len(selected_ids),
        "selected_source_ids": selected_ids,
        "selected_paths": [
            str((record_by_id.get(source_id) or {}).get("resolved_path") or "")
            for source_id in selected_ids
            if source_id in record_by_id
        ],
        "excluded_source_ids": excluded_ids,
        "missing_explicit_sources": missing,
        "ambiguous_explicit_sources": ambiguous,
        "out_of_range_indices": out_of_range_indices,
        "selection_assumptions": (
            ["An unspecified set of N files was resolved as the first N files in natural-sort order."]
            if selector_mode == "count" else []
        ),
        "expected_count": expected_count,
        "selection_complete": selection_complete,
    }


def _build_binding_manifest(
    records: List[Dict[str, Any]],
    source_bindings: Optional[Iterable[Mapping[str, Any]]],
) -> Dict[str, Any]:
    """Resolve user-declared source roles to exactly one authorized file."""

    candidates = [
        record for record in records
        if record.get("status") == "resolved"
        and record.get("source_type") == "file"
        and record.get("inside_authorized_root", True)
    ]
    resolved_bindings: List[Dict[str, Any]] = []
    missing: List[Dict[str, Any]] = []
    ambiguous: List[Dict[str, Any]] = []
    optional_unresolved: List[Dict[str, Any]] = []

    def match_binding(binding: Mapping[str, Any]) -> List[Dict[str, Any]]:
        hint = str(binding.get("source_hint") or "").strip().strip('`"').strip("'")
        normalized_hint = hint.replace("\\", "/").casefold()
        hint_name = Path(normalized_hint).name.casefold()
        exact_matches = [
            record for record in candidates
            if str(record.get("resolved_path") or "").replace("\\", "/").casefold() == normalized_hint
        ]
        suffix_matches = [
            record for record in candidates
            if str(record.get("resolved_path") or "").replace("\\", "/").casefold().endswith("/" + normalized_hint)
        ]
        basename_matches = [
            record for record in candidates
            if Path(str(record.get("resolved_path") or "")).name.casefold() == hint_name
        ]
        matches = exact_matches or suffix_matches or basename_matches
        unique: Dict[str, Dict[str, Any]] = {}
        for record in matches:
            normalized = str(record.get("resolved_path") or "").replace("\\", "/").casefold()
            current = unique.get(normalized)
            if current is None or (
                current.get("source_origin") != "direct"
                and record.get("source_origin") == "direct"
            ):
                unique[normalized] = record
        return list(unique.values())

    for raw_binding in source_bindings or []:
        binding = dict(raw_binding)
        matches = match_binding(binding)
        if len(matches) == 1:
            record = matches[0]
            binding.update({
                "status": "resolved",
                "source_id": str(record.get("source_id") or ""),
                "resolved_path": str(record.get("resolved_path") or ""),
                "detected_format": str(record.get("detected_format") or "unknown"),
            })
            resolved_bindings.append(binding)
            record.setdefault("source_bindings", []).append({
                "binding_id": binding.get("binding_id", ""),
                "role": binding.get("role", "custom"),
                "purpose": binding.get("purpose", ""),
                "allowed_operations": list(binding.get("allowed_operations") or []),
                "exclusive": bool(binding.get("exclusive")),
            })
            record.setdefault("declared_roles", [])
            role = str(binding.get("role") or "custom")
            if role not in record["declared_roles"]:
                record["declared_roles"].append(role)
        elif not matches:
            binding.update({"status": "missing", "source_id": "", "resolved_path": ""})
            if binding.get("explicit") or binding.get("exclusive"):
                missing.append(binding)
            else:
                optional_unresolved.append(binding)
        else:
            binding.update({
                "status": "ambiguous",
                "matches": [str(record.get("resolved_path") or "") for record in matches],
            })
            if binding.get("explicit") or binding.get("exclusive"):
                ambiguous.append(binding)
            else:
                optional_unresolved.append(binding)

    bindings = [*resolved_bindings, *missing, *ambiguous, *optional_unresolved]
    return {
        "binding_count": len(bindings),
        "resolved_count": len(resolved_bindings),
        "missing_count": len(missing),
        "ambiguous_count": len(ambiguous),
        "optional_unresolved_count": len(optional_unresolved),
        "bindings": bindings,
        "resolved_bindings": resolved_bindings,
        "missing_bindings": missing,
        "ambiguous_bindings": ambiguous,
        "optional_unresolved_bindings": optional_unresolved,
        "binding_complete": not missing and not ambiguous,
    }


def resolve_input_sources(
    input_files: Any = None,
    *,
    task_dir: Any = "",
    task_text: str = "",
    authorized_roots: Optional[Iterable[Any]] = None,
    inspect_references: bool = True,
    max_reference_files: int = -1,
    max_candidates: int = 0,
    max_depth: int = -1,
    source_selection: Optional[Mapping[str, Any]] = None,
    source_bindings: Optional[Iterable[Mapping[str, Any]]] = None,
) -> Dict[str, Any]:
    """Resolve direct, directory-discovered, and manifest-referenced sources."""

    max_reference_files = int(max_reference_files)
    max_candidates = max(0, int(max_candidates))
    max_depth = int(max_depth)
    direct_values = normalize_source_inputs(input_files)
    if task_dir:
        direct_values = normalize_source_inputs([str(task_dir), *direct_values])

    if authorized_roots:
        roots = [
            Path(value).expanduser().resolve(strict=False)
            for value in normalize_source_inputs(authorized_roots)
        ]
    else:
        roots: List[Path] = []
        for value in direct_values:
            if _is_remote_reference(value):
                continue
            path = Path(value).expanduser().resolve(strict=False)
            roots.append(path if path.is_dir() else path.parent)
    roots = list(dict.fromkeys(roots))

    records_by_id: Dict[str, SourceRecord] = {}
    references: List[Dict[str, Any]] = []
    manifest_files: List[Path] = []
    inventory_truncated = False
    remaining_candidates = max_candidates

    def add_record(record: SourceRecord) -> None:
        existing = records_by_id.get(record.source_id)
        if existing is None:
            records_by_id[record.source_id] = record
            return
        if existing.source_origin != "direct" and record.source_origin == "direct":
            records_by_id[record.source_id] = record

    for value in direct_values:
        if _is_remote_reference(value):
            add_record(_remote_record(value, origin="direct"))
            continue
        path = Path(value).expanduser().resolve(strict=False)
        record = _record_for_path(value, path, origin="direct", roots=roots)
        add_record(record)
        if record.status != "resolved":
            continue
        if record.source_type == "file" and path.suffix.casefold() in REFERENCE_TEXT_EXTENSIONS and not _is_answer_key(path):
            manifest_files.append(path)
        elif record.source_type == "directory":
            discovered, truncated = _inventory_directory(path, max_depth=max_depth, max_candidates=remaining_candidates)
            inventory_truncated = inventory_truncated or truncated
            remaining_candidates = max(0, remaining_candidates - len(discovered)) if max_candidates else 0
            for child in discovered:
                child_record = _record_for_path(str(child), child, origin="directory_discovery", roots=roots)
                add_record(child_record)
                if child.suffix.casefold() in REFERENCE_TEXT_EXTENSIONS and not _is_answer_key(child):
                    manifest_files.append(child)
            if max_candidates and remaining_candidates <= 0:
                break

    task_base = Path(str(task_dir)).expanduser().resolve(strict=False) if task_dir else (roots[0] if roots else Path.cwd())
    pending_references: List[Tuple[Dict[str, Any], Path, str]] = []
    if inspect_references:
        seen_manifests = set()
        for manifest in manifest_files:
            key = os.path.normcase(str(manifest.resolve(strict=False)))
            if key in seen_manifests or (max_reference_files >= 0 and len(seen_manifests) >= max_reference_files):
                continue
            seen_manifests.add(key)
            extracted = extract_source_references(manifest)
            references.append(extracted)
            for item in extracted.get("references") or []:
                pending_references.append((item, manifest.parent, str(manifest)))
        if str(task_text or "").strip():
            inline = {"file_path": "", "references": _extract_text_references(str(task_text)), "warnings": [], "errors": []}
            references.append(inline)
            for item in inline["references"]:
                pending_references.append((item, task_base, ""))

    basename_index: Dict[str, List[Path]] = {}
    for record in records_by_id.values():
        if record.status == "resolved":
            basename_index.setdefault(Path(record.resolved_path).name.casefold(), []).append(Path(record.resolved_path))

    unresolved_variables: List[str] = []
    for item, base_dir, reference_file in pending_references:
        declared = str(item.get("declared_value") or "").strip()
        candidate, remote = _resolve_declared_reference(declared, base_dir)
        if remote:
            record = _remote_record(remote, origin="reference", reference_file=reference_file, reference_key=str(item.get("reference_key") or ""))
        elif candidate is None:
            unresolved_variables.append(declared)
            continue
        else:
            candidate_exists = _is_under(candidate, roots) and candidate.exists()
            remapped_from_declared = False
            if not candidate_exists:
                declared_name = Path(declared).name
                matches = list(basename_index.get(declared_name.casefold()) or [])
                for root in roots:
                    local_candidate = (root / declared_name).resolve(strict=False)
                    if _is_under(local_candidate, roots) and local_candidate.exists():
                        matches.append(local_candidate)
                matches = list(dict.fromkeys(matches))
                if len(matches) == 1:
                    candidate = matches[0]
                    remapped_from_declared = True
            record = _record_for_path(
                declared,
                candidate,
                origin="reference",
                roots=roots,
                reference_file=reference_file,
                reference_key=str(item.get("reference_key") or ""),
                reference_line=item.get("reference_line"),
            )
            if remapped_from_declared:
                record.warnings.append(
                    "The declared path was unavailable in scope and was remapped to one unique same-name source inside the authorized roots."
                )
        add_record(record)

    records = [record.to_dict() for record in records_by_id.values()]
    selection_manifest = _build_selection_manifest(records, source_selection)
    binding_manifest = _build_binding_manifest(records, source_bindings)
    status_counts: Dict[str, int] = {}
    format_counts: Dict[str, int] = {}
    for record in records:
        status = str(record.get("status") or "unknown")
        detected_format = str(record.get("detected_format") or "unknown")
        status_counts[status] = status_counts.get(status, 0) + 1
        format_counts[detected_format] = format_counts.get(detected_format, 0) + 1
    limitations: List[str] = []
    if inventory_truncated:
        limitations.append(f"Directory discovery stopped at the configured limit of {max_candidates} candidates.")
    if status_counts.get("missing"):
        limitations.append(f"{status_counts.get('missing')} declared or discovered source path(s) could not be found.")
    if max_reference_files >= 0 and len(set(str(path) for path in manifest_files)) > max_reference_files:
        limitations.append(f"Reference inspection stopped at the configured limit of {max_reference_files} manifest files.")
    if status_counts.get("outside_authorized_root"):
        limitations.append("Some referenced paths are outside the authorized roots and were not probed.")
    if status_counts.get("remote_reference_not_fetched"):
        limitations.append("Remote references were reported but not downloaded.")
    if unresolved_variables:
        limitations.append("Some references contain unresolved environment/template variables and were not expanded.")
    if selection_manifest.get("missing_explicit_sources"):
        limitations.append(
            f"{len(selection_manifest.get('missing_explicit_sources') or [])} explicitly requested source file(s) were not found."
        )
    if selection_manifest.get("ambiguous_explicit_sources"):
        limitations.append(
            f"{len(selection_manifest.get('ambiguous_explicit_sources') or [])} explicitly requested source file(s) matched more than one candidate."
        )
    if selection_manifest.get("out_of_range_indices"):
        limitations.append(
            "Requested one-based file positions are outside the resolved candidate set: "
            + ", ".join(map(str, selection_manifest.get("out_of_range_indices") or []))
        )
    if binding_manifest.get("missing_count"):
        limitations.append(
            f"{binding_manifest.get('missing_count')} declared file-role binding(s) could not be resolved."
        )
    if binding_manifest.get("ambiguous_count"):
        limitations.append(
            f"{binding_manifest.get('ambiguous_count')} declared file-role binding(s) matched multiple files."
        )

    return {
        "schema_version": UNDERSTANDING_SCHEMA_VERSION,
        "authorized_roots": [str(path) for path in roots],
        "sources": records,
        "selection_manifest": selection_manifest,
        "binding_manifest": binding_manifest,
        "references": references,
        "summary": {
            "source_count": len(records),
            "resolved_count": status_counts.get("resolved", 0),
            "missing_count": status_counts.get("missing", 0),
            "outside_authorized_root_count": status_counts.get("outside_authorized_root", 0),
            "excluded_count": status_counts.get("excluded_by_policy", 0),
            "remote_count": status_counts.get("remote_reference_not_fetched", 0),
            "status_counts": status_counts,
            "format_counts": format_counts,
            "inventory_truncated": inventory_truncated,
            "manifest_files_inspected": len(seen_manifests) if inspect_references else 0,
        },
        "unresolved_variable_references": sorted(set(unresolved_variables)),
        "limitations": limitations,
        "execution_boundary": "Sources were located and classified only; no archive extraction or data-object deserialization was performed.",
        "read_only": True,
    }
