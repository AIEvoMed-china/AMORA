"""Permission-aware, read-only input source discovery and resolution.

This module stops at locating and classifying sources.  It does not deserialize
R objects, extract archives, open workbooks, or interpret scientific values;
those responsibilities belong to the next reader-registry stage.
"""

from __future__ import annotations

import configparser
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
    "06_logs", "99_other", "__pycache__", ".git", ".idea", ".vscode",
    ".pytest_cache", ".mypy_cache", "node_modules", "_biomedagent_runs",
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
    for line_number, line in enumerate(text.splitlines(), 1):
        key_match = re.match(r"\s*[-*]?\s*([\w .-]{2,80}?)\s*[:=]\s*(.+?)\s*$", line)
        if key_match and _looks_path_like(key_match.group(2), key_match.group(1).strip().replace(" ", "_")):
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
                references.append({
                    "declared_value": value.strip(" `\"'.,，。;；"),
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
                if name.casefold() not in OUTPUT_DIR_NAMES and depth < max_depth
            )
            for name in sorted(files):
                output.append(current_path / name)
                if len(output) >= max_candidates:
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


def resolve_input_sources(
    input_files: Any = None,
    *,
    task_dir: Any = "",
    task_text: str = "",
    authorized_roots: Optional[Iterable[Any]] = None,
    inspect_references: bool = True,
    max_reference_files: int = 50,
    max_candidates: int = 1000,
    max_depth: int = 4,
) -> Dict[str, Any]:
    """Resolve direct, directory-discovered, and manifest-referenced sources."""

    max_reference_files = max(0, int(max_reference_files))
    max_candidates = max(1, int(max_candidates))
    max_depth = max(0, int(max_depth))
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
            remaining_candidates = max(0, remaining_candidates - len(discovered))
            for child in discovered:
                child_record = _record_for_path(str(child), child, origin="directory_discovery", roots=roots)
                add_record(child_record)
                if child.suffix.casefold() in REFERENCE_TEXT_EXTENSIONS and not _is_answer_key(child):
                    manifest_files.append(child)
            if remaining_candidates <= 0:
                break

    task_base = Path(str(task_dir)).expanduser().resolve(strict=False) if task_dir else (roots[0] if roots else Path.cwd())
    pending_references: List[Tuple[Dict[str, Any], Path, str]] = []
    if inspect_references:
        seen_manifests = set()
        for manifest in manifest_files:
            key = os.path.normcase(str(manifest.resolve(strict=False)))
            if key in seen_manifests or len(seen_manifests) >= max(0, int(max_reference_files)):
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
    if len(set(str(path) for path in manifest_files)) > max_reference_files:
        limitations.append(f"Reference inspection stopped at the configured limit of {max_reference_files} manifest files.")
    if status_counts.get("outside_authorized_root"):
        limitations.append("Some referenced paths are outside the authorized roots and were not probed.")
    if status_counts.get("remote_reference_not_fetched"):
        limitations.append("Remote references were reported but not downloaded.")
    if unresolved_variables:
        limitations.append("Some references contain unresolved environment/template variables and were not expanded.")

    return {
        "schema_version": UNDERSTANDING_SCHEMA_VERSION,
        "authorized_roots": [str(path) for path in roots],
        "sources": records,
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
            "manifest_files_inspected": min(len(set(str(path) for path in manifest_files)), max_reference_files),
        },
        "unresolved_variable_references": sorted(set(unresolved_variables)),
        "limitations": limitations,
        "execution_boundary": "Sources were located and classified only; no archive extraction or data-object deserialization was performed.",
        "read_only": True,
    }
