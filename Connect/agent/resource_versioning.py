"""Resource-version requirements and non-blocking fallback audits.

The Agent may still produce useful work when an exact historical database
release is unavailable.  This module keeps that fallback explicit: requested
versions are parsed into a stable contract, actual resource provenance is
normalized, and every mismatch or unverifiable release produces a user-facing
warning that asks for the requested file when exact reproduction is required.
"""

from __future__ import annotations

import json
import re
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence


RESOURCE_VERSION_AUDIT_SCHEMA_VERSION = "1.0"


_RESOURCE_ALIASES = {
    "kegg": "KEGG",
    "reactome": "Reactome",
    "go": "GO",
    "gene ontology": "GO",
    "msigdb": "MSigDB",
    "string": "STRING",
    "ensembl": "Ensembl",
    "dbsnp": "dbSNP",
    "clinvar": "ClinVar",
    "disgenet": "DisGeNET",
    "uniprot": "UniProt",
    "ncbi gene": "NCBI Gene",
}


_RESOURCE_PATTERNS: Sequence[tuple[str, str]] = (
    (
        "KEGG",
        r"(?<![A-Za-z0-9])KEGG(?:[_\s-]*(?:database|pathways?|genesets?|gene[_\s-]*sets?))?"
        r"(?:[_\s-]*(?:(?:release|version|ver|v|版本)\s*)?)"
        r"(?P<version>(?:19|20)\d{2}(?:[._-]\d{1,2}(?:[._-]\d{1,2})?)?)(?!\d)",
    ),
    (
        "Reactome",
        r"(?<![A-Za-z0-9])Reactome(?:[_\s-]*database)?"
        r"(?:[_\s-]*(?:(?:release|version|ver|v|版本)\s*)?)"
        r"(?P<version>(?:(?:19|20)\d{2}(?:[._-]\d{1,2}){0,2}|\d{2,3}))(?!\d)",
    ),
    (
        "GO",
        r"(?<![A-Za-z0-9])(?:GO|Gene\s+Ontology)"
        r"(?:[_\s-]*(?:Biological[_\s-]*Process|Molecular[_\s-]*Function|Cellular[_\s-]*Component|BP|MF|CC))?"
        r"(?:[_\s-]*(?:(?:release|version|ver|v|版本)\s*)?)"
        r"(?P<version>(?:19|20)\d{2}(?:[._-]\d{1,2}(?:[._-]\d{1,2})?)?)(?!\d)",
    ),
    (
        "MSigDB",
        r"(?<![A-Za-z0-9])MSigDB(?:[_\s-]*(?:(?:release|version|ver|v)\s*)?)"
        r"(?P<version>\d+(?:\.\d+){0,2})(?!\d)",
    ),
    (
        "STRING",
        r"(?<![A-Za-z0-9])STRING(?:[_\s-]*(?:(?:release|version|ver|v)\s*)?)"
        r"(?P<version>\d+(?:\.\d+){0,2})(?!\d)",
    ),
    (
        "Ensembl",
        r"(?<![A-Za-z0-9])Ensembl(?:[_\s-]*(?:(?:release|version|ver|v)\s*)?)"
        r"(?P<version>\d{2,3})(?!\d)",
    ),
    (
        "dbSNP",
        r"(?<![A-Za-z0-9])dbSNP(?:[_\s-]*(?:(?:build|release|version|ver|v|b)\s*)?)"
        r"(?P<version>\d{2,3})(?!\d)",
    ),
    (
        "ClinVar",
        r"(?<![A-Za-z0-9])ClinVar(?:[_\s-]*(?:(?:release|version|ver|v)\s*)?)"
        r"(?P<version>(?:19|20)\d{2}(?:[._-]\d{1,2}){0,2})(?!\d)",
    ),
    (
        "DisGeNET",
        r"(?<![A-Za-z0-9])DisGeNET(?:[_\s-]*(?:(?:release|version|ver|v)\s*)?)"
        r"(?P<version>\d+(?:\.\d+){0,2})(?!\d)",
    ),
    (
        "UniProt",
        r"(?<![A-Za-z0-9])UniProt(?:[_\s-]*(?:(?:release|version|ver|v)\s*)?)"
        r"(?P<version>(?:19|20)\d{2}(?:[._-]\d{1,2}){0,2})(?!\d)",
    ),
)


_REVERSED_RESOURCE_PATTERNS: Sequence[tuple[str, str]] = (
    ("KEGG", r"(?<!\d)(?P<version>(?:19|20)\d{2}(?:[._-]\d{1,2}){0,2})\s*版(?:本)?\s*KEGG(?![A-Za-z0-9])"),
    ("Reactome", r"(?<!\d)(?P<version>(?:19|20)\d{2}|\d{2,3})\s*版(?:本)?\s*Reactome(?![A-Za-z0-9])"),
    ("GO", r"(?<!\d)(?P<version>(?:19|20)\d{2}(?:[._-]\d{1,2}){0,2})\s*版(?:本)?\s*(?:GO|Gene\s+Ontology)(?![A-Za-z0-9])"),
    ("MSigDB", r"(?<!\d)(?P<version>\d+(?:\.\d+){0,2})\s*版(?:本)?\s*MSigDB(?![A-Za-z0-9])"),
    ("STRING", r"(?<!\d)(?P<version>\d+(?:\.\d+){0,2})\s*版(?:本)?\s*STRING(?![A-Za-z0-9])"),
    ("Ensembl", r"(?<!\d)(?P<version>\d{2,3})\s*版(?:本)?\s*Ensembl(?![A-Za-z0-9])"),
)


_STRICT_PATTERNS = (
    r"\b(?:must|only|exact(?:ly)?|strict(?:ly)?|no\s+fallback|do\s+not\s+(?:replace|substitute)|"
    r"stop\s+if\s+(?:it\s+is\s+)?unavailable)\b",
    r"必须|只能|仅限|严格(?:使用|按照|采用)?|不得(?:替代|更换|回退)|不要回退|无(?:精确|对应)版本则停止|没有则停止",
)


_ALLOW_FALLBACK_PATTERNS = (
    r"\b(?:may|can)\s+continue\b|\bcontinue\s+(?:with|using)\b|"
    r"\bif\s+unavailable[^.。;；\n]{0,80}\b(?:continue|use)\b|\ballow\s+fallback\b",
    r"可以继续|可继续|允许回退|允许替代|若无[^。；\n]{0,80}(?:继续|使用|采用)|"
    r"如果没有[^。；\n]{0,80}(?:继续|使用|采用)|可用(?:当前|最新)版本",
)


_CURRENT_VERSION_TOKENS = {
    "current", "latest", "bundled_current", "current_unversioned",
    "latest_unversioned", "rolling", "live",
}


_PATHWAY_RESOURCES = {"KEGG", "Reactome", "GO", "MSigDB", "Gene set"}


def _has_cjk(value: Any) -> bool:
    return bool(re.search(r"[\u3400-\u9fff]", str(value or "")))


def canonical_resource_name(value: Any) -> str:
    text = re.sub(r"[_\s-]+", " ", str(value or "").strip()).casefold()
    if not text:
        return ""
    for alias, canonical in _RESOURCE_ALIASES.items():
        if text == alias or re.search(rf"(?<![a-z0-9]){re.escape(alias)}(?![a-z0-9])", text):
            return canonical
    if "gene set" in text or text.endswith("gmt"):
        return "Gene set"
    return str(value or "").strip()


def normalize_resource_version(value: Any) -> str:
    text = str(value or "").strip()
    if not text:
        return ""
    lowered = text.casefold().replace("版本", "").strip()
    if lowered in _CURRENT_VERSION_TOKENS:
        return lowered
    lowered = re.sub(r"^(?:release|version|ver|build|v|b)\s*", "", lowered)
    lowered = lowered.strip(" _-")
    if re.fullmatch(r"\d{4}[._-]\d{1,2}(?:[._-]\d{1,2})?", lowered):
        return re.sub(r"[._]", "-", lowered)
    return lowered


def _collection_from_match(raw_match: str, resource: str) -> str:
    if resource != "GO":
        return ""
    lower = raw_match.casefold().replace("_", " ").replace("-", " ")
    if "biological process" in lower or re.search(r"\bgo\s+bp\b", lower):
        return "GO Biological Process"
    if "molecular function" in lower or re.search(r"\bgo\s+mf\b", lower):
        return "GO Molecular Function"
    if "cellular component" in lower or re.search(r"\bgo\s+cc\b", lower):
        return "GO Cellular Component"
    return ""


def parse_resource_requirements(text: Any) -> List[Dict[str, Any]]:
    """Extract explicit database/resource release requirements from text.

    Fallback is allowed by default.  Only explicit strict wording disables it;
    an explicit "continue/use current if unavailable" clause wins over strict
    wording in the same local context.
    """

    source = str(text or "")
    requirements: List[Dict[str, Any]] = []
    seen = set()
    for resource, pattern in (*_RESOURCE_PATTERNS, *_REVERSED_RESOURCE_PATTERNS):
        for match in re.finditer(pattern, source, flags=re.IGNORECASE):
            version = normalize_resource_version(match.group("version"))
            if not version:
                continue
            window = source[max(0, match.start() - 140):min(len(source), match.end() + 180)]
            strict = any(re.search(item, window, flags=re.IGNORECASE) for item in _STRICT_PATTERNS)
            explicit_fallback = any(
                re.search(item, window, flags=re.IGNORECASE)
                for item in _ALLOW_FALLBACK_PATTERNS
            )
            if explicit_fallback:
                strict = False
            key = (resource.casefold(), version.casefold())
            if key in seen:
                continue
            seen.add(key)
            raw_match = match.group(0)
            requirements.append({
                "resource": resource,
                "requested_version": version,
                "collection": _collection_from_match(raw_match, resource),
                "raw_match": raw_match,
                "fallback_policy": "require_exact" if strict else "continue_with_warning",
                "allow_fallback": not strict,
                "strict": strict,
                "requires_user_warning": True,
                "language": "zh" if _has_cjk(source) else "en",
            })
    return requirements


def merge_resource_requirements(*groups: Any) -> List[Dict[str, Any]]:
    merged: List[Dict[str, Any]] = []
    seen = set()
    for group in groups:
        if isinstance(group, Mapping):
            group = [group]
        if not isinstance(group, (list, tuple)):
            continue
        for item in group:
            if not isinstance(item, Mapping):
                continue
            normalized = dict(item)
            normalized["resource"] = canonical_resource_name(normalized.get("resource"))
            normalized["requested_version"] = normalize_resource_version(
                normalized.get("requested_version") or normalized.get("version")
            )
            if not normalized["resource"] or not normalized["requested_version"]:
                continue
            normalized.setdefault("fallback_policy", "continue_with_warning")
            normalized.setdefault("allow_fallback", normalized["fallback_policy"] != "require_exact")
            normalized.setdefault("strict", not bool(normalized["allow_fallback"]))
            legacy_requires_warning = normalized.pop("requires_user_notice", True)
            normalized.setdefault("requires_user_warning", legacy_requires_warning)
            key = (
                normalized["resource"].casefold(),
                normalized["requested_version"].casefold(),
                str(normalized.get("collection") or "").casefold(),
            )
            if key not in seen:
                merged.append(normalized)
                seen.add(key)
    return merged


def _walk_metadata(value: Any, *, prefix: str = "") -> Iterable[tuple[str, Any]]:
    if isinstance(value, Mapping):
        for key, item in value.items():
            name = f"{prefix}.{key}" if prefix else str(key)
            yield name, item
            yield from _walk_metadata(item, prefix=name)
    elif isinstance(value, (list, tuple)):
        for index, item in enumerate(value):
            yield from _walk_metadata(item, prefix=f"{prefix}[{index}]")


def read_resource_metadata(path: Any) -> Dict[str, Any]:
    """Read a small adjacent manifest/metadata sidecar when one is available."""

    if not path:
        return {}
    resource_path = Path(str(path))
    candidates = [
        Path(str(resource_path) + ".manifest.json"),
        resource_path.with_name(resource_path.stem + ".manifest.json"),
        Path(str(resource_path) + ".metadata.json"),
        resource_path.with_name(resource_path.stem + ".metadata.json"),
        resource_path.parent / "manifest.json",
        resource_path.parent / "resource_manifest.json",
    ]
    seen = set()
    for candidate in candidates:
        key = str(candidate).casefold()
        if key in seen or not candidate.is_file():
            continue
        seen.add(key)
        try:
            if candidate.stat().st_size > 2 * 1024 * 1024:
                continue
            payload = json.loads(candidate.read_text(encoding="utf-8-sig"))
        except (OSError, UnicodeError, ValueError, TypeError):
            continue
        if not isinstance(payload, Mapping):
            continue
        version = ""
        resource = ""
        for dotted_key, value in _walk_metadata(payload):
            leaf = dotted_key.rsplit(".", 1)[-1].casefold()
            if not version and leaf in {
                "database_version", "resource_version", "source_release",
                "database_release", "release", "version", "build",
            } and not isinstance(value, (dict, list, tuple)):
                version = normalize_resource_version(value)
            if not resource and leaf in {"resource", "database", "source", "name"}:
                resource = canonical_resource_name(value)
        if version or resource:
            return {
                "resource": resource,
                "version": version,
                "metadata_file": str(candidate),
                "metadata": dict(payload),
            }
    return {}


def infer_version_from_path(path: Any, resource: Any = "") -> str:
    if not path:
        return ""
    name = Path(str(path)).name
    requested_resource = canonical_resource_name(resource)
    for requirement in parse_resource_requirements(name):
        if not requested_resource or requirement["resource"] == requested_resource:
            return requirement["requested_version"]
    if requested_resource == "Reactome":
        match = re.search(r"(?:^|[_-])v(\d{2,3})(?:[_\-.]|$)", name, flags=re.IGNORECASE)
        if match:
            return normalize_resource_version(match.group(1))
    return ""


def describe_resource_usage(
    resource: Any,
    *,
    actual_version: Any = "",
    source_label: Any = "",
    resource_file: Any = "",
    metadata: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    metadata_record = dict(metadata or {}) or read_resource_metadata(resource_file)
    canonical = canonical_resource_name(resource or source_label or resource_file)
    metadata_resource = canonical_resource_name(metadata_record.get("resource"))
    if metadata_resource and canonical in {"", "Gene set"}:
        canonical = metadata_resource
    version = normalize_resource_version(
        actual_version
        or metadata_record.get("version")
        or infer_version_from_path(resource_file, canonical)
        or infer_version_from_path(source_label, canonical)
    )
    return {
        "resource": canonical,
        "actual_version": version,
        "source_label": str(source_label or "").strip(),
        "resource_file": str(resource_file or "").strip(),
        "metadata_file": str(metadata_record.get("metadata_file") or ""),
        "version_metadata_available": bool(version and version not in _CURRENT_VERSION_TOKENS),
    }


def _resource_from_gene_set_record(record: Mapping[str, Any]) -> str:
    for value in (
        record.get("gene_set_collection"),
        record.get("gene_sets_source"),
        record.get("gmt_file"),
    ):
        canonical = canonical_resource_name(value)
        if canonical in _PATHWAY_RESOURCES:
            return canonical
    return "Gene set"


def _read_small_json(path: Any) -> Dict[str, Any]:
    candidate = Path(str(path or ""))
    try:
        if not candidate.is_file() or candidate.suffix.casefold() != ".json":
            return {}
        if candidate.stat().st_size > 4 * 1024 * 1024:
            return {}
        value = json.loads(candidate.read_text(encoding="utf-8-sig"))
        return dict(value) if isinstance(value, Mapping) else {}
    except (OSError, UnicodeError, ValueError, TypeError):
        return {}


def discover_tool_resource_usages(
    tool: Any,
    args: Optional[Mapping[str, Any]] = None,
    result: Optional[Mapping[str, Any]] = None,
    state: Optional[Mapping[str, Any]] = None,
) -> List[Dict[str, Any]]:
    """Normalize resource provenance emitted by current and future tools."""

    tool_name = str(tool or "").strip()
    arguments = dict(args or {})
    outcome = dict(result or {})
    runtime_state = dict(state or {})
    usages: List[Dict[str, Any]] = []

    explicit = outcome.get("resource_usages") or []
    if isinstance(explicit, Mapping):
        explicit = [explicit]
    for item in explicit if isinstance(explicit, (list, tuple)) else []:
        if isinstance(item, Mapping):
            usages.append(describe_resource_usage(
                item.get("resource"),
                actual_version=item.get("actual_version") or item.get("version"),
                source_label=item.get("source_label") or item.get("source"),
                resource_file=item.get("resource_file") or item.get("file"),
                metadata=item.get("metadata") if isinstance(item.get("metadata"), Mapping) else None,
            ))

    files = [str(path) for path in (outcome.get("files") or []) if str(path).strip()]
    for file_path in files:
        name = Path(file_path).name.casefold()
        if "pathway_enrichment_parameters" in name and name.endswith(".json"):
            record = _read_small_json(file_path)
            if record:
                resource = _resource_from_gene_set_record(record)
                source_label = record.get("gene_sets_source") or ""
                actual_version = ""
                source_lower = str(source_label).casefold()
                if resource == "KEGG" and "built-in" in source_lower:
                    actual_version = "bundled_current"
                elif resource == "GO" and ("built-in" in source_lower or "current" in source_lower):
                    actual_version = "current"
                usages.append(describe_resource_usage(
                    resource,
                    actual_version=actual_version,
                    source_label=source_label,
                    resource_file=record.get("gmt_file"),
                ))
        elif "reactome_query_summary" in name and name.endswith(".json"):
            record = _read_small_json(file_path)
            source = str(record.get("source") or "")
            bundled = "bundled" in source.casefold()
            usages.append(describe_resource_usage(
                "Reactome",
                actual_version="97" if bundled else "current_unversioned",
                source_label=source or "Reactome query",
                resource_file=record.get("bundled_gmt_file"),
            ))

    if tool_name == "run_pathway_enrichment" and not usages:
        source = str(arguments.get("gene_set_source") or arguments.get("gene_set_library") or "")
        resource_file = arguments.get("gmt_file") or runtime_state.get("last_pathway_gmt") or ""
        resource = canonical_resource_name(source or resource_file or "KEGG")
        actual_version = ""
        if not resource_file and resource == "KEGG":
            actual_version = "bundled_current"
        elif not resource_file and resource == "GO":
            actual_version = "current"
        elif not resource_file and resource == "Reactome":
            actual_version = "97"
        usages.append(describe_resource_usage(
            resource,
            actual_version=actual_version,
            source_label=source or f"Built-in {resource} resource",
            resource_file=resource_file,
        ))

    if tool_name in {"query_gene_list", "search_single_gene"}:
        if bool(arguments.get("include_pathways", True)):
            usages.append(describe_resource_usage(
                "KEGG",
                actual_version="bundled_current",
                source_label="Built-in current KEGG annotation resource",
                resource_file=runtime_state.get("last_pathway_gmt") or "",
            ))
        if bool(arguments.get("include_go", True)):
            usages.append(describe_resource_usage(
                "GO",
                actual_version="current",
                source_label="Current GO annotation query",
                resource_file=runtime_state.get("last_go_gmt") or "",
            ))
    elif tool_name == "query_reactome" and not any(item.get("resource") == "Reactome" for item in usages):
        usages.append(describe_resource_usage(
            "Reactome",
            actual_version="current_unversioned",
            source_label="Current official Reactome API",
        ))

    deduped: List[Dict[str, Any]] = []
    seen = set()
    for usage in usages:
        if not usage.get("resource"):
            continue
        key = (
            str(usage.get("resource") or "").casefold(),
            str(usage.get("actual_version") or "").casefold(),
            str(usage.get("source_label") or "").casefold(),
            str(usage.get("resource_file") or "").casefold(),
        )
        if key not in seen:
            deduped.append(usage)
            seen.add(key)
    return deduped


def resource_usages_from_execution_contract(contract: Optional[Mapping[str, Any]]) -> List[Dict[str, Any]]:
    source = dict(contract or {})
    usages = source.get("resource_usages") or []
    if isinstance(usages, Mapping):
        usages = [usages]
    normalized = []
    for item in usages if isinstance(usages, (list, tuple)) else []:
        if isinstance(item, Mapping):
            normalized.append(describe_resource_usage(
                item.get("resource"),
                actual_version=item.get("actual_version") or item.get("version"),
                source_label=item.get("source_label") or item.get("source"),
                resource_file=item.get("resource_file") or item.get("file"),
            ))
    if normalized:
        return normalized
    gene_set_source = source.get("gene_set_source") or source.get("ontology") or ""
    if gene_set_source:
        normalized.append(describe_resource_usage(
            canonical_resource_name(gene_set_source),
            actual_version=source.get("gene_set_release") or source.get("resource_version"),
            source_label=gene_set_source,
            resource_file=source.get("gene_set_file") or source.get("resource_file"),
        ))
    return normalized


def _version_display(version: str, *, zh: bool) -> str:
    if version == "bundled_current":
        return "内置当前版本（具体 release 元数据不可用）" if zh else "the bundled current resource (exact release metadata unavailable)"
    if version in {"current", "current_unversioned", "latest", "latest_unversioned", "rolling", "live"}:
        return "当前版本（具体 release 元数据不可用）" if zh else "the current resource (exact release metadata unavailable)"
    if not version:
        return "版本无法核实" if zh else "an unverified release"
    return version


def audit_resource_requirement(
    requirement: Mapping[str, Any],
    usage: Mapping[str, Any],
    *,
    language: str = "",
) -> Dict[str, Any]:
    requested_resource = canonical_resource_name(requirement.get("resource"))
    requested_version = normalize_resource_version(
        requirement.get("requested_version") or requirement.get("version")
    )
    actual_resource = canonical_resource_name(usage.get("resource"))
    actual_version = normalize_resource_version(
        usage.get("actual_version") or usage.get("version")
    )
    same_resource = requested_resource == actual_resource
    if same_resource and requested_version and actual_version == requested_version:
        status = "matched"
    elif same_resource and actual_version in _CURRENT_VERSION_TOKENS:
        requested_year = int(requested_version) if re.fullmatch(r"(?:19|20)\d{2}", requested_version) else 0
        status = (
            "version_mismatch"
            if requested_year and requested_year < datetime.now().year
            else "version_unverified"
        )
    elif same_resource and actual_version:
        status = "version_mismatch"
    elif same_resource:
        status = "version_unverified"
    elif actual_resource == "Gene set" and requested_resource in _PATHWAY_RESOURCES:
        status = "version_unverified"
    else:
        status = "resource_mismatch"

    zh = language == "zh" or (not language and requirement.get("language") == "zh")
    source_label = str(usage.get("source_label") or "").strip()
    resource_file = str(usage.get("resource_file") or "").strip()
    actual_display_zh = _version_display(actual_version, zh=True)
    actual_display_en = _version_display(actual_version, zh=False)
    actual_name_zh = actual_resource or "未知资源"
    actual_name_en = actual_resource or "unknown resource"
    if source_label:
        actual_description_zh = f"{actual_name_zh} {actual_display_zh}（{source_label}）"
        actual_description_en = f"{actual_name_en} {actual_display_en} ({source_label})"
    else:
        actual_description_zh = f"{actual_name_zh} {actual_display_zh}"
        actual_description_en = f"{actual_name_en} {actual_display_en}"

    if status == "matched":
        warning_zh = f"已核实本次使用的 {requested_resource} 版本与用户指定版本 {requested_version} 一致。"
        warning_en = f"The {requested_resource} resource used in this run matches requested version {requested_version}."
        next_zh = "无需额外操作。"
        next_en = "No additional action is required."
    elif status == "version_unverified":
        warning_zh = (
            f"无法核实本次实际使用的 {requested_resource} 文件是否为用户指定的 {requested_version} 版本；"
            f"实际来源为 {actual_description_zh}。版本变化可能影响注释、通路成员或排序结果。"
        )
        warning_en = (
            f"The Agent could not verify that the {requested_resource} file used for this result is the requested "
            f"version {requested_version}; the actual source was {actual_description_en}. Version differences may change "
            "annotations, pathway membership, or rankings."
        )
        next_zh = f"如需严格按 {requested_resource} {requested_version} 版本复现，请上传对应版本的资源文件（例如 GMT/注释文件）后重跑。"
        next_en = f"For strict {requested_resource} {requested_version} reproduction, upload that release's resource file (for example GMT/annotation data) and rerun."
    else:
        warning_zh = (
            f"本次结果并非由用户指定的 {requested_resource} {requested_version} 版本文件得出；"
            f"实际使用的是 {actual_description_zh}。版本变化可能影响注释、通路成员或排序结果。"
        )
        warning_en = (
            f"This result was not produced from the requested {requested_resource} {requested_version} file; "
            f"the actual source was {actual_description_en}. Version differences may change annotations, pathway "
            "membership, or rankings."
        )
        next_zh = f"如需严格按 {requested_resource} {requested_version} 版本复现，请上传对应版本的资源文件（例如 GMT/注释文件）后重跑。"
        next_en = f"For strict {requested_resource} {requested_version} reproduction, upload that release's resource file (for example GMT/annotation data) and rerun."

    return {
        "schema_version": RESOURCE_VERSION_AUDIT_SCHEMA_VERSION,
        "status": status,
        "resource": requested_resource,
        "requested_version": requested_version,
        "actual_resource": actual_resource,
        "actual_version": actual_version,
        "source_label": source_label,
        "resource_file": resource_file,
        "metadata_file": str(usage.get("metadata_file") or ""),
        "fallback_policy": str(requirement.get("fallback_policy") or "continue_with_warning"),
        "allow_fallback": bool(requirement.get("allow_fallback", True)),
        "strict": bool(requirement.get("strict", False)),
        "warning": warning_zh if zh else warning_en,
        "warning_zh": warning_zh,
        "warning_en": warning_en,
        "next_action": next_zh if zh else next_en,
        "next_action_zh": next_zh,
        "next_action_en": next_en,
        "requires_user_warning": status != "matched",
    }


def build_resource_version_audits(
    requirements: Any,
    usages: Any,
    *,
    language: str = "",
) -> List[Dict[str, Any]]:
    normalized_requirements = merge_resource_requirements(requirements)
    normalized_usages = [dict(item) for item in usages or [] if isinstance(item, Mapping)]
    audits: List[Dict[str, Any]] = []
    seen = set()
    for requirement in normalized_requirements:
        requested_resource = canonical_resource_name(requirement.get("resource"))
        exact = [
            usage for usage in normalized_usages
            if canonical_resource_name(usage.get("resource")) == requested_resource
        ]
        candidates = exact
        if not candidates and requested_resource in _PATHWAY_RESOURCES:
            generic_candidates = [
                usage for usage in normalized_usages
                if canonical_resource_name(usage.get("resource")) == "Gene set"
            ]
            candidates = generic_candidates
            if not candidates and len(normalized_requirements) == 1:
                candidates = [
                    usage for usage in normalized_usages
                    if canonical_resource_name(usage.get("resource")) in _PATHWAY_RESOURCES
                ]
        if not candidates:
            continue
        for usage in candidates:
            audit = audit_resource_requirement(requirement, usage, language=language)
            key = (
                audit["resource"].casefold(),
                audit["requested_version"].casefold(),
                audit["actual_resource"].casefold(),
                audit["actual_version"].casefold(),
                audit["resource_file"].casefold(),
            )
            if key not in seen:
                audits.append(audit)
                seen.add(key)
    return audits


def resource_requirements_from_tool_args(tool: Any, args: Optional[Mapping[str, Any]]) -> List[Dict[str, Any]]:
    arguments = dict(args or {})
    explicit = merge_resource_requirements(arguments.get("resource_requirements") or [])
    # A requested release is often encoded only in the GMT filename. Keep it
    # as an audit requirement even when the missing file is substituted later.
    if str(tool) == "run_pathway_enrichment":
        inferred = []
        for key in ("gmt_file", "gene_set_file", "pathway_file", "gene_set_source", "gene_set_library"):
            value = str(arguments.get(key) or "")
            inferred.extend(parse_resource_requirements(value.replace("\\", "/").rsplit("/", 1)[-1]))
        if "allow_resource_version_fallback" in arguments:
            allow = arguments["allow_resource_version_fallback"] not in (False, "false", "False", 0)
            for requirement in inferred:
                requirement.update(allow_fallback=allow, strict=not allow,
                                   fallback_policy="continue_with_warning" if allow else "require_exact")
        explicit = merge_resource_requirements(explicit, inferred)
    requested_version = normalize_resource_version(arguments.get("requested_resource_version"))
    if not requested_version:
        return explicit
    source = (
        arguments.get("requested_resource")
        or arguments.get("gene_set_source")
        or arguments.get("gene_set_library")
    )
    if not source:
        source = "Reactome" if str(tool) == "query_reactome" else "KEGG"
    allow = bool(arguments.get("allow_resource_version_fallback", True))
    return merge_resource_requirements(explicit, [{
        "resource": canonical_resource_name(source),
        "requested_version": requested_version,
        "fallback_policy": "continue_with_warning" if allow else "require_exact",
        "allow_fallback": allow,
        "strict": not allow,
        "requires_user_warning": True,
    }])


def resource_version_warning_text(audit: Mapping[str, Any], *, language: str = "") -> str:
    """Get localized audit text, including details from saved older audits."""
    suffixes = {
        "zh": ("_zh", "", "_en"),
        "en": ("_en", "", "_zh"),
    }.get(language, ("", "_en", "_zh"))
    for suffix in suffixes:
        for key in (f"warning{suffix}", f"notice{suffix}"):
            text = str(audit.get(key) or "").strip()
            if text:
                return text
    return ""


def resource_version_warnings(audits: Any, *, language: str = "") -> List[str]:
    warnings: List[str] = []
    seen = set()
    language = "zh" if language == "zh" else "en"
    for audit in audits or []:
        if not isinstance(audit, Mapping) or audit.get("status") == "matched":
            continue
        warning = resource_version_warning_text(audit, language=language)
        if language == "zh":
            next_value = audit.get("next_action_zh") or audit.get("next_action") or audit.get("next_action_en")
        else:
            next_value = audit.get("next_action_en") or audit.get("next_action") or audit.get("next_action_zh")
        next_action = str(next_value or "").strip()
        combined = f"{warning} {next_action}".strip()
        key = combined.casefold()
        if combined and key not in seen:
            warnings.append(combined)
            seen.add(key)
    return warnings


def format_resource_version_audit_report(audits: Any) -> str:
    rows = [dict(item) for item in audits or [] if isinstance(item, Mapping)]
    lines = [
        "AMORA Resource Version Audit",
        "============================",
        "",
    ]
    if not rows:
        lines.append("No versioned resource requirement was audited.")
        return "\n".join(lines).rstrip() + "\n"
    for index, audit in enumerate(rows, 1):
        matched = audit.get("status") == "matched"
        label_en = "Version confirmation" if matched else "Warning"
        label_zh = "版本确认" if matched else "中文警告"
        text_en = resource_version_warning_text(audit, language="en")
        text_zh = (
            resource_version_warning_text(audit, language="zh")
            if audit.get("warning_zh") or audit.get("notice_zh") else ""
        )
        lines.extend([
            f"{index}. {audit.get('resource', '')} {audit.get('requested_version', '')}",
            f"   Status: {audit.get('status', '')}",
            f"   Actual resource: {audit.get('actual_resource', '')}",
            f"   Actual version: {audit.get('actual_version', '') or 'unverified'}",
            f"   Source: {audit.get('source_label', '')}",
            f"   Resource file: {audit.get('resource_file', '')}",
            f"   {label_en}: {text_en}",
            f"   {label_zh}: {text_zh}",
            f"   Next action: {audit.get('next_action_en') or audit.get('next_action', '')}",
            "",
        ])
    return "\n".join(lines).rstrip() + "\n"
