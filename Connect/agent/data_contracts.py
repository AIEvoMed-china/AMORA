"""Stable data contracts for requirement and input-source understanding.

The first-stage understanding pipeline is intentionally read-only.  These
contracts keep its output explicit and JSON serialisable so the GUI, headless
runner, future readers, and tests can consume the same structure.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional


UNDERSTANDING_SCHEMA_VERSION = "2.0"


def _json_safe(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(key): _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_json_safe(item) for item in value]
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    return str(value)


class JsonContract:
    """Mixin for small, versioned, JSON-safe pipeline contracts."""

    def to_dict(self) -> Dict[str, Any]:
        return _json_safe(asdict(self))


def _dict_list(value: Any) -> List[Dict[str, Any]]:
    if not isinstance(value, (list, tuple)):
        return []
    return [dict(item) for item in value if isinstance(item, Mapping)]


def _string_list(value: Any) -> List[str]:
    if not isinstance(value, (list, tuple, set)):
        return []
    output: List[str] = []
    seen = set()
    for item in value:
        text = str(item).strip()
        if text and text not in seen:
            output.append(text)
            seen.add(text)
    return output


@dataclass
class RequirementSpec(JsonContract):
    """Normalized representation of what the user is asking for."""

    schema_version: str = UNDERSTANDING_SCHEMA_VERSION
    action: str = "unknown"
    target_entities: List[Dict[str, Any]] = field(default_factory=list)
    requested_metrics: List[Dict[str, Any]] = field(default_factory=list)
    comparison: Dict[str, Any] = field(default_factory=dict)
    filters: List[Dict[str, Any]] = field(default_factory=list)
    transformations: List[Dict[str, Any]] = field(default_factory=list)
    aggregation: Dict[str, Any] = field(default_factory=dict)
    rounding_digits: Optional[int] = None
    requested_output: str = "unspecified"
    reporting: Dict[str, Any] = field(default_factory=dict)
    explicit_source_hints: List[str] = field(default_factory=list)
    source_selection: Dict[str, Any] = field(default_factory=dict)
    source_bindings: List[Dict[str, Any]] = field(default_factory=list)
    work_unit: Dict[str, Any] = field(default_factory=dict)
    operations: List[Dict[str, Any]] = field(default_factory=list)
    requested_deliverables: List[Dict[str, Any]] = field(default_factory=list)
    resource_requirements: List[Dict[str, Any]] = field(default_factory=list)
    constraints: List[str] = field(default_factory=list)
    ambiguities: List[Dict[str, Any]] = field(default_factory=list)
    parser_source: str = "deterministic"
    confidence: float = 0.0
    raw_request: str = ""

    @classmethod
    def from_mapping(cls, value: Optional[Mapping[str, Any]]) -> "RequirementSpec":
        source = dict(value) if isinstance(value, Mapping) else {}
        rounding = source.get("rounding_digits")
        try:
            rounding = int(rounding) if rounding not in (None, "") else None
        except (TypeError, ValueError):
            rounding = None
        try:
            confidence = max(0.0, min(1.0, float(source.get("confidence") or 0.0)))
        except (TypeError, ValueError):
            confidence = 0.0
        return cls(
            schema_version=str(source.get("schema_version") or UNDERSTANDING_SCHEMA_VERSION),
            action=str(source.get("action") or "unknown"),
            target_entities=_dict_list(source.get("target_entities")),
            requested_metrics=_dict_list(source.get("requested_metrics")),
            comparison=dict(source.get("comparison") or {}) if isinstance(source.get("comparison"), Mapping) else {},
            filters=_dict_list(source.get("filters")),
            transformations=_dict_list(source.get("transformations")),
            aggregation=dict(source.get("aggregation") or {}) if isinstance(source.get("aggregation"), Mapping) else {},
            rounding_digits=rounding,
            requested_output=str(source.get("requested_output") or "unspecified"),
            reporting=dict(source.get("reporting") or {}) if isinstance(source.get("reporting"), Mapping) else {},
            explicit_source_hints=_string_list(source.get("explicit_source_hints")),
            source_selection=(
                dict(source.get("source_selection") or {})
                if isinstance(source.get("source_selection"), Mapping)
                else {}
            ),
            source_bindings=_dict_list(source.get("source_bindings")),
            work_unit=(
                dict(source.get("work_unit") or {})
                if isinstance(source.get("work_unit"), Mapping)
                else {}
            ),
            operations=_dict_list(source.get("operations")),
            requested_deliverables=_dict_list(source.get("requested_deliverables")),
            resource_requirements=_dict_list(source.get("resource_requirements")),
            constraints=_string_list(source.get("constraints")),
            ambiguities=_dict_list(source.get("ambiguities")),
            parser_source=str(source.get("parser_source") or "model"),
            confidence=confidence,
            raw_request=str(source.get("raw_request") or ""),
        )


@dataclass
class SourceRecord(JsonContract):
    """One direct, discovered, or referenced input source."""

    source_id: str
    declared_value: str
    resolved_path: str
    source_origin: str
    source_type: str
    extension: str
    detected_format: str
    exists: bool
    readable: bool
    inside_authorized_root: bool
    status: str
    size_bytes: Optional[int] = None
    reference_file: str = ""
    reference_key: str = ""
    reference_line: Optional[int] = None
    warnings: List[str] = field(default_factory=list)
    errors: List[str] = field(default_factory=list)
    schema_version: str = UNDERSTANDING_SCHEMA_VERSION


@dataclass
class DataObjectRecord(JsonContract):
    """Reserved contract for the next reader-registry stage."""

    object_id: str
    source_id: str
    object_name: str
    object_type: str
    shape: List[Optional[int]] = field(default_factory=list)
    fields: List[Dict[str, Any]] = field(default_factory=list)
    metadata: Dict[str, Any] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)
    errors: List[str] = field(default_factory=list)
    schema_version: str = UNDERSTANDING_SCHEMA_VERSION


@dataclass
class EvidenceRecord(JsonContract):
    """Traceable evidence linking an interpretation to a source location."""

    evidence_id: str
    source_id: str
    object_id: str = ""
    location: Dict[str, Any] = field(default_factory=dict)
    observation: str = ""
    supports: List[str] = field(default_factory=list)
    confidence: float = 0.0
    schema_version: str = UNDERSTANDING_SCHEMA_VERSION


@dataclass
class UnderstandingReport(JsonContract):
    """Top-level contract spanning current and future understanding stages."""

    requirement: RequirementSpec = field(default_factory=RequirementSpec)
    sources: List[SourceRecord] = field(default_factory=list)
    data_objects: List[DataObjectRecord] = field(default_factory=list)
    evidence: List[EvidenceRecord] = field(default_factory=list)
    limitations: List[str] = field(default_factory=list)
    read_only: bool = True
    schema_version: str = UNDERSTANDING_SCHEMA_VERSION
