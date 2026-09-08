"""Build auditable element sets for Venn and UpSet plots."""

from __future__ import annotations

import math
import re
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd


ELEMENT_COLUMN_ALIASES = (
    "gene_name",
    "gene",
    "gene_symbol",
    "symbol",
    "geneid",
    "gene_id",
    "feature_name",
    "feature",
    "feature_id",
    "protein",
    "protein_id",
    "metabolite",
    "compound",
    "item",
    "member",
    "element",
)


_OPERATOR_ALIASES = {
    "<": "lt",
    "lt": "lt",
    "less_than": "lt",
    "小于": "lt",
    "<=": "le",
    "=<": "le",
    "le": "le",
    "less_than_or_equal": "le",
    "小于等于": "le",
    ">": "gt",
    "gt": "gt",
    "greater_than": "gt",
    "大于": "gt",
    ">=": "ge",
    "=>": "ge",
    "ge": "ge",
    "greater_than_or_equal": "ge",
    "大于等于": "ge",
    "=": "eq",
    "==": "eq",
    "eq": "eq",
    "equals": "eq",
    "exact": "eq",
    "等于": "eq",
    "!=": "ne",
    "<>": "ne",
    "ne": "ne",
    "not_equals": "ne",
    "不等于": "ne",
    "between": "between",
    "区间": "between",
    "not_between": "not_between",
    "outside": "not_between",
    "abs<": "abs_lt",
    "abs_lt": "abs_lt",
    "abs<=": "abs_le",
    "abs_le": "abs_le",
    "abs>": "abs_gt",
    "abs_gt": "abs_gt",
    "abs>=": "abs_ge",
    "abs_ge": "abs_ge",
    "contains": "contains",
    "包含": "contains",
    "not_contains": "not_contains",
    "不包含": "not_contains",
    "starts_with": "starts_with",
    "ends_with": "ends_with",
    "regex": "regex",
    "matches": "regex",
    "in": "in",
    "isin": "in",
    "属于": "in",
    "not_in": "not_in",
    "notin": "not_in",
    "is_missing": "is_missing",
    "missing": "is_missing",
    "为空": "is_missing",
    "not_missing": "not_missing",
    "is_not_missing": "not_missing",
    "非空": "not_missing",
    "truthy": "truthy",
    "true": "truthy",
    "falsy": "falsy",
    "false": "falsy",
}


_NUMERIC_OPERATORS = {
    "lt",
    "le",
    "gt",
    "ge",
    "between",
    "not_between",
    "abs_lt",
    "abs_le",
    "abs_gt",
    "abs_ge",
}


def _clean_column_token(value: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "", str(value or "").strip().casefold())


def resolve_column(
    frame: pd.DataFrame,
    requested: Optional[str] = None,
    aliases: Sequence[str] = (),
    *,
    role: str = "column",
) -> str:
    """Resolve a column case-insensitively and fail with a useful message."""

    columns = [str(column) for column in frame.columns]
    exact = {str(column).casefold(): str(column) for column in columns}
    normalized = {_clean_column_token(column): str(column) for column in columns}
    explicit_request = requested not in (None, "", "auto", "AUTO")
    candidates = [str(requested)] if explicit_request else [str(alias) for alias in aliases]
    for candidate in candidates:
        if candidate in columns:
            return candidate
        if candidate.casefold() in exact:
            return exact[candidate.casefold()]
        token = _clean_column_token(candidate)
        if token in normalized:
            return normalized[token]
    if explicit_request:
        raise ValueError(
            f"Requested {role} was not found: {requested}. "
            f"Available columns: {', '.join(columns[:80])}"
        )
    if columns:
        return columns[0]
    raise ValueError(f"Cannot resolve {role}: the table has no columns.")


def resolve_element_column(frame: pd.DataFrame, requested: Optional[str] = None) -> str:
    return resolve_column(
        frame,
        requested=requested,
        aliases=ELEMENT_COLUMN_ALIASES,
        role="element column",
    )


def _operator(value: Any) -> str:
    token = str(value or "eq").strip().casefold().replace(" ", "_").replace("-", "_")
    if token not in _OPERATOR_ALIASES:
        supported = sorted(set(_OPERATOR_ALIASES.values()))
        raise ValueError(
            f"Unsupported set filter operator: {value}. Supported operators: {', '.join(supported)}"
        )
    return _OPERATOR_ALIASES[token]


def _as_list(value: Any) -> List[Any]:
    if value is None:
        return []
    if isinstance(value, (list, tuple, set, pd.Series, np.ndarray)):
        return list(value)
    if isinstance(value, str):
        text = value.strip()
        if not text:
            return []
        return [part.strip() for part in re.split(r"[;,\n\r|]+", text) if part.strip()]
    return [value]


def _numeric_value(value: Any, *, label: str) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be numeric; received {value!r}.") from exc
    if not math.isfinite(number):
        raise ValueError(f"{label} must be finite; received {value!r}.")
    return number


def _between_values(spec: Mapping[str, Any]) -> Tuple[float, float]:
    raw = spec.get("value")
    values = _as_list(raw)
    if len(values) < 2:
        values = [spec.get("min"), spec.get("max")]
    if len(values) < 2 or values[0] is None or values[1] is None:
        raise ValueError("between/not_between filters require two values or min/max.")
    lower = _numeric_value(values[0], label="between lower bound")
    upper = _numeric_value(values[1], label="between upper bound")
    if lower > upper:
        lower, upper = upper, lower
    return lower, upper


def _truthy_mask(series: pd.Series) -> pd.Series:
    text = series.fillna("").astype(str).str.strip().str.casefold()
    return text.isin({"1", "true", "yes", "y", "on", "是", "有"})


def filter_mask(frame: pd.DataFrame, spec: Mapping[str, Any]) -> Tuple[pd.Series, Dict[str, Any]]:
    """Return one filter mask plus a normalized, auditable filter record."""

    if not isinstance(spec, Mapping):
        raise ValueError("Each set filter must be an object with column/operator/value fields.")
    requested_column = spec.get("column") or spec.get("col") or spec.get("field")
    operation = _operator(spec.get("operator") or spec.get("op") or "eq")
    if operation in {"is_missing", "not_missing"} and not requested_column:
        raise ValueError(f"{operation} filter requires a column.")
    column = resolve_column(frame, requested_column, role="filter column")
    series = frame[column]
    value = spec.get("value")
    case_sensitive = bool(spec.get("case_sensitive", False))

    if operation in _NUMERIC_OPERATORS:
        numeric = pd.to_numeric(series, errors="coerce")
        if operation in {"between", "not_between"}:
            lower, upper = _between_values(spec)
            mask = numeric.between(lower, upper, inclusive="both")
            if operation == "not_between":
                mask = numeric.notna() & ~mask
            normalized_value: Any = [lower, upper]
        else:
            threshold = _numeric_value(value, label=f"{column} filter value")
            comparison = numeric.abs() if operation.startswith("abs_") else numeric
            suffix = operation.split("_", 1)[-1] if operation.startswith("abs_") else operation
            if suffix == "lt":
                mask = comparison.lt(threshold)
            elif suffix == "le":
                mask = comparison.le(threshold)
            elif suffix == "gt":
                mask = comparison.gt(threshold)
            else:
                mask = comparison.ge(threshold)
            normalized_value = threshold
    elif operation == "is_missing":
        text = series.fillna("").astype(str).str.strip().str.casefold()
        mask = series.isna() | text.isin({"", "nan", "none", "null", "na", "n/a"})
        normalized_value = None
    elif operation == "not_missing":
        text = series.fillna("").astype(str).str.strip().str.casefold()
        mask = series.notna() & ~text.isin({"", "nan", "none", "null", "na", "n/a"})
        normalized_value = None
    elif operation in {"truthy", "falsy"}:
        mask = _truthy_mask(series)
        if operation == "falsy":
            mask = ~mask
        normalized_value = operation == "truthy"
    else:
        text = series.fillna("").astype(str).str.strip()
        compare_text = text if case_sensitive else text.str.casefold()
        values = _as_list(value)
        compare_values = [str(item).strip() for item in values]
        if not case_sensitive:
            compare_values = [item.casefold() for item in compare_values]
        if operation in {"eq", "ne"}:
            if isinstance(value, (int, float, np.integer, np.floating)):
                numeric = pd.to_numeric(series, errors="coerce")
                target = float(value)
                mask = numeric.eq(target)
            else:
                target = compare_values[0] if compare_values else ""
                mask = compare_text.eq(target)
            if operation == "ne":
                mask = ~mask
        elif operation in {"in", "not_in"}:
            mask = compare_text.isin(compare_values)
            if operation == "not_in":
                mask = ~mask
        elif operation in {"contains", "not_contains"}:
            needle = compare_values[0] if compare_values else ""
            mask = compare_text.str.contains(re.escape(needle), regex=True, na=False)
            if operation == "not_contains":
                mask = ~mask
        elif operation == "starts_with":
            needle = compare_values[0] if compare_values else ""
            mask = compare_text.str.startswith(needle, na=False)
        elif operation == "ends_with":
            needle = compare_values[0] if compare_values else ""
            mask = compare_text.str.endswith(needle, na=False)
        elif operation == "regex":
            pattern = str(value or "")
            flags = 0 if case_sensitive else re.IGNORECASE
            try:
                mask = text.str.contains(pattern, regex=True, na=False, flags=flags)
            except re.error as exc:
                raise ValueError(f"Invalid regex filter for {column}: {pattern}: {exc}") from exc
        else:
            raise ValueError(f"Unsupported normalized set filter operator: {operation}")
        normalized_value = value

    mask = pd.Series(mask, index=frame.index).fillna(False).astype(bool)
    audit = {
        "column": column,
        "operator": operation,
        "value": normalized_value,
        "case_sensitive": case_sensitive,
        "matched_rows": int(mask.sum()),
    }
    return mask, audit


def apply_filters(
    frame: pd.DataFrame,
    filters: Optional[Sequence[Mapping[str, Any]]] = None,
    *,
    logic: str = "and",
) -> Tuple[pd.DataFrame, List[Dict[str, Any]]]:
    filters = list(filters or [])
    if not filters:
        return frame.copy(), []
    normalized_logic = str(logic or "and").strip().casefold()
    if normalized_logic not in {"and", "all", "or", "any"}:
        raise ValueError("filter_logic must be 'and' or 'or'.")
    combined = pd.Series(normalized_logic in {"and", "all"}, index=frame.index, dtype=bool)
    audits: List[Dict[str, Any]] = []
    for spec in filters:
        current, audit = filter_mask(frame, spec)
        audits.append(audit)
        if normalized_logic in {"and", "all"}:
            combined &= current
        else:
            combined |= current
    return frame.loc[combined].copy(), audits


def _normalize_element(value: Any, case_mode: str = "preserve") -> str:
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except Exception:
        pass
    text = str(value).strip()
    if not text or text.casefold() in {"nan", "none", "null", "na", "n/a"}:
        return ""
    mode = str(case_mode or "preserve").strip().casefold()
    if mode in {"upper", "uppercase"}:
        return text.upper()
    if mode in {"lower", "lowercase"}:
        return text.lower()
    return text


def split_elements(
    value: Any,
    *,
    case_mode: str = "preserve",
    split_multi_value_cells: bool = True,
    element_separator: Optional[str] = None,
) -> List[Tuple[str, str]]:
    if isinstance(value, (list, tuple, set, pd.Series, np.ndarray)):
        result: List[Tuple[str, str]] = []
        for item in value:
            result.extend(
                split_elements(
                    item,
                    case_mode=case_mode,
                    split_multi_value_cells=split_multi_value_cells,
                    element_separator=element_separator,
                )
            )
        return result
    raw = "" if value is None else str(value).strip()
    if not raw or raw.casefold() in {"nan", "none", "null", "na", "n/a"}:
        return []
    parts = [raw]
    if split_multi_value_cells:
        if element_separator:
            parts = raw.split(str(element_separator))
        else:
            parts = re.split(r"[;,|\t\n\r]+", raw)
    result = []
    for part in parts:
        normalized = _normalize_element(part, case_mode=case_mode)
        if normalized:
            result.append((normalized, str(part).strip()))
    return result


def _normalized_requested_elements(
    values: Any,
    *,
    case_mode: str,
    element_separator: Optional[str],
) -> List[str]:
    return list(
        dict.fromkeys(
            normalized
            for normalized, _ in split_elements(
                values,
                case_mode=case_mode,
                split_multi_value_cells=True,
                element_separator=element_separator,
            )
        )
    )


def build_filtered_element_set(
    frame: pd.DataFrame,
    *,
    set_name: str,
    element_col: Optional[str] = None,
    filters: Optional[Sequence[Mapping[str, Any]]] = None,
    filter_logic: str = "and",
    include_elements: Any = None,
    exclude_elements: Any = None,
    case_mode: str = "preserve",
    split_multi_value_cells: bool = True,
    element_separator: Optional[str] = None,
    source_file: str = "",
    sheet_name: Optional[str] = None,
) -> Tuple[List[str], pd.DataFrame, Dict[str, Any]]:
    """Build one named set and retain row-level provenance for every member."""

    if frame is None:
        raise ValueError(f"Set {set_name!r} has no input table.")
    frame = frame.copy()
    frame.columns = [str(column) for column in frame.columns]
    resolved_element_col = resolve_element_column(frame, requested=element_col)
    filtered, filter_audit = apply_filters(frame, filters, logic=filter_logic)
    include = _normalized_requested_elements(
        include_elements,
        case_mode=case_mode,
        element_separator=element_separator,
    )
    exclude = set(
        _normalized_requested_elements(
            exclude_elements,
            case_mode=case_mode,
            element_separator=element_separator,
        )
    )
    include_lookup = set(include)

    rows: List[Dict[str, Any]] = []
    all_after_filter: List[str] = []
    for row_index, value in filtered[resolved_element_col].items():
        for element, raw_element in split_elements(
            value,
            case_mode=case_mode,
            split_multi_value_cells=split_multi_value_cells,
            element_separator=element_separator,
        ):
            all_after_filter.append(element)
            if include_lookup and element not in include_lookup:
                continue
            if element in exclude:
                continue
            rows.append(
                {
                    "set_name": str(set_name),
                    "element": element,
                    "raw_element": raw_element,
                    "source_file": str(source_file or ""),
                    "sheet_name": str(sheet_name or ""),
                    "source_row_index": row_index,
                    "element_column": resolved_element_col,
                }
            )

    members = list(dict.fromkeys(row["element"] for row in rows))
    member_frame = pd.DataFrame(
        rows,
        columns=[
            "set_name",
            "element",
            "raw_element",
            "source_file",
            "sheet_name",
            "source_row_index",
            "element_column",
        ],
    )
    missing_requested = [element for element in include if element not in set(all_after_filter)]
    audit = {
        "set_name": str(set_name),
        "source_file": str(source_file or ""),
        "sheet_name": str(sheet_name or ""),
        "element_column": resolved_element_col,
        "input_rows": int(len(frame)),
        "rows_after_filters": int(len(filtered)),
        "nonempty_elements_after_filters": int(len(all_after_filter)),
        "unique_elements": int(len(members)),
        "duplicate_element_rows_removed": int(max(0, len(rows) - len(members))),
        "filter_logic": str(filter_logic or "and").lower(),
        "filters": filter_audit,
        "requested_element_count": int(len(include)),
        "excluded_element_count": int(len(exclude)),
        "missing_requested_elements": missing_requested,
        "case_mode": str(case_mode or "preserve"),
        "split_multi_value_cells": bool(split_multi_value_cells),
        "element_separator": element_separator,
    }
    return members, member_frame, audit


def build_wide_set_table(sets: Mapping[str, Iterable[Any]]) -> pd.DataFrame:
    normalized = {str(name): list(dict.fromkeys(values or [])) for name, values in sets.items()}
    max_len = max((len(values) for values in normalized.values()), default=0)
    return pd.DataFrame(
        {
            name: values + [""] * (max_len - len(values))
            for name, values in normalized.items()
        }
    )
