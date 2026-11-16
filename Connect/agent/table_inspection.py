"""Read-only, multi-table content inspection for Agent inputs.

The GUI historically read only the first Excel worksheet and treated every
delimited file as one table.  This module provides one shared representation
for every worksheet and for logical table regions separated by blank rows or
columns.  It deliberately returns JSON-friendly summaries instead of copying
entire user datasets into model context.
"""

from __future__ import annotations

import csv
import copy
import hashlib
import io
import json
import math
import os
import re
import tempfile
from collections import OrderedDict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import pandas as pd

from .cache_policy import cache_controlled, cache_reads_allowed, cache_writes_allowed


TABULAR_EXTENSIONS = {".csv", ".tsv", ".txt", ".xlsx", ".xls", ".xlsm", ".xlxs", ".gmt"}
DEFAULT_PREVIEW_ROWS = 8
DEFAULT_PROFILE_COLUMNS = 250
LARGE_DELIMITED_FILE_BYTES = 16 * 1024 * 1024
LARGE_PROFILE_ROWS = 2000
PROFILE_CACHE_MAX_ENTRIES = 128


# Cache the compact, JSON-safe profile rather than whole DataFrames.  BixBench
# and ordinary user workspaces commonly contain byte-identical copies of the
# same input under several question folders, so a path-only cache would miss
# the main performance opportunity and retain more memory than necessary.
_TABULAR_PROFILE_CACHE: "OrderedDict[Tuple[Any, ...], Dict[str, Any]]" = OrderedDict()
TABULAR_PROFILE_CACHE_SCHEMA = 2


def _bounded_file_fingerprint(path: Path) -> Tuple[int, str]:
    """Return a content fingerprint using a fixed amount of file I/O."""

    size = int(path.stat().st_size)
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        offsets = (0, max(size // 2 - 32768, 0), max(size - 65536, 0))
        for offset in offsets:
            handle.seek(offset)
            digest.update(handle.read(65536))
    return size, digest.hexdigest()


def clear_tabular_profile_cache() -> None:
    """Clear in-process profiles, primarily for tests and long-running GUIs."""

    _TABULAR_PROFILE_CACHE.clear()


def _profile_cache_file(cache_key: Tuple[Any, ...]) -> Path:
    digest = hashlib.sha256(
        json.dumps(cache_key, ensure_ascii=False, sort_keys=True, default=str).encode("utf-8")
    ).hexdigest()
    root = Path(tempfile.gettempdir()) / "Gene2DiseaseTools" / "table_profile_cache"
    if cache_writes_allowed('table_profile_directory'):
        root.mkdir(parents=True, exist_ok=True)
    return root / f"{digest}.json"


def _cell_text(value: Any) -> str:
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    return str(value).strip()


def _json_value(value: Any) -> Any:
    if value is None:
        return None
    try:
        if pd.isna(value):
            return None
    except (TypeError, ValueError):
        pass
    if hasattr(value, "item"):
        try:
            value = value.item()
        except (TypeError, ValueError):
            pass
    if hasattr(value, "isoformat"):
        try:
            return value.isoformat()
        except (TypeError, ValueError):
            pass
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, (str, int, float, bool)):
        return value
    return str(value)


def _dedupe_headers(values: Iterable[Any]) -> List[str]:
    headers: List[str] = []
    counts: Dict[str, int] = {}
    for index, value in enumerate(values, 1):
        base = _cell_text(value) or f"column_{index}"
        count = counts.get(base, 0)
        counts[base] = count + 1
        headers.append(base if count == 0 else f"{base}_{count + 1}")
    return headers


def _is_number_text(value: Any) -> bool:
    text = _cell_text(value)
    if not text:
        return False
    try:
        float(text.replace(",", ""))
        return True
    except ValueError:
        return False


def _looks_like_header(row: List[Any], following_rows: List[List[Any]]) -> bool:
    values = [_cell_text(value) for value in row]
    nonempty = [value for value in values if value]
    blank_leading_identifier = len(values) >= 2 and not values[0] and len(nonempty) >= 1
    if len(nonempty) < 2 and not blank_leading_identifier:
        return False
    text_ratio = sum(not _is_number_text(value) for value in nonempty) / len(nonempty)
    unique_ratio = len({value.lower() for value in nonempty}) / len(nonempty)
    if text_ratio < 0.5 or unique_ratio < 0.7:
        return False
    next_nonempty = [
        sum(bool(_cell_text(value)) for value in candidate)
        for candidate in following_rows[:3]
    ]
    width_compatible = not next_nonempty or max(next_nonempty) >= max(2, len(nonempty) - 1)
    normalized = {_normalized_column_name(value) for value in nonempty}
    common_headers = {
        "id", "name", "gene", "gene_id", "gene_name", "symbol", "feature", "feature_id",
        "sample", "sample_id", "group", "condition", "status", "value", "score",
        "pvalue", "p_value", "padj", "fdr", "log2fc", "logfc", "pathway", "disease",
    }
    known_header = bool(normalized.intersection(common_headers))
    following_values = [
        _cell_text(value)
        for candidate in following_rows[:3]
        for value in candidate
        if _cell_text(value)
    ]
    following_text_ratio = (
        sum(not _is_number_text(value) for value in following_values) / len(following_values)
        if following_values else 1.0
    )
    type_shift = text_ratio - following_text_ratio >= 0.3
    return width_compatible and (blank_leading_identifier or known_header or type_shift)


def _trim_grid(rows: List[List[Any]]) -> List[List[Any]]:
    rows = [list(row) for row in rows]
    while rows and not any(_cell_text(value) for value in rows[0]):
        rows.pop(0)
    while rows and not any(_cell_text(value) for value in rows[-1]):
        rows.pop()
    if not rows:
        return []
    width = max(len(row) for row in rows)
    rows = [row + [None] * (width - len(row)) for row in rows]
    used = [
        index
        for index in range(width)
        if any(_cell_text(row[index]) for row in rows)
    ]
    if not used:
        return []
    left, right = min(used), max(used)
    return [row[left:right + 1] for row in rows]


def _split_vertical_tables(rows: List[List[Any]]) -> List[List[List[Any]]]:
    """Split only when the next non-empty run starts with a credible header.

    A single blank row inside an ordinary matrix is therefore retained as part
    of the same logical table instead of accidentally creating a new table.
    """

    runs: List[List[List[Any]]] = []
    current: List[List[Any]] = []
    for row in rows:
        if any(_cell_text(value) for value in row):
            current.append(row)
        elif current:
            runs.append(current)
            current = []
    if current:
        runs.append(current)
    if len(runs) <= 1:
        return runs

    tables: List[List[List[Any]]] = [runs[0]]
    for run in runs[1:]:
        starts_table = len(run) >= 2 and _looks_like_header(run[0], run[1:])
        previous_is_table = len(tables[-1]) >= 2
        if starts_table and previous_is_table:
            tables.append(run)
        else:
            tables[-1].extend(run)
    return tables


def _split_horizontal_tables(rows: List[List[Any]]) -> List[Tuple[List[List[Any]], Tuple[int, int]]]:
    if not rows:
        return []
    width = max(len(row) for row in rows)
    padded = [row + [None] * (width - len(row)) for row in rows]
    blank = [not any(_cell_text(row[index]) for row in padded) for index in range(width)]
    ranges: List[Tuple[int, int]] = []
    start: Optional[int] = None
    for index, is_blank in enumerate(blank + [True]):
        if not is_blank and start is None:
            start = index
        elif is_blank and start is not None:
            ranges.append((start, index))
            start = None
    viable = [(left, right) for left, right in ranges if right - left >= 2]
    if len(viable) <= 1:
        return [(_trim_grid(padded), (0, width))]
    return [(_trim_grid([row[left:right] for row in padded]), (left, right)) for left, right in viable]


def _header_index(rows: List[List[Any]]) -> int:
    best_index = 0
    best_score = float("-inf")
    for index, row in enumerate(rows[:10]):
        values = [_cell_text(value) for value in row]
        nonempty = [value for value in values if value]
        if not nonempty:
            continue
        text_ratio = sum(not _is_number_text(value) for value in nonempty) / len(nonempty)
        unique_ratio = len({value.lower() for value in nonempty}) / len(nonempty)
        density_ratio = len(nonempty) / max(len(values), 1)
        following = rows[index + 1:index + 4]
        compatible = 0.0
        if following:
            next_width = max(sum(bool(_cell_text(value)) for value in item) for item in following)
            compatible = 0.5 if next_width >= len(nonempty) - 1 else 0.0
        single_value_penalty = 0.5 if len(nonempty) == 1 else 0.0
        blank_first_bonus = 0.4 if len(values) >= 2 and not values[0] else 0.0
        normalized = {_normalized_column_name(value) for value in nonempty}
        known_header_tokens = {
            "id", "index", "name", "gene", "geneid", "gene_id", "gene_name", "genesymbol",
            "sample", "sampleid", "sample_id", "group", "condition", "response", "tissue",
            "status", "value", "score", "pvalue", "p_value", "padj", "fdr", "log2fc",
            "logfc", "pathway", "disease",
        }
        known_header_bonus = 1.2 if normalized.intersection(known_header_tokens) else 0.0
        score = (
            (2.0 * text_ratio)
            + unique_ratio
            + compatible
            + (1.5 * density_ratio)
            + blank_first_bonus
            + known_header_bonus
            - single_value_penalty
            - (0.04 * index)
        )
        if score > best_score:
            best_index, best_score = index, score
    return best_index


def _convert_columns(frame: pd.DataFrame) -> pd.DataFrame:
    result = frame.copy()
    for column in result.columns:
        series = result[column]
        nonempty_mask = series.map(lambda value: bool(_cell_text(value)))
        if not nonempty_mask.any():
            result[column] = pd.NA
            continue
        numeric = pd.to_numeric(series.where(nonempty_mask), errors="coerce")
        convertible = float(numeric.notna().sum()) / float(nonempty_mask.sum())
        if convertible >= 0.9:
            result[column] = numeric
        else:
            result[column] = series.map(lambda value: _cell_text(value) or pd.NA)
    return result.convert_dtypes()


def _frame_from_grid(rows: List[List[Any]], *, headerless: bool = False) -> Tuple[pd.DataFrame, List[str], int]:
    rows = _trim_grid(rows)
    if not rows:
        return pd.DataFrame(), [], 0
    width = max(len(row) for row in rows)
    rows = [row + [None] * (width - len(row)) for row in rows]
    header_index = 0 if headerless else _header_index(rows)
    leading_notes = [
        " | ".join(_cell_text(value) for value in row if _cell_text(value))
        for row in rows[:header_index]
    ]
    if headerless:
        headers = [f"column_{index}" for index in range(1, width + 1)]
        data_rows = rows
    else:
        headers = _dedupe_headers(rows[header_index])
        data_rows = rows[header_index + 1:]
    data_rows = [row for row in data_rows if any(_cell_text(value) for value in row)]
    frame = pd.DataFrame(data_rows, columns=headers)
    return _convert_columns(frame), leading_notes, header_index


def _decode_bytes(raw: bytes) -> Tuple[str, str]:
    for encoding in ("utf-8-sig", "utf-8", "gb18030", "utf-16", "cp1252"):
        try:
            return raw.decode(encoding), encoding
        except UnicodeDecodeError:
            continue
    return raw.decode("utf-8", errors="replace"), "utf-8-replace"


def _delimited_rows(path: Path) -> Tuple[List[List[Any]], str, str]:
    raw = path.read_bytes()
    text, encoding = _decode_bytes(raw)
    extension = path.suffix.lower()
    if extension == ".gmt":
        delimiter = "\t"
    elif extension == ".tsv":
        delimiter = "\t"
    else:
        sample = text[:65536]
        try:
            delimiter = csv.Sniffer().sniff(sample, delimiters=",\t;|").delimiter
        except csv.Error:
            first_line = next((line for line in text.splitlines() if line.strip()), "")
            delimiter = "\t" if "\t" in first_line else ","
    if delimiter == "," and extension == ".txt":
        first_line = next((line for line in text.splitlines() if line.strip()), "")
        if "," not in first_line and re.search(r"\s{2,}", first_line):
            rows = [re.split(r"\s+", line.strip()) if line.strip() else [] for line in text.splitlines()]
            return rows, "whitespace", encoding
    return [list(row) for row in csv.reader(io.StringIO(text), delimiter=delimiter)], delimiter, encoding


def _file_prefix(path: Path, size: int = 65536) -> bytes:
    with path.open("rb") as handle:
        return handle.read(size)


def _is_excel_container(path: Path) -> bool:
    prefix = _file_prefix(path, 8)
    return prefix.startswith(b"\xd0\xcf\x11\xe0\xa1\xb1\x1a\xe1") or prefix.startswith(b"PK\x03\x04")


def _sniff_delimited_text(path: Path) -> Tuple[str, str]:
    sample_text, encoding = _decode_bytes(_file_prefix(path))
    extension = path.suffix.lower()
    if extension in {".tsv", ".gmt"}:
        return "\t", encoding
    try:
        delimiter = csv.Sniffer().sniff(sample_text, delimiters=",\t;|").delimiter
    except csv.Error:
        first_line = next((line for line in sample_text.splitlines() if line.strip()), "")
        delimiter = "\t" if "\t" in first_line else ","
    if delimiter == "," and extension == ".txt":
        first_line = next((line for line in sample_text.splitlines() if line.strip()), "")
        if "," not in first_line and re.search(r"\s{2,}", first_line):
            delimiter = "whitespace"
    return delimiter, encoding


def _read_flat_delimited_table(
    path: Path,
    *,
    max_rows: Optional[int] = None,
    max_columns: Optional[int] = None,
) -> Dict[str, Any]:
    delimiter, encoding = _sniff_delimited_text(path)
    read_kwargs: Dict[str, Any] = {
        "encoding": encoding,
        "nrows": max_rows,
        "low_memory": False,
    }
    if delimiter == "whitespace":
        read_kwargs["sep"] = r"\s+"
        read_kwargs["engine"] = "python"
    else:
        read_kwargs["sep"] = delimiter
    if path.suffix.lower() == ".gmt":
        read_kwargs["header"] = None

    source_column_count: Optional[int] = None
    if max_columns is not None and path.suffix.lower() != ".gmt":
        header_kwargs = dict(read_kwargs)
        header_kwargs["nrows"] = 0
        header = pd.read_csv(path, **header_kwargs)
        source_column_count = int(len(header.columns))
        if source_column_count > max_columns:
            read_kwargs["usecols"] = list(header.columns[:max_columns])
    frame = pd.read_csv(path, **read_kwargs)
    if path.suffix.lower() == ".gmt":
        frame.columns = [f"column_{index}" for index in range(1, len(frame.columns) + 1)]
    return {
        "table_name": "table_1",
        "sheet_name": "",
        "sheet_index": None,
        "logical_table_index": 0,
        "global_table_index": 0,
        "region": "flat delimited table",
        "leading_notes": [],
        "header_row_index": 0,
        "delimiter": delimiter,
        "encoding": encoding,
        "source_column_count": source_column_count or int(len(frame.columns)),
        "rows_bounded": max_rows is not None and len(frame) >= max_rows,
        "columns_bounded": source_column_count is not None and source_column_count > len(frame.columns),
        "detected_from_content": path.suffix.lower() in {".xlsx", ".xls", ".xlsm", ".xlxs"},
        "dataframe": frame,
    }


def _excel_column_name(index: int) -> str:
    value = index + 1
    output = ""
    while value:
        value, remainder = divmod(value - 1, 26)
        output = chr(65 + remainder) + output
    return output


def _region_label(row_start: int, row_end: int, col_start: int, col_end: int) -> str:
    return f"{_excel_column_name(col_start)}{row_start + 1}:{_excel_column_name(max(col_start, col_end - 1))}{row_end}"


def read_tabular_tables(
    file_path: Any,
    *,
    max_rows: Optional[int] = None,
    max_columns: Optional[int] = None,
) -> List[Dict[str, Any]]:
    """Read every worksheet/logical table and return DataFrames plus metadata."""

    path = Path(os.path.normpath(str(file_path).strip().strip('"').strip("'")))
    if not path.exists() or not path.is_file():
        raise ValueError(f"Table file does not exist: {path}")
    extension = path.suffix.lower()
    if extension not in TABULAR_EXTENSIONS:
        raise ValueError(f"Unsupported table format: {extension or '(none)'}")

    results: List[Dict[str, Any]] = []
    excel_extension = extension in {".xlsx", ".xls", ".xlsm", ".xlxs"}
    if excel_extension and not _is_excel_container(path):
        return [_read_flat_delimited_table(path, max_rows=max_rows, max_columns=max_columns)]

    if excel_extension:
        excel_kwargs = {"engine": "openpyxl"} if extension == ".xlxs" else {}
        with pd.ExcelFile(path, **excel_kwargs) as workbook:
            for sheet_index, sheet_name in enumerate(workbook.sheet_names):
                raw = pd.read_excel(
                    workbook,
                    sheet_name=sheet_name,
                    header=None,
                    dtype=object,
                    nrows=max_rows,
                    usecols=range(max_columns) if max_columns is not None else None,
                )
                grid = raw.where(pd.notna(raw), None).values.tolist()
                vertical = _split_vertical_tables(grid) or [[]]
                logical_index = 0
                for row_block in vertical:
                    for region, (left, right) in _split_horizontal_tables(row_block):
                        if not region:
                            continue
                        frame, notes, header_index = _frame_from_grid(region)
                        logical_index += 1
                        table_name = f"{sheet_name}::table_{logical_index}"
                        results.append({
                            "table_name": table_name,
                            "sheet_name": str(sheet_name),
                            "sheet_index": sheet_index,
                            "logical_table_index": logical_index - 1,
                            "global_table_index": len(results),
                            "region": _region_label(0, len(row_block), left, right),
                            "leading_notes": notes,
                            "header_row_index": header_index,
                            "dataframe": frame,
                        })
                if logical_index == 0:
                    results.append({
                        "table_name": str(sheet_name),
                        "sheet_name": str(sheet_name),
                        "sheet_index": sheet_index,
                        "logical_table_index": 0,
                        "global_table_index": len(results),
                        "region": "",
                        "leading_notes": [],
                        "header_row_index": 0,
                        "dataframe": pd.DataFrame(),
                    })
        return results

    if path.stat().st_size >= LARGE_DELIMITED_FILE_BYTES or max_rows is not None or max_columns is not None:
        return [_read_flat_delimited_table(path, max_rows=max_rows, max_columns=max_columns)]

    rows, delimiter, encoding = _delimited_rows(path)
    blocks = _split_vertical_tables(rows) or [[]]
    logical_index = 0
    for row_block in blocks:
        for region, (left, right) in _split_horizontal_tables(row_block):
            if not region:
                continue
            frame, notes, header_index = _frame_from_grid(region, headerless=extension == ".gmt")
            logical_index += 1
            results.append({
                "table_name": f"table_{logical_index}",
                "sheet_name": "",
                "sheet_index": None,
                "logical_table_index": logical_index - 1,
                "global_table_index": len(results),
                "region": f"rows/columns region {left + 1}-{right}",
                "leading_notes": notes,
                "header_row_index": header_index,
                "delimiter": delimiter,
                "encoding": encoding,
                "dataframe": frame,
            })
    return results


ROLE_PATTERNS = {
    "gene_identifier": ("gene", "symbol", "entrez", "ensembl", "hgnc"),
    "protein_identifier": ("protein", "uniprot", "accession"),
    "metabolite_identifier": ("metabolite", "compound", "hmdb", "chebi"),
    "sample_identifier": ("sample", "subject", "patient", "participant"),
    "group_or_condition": ("group", "condition", "treatment", "status", "phenotype", "cohort", "class"),
    "p_value": ("pvalue", "p_value", "p.value", "pval", "p_val"),
    "adjusted_p_value": ("padj", "fdr", "qvalue", "q_value", "adj_p", "adjusted_p"),
    "effect_size": ("log2fc", "logfc", "fold_change", "foldchange", "effect", "estimate"),
    "pathway": ("pathway", "term", "geneset", "gene_set", "ontology", "go_id"),
    "disease": ("disease", "disorder", "phenotype"),
}


def _normalized_column_name(name: Any) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(name).strip().lower()).strip("_")


def _column_roles(name: Any, series: pd.Series) -> List[str]:
    normalized = _normalized_column_name(name)
    roles = [
        role
        for role, patterns in ROLE_PATTERNS.items()
        if any(pattern == normalized or pattern in normalized for pattern in patterns)
    ]
    non_null_sample = series.dropna().head(1000)
    if pd.api.types.is_numeric_dtype(series.dtype):
        roles.append("numeric_measurement")
    elif non_null_sample.nunique() == len(non_null_sample) and len(non_null_sample) > 1:
        roles.append("possible_identifier")
    text_values = [str(value).strip() for value in non_null_sample.head(100) if str(value).strip()]
    if text_values:
        gene_like = sum(
            bool(
                re.fullmatch(r"ENS[A-Z]*G\d+(?:\.\d+)?", value, flags=re.IGNORECASE)
                or re.fullmatch(r"\d+_[A-Za-z0-9_]*at", value, flags=re.IGNORECASE)
                or re.fullmatch(r"[A-Z][A-Z0-9-]{1,11}", value)
            )
            for value in text_values
        ) / len(text_values)
        non_gene_roles = {"sample_identifier", "group_or_condition", "pathway", "disease"}
        if gene_like >= 0.7 and not non_gene_roles.intersection(roles):
            roles.append("gene_identifier")
    return list(dict.fromkeys(roles))


def _table_type(role_columns: Dict[str, List[str]], frame: pd.DataFrame) -> List[str]:
    roles = set(role_columns)
    types: List[str] = []
    if "effect_size" in roles and ("p_value" in roles or "adjusted_p_value" in roles):
        types.append("differential_result")
    if "pathway" in roles and ("p_value" in roles or "adjusted_p_value" in roles):
        types.append("enrichment_result")
    if "pathway" in roles and "gene_identifier" in roles:
        types.append("pathway_mapping")
    if "sample_identifier" in roles and "group_or_condition" in roles:
        types.append("sample_metadata")
    numeric_count = sum(pd.api.types.is_numeric_dtype(dtype) for dtype in frame.dtypes)
    if "gene_identifier" in roles and numeric_count >= 1:
        types.append("expression_or_omics_matrix")
    if "gene_identifier" in roles and numeric_count < 1:
        types.append("gene_list_or_annotation")
    if "possible_identifier" in roles and numeric_count >= 1 and not types:
        types.append("identifier_measurement_matrix")
    if not types and numeric_count >= 2:
        types.append("generic_numeric_table")
    if not types:
        types.append("general_table")
    return types


def _role_reason(role: str) -> str:
    reasons = {
        "gene_identifier": "can identify genes and support expression, annotation, or enrichment workflows",
        "protein_identifier": "can identify proteins for proteomics or cross-omics mapping",
        "metabolite_identifier": "can identify metabolites for metabolomics mapping",
        "sample_identifier": "can join measurements to sample-level metadata",
        "group_or_condition": "can define comparison groups or experimental conditions",
        "p_value": "can represent statistical significance",
        "adjusted_p_value": "can control multiple-testing significance",
        "effect_size": "can represent direction and magnitude of change",
        "pathway": "can identify pathways or gene sets",
        "disease": "can support disease association interpretation",
        "numeric_measurement": "may contain expression, abundance, score, or other quantitative measurements",
        "possible_identifier": "may be a row-level identifier or join key",
    }
    return reasons.get(role, "may be useful for downstream analysis")


def _request_role_weights(user_request: str) -> Dict[str, int]:
    lower = str(user_request or "").lower()
    weights: Dict[str, int] = {}
    groups = {
        "gene_identifier": ("gene", "expression", "基因", "表达"),
        "group_or_condition": ("group", "condition", "contrast", "分组", "对照", "处理"),
        "p_value": ("p-value", "p value", "pvalue", "显著", "差异"),
        "adjusted_p_value": ("fdr", "padj", "adjusted", "校正"),
        "effect_size": ("fold", "log2fc", "effect", "差异", "变化"),
        "pathway": ("pathway", "enrichment", "gsea", "通路", "富集"),
        "disease": ("disease", "疾病"),
        "sample_identifier": ("sample", "patient", "样本", "患者"),
    }
    for role, terms in groups.items():
        if any(term in lower for term in terms):
            weights[role] = 4
    return weights


def profile_tabular_tables(
    file_path: Any,
    tables: List[Dict[str, Any]],
    *,
    user_request: str = "",
    max_preview_rows: int = DEFAULT_PREVIEW_ROWS,
    max_profile_columns: int = DEFAULT_PROFILE_COLUMNS,
) -> Dict[str, Any]:
    path = Path(file_path)
    max_preview_rows = max(1, min(int(max_preview_rows or DEFAULT_PREVIEW_ROWS), 100))
    max_profile_columns = max(1, min(int(max_profile_columns or DEFAULT_PROFILE_COLUMNS), 2000))
    request_weights = _request_role_weights(user_request)
    profiles: List[Dict[str, Any]] = []

    for item in tables:
        frame: pd.DataFrame = item["dataframe"]
        role_columns: Dict[str, List[str]] = {}
        column_profiles: List[Dict[str, Any]] = []
        useful_columns: List[Dict[str, Any]] = []
        for index, column in enumerate(frame.columns):
            series = frame[column]
            roles = _column_roles(column, series)
            for role in roles:
                role_columns.setdefault(role, []).append(str(column))
            non_null = int(series.notna().sum())
            should_profile_column = index < max_profile_columns
            unique_count = int(series.dropna().nunique()) if should_profile_column else None
            if index < max_profile_columns:
                values = [_json_value(value) for value in series.dropna().head(3).tolist()]
                column_info: Dict[str, Any] = {
                    "name": str(column),
                    "dtype": str(series.dtype),
                    "non_null_count": non_null,
                    "missing_count": int(len(series) - non_null),
                    "missing_fraction": round((len(series) - non_null) / max(len(series), 1), 6),
                    "unique_count": unique_count,
                    "roles": roles,
                    "example_values": values,
                }
                if pd.api.types.is_numeric_dtype(series.dtype) and non_null:
                    numeric = pd.to_numeric(series, errors="coerce").dropna()
                    if not numeric.empty:
                        column_info["numeric_summary"] = {
                            "min": _json_value(numeric.min()),
                            "max": _json_value(numeric.max()),
                            "mean": _json_value(numeric.mean()),
                            "median": _json_value(numeric.median()),
                        }
                column_profiles.append(column_info)
            meaningful_roles = [role for role in roles if role != "numeric_measurement"]
            if meaningful_roles:
                matched_roles = [role for role in meaningful_roles if role in request_weights]
                useful_columns.append({
                    "column": str(column),
                    "roles": meaningful_roles,
                    "why_useful": [_role_reason(role) for role in meaningful_roles],
                    "matches_user_request": bool(matched_roles),
                    "request_matched_roles": matched_roles,
                })

        inferred_types = _table_type(role_columns, frame)
        matched_request_roles = sorted(role for role in role_columns if role in request_weights)
        relevance_score = sum(request_weights.get(role, 0) for role in role_columns)
        relevance_score += 2 * len(useful_columns)
        if not frame.empty:
            relevance_score += 1
        preview = [
            {str(key): _json_value(value) for key, value in row.items()}
            for row in frame.head(max_preview_rows).to_dict(orient="records")
        ]
        tail = [
            {str(key): _json_value(value) for key, value in row.items()}
            for row in frame.tail(min(3, max_preview_rows)).to_dict(orient="records")
        ]
        duplicate_rows = int(frame.duplicated().sum()) if len(frame.columns) else 0
        profiles.append({
            "table_name": item.get("table_name", ""),
            "sheet_name": item.get("sheet_name", ""),
            "sheet_index": item.get("sheet_index"),
            "logical_table_index": item.get("logical_table_index", 0),
            "global_table_index": item.get("global_table_index", len(profiles)),
            "region": item.get("region", ""),
            "leading_notes": item.get("leading_notes") or [],
            "shape": [int(frame.shape[0]), int(frame.shape[1])],
            "columns": [str(column) for column in frame.columns],
            "dtypes": {str(column): str(dtype) for column, dtype in frame.dtypes.items()},
            "column_profiles": column_profiles,
            "column_profiles_truncated": len(frame.columns) > max_profile_columns,
            "role_columns": role_columns,
            "useful_columns": useful_columns,
            "inferred_table_types": inferred_types,
            "matched_request_roles": matched_request_roles,
            "request_relevance": (
                "Directly matches requested concepts: " + ", ".join(matched_request_roles)
                if matched_request_roles
                else "No explicit request term matched; usefulness is based on detected data roles."
            ),
            "relevance_score": relevance_score,
            "preview_rows": preview,
            "tail_rows": tail,
            "quality_summary": {
                "duplicate_row_count": duplicate_rows,
                "missing_cell_count": int(frame.isna().sum().sum()) if not frame.empty else 0,
                "empty": bool(frame.empty),
            },
        })

    nonempty = [profile for profile in profiles if not profile["quality_summary"]["empty"]]
    ranked = sorted(nonempty or profiles, key=lambda profile: (-profile["relevance_score"], profile["global_table_index"]))
    recommended = ranked[0] if ranked else None
    worksheets = list(dict.fromkeys(profile["sheet_name"] for profile in profiles if profile["sheet_name"]))
    format_name = "excel_workbook" if path.suffix.lower() in {".xlsx", ".xls", ".xlsm", ".xlxs"} else "delimited_text"
    return {
        "file_path": str(path),
        "file_name": path.name,
        "extension": path.suffix.lower(),
        "size_bytes": path.stat().st_size if path.exists() else None,
        "format": format_name,
        "worksheet_count": len(worksheets),
        "worksheet_names": worksheets,
        "table_count": len(profiles),
        "tables": profiles,
        "recommended_table": {
            "table_name": recommended["table_name"],
            "sheet_name": recommended["sheet_name"],
            "global_table_index": recommended["global_table_index"],
            "inferred_table_types": recommended["inferred_table_types"],
            "matched_request_roles": recommended["matched_request_roles"],
            "reason": (
                "highest direct match to requested concepts and detected analysis-ready fields"
                if recommended["matched_request_roles"]
                else "highest detected analysis-readiness among the available tables"
            ),
        } if recommended else {},
        "useful_information": [
            {
                "table_name": profile["table_name"],
                "sheet_name": profile["sheet_name"],
                "inferred_table_types": profile["inferred_table_types"],
                "key_columns": [item["column"] for item in profile["useful_columns"]],
                "matched_request_roles": profile["matched_request_roles"],
                "request_relevance": profile["request_relevance"],
                "leading_notes": profile["leading_notes"],
            }
            for profile in profiles
        ],
        "read_all_tables": True,
        "read_only": True,
    }


@cache_controlled
def inspect_tabular_file(
    file_path: Any,
    *,
    user_request: str = "",
    max_preview_rows: int = DEFAULT_PREVIEW_ROWS,
    max_profile_columns: int = DEFAULT_PROFILE_COLUMNS,
) -> Dict[str, Any]:
    path = Path(os.path.normpath(str(file_path).strip().strip('"').strip("'")))
    if not path.exists() or not path.is_file():
        raise ValueError(f"Table file does not exist: {path}")
    role_weights = tuple(sorted(_request_role_weights(user_request).items()))
    cache_key = (
        TABULAR_PROFILE_CACHE_SCHEMA,
        str(pd.__version__),
        path.suffix.lower(),
        *_bounded_file_fingerprint(path),
        role_weights,
        int(max_preview_rows or DEFAULT_PREVIEW_ROWS),
        int(max_profile_columns or DEFAULT_PROFILE_COLUMNS),
    )
    cached = _TABULAR_PROFILE_CACHE.get(cache_key) if cache_reads_allowed("table_profile") else None
    if cached is not None:
        _TABULAR_PROFILE_CACHE.move_to_end(cache_key)
        result = copy.deepcopy(cached)
        result["file_path"] = str(path)
        result["file_name"] = path.name
        result["profile_cache"] = "hit"
        return result
    disk_cache = _profile_cache_file(cache_key)
    if cache_reads_allowed("table_profile_disk") and disk_cache.exists():
        try:
            result = json.loads(disk_cache.read_text(encoding="utf-8"))
            result["file_path"] = str(path)
            result["file_name"] = path.name
            result["profile_cache"] = "disk_hit"
            _TABULAR_PROFILE_CACHE[cache_key] = copy.deepcopy(result)
            _TABULAR_PROFILE_CACHE.move_to_end(cache_key)
            return result
        except (OSError, ValueError, TypeError):
            pass

    is_large = path.exists() and path.stat().st_size >= LARGE_DELIMITED_FILE_BYTES
    tables = read_tabular_tables(
        file_path,
        max_rows=LARGE_PROFILE_ROWS if is_large else None,
        max_columns=max_profile_columns if is_large and path.suffix.lower() not in {".xlsx", ".xlsm", ".xlxs"} else None,
    )
    result = profile_tabular_tables(
        file_path,
        tables,
        user_request=user_request,
        max_preview_rows=max_preview_rows,
        max_profile_columns=max_profile_columns,
    )
    result["profile_cache"] = "miss"
    result["profile_cache_schema"] = TABULAR_PROFILE_CACHE_SCHEMA
    result["pandas_version"] = str(pd.__version__)
    if cache_writes_allowed("table_profile"):
        try:
            temporary = disk_cache.with_suffix(".json.tmp")
            temporary.write_text(json.dumps(result, ensure_ascii=False), encoding="utf-8")
            os.replace(temporary, disk_cache)
        except (OSError, TypeError, ValueError):
            pass
        _TABULAR_PROFILE_CACHE[cache_key] = copy.deepcopy(result)
        _TABULAR_PROFILE_CACHE.move_to_end(cache_key)
        while len(_TABULAR_PROFILE_CACHE) > PROFILE_CACHE_MAX_ENTRIES:
            _TABULAR_PROFILE_CACHE.popitem(last=False)
    return result


def select_tabular_table(
    file_path: Any,
    *,
    sheet_name: Any = None,
    table_name: Any = None,
    table_index: Any = None,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Select one table for downstream analysis while keeping inspection exhaustive."""

    tables = read_tabular_tables(file_path)
    candidates = tables
    if sheet_name not in (None, ""):
        target = str(sheet_name).strip().lower()
        candidates = [item for item in candidates if str(item.get("sheet_name", "")).lower() == target]
    if table_name not in (None, ""):
        target = str(table_name).strip().lower()
        candidates = [item for item in candidates if str(item.get("table_name", "")).lower() == target]
    if not candidates:
        raise ValueError(f"No matching worksheet/logical table was found in {file_path}.")
    if table_index not in (None, ""):
        index = int(table_index)
        if index < 0 or index >= len(candidates):
            raise ValueError(f"table_index {index} is outside the available range 0-{len(candidates) - 1}.")
        selected = candidates[index]
    else:
        selected = next((item for item in candidates if not item["dataframe"].empty), candidates[0])
    metadata = {key: value for key, value in selected.items() if key != "dataframe"}
    return selected["dataframe"].copy(), metadata
