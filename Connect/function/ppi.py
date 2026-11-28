"""Protein interaction retrieval used by the Four-Method hub workflow.

The module keeps remote STRING access separate from topology scoring so the
Degree/EPC/MCC/MNC implementation remains deterministic once an edge table has
been acquired.  Every query returns interaction edges, identifier/protein
annotations, unmapped identifiers, and a compact provenance record.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
import gzip
import hashlib
import json
import os
import re
import tempfile
import time
from typing import Any, Dict, Iterable, List, Mapping, Optional

import pandas as pd

try:
    from .species_support import species_profile
except ImportError:  # Support loading from the standalone ``function`` path.
    from species_support import species_profile


STRING_DEFAULT_API_BASE = "https://version-12-0.string-db.org/api"
STRING_BULK_DOWNLOAD_BASE = "https://stringdb-downloads.org/download"
STRING_CALLER_IDENTITY = "AMORA"
DEFAULT_MAX_NETWORK_NODES = 30000
DEFAULT_MAX_NETWORK_EDGES = 500000
STRING_MAPPING_COLUMNS = [
    "query_identifier",
    "query_index",
    "mapping_status",
    "string_id",
    "preferred_name",
    "ncbi_taxon_id",
    "taxon_name",
    "protein_annotation",
    "used_for_network",
]
STRING_EDGE_COLUMNS = [
    "source",
    "target",
    "weight",
    "combined_score",
    "combined_score_1000",
    "string_id_source",
    "string_id_target",
    "ncbi_taxon_id",
    "nscore",
    "fscore",
    "pscore",
    "ascore",
    "escore",
    "dscore",
    "tscore",
    "relation",
    "evidence_type",
    "source_type",
    "target_type",
    "source_database",
    "source_is_query_protein",
    "target_is_query_protein",
]


class PPIQueryError(RuntimeError):
    """Stable, actionable error raised by a PPI provider."""

    def __init__(self, code: str, message: str, details: Optional[Mapping[str, Any]] = None):
        super().__init__(message)
        self.code = str(code)
        self.details = dict(details or {})

    def as_dict(self) -> Dict[str, Any]:
        return {
            "code": self.code,
            "message": str(self),
            "details": dict(self.details),
        }


@dataclass
class PPIQueryResult:
    edges: pd.DataFrame
    proteins: pd.DataFrame
    unmapped: pd.DataFrame
    metadata: Dict[str, Any]


def normalize_protein_identifiers(values: Iterable[Any]) -> List[str]:
    """Return stable, de-duplicated identifiers while preserving input order."""

    if isinstance(values, str):
        values = re.split(r"[;,|\r\n]+", values)
    output: List[str] = []
    seen = set()
    for value in values or []:
        text = str(value or "").strip()
        if not text or text.casefold() in {"nan", "none", "null", "na"}:
            continue
        key = text.casefold()
        if key in seen:
            continue
        seen.add(key)
        output.append(text)
    return output


def _normalize_guard_limit(value: Any, *, field: str, default: int) -> int:
    """Return a non-negative guard limit; zero disables that guard."""

    candidate = default if value is None else value
    try:
        limit = int(candidate)
    except (TypeError, ValueError) as exc:
        raise PPIQueryError(
            "INVALID_NETWORK_GUARD",
            f"{field} must be a non-negative integer; use 0 to disable the guard.",
            {"field": field, "value": value},
        ) from exc
    if limit < 0:
        raise PPIQueryError(
            "INVALID_NETWORK_GUARD",
            f"{field} must be a non-negative integer; use 0 to disable the guard.",
            {"field": field, "value": value},
        )
    return limit


def validate_ppi_network_size(
    node_count: int,
    edge_count: int,
    *,
    max_network_nodes: Any = DEFAULT_MAX_NETWORK_NODES,
    max_network_edges: Any = DEFAULT_MAX_NETWORK_EDGES,
    stage: str = "PPI network",
) -> Dict[str, int]:
    """Validate topology-size guards and return the normalized limits.

    Identifier count is intentionally not used as a proxy for workload. The
    connected node and retained edge counts are the quantities that govern
    topology-scoring memory and runtime. A zero limit explicitly disables the
    corresponding guard.
    """

    node_limit = _normalize_guard_limit(
        max_network_nodes,
        field="ppi_max_network_nodes",
        default=DEFAULT_MAX_NETWORK_NODES,
    )
    edge_limit = _normalize_guard_limit(
        max_network_edges,
        field="ppi_max_network_edges",
        default=DEFAULT_MAX_NETWORK_EDGES,
    )
    observed_nodes = max(0, int(node_count or 0))
    observed_edges = max(0, int(edge_count or 0))
    if node_limit and observed_nodes > node_limit:
        raise PPIQueryError(
            "NETWORK_NODE_LIMIT_EXCEEDED",
            "The connected PPI network exceeds the configured node safety limit. "
            "Raise ppi_max_network_nodes, use 0 to disable it explicitly, or tighten the STRING score threshold.",
            {
                "stage": str(stage),
                "observed_node_count": observed_nodes,
                "max_network_nodes": node_limit,
            },
        )
    if edge_limit and observed_edges > edge_limit:
        raise PPIQueryError(
            "NETWORK_EDGE_LIMIT_EXCEEDED",
            "The connected PPI network exceeds the configured edge safety limit. "
            "Raise ppi_max_network_edges, use 0 to disable it explicitly, or tighten the STRING score threshold.",
            {
                "stage": str(stage),
                "observed_edge_count": observed_edges,
                "max_network_edges": edge_limit,
            },
        )
    return {
        "max_network_nodes": node_limit,
        "max_network_edges": edge_limit,
    }


def _validated_string_parameters(
    species: Any,
    required_score: Any,
    network_type: Any,
    add_nodes: Any,
) -> Dict[str, Any]:
    try:
        profile = species_profile(species or "Human")
    except ValueError as exc:
        raise PPIQueryError(
            "UNSUPPORTED_SPECIES",
            str(exc),
            {"species": species},
        ) from exc
    try:
        score = int(required_score)
    except (TypeError, ValueError):
        raise PPIQueryError(
            "INVALID_REQUIRED_SCORE",
            "STRING required_score must be an integer from 0 to 1000.",
            {"required_score": required_score},
        )
    if score < 0 or score > 1000:
        raise PPIQueryError(
            "INVALID_REQUIRED_SCORE",
            "STRING required_score must be between 0 and 1000.",
            {"required_score": score},
        )
    resolved_network_type = str(network_type or "physical").strip().lower()
    if resolved_network_type not in {"physical", "functional"}:
        raise PPIQueryError(
            "INVALID_NETWORK_TYPE",
            "STRING network_type must be 'physical' or 'functional'.",
            {"network_type": network_type},
        )
    try:
        resolved_add_nodes = int(add_nodes or 0)
    except (TypeError, ValueError):
        raise PPIQueryError(
            "INVALID_ADD_NODES",
            "STRING add_nodes must be a non-negative integer.",
            {"add_nodes": add_nodes},
        )
    if resolved_add_nodes < 0 or resolved_add_nodes > 500:
        raise PPIQueryError(
            "INVALID_ADD_NODES",
            "STRING add_nodes must be between 0 and 500.",
            {"add_nodes": resolved_add_nodes},
        )
    return {
        "profile": profile,
        "required_score": score,
        "network_type": resolved_network_type,
        "add_nodes": resolved_add_nodes,
    }


def _string_post_json(
    client: Any,
    url: str,
    data: Mapping[str, Any],
    *,
    timeout: float,
    max_retries: int,
    sleep_fn: Any,
) -> List[Mapping[str, Any]]:
    last_error: Optional[Exception] = None
    attempts = max(1, int(max_retries or 0) + 1)
    for attempt in range(attempts):
        try:
            response = client.post(url, data=dict(data), timeout=float(timeout))
            status = int(getattr(response, "status_code", 200))
            if status < 400:
                payload = response.json()
                if not isinstance(payload, list):
                    raise PPIQueryError(
                        "INVALID_RESPONSE",
                        "STRING returned an unexpected JSON payload.",
                        {"url": url, "payload_type": type(payload).__name__},
                    )
                return payload
            response_text = str(getattr(response, "text", ""))[:500]
            if status == 404:
                raise PPIQueryError(
                    "IDENTIFIERS_NOT_FOUND",
                    "STRING could not resolve any submitted identifiers for the selected species.",
                    {"url": url, "status_code": status, "response": response_text},
                )
            if status == 429 or status >= 500:
                last_error = RuntimeError(f"HTTP {status}: {response_text}")
            else:
                raise PPIQueryError(
                    "HTTP_ERROR",
                    f"STRING request failed with HTTP {status}.",
                    {"url": url, "status_code": status, "response": response_text},
                )
        except PPIQueryError:
            raise
        except Exception as exc:
            last_error = exc
        if attempt + 1 < attempts:
            sleep_fn(min(4.0, float(2 ** attempt)))
    raise PPIQueryError(
        "NETWORK_REQUEST_FAILED",
        "STRING request failed after retrying. Check network access and try again.",
        {"url": url, "attempts": attempts, "error": str(last_error or "unknown error")},
    )


def _mapping_table(identifiers: List[str], rows: Iterable[Mapping[str, Any]]) -> pd.DataFrame:
    returned: Dict[str, Mapping[str, Any]] = {}
    for row in rows or []:
        query_item = str(row.get("queryItem") or "").strip()
        if query_item and query_item.casefold() not in returned:
            returned[query_item.casefold()] = row

    records = []
    for index, identifier in enumerate(identifiers):
        row = returned.get(identifier.casefold())
        if row is None:
            records.append({
                "query_identifier": identifier,
                "query_index": index,
                "mapping_status": "unmapped",
                "string_id": "",
                "preferred_name": "",
                "ncbi_taxon_id": "",
                "taxon_name": "",
                "protein_annotation": "",
                "used_for_network": False,
            })
            continue
        string_id = str(row.get("stringId") or "").strip()
        records.append({
            "query_identifier": identifier,
            "query_index": index,
            "mapping_status": "mapped" if string_id else "unmapped",
            "string_id": string_id,
            "preferred_name": str(row.get("preferredName") or "").strip(),
            "ncbi_taxon_id": str(row.get("ncbiTaxonId") or "").strip(),
            "taxon_name": str(row.get("taxonName") or "").strip(),
            "protein_annotation": str(row.get("annotation") or "").strip(),
            "used_for_network": bool(string_id),
        })
    return pd.DataFrame(records, columns=STRING_MAPPING_COLUMNS)


def _number(row: Mapping[str, Any], key: str, default: float = 0.0) -> float:
    try:
        return float(row.get(key, default))
    except (TypeError, ValueError):
        return float(default)


def _edge_table(
    rows: Iterable[Mapping[str, Any]],
    *,
    network_type: str,
    query_string_ids: Iterable[str],
) -> pd.DataFrame:
    query_ids = {str(value).strip() for value in query_string_ids if str(value).strip()}
    relation = (
        "protein_protein_interaction"
        if network_type == "physical"
        else "functional_protein_association"
    )
    source_database = "STRING"
    edges: Dict[Any, Dict[str, Any]] = {}
    for row in rows or []:
        string_a = str(row.get("stringId_A") or "").strip()
        string_b = str(row.get("stringId_B") or "").strip()
        name_a = str(row.get("preferredName_A") or string_a).strip()
        name_b = str(row.get("preferredName_B") or string_b).strip()
        if not name_a or not name_b or name_a == name_b:
            continue
        identity_a = string_a or name_a.casefold()
        identity_b = string_b or name_b.casefold()
        pair_key = tuple(sorted((identity_a, identity_b)))
        score = _number(row, "score", 0.0)
        record = {
            "source": name_a,
            "target": name_b,
            "weight": score,
            "combined_score": score,
            "combined_score_1000": int(round(max(0.0, min(1.0, score)) * 1000.0)),
            "string_id_source": string_a,
            "string_id_target": string_b,
            "ncbi_taxon_id": str(row.get("ncbiTaxonId") or "").strip(),
            "nscore": _number(row, "nscore"),
            "fscore": _number(row, "fscore"),
            "pscore": _number(row, "pscore"),
            "ascore": _number(row, "ascore"),
            "escore": _number(row, "escore"),
            "dscore": _number(row, "dscore"),
            "tscore": _number(row, "tscore"),
            "relation": relation,
            "evidence_type": f"STRING_{network_type}",
            "source_type": "protein",
            "target_type": "protein",
            "source_database": source_database,
            "source_is_query_protein": string_a in query_ids,
            "target_is_query_protein": string_b in query_ids,
        }
        previous = edges.get(pair_key)
        if previous is None or float(previous.get("combined_score", 0.0)) < score:
            edges[pair_key] = record
    frame = pd.DataFrame(list(edges.values()), columns=STRING_EDGE_COLUMNS)
    if not frame.empty:
        frame = frame.sort_values(
            ["combined_score", "source", "target"],
            ascending=[False, True, True],
            kind="mergesort",
        ).reset_index(drop=True)
    return frame


def _string_release_from_api_base(api_base: str) -> str:
    match = re.search(r"version[-_](\d+)[-_](\d+)", str(api_base or ""), flags=re.I)
    return f"{match.group(1)}.{match.group(2)}" if match else "unspecified"


def _normalize_large_list_mode(value: Any) -> str:
    mode = str(value or "auto").strip().lower().replace("-", "_").replace(" ", "_")
    aliases = {
        "auto": "auto",
        "automatic": "auto",
        "api": "api",
        "online": "api",
        "bulk": "bulk",
        "download": "bulk",
        "local_bulk": "bulk",
    }
    if mode not in aliases:
        raise PPIQueryError(
            "INVALID_LARGE_LIST_MODE",
            "large_list_mode must be 'auto', 'api', or 'bulk'.",
            {"large_list_mode": value},
        )
    return aliases[mode]


def _string_bulk_links_url(taxid: str, release: str, network_type: str) -> str:
    if release == "unspecified":
        raise PPIQueryError(
            "UNVERSIONED_BULK_SOURCE",
            "A version-specific STRING API base is required for reproducible bulk retrieval.",
        )
    release_token = f"v{release}"
    collection = "protein.physical.links" if network_type == "physical" else "protein.links"
    filename = f"{taxid}.{collection}.{release_token}.txt.gz"
    return f"{STRING_BULK_DOWNLOAD_BASE}/{collection}.{release_token}/{filename}"


def _string_bulk_protein_info_url(taxid: str, release: str) -> str:
    if release == "unspecified":
        raise PPIQueryError(
            "UNVERSIONED_BULK_SOURCE",
            "A version-specific STRING API base is required for reproducible bulk retrieval.",
        )
    release_token = f"v{release}"
    filename = f"{taxid}.protein.info.{release_token}.txt.gz"
    return f"{STRING_BULK_DOWNLOAD_BASE}/protein.info.{release_token}/{filename}"


def _download_bulk_file(
    client: Any,
    url: str,
    cache_dir: str,
    *,
    timeout: float,
    max_retries: int,
    sleep_fn: Any,
) -> Dict[str, Any]:
    cache_root = os.path.abspath(os.path.expanduser(str(cache_dir)))
    os.makedirs(cache_root, exist_ok=True)
    target_path = os.path.join(cache_root, os.path.basename(url))
    if os.path.isfile(target_path) and os.path.getsize(target_path) > 0:
        return {
            "path": target_path,
            "cache_hit": True,
            "downloaded": False,
            "size_bytes": int(os.path.getsize(target_path)),
        }

    partial_path = target_path + ".part"
    attempts = max(1, int(max_retries or 0) + 1)
    last_error: Optional[Exception] = None
    for attempt in range(attempts):
        try:
            response = client.get(url, stream=True, timeout=float(timeout))
            status = int(getattr(response, "status_code", 200))
            if status == 404:
                raise PPIQueryError(
                    "BULK_RESOURCE_NOT_FOUND",
                    "The versioned STRING bulk interaction file was not found.",
                    {"url": url, "status_code": status},
                )
            if status >= 400:
                raise RuntimeError(f"HTTP {status}: {str(getattr(response, 'text', ''))[:300]}")
            with open(partial_path, "wb") as handle:
                iterator = response.iter_content(chunk_size=1024 * 1024)
                for chunk in iterator:
                    if chunk:
                        handle.write(chunk)
            if not os.path.isfile(partial_path) or os.path.getsize(partial_path) == 0:
                raise RuntimeError("STRING bulk download returned an empty file.")
            os.replace(partial_path, target_path)
            return {
                "path": target_path,
                "cache_hit": False,
                "downloaded": True,
                "size_bytes": int(os.path.getsize(target_path)),
            }
        except PPIQueryError:
            raise
        except Exception as exc:
            last_error = exc
            if os.path.exists(partial_path):
                try:
                    os.remove(partial_path)
                except OSError:
                    pass
            if attempt + 1 < attempts:
                sleep_fn(min(4.0, float(2 ** attempt)))
    raise PPIQueryError(
        "BULK_DOWNLOAD_FAILED",
        "STRING bulk interaction download failed after retrying.",
        {"url": url, "attempts": attempts, "error": str(last_error or "unknown error")},
    )


def _bulk_edge_table(
    bulk_path: str,
    proteins: pd.DataFrame,
    *,
    required_score: int,
    network_type: str,
    provider_release: str,
    max_network_nodes: int,
    max_network_edges: int,
) -> pd.DataFrame:
    mapped = proteins.loc[proteins["mapping_status"].eq("mapped")].copy()
    id_to_name = dict(zip(mapped["string_id"].astype(str), mapped["preferred_name"].astype(str)))
    selected_ids = set(id_to_name)
    relation = (
        "protein_protein_interaction"
        if network_type == "physical"
        else "functional_protein_association"
    )
    source_database = f"STRING v{provider_release} bulk"
    records: Dict[Any, Dict[str, Any]] = {}
    retained_nodes = set()
    try:
        with gzip.open(bulk_path, "rt", encoding="utf-8") as handle:
            header = handle.readline().strip().split()
            positions = {name: index for index, name in enumerate(header)}
            required = {"protein1", "protein2", "combined_score"}
            if not required.issubset(positions):
                raise PPIQueryError(
                    "INVALID_BULK_FILE",
                    "STRING bulk interaction file is missing required columns.",
                    {"path": bulk_path, "columns": header},
                )
            for line in handle:
                fields = line.split()
                try:
                    string_a = fields[positions["protein1"]]
                    string_b = fields[positions["protein2"]]
                    score_1000 = int(float(fields[positions["combined_score"]]))
                except (IndexError, TypeError, ValueError):
                    continue
                if score_1000 < required_score or string_a not in selected_ids or string_b not in selected_ids:
                    continue
                name_a = id_to_name.get(string_a) or string_a
                name_b = id_to_name.get(string_b) or string_b
                if name_a == name_b:
                    continue
                pair_key = tuple(sorted((string_a, string_b)))
                if pair_key not in records:
                    prospective_nodes = len(retained_nodes)
                    prospective_nodes += int(string_a not in retained_nodes)
                    prospective_nodes += int(string_b not in retained_nodes)
                    prospective_edges = len(records) + 1
                    if (
                        (max_network_nodes and prospective_nodes > max_network_nodes)
                        or (max_network_edges and prospective_edges > max_network_edges)
                    ):
                        validate_ppi_network_size(
                            prospective_nodes,
                            prospective_edges,
                            max_network_nodes=max_network_nodes,
                            max_network_edges=max_network_edges,
                            stage="STRING bulk filtering",
                        )
                    retained_nodes.update((string_a, string_b))
                score = max(0.0, min(1.0, score_1000 / 1000.0))
                records[pair_key] = {
                    "source": name_a,
                    "target": name_b,
                    "weight": score,
                    "combined_score": score,
                    "combined_score_1000": score_1000,
                    "string_id_source": string_a,
                    "string_id_target": string_b,
                    "ncbi_taxon_id": string_a.split(".", 1)[0],
                    "nscore": 0.0,
                    "fscore": 0.0,
                    "pscore": 0.0,
                    "ascore": 0.0,
                    "escore": 0.0,
                    "dscore": 0.0,
                    "tscore": 0.0,
                    "relation": relation,
                    "evidence_type": f"STRING_{network_type}_bulk",
                    "source_type": "protein",
                    "target_type": "protein",
                    "source_database": source_database,
                    "source_is_query_protein": True,
                    "target_is_query_protein": True,
                }
    except PPIQueryError:
        raise
    except (OSError, EOFError) as exc:
        raise PPIQueryError(
            "INVALID_BULK_FILE",
            "STRING bulk interaction file could not be read.",
            {"path": bulk_path, "error": str(exc)},
        ) from exc
    frame = pd.DataFrame(list(records.values()), columns=STRING_EDGE_COLUMNS)
    if not frame.empty:
        frame = frame.sort_values(
            ["combined_score", "source", "target"],
            ascending=[False, True, True],
            kind="mergesort",
        ).reset_index(drop=True)
    return frame


def _bulk_mapping_table(
    identifiers: List[str],
    protein_info_path: str,
    *,
    taxid: str,
    taxon_name: str,
) -> pd.DataFrame:
    wanted = {value.casefold(): value for value in identifiers}
    by_query: Dict[str, Dict[str, str]] = {}
    try:
        with gzip.open(protein_info_path, "rt", encoding="utf-8") as handle:
            header = handle.readline().rstrip("\r\n").split("\t")
            normalized_header = [name.lstrip("#") for name in header]
            positions = {name: index for index, name in enumerate(normalized_header)}
            required = {"string_protein_id", "preferred_name"}
            if not required.issubset(positions):
                raise PPIQueryError(
                    "INVALID_BULK_PROTEIN_INFO",
                    "STRING bulk protein information file is missing required columns.",
                    {"path": protein_info_path, "columns": normalized_header},
                )
            for line in handle:
                fields = line.rstrip("\r\n").split("\t")
                try:
                    string_id = fields[positions["string_protein_id"]].strip()
                    preferred_name = fields[positions["preferred_name"]].strip()
                except IndexError:
                    continue
                candidate_keys = {preferred_name.casefold(), string_id.casefold()}
                matched_key = next((key for key in candidate_keys if key in wanted), None)
                if matched_key is None or matched_key in by_query:
                    continue
                annotation = ""
                if "annotation" in positions and positions["annotation"] < len(fields):
                    annotation = fields[positions["annotation"]].strip()
                by_query[matched_key] = {
                    "string_id": string_id,
                    "preferred_name": preferred_name,
                    "protein_annotation": annotation,
                }
    except PPIQueryError:
        raise
    except (OSError, EOFError) as exc:
        raise PPIQueryError(
            "INVALID_BULK_PROTEIN_INFO",
            "STRING bulk protein information file could not be read.",
            {"path": protein_info_path, "error": str(exc)},
        ) from exc

    records = []
    for index, identifier in enumerate(identifiers):
        match = by_query.get(identifier.casefold())
        records.append({
            "query_identifier": identifier,
            "query_index": index,
            "mapping_status": "mapped" if match else "unmapped",
            "string_id": match.get("string_id", "") if match else "",
            "preferred_name": match.get("preferred_name", "") if match else "",
            "ncbi_taxon_id": str(taxid) if match else "",
            "taxon_name": str(taxon_name) if match else "",
            "protein_annotation": match.get("protein_annotation", "") if match else "",
            "used_for_network": bool(match),
        })
    return pd.DataFrame(records, columns=STRING_MAPPING_COLUMNS)


def _returned_protein_lookup(edges: pd.DataFrame) -> Dict[str, Dict[str, str]]:
    lookup: Dict[str, Dict[str, str]] = {}
    if edges is None or edges.empty:
        return lookup
    for row in edges.to_dict(orient="records"):
        taxid = str(row.get("ncbi_taxon_id") or "").strip()
        for side in ("source", "target"):
            string_id = str(row.get(f"string_id_{side}") or "").strip()
            if string_id:
                lookup[string_id] = {
                    "preferred_name": str(row.get(side) or "").strip(),
                    "ncbi_taxon_id": taxid,
                }
    return lookup


def _added_interactor_table(
    added_string_ids: List[str],
    mapping_rows: Iterable[Mapping[str, Any]],
    edge_lookup: Mapping[str, Mapping[str, str]],
) -> pd.DataFrame:
    frame = _mapping_table(added_string_ids, mapping_rows)
    for index, row in frame.iterrows():
        submitted_id = str(row.get("query_identifier") or "").strip()
        fallback = dict(edge_lookup.get(submitted_id, {}))
        if not str(row.get("string_id") or "").strip():
            frame.at[index, "string_id"] = submitted_id
        if not str(row.get("preferred_name") or "").strip():
            frame.at[index, "preferred_name"] = fallback.get("preferred_name", "")
        if not str(row.get("ncbi_taxon_id") or "").strip():
            frame.at[index, "ncbi_taxon_id"] = fallback.get("ncbi_taxon_id", "")
        frame.at[index, "query_index"] = pd.NA
        frame.at[index, "mapping_status"] = "added_interactor"
        frame.at[index, "used_for_network"] = True
    return frame


def query_string_ppi_network(
    identifiers: Iterable[Any],
    *,
    species: Any = "Human",
    required_score: int = 400,
    network_type: str = "physical",
    add_nodes: int = 0,
    api_base: str = STRING_DEFAULT_API_BASE,
    caller_identity: str = STRING_CALLER_IDENTITY,
    timeout: float = 60.0,
    mapping_batch_size: int = 500,
    max_identifiers: Optional[int] = None,
    max_online_identifiers: int = 2000,
    max_network_nodes: int = DEFAULT_MAX_NETWORK_NODES,
    max_network_edges: int = DEFAULT_MAX_NETWORK_EDGES,
    large_list_mode: str = "auto",
    bulk_cache_dir: Optional[str] = None,
    rate_limit_seconds: float = 1.0,
    max_retries: int = 2,
    session: Any = None,
    sleep_fn: Any = time.sleep,
) -> PPIQueryResult:
    """Map protein identifiers and retrieve a scored STRING interaction table.

    STRING is queried with POST requests.  A version-specific API base is used
    by default so identical inputs do not silently move to another database
    release. Identifier mapping is batched. In ``auto`` mode, interaction
    retrieval switches from the online network endpoint to the versioned STRING
    bulk links file when the input exceeds ``max_online_identifiers``. This
    preserves cross-batch interactions without silently truncating the list.
    Input identifiers have no default hard cap; connected-node and retained-edge
    guards protect the actual topology workload instead. ``max_identifiers`` is
    retained as an optional backward-compatible override and zero disables it.
    """

    normalized = normalize_protein_identifiers(identifiers)
    if len(normalized) < 2:
        raise PPIQueryError(
            "INSUFFICIENT_IDENTIFIERS",
            "At least two unique gene or protein identifiers are required for a PPI network.",
            {"identifier_count": len(normalized)},
        )
    identifier_limit = _normalize_guard_limit(
        max_identifiers,
        field="ppi_max_identifiers",
        default=0,
    )
    if identifier_limit and len(normalized) > identifier_limit:
        raise PPIQueryError(
            "TOO_MANY_IDENTIFIERS",
            "The optional legacy STRING identifier limit was exceeded. Raise it or set ppi_max_identifiers=0 to disable it.",
            {"identifier_count": len(normalized), "max_identifiers": identifier_limit},
        )
    network_limits = validate_ppi_network_size(
        0,
        0,
        max_network_nodes=max_network_nodes,
        max_network_edges=max_network_edges,
        stage="PPI guard validation",
    )
    resolved_large_list_mode = _normalize_large_list_mode(large_list_mode)
    online_limit = max(2, int(max_online_identifiers or 2000))
    use_bulk = resolved_large_list_mode == "bulk" or (
        resolved_large_list_mode == "auto" and len(normalized) > online_limit
    )
    if resolved_large_list_mode == "api" and len(normalized) > online_limit:
        raise PPIQueryError(
            "ONLINE_IDENTIFIER_LIMIT_EXCEEDED",
            "The explicit STRING API mode is limited to avoid large-scale API use. Use large_list_mode='bulk'.",
            {"identifier_count": len(normalized), "max_online_identifiers": online_limit},
        )
    params = _validated_string_parameters(species, required_score, network_type, add_nodes)
    profile = params["profile"]
    base = str(api_base or STRING_DEFAULT_API_BASE).rstrip("/")
    if not base.lower().endswith("/api"):
        base += "/api"
    provider_release = _string_release_from_api_base(base)
    if use_bulk and params["add_nodes"]:
        raise PPIQueryError(
            "BULK_ADD_NODES_UNSUPPORTED",
            "STRING bulk mode ranks the submitted proteins only; set add_nodes=0.",
            {"add_nodes": params["add_nodes"]},
        )

    if session is None:
        import requests

        client = requests
    else:
        client = session

    mapping_url = f"{base}/json/get_string_ids"
    network_url = f"{base}/json/network"
    batch_size = max(1, int(mapping_batch_size or 500))
    request_count = 0
    bulk_mapping_info: Dict[str, Any] = {}
    bulk_cache_root = bulk_cache_dir
    if use_bulk and not bulk_cache_root:
        temp_root = tempfile.gettempdir()
        bulk_cache_root = os.path.join(temp_root, "AMORA", "string_bulk")
        legacy_cache = os.path.join(temp_root, "Gene2DiseaseTools", "string_bulk")
        if not os.path.isdir(bulk_cache_root) and os.path.isdir(legacy_cache):
            bulk_cache_root = legacy_cache
    if use_bulk:
        mapping_url = _string_bulk_protein_info_url(str(profile.taxid), provider_release)
        bulk_mapping_info = _download_bulk_file(
            client,
            mapping_url,
            bulk_cache_root,
            timeout=timeout,
            max_retries=max_retries,
            sleep_fn=sleep_fn,
        )
        if bulk_mapping_info.get("downloaded"):
            request_count += 1
        proteins = _bulk_mapping_table(
            normalized,
            bulk_mapping_info["path"],
            taxid=str(profile.taxid),
            taxon_name=profile.canonical_name,
        )
    else:
        mapping_rows: List[Mapping[str, Any]] = []
        for start in range(0, len(normalized), batch_size):
            batch = normalized[start:start + batch_size]
            payload = _string_post_json(
                client,
                mapping_url,
                {
                    "identifiers": "\r".join(batch),
                    "species": profile.taxid,
                    "echo_query": 1,
                    "caller_identity": caller_identity,
                },
                timeout=timeout,
                max_retries=max_retries,
                sleep_fn=sleep_fn,
            )
            mapping_rows.extend(payload)
            request_count += 1
            if start + batch_size < len(normalized) and float(rate_limit_seconds or 0) > 0:
                sleep_fn(float(rate_limit_seconds))
        proteins = _mapping_table(normalized, mapping_rows)
    mapped_ids = proteins.loc[
        proteins["mapping_status"].eq("mapped"), "string_id"
    ].dropna().astype(str).tolist()
    mapped_ids = list(dict.fromkeys(value for value in mapped_ids if value))
    unmapped = proteins.loc[proteins["mapping_status"].ne("mapped")].copy()
    if len(mapped_ids) < 2:
        raise PPIQueryError(
            "INSUFFICIENT_MAPPED_PROTEINS",
            "Fewer than two identifiers mapped to STRING proteins for the selected species.",
            {
                "input_count": len(normalized),
                "mapped_count": len(mapped_ids),
                "unmapped_identifiers": unmapped["query_identifier"].astype(str).tolist(),
            },
        )

    bulk_info: Dict[str, Any] = {}
    retrieval_mode = "bulk_links" if use_bulk else "api_network"
    if use_bulk:
        network_url = _string_bulk_links_url(
            str(profile.taxid), provider_release, params["network_type"]
        )
        bulk_info = _download_bulk_file(
            client,
            network_url,
            bulk_cache_root,
            timeout=timeout,
            max_retries=max_retries,
            sleep_fn=sleep_fn,
        )
        if bulk_info.get("downloaded"):
            request_count += 1
        edges = _bulk_edge_table(
            bulk_info["path"],
            proteins,
            required_score=params["required_score"],
            network_type=params["network_type"],
            provider_release=provider_release,
            max_network_nodes=network_limits["max_network_nodes"],
            max_network_edges=network_limits["max_network_edges"],
        )
    else:
        if float(rate_limit_seconds or 0) > 0:
            sleep_fn(float(rate_limit_seconds))
        network_rows = _string_post_json(
            client,
            network_url,
            {
                "identifiers": "\r".join(mapped_ids),
                "species": profile.taxid,
                "required_score": params["required_score"],
                "network_type": params["network_type"],
                "add_nodes": params["add_nodes"],
                "show_query_node_labels": 0,
                "caller_identity": caller_identity,
            },
            timeout=timeout,
            max_retries=max_retries,
            sleep_fn=sleep_fn,
        )
        request_count += 1
        edges = _edge_table(
            network_rows,
            network_type=params["network_type"],
            query_string_ids=mapped_ids,
        )
        if not edges.empty:
            edges["source_database"] = (
                f"STRING v{provider_release}" if provider_release != "unspecified" else "STRING"
            )
    returned_node_count = int(len(set(edges["source"]).union(edges["target"])))
    validate_ppi_network_size(
        returned_node_count,
        int(len(edges)),
        max_network_nodes=network_limits["max_network_nodes"],
        max_network_edges=network_limits["max_network_edges"],
        stage="retrieved STRING network",
    )
    if edges.empty:
        raise PPIQueryError(
            "NO_INTERACTIONS",
            "STRING returned no interactions at the selected confidence threshold. Lower required_score or review identifier mapping.",
            {
                "mapped_count": len(mapped_ids),
                "required_score": params["required_score"],
                "network_type": params["network_type"],
                "add_nodes": params["add_nodes"],
            },
        )

    edge_lookup = _returned_protein_lookup(edges)
    returned_string_ids = set(edge_lookup)
    proteins["used_for_network"] = proteins["string_id"].astype(str).isin(returned_string_ids)
    added_string_ids = sorted(set(edge_lookup).difference(mapped_ids))
    added_annotation_status = "not_applicable"
    if added_string_ids:
        if float(rate_limit_seconds or 0) > 0:
            sleep_fn(float(rate_limit_seconds))
        added_rows: List[Mapping[str, Any]] = []
        try:
            for start in range(0, len(added_string_ids), batch_size):
                batch = added_string_ids[start:start + batch_size]
                added_rows.extend(_string_post_json(
                    client,
                    mapping_url,
                    {
                        "identifiers": "\r".join(batch),
                        "species": profile.taxid,
                        "echo_query": 1,
                        "caller_identity": caller_identity,
                    },
                    timeout=timeout,
                    max_retries=max_retries,
                    sleep_fn=sleep_fn,
                ))
                request_count += 1
                if start + batch_size < len(added_string_ids) and float(rate_limit_seconds or 0) > 0:
                    sleep_fn(float(rate_limit_seconds))
            added_annotation_status = "retrieved"
        except PPIQueryError as exc:
            added_annotation_status = f"fallback_without_annotation:{exc.code}"
        proteins = pd.concat(
            [proteins, _added_interactor_table(added_string_ids, added_rows, edge_lookup)],
            ignore_index=True,
        )

    query_signature = json.dumps({
        "identifiers": normalized,
        "species": profile.taxid,
        "required_score": params["required_score"],
        "network_type": params["network_type"],
        "add_nodes": params["add_nodes"],
        "api_base": base,
        "retrieval_mode": retrieval_mode,
        "bulk_url": network_url if use_bulk else "",
        "max_identifiers": identifier_limit,
        "max_network_nodes": network_limits["max_network_nodes"],
        "max_network_edges": network_limits["max_network_edges"],
    }, ensure_ascii=False, sort_keys=True)
    metadata = {
        "provider": "STRING",
        "provider_release": provider_release,
        "api_base": base,
        "mapping_endpoint": mapping_url,
        "network_endpoint": network_url,
        "retrieval_mode": retrieval_mode,
        "large_list_mode": resolved_large_list_mode,
        "max_identifiers": identifier_limit,
        "identifier_limit_enabled": bool(identifier_limit),
        "max_online_identifiers": online_limit,
        "max_network_nodes": network_limits["max_network_nodes"],
        "max_network_edges": network_limits["max_network_edges"],
        "species": profile.canonical_name,
        "ncbi_taxon_id": profile.taxid,
        "required_score": params["required_score"],
        "network_type": params["network_type"],
        "add_nodes": params["add_nodes"],
        "input_identifier_count": len(normalized),
        "mapped_protein_count": len(mapped_ids),
        "unmapped_identifier_count": int(len(unmapped)),
        "returned_edge_count": int(len(edges)),
        "returned_protein_count": returned_node_count,
        "added_interactor_count": len(added_string_ids),
        "added_interactor_annotation_status": added_annotation_status,
        "score_components_available": not use_bulk,
        "bulk_cache_path": str(bulk_info.get("path") or ""),
        "bulk_cache_hit": bool(bulk_info.get("cache_hit", False)) if use_bulk else False,
        "bulk_file_size_bytes": int(bulk_info.get("size_bytes", 0) or 0),
        "bulk_mapping_path": str(bulk_mapping_info.get("path") or ""),
        "bulk_mapping_cache_hit": bool(bulk_mapping_info.get("cache_hit", False)) if use_bulk else False,
        "bulk_mapping_file_size_bytes": int(bulk_mapping_info.get("size_bytes", 0) or 0),
        "request_count": request_count,
        "query_sha256": hashlib.sha256(query_signature.encode("utf-8")).hexdigest(),
        "queried_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    return PPIQueryResult(
        edges=edges,
        proteins=proteins,
        unmapped=unmapped,
        metadata=metadata,
    )
