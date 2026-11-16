"""Small, license-neutral client for the official Reactome REST services.

The project intentionally uses its existing ``requests`` dependency instead of
embedding a third-party Reactome wrapper.  This keeps the packaged executable
free of an additional GPL runtime dependency while still exposing the official
Content Service and Analysis Service endpoints.
"""

from __future__ import annotations

import html
import re
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence
from urllib.parse import quote, unquote

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


CONTENT_SERVICE_URL = "https://reactome.org/ContentService"
ANALYSIS_SERVICE_URL = "https://reactome.org/AnalysisService"
DEFAULT_TIMEOUT_SECONDS = 30.0
DEFAULT_USER_AGENT = "Gene2DiseaseTools/ReactomeAPI"


class ReactomeAPIError(RuntimeError):
    """Raised when Reactome cannot be reached or returns an invalid response."""

    def __init__(
        self,
        message: str,
        *,
        url: str = "",
        status_code: Optional[int] = None,
        response_text: str = "",
    ) -> None:
        super().__init__(message)
        self.url = url
        self.status_code = status_code
        self.response_text = response_text


def _clean_markup(value: Any) -> str:
    text = html.unescape(str(value or ""))
    text = re.sub(r"<[^>]+>", "", text)
    return re.sub(r"\s+", " ", text).strip()


def _dedupe_identifiers(values: Iterable[Any], *, max_identifiers: int = 5000) -> List[str]:
    identifiers: List[str] = []
    seen = set()
    for value in values:
        text = str(value or "").strip()
        if not text or text.casefold() in {"nan", "none", "null"}:
            continue
        if len(text) > 250:
            raise ValueError("Reactome identifiers must be 250 characters or fewer.")
        key = text.casefold()
        if key in seen:
            continue
        seen.add(key)
        identifiers.append(text)
        if len(identifiers) > int(max_identifiers):
            raise ValueError(f"Reactome analysis accepts at most {max_identifiers} unique identifiers per call.")
    return identifiers


def flatten_search_results(payload: Mapping[str, Any], *, limit: int = 100) -> List[Dict[str, Any]]:
    """Flatten clustered Content Service search results into table-ready rows."""

    rows: List[Dict[str, Any]] = []
    for result_group in payload.get("results") or []:
        if not isinstance(result_group, Mapping):
            continue
        group_name = _clean_markup(
            result_group.get("name") or result_group.get("type") or result_group.get("exactType")
        )
        for entry in result_group.get("entries") or []:
            if not isinstance(entry, Mapping):
                continue
            species = entry.get("species") or []
            if isinstance(species, str):
                species = [species]
            stable_id = str(entry.get("stId") or entry.get("id") or "").strip()
            rows.append(
                {
                    "stable_id": stable_id,
                    "name": _clean_markup(entry.get("name") or entry.get("displayName")),
                    "type": str(entry.get("type") or ""),
                    "exact_type": str(entry.get("exactType") or ""),
                    "species": "; ".join(str(value) for value in species if str(value).strip()),
                    "summary": _clean_markup(entry.get("summation") or entry.get("summary")),
                    "result_group": group_name,
                    "reactome_url": (
                        f"https://reactome.org/content/detail/{quote(stable_id, safe='-')}"
                        if stable_id else ""
                    ),
                }
            )
            if len(rows) >= max(1, int(limit)):
                return rows
    return rows


def normalize_pathway_details(payload: Mapping[str, Any]) -> Dict[str, Any]:
    """Reduce the large Content Service object to a stable table-friendly row."""

    stable_id = str(payload.get("stId") or payload.get("stIdVersion") or "").strip()
    diseases = []
    for disease in payload.get("disease") or []:
        if isinstance(disease, Mapping):
            name = str(disease.get("displayName") or disease.get("name") or "").strip()
            if name:
                diseases.append(name)
    summaries = []
    for item in payload.get("summation") or []:
        if isinstance(item, Mapping):
            text = _clean_markup(item.get("text") or item.get("displayName"))
            if text:
                summaries.append(text)
    compartments = []
    for item in payload.get("compartment") or []:
        if isinstance(item, Mapping):
            name = str(item.get("displayName") or item.get("name") or "").strip()
            if name:
                compartments.append(name)
    return {
        "stable_id": stable_id,
        "stable_id_version": str(payload.get("stIdVersion") or ""),
        "database_id": payload.get("dbId"),
        "name": str(payload.get("displayName") or "").strip(),
        "schema_class": str(payload.get("schemaClass") or payload.get("className") or ""),
        "species": str(payload.get("speciesName") or ""),
        "is_in_disease": bool(payload.get("isInDisease", False)),
        "is_inferred": bool(payload.get("isInferred", False)),
        "diseases": "; ".join(dict.fromkeys(diseases)),
        "compartments": "; ".join(dict.fromkeys(compartments)),
        "release_date": str(payload.get("releaseDate") or ""),
        "summary": " ".join(dict.fromkeys(summaries)),
        "reactome_url": (
            f"https://reactome.org/content/detail/{quote(stable_id, safe='-')}"
            if stable_id else ""
        ),
    }


def analysis_pathway_rows(payload: Mapping[str, Any]) -> List[Dict[str, Any]]:
    """Convert Analysis Service pathway results to a stable tabular schema."""

    summary = payload.get("summary") if isinstance(payload.get("summary"), Mapping) else {}
    token = str(summary.get("token") or "")
    rows: List[Dict[str, Any]] = []
    for rank, pathway in enumerate(payload.get("pathways") or [], start=1):
        if not isinstance(pathway, Mapping):
            continue
        entities = pathway.get("entities") if isinstance(pathway.get("entities"), Mapping) else {}
        reactions = pathway.get("reactions") if isinstance(pathway.get("reactions"), Mapping) else {}
        species_value = pathway.get("species")
        if isinstance(species_value, Mapping):
            species = str(species_value.get("name") or species_value.get("displayName") or "")
        else:
            species = str(species_value or "")
        stable_id = str(pathway.get("stId") or "").strip()
        encoded_token = quote(unquote(token), safe="-_") if token else ""
        rows.append(
            {
                "rank": rank,
                "stable_id": stable_id,
                "pathway_name": str(pathway.get("name") or pathway.get("displayName") or ""),
                "species": species,
                "is_in_disease": bool(pathway.get("isInDisease", pathway.get("inDisease", False))),
                "entities_found": entities.get("found"),
                "entities_total": entities.get("total"),
                "entities_ratio": entities.get("ratio"),
                "pvalue": entities.get("pValue"),
                "fdr": entities.get("fdr"),
                "reactions_found": reactions.get("found"),
                "reactions_total": reactions.get("total"),
                "reactions_ratio": reactions.get("ratio"),
                "analysis_token": token,
                "reactome_url": (
                    f"https://reactome.org/PathwayBrowser/#{quote(stable_id, safe='-')}"
                    f"&DTAB=AN&ANALYSIS={encoded_token}"
                    if stable_id and token else ""
                ),
            }
        )
    return rows


class ReactomeClient:
    """Client for Reactome Content Service and token-based Analysis Service."""

    def __init__(
        self,
        *,
        timeout: float = DEFAULT_TIMEOUT_SECONDS,
        retries: int = 2,
        content_base_url: str = CONTENT_SERVICE_URL,
        analysis_base_url: str = ANALYSIS_SERVICE_URL,
        session: Optional[requests.Session] = None,
    ) -> None:
        self.timeout = min(120.0, max(5.0, float(timeout)))
        self.content_base_url = str(content_base_url).rstrip("/")
        self.analysis_base_url = str(analysis_base_url).rstrip("/")
        self.session = session or requests.Session()
        self.session.headers.update(
            {
                "User-Agent": DEFAULT_USER_AGENT,
                "Accept": "application/json, text/plain;q=0.9",
            }
        )
        if session is None:
            retry = Retry(
                total=max(0, int(retries)),
                connect=max(0, int(retries)),
                read=max(0, int(retries)),
                status=max(0, int(retries)),
                backoff_factor=0.5,
                status_forcelist=(429, 500, 502, 503, 504, 520),
                allowed_methods=frozenset({"GET", "POST"}),
                respect_retry_after_header=True,
                raise_on_status=False,
            )
            adapter = HTTPAdapter(max_retries=retry)
            self.session.mount("https://", adapter)
            self.session.mount("http://", adapter)

    def _request(self, method: str, url: str, **kwargs: Any) -> requests.Response:
        try:
            response = self.session.request(method, url, timeout=self.timeout, **kwargs)
        except requests.RequestException as exc:
            raise ReactomeAPIError(f"Reactome request failed: {exc}", url=url) from exc
        if not 200 <= int(response.status_code) < 300:
            snippet = str(response.text or "")[:1000]
            raise ReactomeAPIError(
                f"Reactome returned HTTP {response.status_code} for {url}: {snippet}",
                url=url,
                status_code=int(response.status_code),
                response_text=snippet,
            )
        return response

    def _request_json(self, method: str, url: str, **kwargs: Any) -> Dict[str, Any]:
        response = self._request(method, url, **kwargs)
        try:
            payload = response.json()
        except ValueError as exc:
            snippet = str(response.text or "")[:1000]
            raise ReactomeAPIError(
                f"Reactome returned invalid JSON for {url}: {snippet}",
                url=url,
                status_code=int(response.status_code),
                response_text=snippet,
            ) from exc
        if not isinstance(payload, dict):
            raise ReactomeAPIError(
                f"Reactome returned {type(payload).__name__}, expected a JSON object.",
                url=url,
                status_code=int(response.status_code),
            )
        return payload

    def database_version(self) -> str:
        url = f"{self.content_base_url}/data/database/version"
        return str(self._request("GET", url, headers={"Accept": "text/plain"}).text or "").strip()

    def pathway(self, stable_id: str) -> Dict[str, Any]:
        identifier = str(stable_id or "").strip().upper()
        if not re.fullmatch(r"R-[A-Z]{3}-\d+(?:\.\d+)?", identifier):
            raise ValueError("stable_id must look like R-HSA-6791312.")
        url = f"{self.content_base_url}/data/query/{quote(identifier, safe='-.')}"
        return self._request_json("GET", url)

    def participating_entities(self, stable_id: str) -> List[Dict[str, Any]]:
        identifier = str(stable_id or "").strip().upper()
        if not re.fullmatch(r"R-[A-Z]{3}-\d+(?:\.\d+)?", identifier):
            raise ValueError("stable_id must look like R-HSA-6791312.")
        url = f"{self.content_base_url}/data/event/{quote(identifier, safe='-.')}/participatingPhysicalEntities"
        response = self._request("GET", url)
        try:
            payload = response.json()
        except ValueError as exc:
            raise ReactomeAPIError("Reactome returned invalid participant JSON.", url=url) from exc
        if not isinstance(payload, list):
            raise ReactomeAPIError("Reactome participant response was not a JSON array.", url=url)
        return [dict(item) for item in payload if isinstance(item, Mapping)]

    def search(
        self,
        query: str,
        *,
        species: str = "Homo sapiens",
        types: Sequence[str] = ("Pathway",),
        cluster: bool = True,
    ) -> Dict[str, Any]:
        text = str(query or "").strip()
        if not text:
            raise ValueError("Reactome search requires a non-empty query.")
        if len(text) > 500:
            raise ValueError("Reactome search queries must be 500 characters or fewer.")
        params: Dict[str, Any] = {
            "query": text,
            "cluster": str(bool(cluster)).lower(),
        }
        if str(species or "").strip():
            params["species"] = str(species).strip()
        clean_types = [str(value).strip() for value in types if str(value).strip()]
        if clean_types:
            params["types"] = ",".join(clean_types)
        return self._request_json("GET", f"{self.content_base_url}/search/query", params=params)

    def analyze_identifiers(
        self,
        identifiers: Iterable[Any],
        *,
        project_to_human: bool = True,
        include_disease: bool = True,
        include_interactors: bool = False,
        page_size: Optional[int] = 100,
        page: int = 1,
        sort_by: str = "ENTITIES_PVALUE",
        order: str = "ASC",
        resource: str = "TOTAL",
        pvalue: float = 1.0,
    ) -> Dict[str, Any]:
        clean = _dedupe_identifiers(identifiers)
        if not clean:
            raise ValueError("Reactome analysis requires at least one identifier.")
        endpoint = "identifiers/projection" if project_to_human else "identifiers"
        # Reactome's native-species route currently requires the documented
        # trailing slash (without it the service returns HTTP 404).
        url = f"{self.analysis_base_url}/{endpoint}/"
        params = {
            "sortBy": str(sort_by or "ENTITIES_PVALUE"),
            "order": str(order or "ASC").upper(),
            "resource": str(resource or "TOTAL").upper(),
            "pValue": min(1.0, max(0.0, float(pvalue))),
            "includeDisease": str(bool(include_disease)).lower(),
            "interactors": str(bool(include_interactors)).lower(),
        }
        # The official service returns all pathways when pagination is omitted:
        # https://reactome.org/dev/analysis
        if page_size is not None:
            params.update({"pageSize": min(500, max(1, int(page_size))), "page": max(1, int(page))})
        body = "#Genes\n" + "\n".join(clean)
        return self._request_json(
            "POST",
            url,
            params=params,
            data=body.encode("utf-8"),
            headers={"Content-Type": "text/plain; charset=utf-8", "Accept": "application/json"},
        )

    def token_result(self, token: str, *, page_size: int = 100, page: int = 1) -> Dict[str, Any]:
        text = str(token or "").strip()
        decoded = unquote(text)
        if not decoded or len(decoded) > 500 or not re.fullmatch(r"[A-Za-z0-9_+\-/=]+", decoded):
            raise ValueError("Invalid Reactome analysis token.")
        url = f"{self.analysis_base_url}/token/{quote(decoded, safe='-_')}"
        return self._request_json(
            "GET",
            url,
            params={"pageSize": min(500, max(1, int(page_size))), "page": max(1, int(page))},
        )

    def found_entities_for_pathways(
        self,
        token: str,
        pathway_ids: Iterable[Any],
        *,
        resource: str = "TOTAL",
    ) -> Dict[str, Any]:
        """Return submitted identifiers found in each requested pathway."""
        decoded = unquote(str(token or "").strip())
        if not decoded or len(decoded) > 500 or not re.fullmatch(r"[A-Za-z0-9_+\-/=]+", decoded):
            raise ValueError("Invalid Reactome analysis token.")
        pathways: List[str] = []
        for value in pathway_ids or []:
            stable_id = str(value or "").strip().upper()
            if stable_id and stable_id not in pathways:
                if not re.fullmatch(r"R-[A-Z]{3}-\d+(?:\.\d+)?", stable_id):
                    raise ValueError(f"Invalid Reactome pathway stable ID: {value}")
                pathways.append(stable_id)
        if not pathways:
            return {"value": [], "Count": 0}
        url = f"{self.analysis_base_url}/token/{quote(decoded, safe='-_')}/found/all"
        response = self._request(
            "POST",
            url,
            params={"resource": str(resource or "TOTAL").upper()},
            data=",".join(pathways).encode("utf-8"),
            headers={"Content-Type": "text/plain; charset=utf-8", "Accept": "application/json"},
        )
        try:
            payload = response.json()
        except ValueError as exc:
            raise ReactomeAPIError(
                f"Reactome returned invalid hit-entity JSON for {url}.", url=url
            ) from exc
        if isinstance(payload, list):
            return {"value": payload, "Count": len(payload)}
        if isinstance(payload, dict):
            return payload
        raise ReactomeAPIError(
            f"Reactome returned {type(payload).__name__}, expected a JSON array or object.",
            url=url,
        )
