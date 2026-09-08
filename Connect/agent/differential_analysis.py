"""Reusable, cached differential-expression execution for local count tables.

The public task solver supplies already aligned sample-by-gene counts and
metadata.  This module owns model execution, coefficient-safe LFC shrinkage,
and a compact persistent result cache.  Cache files contain only CSV/JSON
created by this module (never pickle), so loading them does not execute code.
"""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
import warnings
from pathlib import Path
from typing import Any, Dict, Iterable, Mapping, Optional, Sequence

import pandas as pd

try:
    from function.deseq2_shrinkage import (
        LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
        apply_deseq2_lfc_shrinkage,
        resolve_deseq2_shrinkage_coefficient,
    )
except ImportError:
    from Connect.function.deseq2_shrinkage import (
        LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
        apply_deseq2_lfc_shrinkage,
        resolve_deseq2_shrinkage_coefficient,
    )


MODEL_CACHE_SCHEMA = 4
_MODEL_MEMORY_CACHE: Dict[str, Dict[str, Any]] = {}

PYDESEQ2_ENGINE_CAPABILITIES = {
    "engine": "pydeseq2",
    "r_deseq2_exact_parity": False,
    "local_dispersion_fallback": False,
    "apeglm_shrinkage": False,
    "lfc_shrinkage": LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
    "multiple_testing": "Benjamini-Hochberg as implemented by PyDESeq2",
}


def _source_digest(paths: Iterable[Path]) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    for path in sorted((Path(item) for item in paths), key=lambda item: item.name.casefold()):
        size = int(path.stat().st_size)
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for offset in (0, max(size // 2 - 32768, 0), max(size - 65536, 0)):
                handle.seek(offset)
                digest.update(handle.read(65536))
        records.append({"name": path.name.casefold(), "size": size, "sample_sha256": digest.hexdigest()})
    return records


def _cache_root() -> Path:
    root = Path(tempfile.gettempdir()) / "Gene2DiseaseTools" / "differential_analysis_cache"
    root.mkdir(parents=True, exist_ok=True)
    return root


def _cache_key(
    *,
    namespace: str,
    source_files: Sequence[Path],
    design: str,
    contrasts: Mapping[str, Sequence[str]],
    shrink_coefficients: Mapping[str, str],
    pydeseq2_version: str,
) -> str:
    payload = {
        "schema": MODEL_CACHE_SCHEMA,
        "namespace": namespace,
        "sources": _source_digest(source_files),
        "design": design,
        "contrasts": {name: list(value) for name, value in contrasts.items()},
        "shrink_coefficients": dict(shrink_coefficients),
        "pydeseq2_version": pydeseq2_version,
    }
    encoded = json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _copy_result(result: Dict[str, Any]) -> Dict[str, Any]:
    copied = dict(result)
    copied["raw_results"] = {name: frame.copy() for name, frame in result["raw_results"].items()}
    copied["shrunk_results"] = {name: frame.copy() for name, frame in result["shrunk_results"].items()}
    copied["dispersion_table"] = result["dispersion_table"].copy()
    return copied


def _load_disk_cache(key: str) -> Optional[Dict[str, Any]]:
    directory = _cache_root() / key
    metadata_path = directory / "metadata.json"
    tables_path = directory / "results.csv.gz"
    dispersion_path = directory / "dispersions.csv.gz"
    if not metadata_path.exists() or not tables_path.exists() or not dispersion_path.exists():
        return None
    try:
        metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
        if int(metadata.get("schema", -1)) != MODEL_CACHE_SCHEMA or metadata.get("cache_key") != key:
            return None
        combined = pd.read_csv(tables_path, compression="gzip", index_col="gene", low_memory=False)
        combined.index = combined.index.astype(str)
        raw: Dict[str, pd.DataFrame] = {}
        shrunk: Dict[str, pd.DataFrame] = {}
        for (name, kind), frame in combined.groupby(["result_name", "result_kind"], sort=False):
            clean = frame.drop(columns=["result_name", "result_kind"])
            (raw if kind == "raw" else shrunk)[str(name)] = clean
        dispersions = pd.read_csv(dispersion_path, compression="gzip", index_col="gene", low_memory=False)
        dispersions.index = dispersions.index.astype(str)
        return {
            "raw_results": raw,
            "shrunk_results": shrunk,
            "dispersion_table": dispersions,
            "pydeseq2_version": str(metadata.get("pydeseq2_version", "")),
            "sample_count": int(metadata.get("sample_count", 0)),
            "gene_count": int(metadata.get("gene_count", 0)),
            "coefficient_names": list(metadata.get("coefficient_names") or []),
            "analysis_warnings": list(metadata.get("analysis_warnings") or []),
            "analysis_contract": dict(metadata.get("analysis_contract") or {}),
            "cache_key": key,
            "cache_status": "disk_hit",
        }
    except Exception:
        return None


def _write_disk_cache(key: str, result: Dict[str, Any]) -> None:
    directory = _cache_root() / key
    directory.mkdir(parents=True, exist_ok=True)
    tables: list[pd.DataFrame] = []
    for kind, mapping in (("raw", result["raw_results"]), ("shrunk", result["shrunk_results"])):
        for name, frame in mapping.items():
            item = frame.copy()
            item.index = item.index.astype(str)
            item.index.name = "gene"
            item["result_name"] = name
            item["result_kind"] = kind
            tables.append(item)
    combined = pd.concat(tables, axis=0) if tables else pd.DataFrame()
    temp_tables = directory / "results.csv.gz.tmp"
    temp_dispersion = directory / "dispersions.csv.gz.tmp"
    temp_metadata = directory / "metadata.json.tmp"
    combined.to_csv(temp_tables, compression="gzip", index=True)
    result["dispersion_table"].to_csv(temp_dispersion, compression="gzip", index=True, index_label="gene")
    temp_metadata.write_text(
        json.dumps(
            {
                "schema": MODEL_CACHE_SCHEMA,
                "cache_key": key,
                "pydeseq2_version": result["pydeseq2_version"],
                "sample_count": result["sample_count"],
                "gene_count": result["gene_count"],
                "coefficient_names": result["coefficient_names"],
                "analysis_warnings": result.get("analysis_warnings") or [],
                "analysis_contract": result.get("analysis_contract") or {},
            },
            ensure_ascii=False,
            indent=2,
        ),
        encoding="utf-8",
    )
    os.replace(temp_tables, directory / "results.csv.gz")
    os.replace(temp_dispersion, directory / "dispersions.csv.gz")
    os.replace(temp_metadata, directory / "metadata.json")


def _coefficient_name(available: Sequence[str], requested: str, factor: str, numerator: str) -> str:
    return resolve_deseq2_shrinkage_coefficient(
        available,
        factor=factor,
        numerator=numerator,
        requested=requested,
    )


def run_pydeseq2_model(
    *,
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    design: str,
    contrasts: Mapping[str, Sequence[str]],
    source_files: Sequence[Path],
    cache_namespace: str,
    shrink_coefficients: Optional[Mapping[str, str]] = None,
) -> Dict[str, Any]:
    """Fit one PyDESeq2 model and return raw/shrunk results for all contrasts."""

    import pydeseq2
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    shrink_coefficients = dict(shrink_coefficients or {})
    key = _cache_key(
        namespace=cache_namespace,
        source_files=source_files,
        design=design,
        contrasts=contrasts,
        shrink_coefficients=shrink_coefficients,
        pydeseq2_version=str(pydeseq2.__version__),
    )
    if key in _MODEL_MEMORY_CACHE:
        result = _copy_result(_MODEL_MEMORY_CACHE[key])
        result["cache_status"] = "memory_hit"
        return result
    cached = _load_disk_cache(key)
    if cached is not None:
        _MODEL_MEMORY_CACHE[key] = _copy_result(cached)
        return cached

    counts = counts.copy()
    metadata = metadata.copy()
    counts.index = counts.index.astype(str)
    metadata.index = metadata.index.astype(str)
    shared_samples = [sample for sample in metadata.index if sample in counts.index]
    if not shared_samples:
        raise ValueError("Count matrix and metadata have no shared sample identifiers.")
    counts = counts.loc[shared_samples]
    metadata = metadata.loc[shared_samples]
    counts = counts.apply(pd.to_numeric, errors="coerce")
    if counts.isna().any().any() or (counts < 0).any().any():
        raise ValueError("DESeq2 counts must be finite, non-negative numeric values.")
    counts = counts.round().astype(int)
    counts = counts.loc[:, counts.sum(axis=0).gt(0)]
    if counts.empty:
        raise ValueError("No expressed genes remain for DESeq2 analysis.")

    inference = DefaultInference(n_cpus=1)
    dds = DeseqDataSet(
        counts=counts,
        metadata=metadata,
        design=design,
        refit_cooks=True,
        inference=inference,
        quiet=True,
        n_cpus=1,
    )
    analysis_warnings: list[str] = []
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        dds.deseq2()
    analysis_warnings.extend(str(item.message) for item in caught)
    coefficient_names = [str(name) for name in dds.varm["LFC"].columns]
    dispersion_table = pd.DataFrame(index=counts.columns.astype(str))
    for name in ("genewise_dispersions", "fitted_dispersions", "dispersions"):
        values = None
        # PyDESeq2 0.5 stores one-dimensional gene properties in ``var``;
        # older releases exposed several of them through ``varm``.
        if name in dds.var.columns:
            values = dds.var[name]
        elif name in dds.varm:
            values = dds.varm[name]
        if values is not None:
            if isinstance(values, pd.DataFrame):
                if values.shape[1]:
                    dispersion_table[name] = values.iloc[:, 0].to_numpy()
            else:
                dispersion_table[name] = pd.Series(values).to_numpy()
    dispersion_table.index.name = "gene"

    raw_results: Dict[str, pd.DataFrame] = {}
    shrunk_results: Dict[str, pd.DataFrame] = {}
    resolved_shrinkage_coefficients: Dict[str, str] = {}
    for name, contrast in contrasts.items():
        if len(contrast) != 3:
            raise ValueError(f"Contrast {name!r} must contain factor, numerator, and denominator.")
        factor, numerator, _ = map(str, contrast)
        stats = DeseqStats(
            dds,
            contrast=list(map(str, contrast)),
            inference=inference,
            quiet=True,
            n_cpus=1,
        )
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            stats.summary()
        analysis_warnings.extend(str(item.message) for item in caught)
        raw_result = stats.results_df.copy()
        raw_result['log2fc_raw'] = pd.to_numeric(
            raw_result.get('log2FoldChange'), errors='coerce'
        )
        raw_result['lfcSE_raw'] = pd.to_numeric(raw_result.get('lfcSE'), errors='coerce')
        raw_result['wald_stat'] = pd.to_numeric(raw_result.get('stat'), errors='coerce')
        raw_result['pvalue_source'] = 'unshrunk PyDESeq2 Wald test'
        raw_result['lfc_shrinkage_method'] = 'none'
        raw_result['log2fc'] = raw_result['log2fc_raw']
        raw_result['log2fc_source'] = 'unshrunk PyDESeq2 Wald GLM coefficient'
        raw_results[name] = raw_result
        if name in shrink_coefficients:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                shrinkage = apply_deseq2_lfc_shrinkage(
                    stats,
                    factor=factor,
                    numerator=numerator,
                    denominator=str(contrast[2]),
                    method=LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP,
                    adapt=True,
                    requested_coefficient=str(shrink_coefficients[name]),
                    available_coefficients=coefficient_names,
                )
            analysis_warnings.extend(str(item.message) for item in caught)
            coefficient = str(shrinkage['coefficient'])
            resolved_shrinkage_coefficients[name] = coefficient
            shrunk_result = shrinkage['shrunk_results'].copy()
            shrunk_result['log2fc_raw'] = raw_result['log2fc_raw'].reindex(
                shrunk_result.index
            )
            shrunk_result['lfcSE_raw'] = raw_result['lfcSE_raw'].reindex(
                shrunk_result.index
            )
            shrunk_result['wald_stat'] = raw_result['wald_stat'].reindex(
                shrunk_result.index
            )
            shrunk_result['log2fc_shrunk'] = pd.to_numeric(
                shrunk_result.get('log2FoldChange'), errors='coerce'
            )
            shrunk_result['lfcSE_shrunk'] = pd.to_numeric(
                shrunk_result.get('lfcSE'), errors='coerce'
            )
            shrunk_result['log2fc'] = shrunk_result['log2fc_shrunk']
            shrunk_result['lfc_shrinkage_method'] = (
                LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP
            )
            shrunk_result['lfc_shrinkage_coefficient'] = coefficient
            shrunk_result['lfc_shrinkage_adapt'] = True
            shrunk_result['lfc_shrink_converged'] = shrinkage['converged'].reindex(
                shrunk_result.index
            )
            shrunk_result['lfc_shrinkage_status'] = 'not_estimable'
            shrunk_result.loc[
                shrunk_result['lfc_shrink_converged'].eq(True).fillna(False),
                'lfc_shrinkage_status',
            ] = 'converged'
            shrunk_result.loc[
                shrunk_result['lfc_shrink_converged'].eq(False).fillna(False),
                'lfc_shrinkage_status',
            ] = 'not_converged'
            shrunk_result['pvalue_source'] = 'unshrunk PyDESeq2 Wald test'
            shrunk_result['log2fc_source'] = (
                'PyDESeq2 adaptive MAP heavy-tailed Cauchy-prior log2FoldChange'
            )
            shrunk_results[name] = shrunk_result

    analysis_contract = {
        "operation": "differential_expression",
        "engine": "pydeseq2",
        "engine_version": str(pydeseq2.__version__),
        "engine_capabilities": dict(PYDESEQ2_ENGINE_CAPABILITIES),
        "design": str(design),
        "design_source": "solver_default",
        "contrasts": {name: list(value) for name, value in contrasts.items()},
        "contrast_source": "inferred_from_data",
        "shrinkage_method": (
            LFC_SHRINKAGE_PYDESEQ2_ADAPTIVE_MAP if shrink_coefficients else "none"
        ),
        "shrinkage_adapt": bool(shrink_coefficients),
        "shrinkage_coefficients_requested": dict(shrink_coefficients),
        "shrinkage_coefficients_resolved": resolved_shrinkage_coefficients,
        "shrinkage_inference_policy": (
            "Wald statistics, p-values, and adjusted p-values remain unshrunk"
        ),
        "sample_count": int(counts.shape[0]),
        "gene_count": int(counts.shape[1]),
    }

    result = {
        "raw_results": raw_results,
        "shrunk_results": shrunk_results,
        "dispersion_table": dispersion_table,
        "pydeseq2_version": str(pydeseq2.__version__),
        "sample_count": int(counts.shape[0]),
        "gene_count": int(counts.shape[1]),
        "coefficient_names": coefficient_names,
        "analysis_warnings": list(dict.fromkeys(analysis_warnings)),
        "analysis_contract": analysis_contract,
        "cache_key": key,
        "cache_status": "miss",
    }
    try:
        _write_disk_cache(key, result)
    except OSError:
        # A read-only or full temp directory must not make the scientific
        # analysis fail; the in-process cache remains available.
        pass
    _MODEL_MEMORY_CACHE[key] = _copy_result(result)
    return result
