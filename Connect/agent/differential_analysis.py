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
import sys
import warnings
from pathlib import Path
from typing import Any, Dict, Iterable, Mapping, Optional, Sequence

import pandas as pd

from .cache_policy import cache_controlled, cache_reads_allowed, cache_writes_allowed

from .deseq2_policy import current_deseq2_engine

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


MODEL_CACHE_SCHEMA = 6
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
    root = Path(tempfile.gettempdir()) / "Gene2DiseaseTools_PrecisionFast" / "differential_analysis_cache"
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
    prepared_counts: Optional[pd.DataFrame] = None,
    prepared_metadata: Optional[pd.DataFrame] = None,
) -> str:
    implementation=Path(__file__).with_name('precision_inference.py')
    if implementation.is_file():
        implementation_hash=hashlib.sha256(implementation.read_bytes()).hexdigest()
    else:
        manifest=Path(sys._MEIPASS)/'resources/runtime_manifest.json'
        manifest_data=json.loads(manifest.read_text(encoding='utf-8'))
        implementation_hash=next(row['sha256'] for row in manifest_data['source_files']
            if row['path']=='Connect/agent/precision_inference.py')
    prepared={}
    for label,table in [('counts',prepared_counts),('metadata',prepared_metadata)]:
        if table is not None:
            digest=hashlib.sha256()
            digest.update(json.dumps({'index':list(map(str,table.index)),
                'columns':list(map(str,table.columns)),'dtypes':list(map(str,table.dtypes))},
                ensure_ascii=False).encode('utf-8'))
            if label=='counts':
                digest.update(table.to_numpy(dtype='int64').tobytes())
            else:
                digest.update(table.astype(str).to_csv().encode('utf-8'))
                for column in table:
                    if isinstance(table[column].dtype,pd.CategoricalDtype):
                        digest.update(repr(table[column].cat.categories.tolist()).encode('utf-8'))
            prepared[label]=digest.hexdigest()
    payload = {
        "schema": MODEL_CACHE_SCHEMA,
        "precision_implementation_sha256": implementation_hash,
        "prepared_input_sha256": prepared,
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
    if 'precision_diagnostics' in result:
        copied['precision_diagnostics']=result['precision_diagnostics'].copy()
    return copied


def _load_disk_cache(key: str) -> Optional[Dict[str, Any]]:
    if not cache_reads_allowed("deseq_disk"):
        return None
    directory = _cache_root() / key
    metadata_path = directory / "metadata.json"
    tables_path = directory / "results.csv.gz"
    dispersion_path = directory / "dispersions.csv.gz"
    diagnostics_path = directory / 'precision_diagnostics.csv.gz'
    if not metadata_path.exists() or not tables_path.exists() or not dispersion_path.exists() or not diagnostics_path.exists():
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
            "precision_summary": metadata.get('precision_summary',{}),
            "precision_diagnostics": pd.read_csv(diagnostics_path,low_memory=False),
        }
    except Exception:
        return None


def _write_disk_cache(key: str, result: Dict[str, Any]) -> None:
    if not cache_writes_allowed("deseq_disk"):
        return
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
                "precision_summary": result.get('precision_summary',{}),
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
    result['precision_diagnostics'].to_csv(directory/'precision_diagnostics.csv.gz',index=False,
                                          compression='gzip',encoding='utf-8-sig')
    os.replace(temp_metadata, directory / "metadata.json")


def _coefficient_name(available: Sequence[str], requested: str, factor: str, numerator: str) -> str:
    return resolve_deseq2_shrinkage_coefficient(
        available,
        factor=factor,
        numerator=numerator,
        requested=requested,
    )


@cache_controlled
def run_pydeseq2_model(
    *,
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    design: str,
    contrasts: Mapping[str, Sequence[str]],
    source_files: Sequence[Path],
    cache_namespace: str,
    shrink_coefficients: Optional[Mapping[str, str]] = None,
    artifact_context: Any = None,
    force_recompute: bool = False,
    use_cache: bool = True,
) -> Dict[str, Any]:
    """Fit one PyDESeq2 model and return raw/shrunk results for all contrasts."""

    import pydeseq2
    from .precision_inference import PrecisionDeseqDataSet as DeseqDataSet, record_precision_stage, POLICY_VERSION
    from .precision_inference import PrecisionInference as DefaultInference
    from .precision_inference import PrecisionDeseqStats as DeseqStats
    from .task_artifacts import record_stage

    # Cache hits still export the caller's prepared inputs and cached tables.
    record_stage(artifact_context, "deseq_model_inputs", counts=counts, metadata=metadata,
                 design=design, contrasts=contrasts, shrink_coefficients=shrink_coefficients)

    shrink_coefficients = dict(shrink_coefficients or {})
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
    key = _cache_key(namespace=cache_namespace,source_files=source_files,design=design,
        contrasts=contrasts,shrink_coefficients=shrink_coefficients,
        pydeseq2_version=str(pydeseq2.__version__),prepared_counts=counts,prepared_metadata=metadata)

    record_stage(artifact_context, "deseq_effective_inputs", counts=counts, metadata=metadata,
                 design=design, contrasts=contrasts)

    if cache_reads_allowed("deseq_model") and key in _MODEL_MEMORY_CACHE:
        result = _copy_result(_MODEL_MEMORY_CACHE[key])
        result["cache_status"] = "memory_hit"
        record_stage(artifact_context, "deseq_model_results", **result)
        return result
    cached = _load_disk_cache(key)
    if cached is not None:
        if cache_writes_allowed("deseq_model"):
            _MODEL_MEMORY_CACHE[key] = _copy_result(cached)
        record_stage(artifact_context, "deseq_model_results", **cached)
        return cached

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
    record_precision_stage(artifact_context, dds)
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
        "numerical_precision_policy": POLICY_VERSION,
        "prior_fixed": False,
        "precision_summary": dds.precision_summary,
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
        "precision_summary": dds.precision_summary,
        "precision_diagnostics": dds.precision_diagnostics,
    }
    try:
        _write_disk_cache(key, result)
    except OSError:
        # A read-only or full temp directory must not make the scientific
        # analysis fail; the in-process cache remains available.
        pass
    if cache_writes_allowed("deseq_model"):
        _MODEL_MEMORY_CACHE[key] = _copy_result(result)
    record_stage(artifact_context, "deseq_model_results", **result)
    return result


@cache_controlled
def run_deseq2_model(*, counts, metadata, design, contrasts, source_files,
                     cache_namespace, shrink_coefficients=None, artifact_context=None,
                     engine=None, rscript_path=None, force_recompute=False, use_cache=True):
    """Agent model dispatcher: Python by default, with explicit R support."""
    selected = engine or current_deseq2_engine()
    if selected == 'pydeseq2':
        result = run_pydeseq2_model(
            counts=counts, metadata=metadata, design=design, contrasts=contrasts,
            source_files=source_files, cache_namespace=cache_namespace,
            shrink_coefficients=shrink_coefficients, artifact_context=artifact_context)
        result['engine'] = 'pydeseq2'
        result['engine_version'] = result['pydeseq2_version']
        return result
    if selected != 'r':
        raise ValueError('DESeq2 engine must be r or pydeseq2.')
    try:
        from function.r_deseq2 import run_r_deseq2
    except ImportError:
        from Connect.function.r_deseq2 import run_r_deseq2
    from .task_artifacts import record_stage

    import numpy as np
    counts, metadata = counts.copy(), metadata.copy()
    counts.index, counts.columns = counts.index.astype(str), counts.columns.astype(str)
    metadata.index = metadata.index.astype(str)
    if counts.index.has_duplicates or metadata.index.has_duplicates:
        raise ValueError('DESeq2 sample identifiers must be unique.')
    if set(metadata.index) != set(counts.index):
        raise ValueError('DESeq2 count matrix and metadata must contain the same samples.')
    counts = counts.loc[metadata.index]
    counts = counts.apply(pd.to_numeric, errors='coerce')
    if not np.isfinite(counts.to_numpy(dtype=float)).all() or (counts < 0).any().any():
        raise ValueError('DESeq2 counts must be finite, non-negative values.')
    counts = counts.loc[:, counts.sum(axis=0).gt(0)]
    if counts.empty or not contrasts:
        raise ValueError('DESeq2 requires expressed genes and at least one contrast.')
    factors = set()
    for contrast in contrasts.values():
        if len(contrast) != 3:
            raise ValueError('DESeq2 contrasts require factor, numerator, and denominator.')
        factor, _, reference = map(str, contrast)
        if factor not in factors:
            values = metadata[factor].astype(str)
            levels = list(metadata[factor].cat.categories) if isinstance(metadata[factor].dtype, pd.CategoricalDtype) else sorted(values.unique())
            metadata[factor] = pd.Categorical(values, categories=[reference] + [str(value) for value in levels if str(value) != reference])
            factors.add(factor)
    record_stage(artifact_context, 'deseq_model_inputs', counts=counts, metadata=metadata,
                 design=design, contrasts=contrasts, engine='r_deseq2')
    raw, shrunk, runtime, cache_statuses, runtime_by_contrast = {}, {}, {}, {}, {}
    for name, contrast in contrasts.items():
        fitted = run_r_deseq2(counts.T, metadata, design, contrast,
                              cache_key=cache_namespace, rscript_path=rscript_path,
                              alpha=0.05, shrinkage='apeglm' if name in (shrink_coefficients or {}) else 'none')
        runtime = fitted['runtime']
        runtime_by_contrast[name] = runtime.copy()
        cache_statuses[name] = runtime['cache_status']
        frame = fitted['results'].copy()
        frame['log2fc_raw'] = frame['log2FoldChange']
        frame['lfcSE_raw'] = frame['lfcSE']
        frame['wald_stat'] = frame['stat']
        frame['pvalue_source'] = 'unshrunk R DESeq2 Wald test'
        frame['lfc_shrinkage_method'] = 'none'
        frame['log2fc'] = frame['log2FoldChange']
        frame['log2fc_source'] = 'unshrunk R DESeq2 Wald GLM coefficient'
        raw[name] = frame
        if fitted['shrunk_results'] is not None:
            item = fitted['shrunk_results'].copy()
            for column in ('pvalue', 'padj', 'stat', 'log2fc_raw', 'lfcSE_raw', 'wald_stat', 'pvalue_source'):
                item[column] = frame[column]
            item['log2fc_shrunk'] = item['log2FoldChange']
            item['lfcSE_shrunk'] = item['lfcSE']
            item['log2fc'] = item['log2FoldChange']
            item['lfc_shrinkage_method'] = 'r_apeglm'
            item['log2fc_source'] = 'R DESeq2 apeglm posterior mode'
            shrunk[name] = item
    contract = {
        'operation': 'differential_expression', 'engine': 'r_deseq2',
        'engine_version': runtime['engine_version'], 'r_version': runtime['r_version'],
        'rscript_path': runtime['rscript_path'], 'design': design,
        'contrasts': {name: list(value) for name, value in contrasts.items()},
        'shrinkage_method': 'apeglm' if shrunk else 'none',
        'engine_capabilities': {'engine': 'r_deseq2', 'apeglm_shrinkage': True,
                                'multiple_testing': 'native R DESeq2 BH/BY with independent filtering'},
        'shrinkage_inference_policy': 'Wald statistics, p-values, and adjusted p-values remain unshrunk',
        'independent_filtering': True, 'alpha': 0.05,
        'sample_count': len(counts), 'gene_count': len(counts.columns),
        'cache_status_by_contrast': cache_statuses,
        'runtime_by_contrast': runtime_by_contrast,
        'dispersion_fit_policy': runtime.get('fit_policy'),
        'dispersion_fit_type': runtime.get('dispersion_fit_type'),
        'locfit_capacity_retries': runtime.get('locfit_capacity_retries', 0),
        'locfit_maxk_used': runtime.get('locfit_maxk_used'),
    }
    result = {'raw_results': raw, 'shrunk_results': shrunk,
              'dispersion_table': fitted['dispersion_table'], 'pydeseq2_version': None,
              'engine': 'r_deseq2', 'engine_version': runtime['engine_version'],
              'sample_count': len(counts), 'gene_count': len(counts.columns),
              'coefficient_names': [], 'analysis_contract': contract,
              'analysis_warnings': [runtime['r_messages']] if runtime.get('r_messages') else [],
              'cache_key': cache_namespace, 'cache_status': 'miss' if 'miss' in cache_statuses.values() else 'hit'}
    record_stage(artifact_context, 'deseq_model_results', **result)
    return result
