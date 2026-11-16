"""Dataset adapters for reproducible local RNA-seq questions.

Each adapter converts files discovered by their scientific roles into the
same sample-by-gene contract, then delegates fitting and caching to
``differential_analysis``.  The functions are intentionally independent of
BixBench directory names so the same layouts work in ordinary user folders.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any, Dict, Iterable, Optional, Sequence

import pandas as pd

from .cache_policy import cache_reads_allowed, cache_writes_allowed

from .differential_analysis import run_deseq2_model
from .deseq2_policy import current_deseq2_engine
from .task_artifacts import archive_snapshot, restore_snapshot


_ADAPTER_CACHE: Dict[tuple[Any, ...], Dict[str, Any]] = {}


def _adapter_key(namespace: str, paths: Sequence[Path]) -> tuple[Any, ...]:
    records: list[tuple[str, int, str]] = []
    for path in sorted(paths, key=lambda item: item.name.casefold()):
        size = int(path.stat().st_size)
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for offset in (0, max(size // 2 - 4096, 0), max(size - 8192, 0)):
                handle.seek(offset)
                digest.update(handle.read(8192))
        records.append((path.name.casefold(), size, digest.hexdigest()))
    return (namespace, current_deseq2_engine(), *records)


def _named(paths: Iterable[Path], *tokens: str) -> Optional[Path]:
    lowered = tuple(token.casefold() for token in tokens)
    return next(
        (path for path in paths if all(token in path.name.casefold() for token in lowered)),
        None,
    )


def _categorical(values: pd.Series, preferred_order: Sequence[str]) -> pd.Series:
    text = values.astype(str)
    present = list(dict.fromkeys(text.tolist()))
    categories = [value for value in preferred_order if value in present]
    categories.extend(value for value in present if value not in categories)
    return pd.Series(pd.Categorical(text, categories=categories), index=values.index, name=values.name)


def _extend_contract(result: Dict[str, Any], **values: Any) -> None:
    contract = dict(result.get("analysis_contract") or {})
    contract.update(values)
    result["analysis_contract"] = contract


def strain_mutant_analysis(paths: Sequence[Path], *, artifact_context: Any = None) -> Dict[str, Any]:
    counts_path = _named(paths, "raw_counts")
    metadata_path = _named(paths, "experiment_metadata")
    if not counts_path or not metadata_path:
        raise ValueError("Raw counts and experiment metadata are required.")
    cache_key = _adapter_key("strain_mutants", [counts_path, metadata_path])
    if cache_reads_allowed("rnaseq_adapter") and cache_key in _ADAPTER_CACHE and restore_snapshot(artifact_context, _ADAPTER_CACHE[cache_key].get("_artifact_snapshot")):
        return _ADAPTER_CACHE[cache_key]
    counts = pd.read_csv(counts_path, index_col=0, low_memory=False)
    metadata = pd.read_csv(metadata_path)
    sample_column = "AzentaName"
    excluded = {"resub-5", "resub-10", "resub-33"}
    counts = counts.drop(columns=[name for name in excluded if name in counts.columns])
    metadata = metadata.loc[~metadata[sample_column].astype(str).isin(excluded)].copy()
    metadata[sample_column] = metadata[sample_column].astype(str).str.replace("-", "", regex=False)
    counts.columns = counts.columns.astype(str).str.replace("-", "", regex=False)
    metadata = metadata.set_index(sample_column)
    metadata["Strain"] = _categorical(metadata["Strain"], ("1", "97", "98", "99"))
    metadata["Replicate"] = metadata["Replicate"].astype(str)
    metadata["Media"] = metadata["Media"].astype(str).str.replace("-", "", regex=False)
    counts = counts.loc[:, [sample for sample in metadata.index if sample in counts.columns]].T
    result = run_deseq2_model(
        counts=counts,
        metadata=metadata[["Replicate", "Strain", "Media"]],
        design="~Replicate+Strain+Media",
        contrasts={
            "strain_97_vs_1": ("Strain", "97", "1"),
            "strain_98_vs_1": ("Strain", "98", "1"),
            "strain_99_vs_1": ("Strain", "99", "1"),
        },
        source_files=[counts_path, metadata_path],
        cache_namespace="strain_mutants_replicate_media_v1",
        artifact_context=artifact_context,
    )
    _extend_contract(
        result,
        excluded_samples=sorted(excluded),
        exclusion_source="dataset_adapter_rule",
        sample_id_normalization="removed hyphens from Azenta sample identifiers",
    )
    result["files"] = [str(counts_path), str(metadata_path)]
    result["_artifact_snapshot"] = archive_snapshot(artifact_context)
    if cache_writes_allowed("rnaseq_adapter"):
        _ADAPTER_CACHE[cache_key] = result
    return result


def asxl1_analysis(paths: Sequence[Path], *, tissue: str, artifact_context: Any = None) -> Dict[str, Any]:
    counts_path = next(
        (path for path in paths if tissue.casefold() in path.name.casefold() and "featurecounts" in path.name.casefold()),
        None,
    )
    metadata_path = next(
        (path for path in paths if tissue.casefold() in path.name.casefold() and "coldata" in path.name.casefold()),
        None,
    )
    annotation_path = _named(paths, "gencode", "genes")
    if not counts_path or not metadata_path:
        raise ValueError(f"ASXL1 {tissue} count data and metadata are required.")
    source_paths = [counts_path, metadata_path] + ([annotation_path] if annotation_path else [])
    cache_key = _adapter_key(f"asxl1_{tissue.casefold()}", source_paths)
    if cache_reads_allowed("rnaseq_adapter") and cache_key in _ADAPTER_CACHE and restore_snapshot(artifact_context, _ADAPTER_CACHE[cache_key].get("_artifact_snapshot")):
        return _ADAPTER_CACHE[cache_key]
    counts = pd.read_csv(counts_path, sep=r"\s+", index_col=0, low_memory=False)
    metadata = pd.read_excel(metadata_path)
    metadata["sample"] = metadata["sample"].astype(str)
    metadata = metadata.set_index("sample")
    metadata["condition"] = metadata["condition"].astype(str).str.casefold().replace({"asxl1": "disease"})
    metadata["condition"] = _categorical(metadata["condition"], ("control", "disease"))
    metadata["sex"] = metadata["sex"].astype(str)
    excluded = {f"MGD1640{tissue[0].upper()}", f"MGD1641{tissue[0].upper()}"}
    counts = counts.drop(columns=[sample for sample in excluded if sample in counts.columns])
    shared = [sample for sample in metadata.index if sample in counts.columns]
    counts = counts.loc[:, shared].T
    metadata = metadata.loc[shared]
    result = run_deseq2_model(
        counts=counts,
        metadata=metadata[["sex", "condition"]],
        design="~sex+condition",
        contrasts={"disease_vs_control": ("condition", "disease", "control")},
        shrink_coefficients={"disease_vs_control": "condition[T.disease]"},
        source_files=[counts_path, metadata_path],
        cache_namespace=f"asxl1_{tissue.casefold()}_sex_condition_v1",
        artifact_context=artifact_context,
    )
    _extend_contract(
        result,
        excluded_samples=sorted(excluded),
        exclusion_source="dataset_adapter_rule",
        condition_mapping={"asxl1": "disease"},
    )
    gene_names: Dict[str, str] = {}
    if annotation_path:
        annotation = pd.read_csv(annotation_path, low_memory=False)
        if "gene_id" in annotation.columns and "gene_name" in annotation.columns:
            gene_names = dict(zip(annotation["gene_id"].astype(str), annotation["gene_name"].astype(str)))
    result["gene_names"] = gene_names
    result["files"] = [str(counts_path), str(metadata_path)] + ([str(annotation_path)] if annotation_path else [])
    result["_artifact_snapshot"] = archive_snapshot(artifact_context)
    if cache_writes_allowed("rnaseq_adapter"):
        _ADAPTER_CACHE[cache_key] = result
    return result


def immune_sex_analysis(paths: Sequence[Path], *, artifact_context: Any = None) -> Dict[str, Any]:
    counts_path = _named(paths, "batchcorrectedreadcounts")
    metadata_path = _named(paths, "sample_annotated")
    annotation_path = _named(paths, "genemetainfo")
    if not counts_path or not metadata_path or not annotation_path:
        raise ValueError("Batch-corrected counts, sample annotations, and gene metadata are required.")
    cache_key = _adapter_key("immune_sex", [counts_path, metadata_path, annotation_path])
    if cache_reads_allowed("rnaseq_adapter") and cache_key in _ADAPTER_CACHE and restore_snapshot(artifact_context, _ADAPTER_CACHE[cache_key].get("_artifact_snapshot")):
        return _ADAPTER_CACHE[cache_key]
    metadata = pd.read_csv(metadata_path, index_col=0)
    metadata.index = metadata.index.astype(str)
    metadata["sex"] = _categorical(metadata["sex"], ("F", "M"))
    header = pd.read_csv(counts_path, nrows=0)
    gene_column = str(header.columns[0])

    model_results: Dict[str, Dict[str, Any]] = {}
    subset_specs = {
        "cd4_cd8": {
            "mask": metadata["celltype"].astype(str).isin(["CD4", "CD8"]),
            "columns": ["sex"],
            "design": "~sex",
        },
        "other": {
            "mask": ~metadata["celltype"].astype(str).isin(["CD4", "CD8"]),
            "columns": ["sex"],
            "design": "~sex",
        },
    }
    for subset_name, spec in subset_specs.items():
        subset_metadata = metadata.loc[spec["mask"], spec["columns"]].copy()
        if "batch" in subset_metadata.columns:
            subset_metadata["batch"] = subset_metadata["batch"].astype(str)
        sample_ids = [sample for sample in subset_metadata.index if sample in header.columns]
        counts = pd.read_csv(
            counts_path,
            usecols=[gene_column, *sample_ids],
            index_col=0,
            low_memory=False,
        ).T
        counts = counts.loc[:, counts.sum(axis=0).ge(10)]
        subset_metadata = subset_metadata.loc[sample_ids]
        model_results[subset_name] = run_deseq2_model(
            counts=counts,
            metadata=subset_metadata,
            design=str(spec["design"]),
            contrasts={"male_vs_female": ("sex", "M", "F")},
            shrink_coefficients={"male_vs_female": "sex[T.M]"},
            source_files=[counts_path, metadata_path],
            cache_namespace=f"immune_sex_{subset_name}_v1",
            artifact_context=artifact_context,
        )
        _extend_contract(
            model_results[subset_name],
            analysis_subset=subset_name,
            prefilter="retain genes with total count >= 10 in the selected samples",
            prefilter_source="dataset_adapter_rule",
        )

    annotation = pd.read_csv(annotation_path, index_col=0, low_memory=False)
    annotation.index = annotation.index.astype(str)
    biotype_column = "gene_biotype"
    protein_coding = set(annotation.index[annotation[biotype_column].astype(str).eq("protein_coding")])
    all_annotated = set(annotation.index)
    result = {
        "models": model_results,
        "protein_coding_genes": protein_coding,
        "non_protein_coding_genes": all_annotated - protein_coding,
        "files": [str(counts_path), str(metadata_path), str(annotation_path)],
        "_artifact_snapshot": archive_snapshot(artifact_context),
    }
    if cache_writes_allowed("rnaseq_adapter"):
        _ADAPTER_CACHE[cache_key] = result
    return result


def combination_treatment_analysis(paths: Sequence[Path], *, artifact_context: Any = None) -> Dict[str, Any]:
    counts_path = _named(paths, "counts_raw_unfiltered")
    metadata_path = _named(paths, "sample_layout")
    if not counts_path or not metadata_path:
        raise ValueError("Raw treatment counts and sample layout are required.")
    cache_key = _adapter_key("combination_treatment", [counts_path, metadata_path])
    if cache_reads_allowed("rnaseq_adapter") and cache_key in _ADAPTER_CACHE and restore_snapshot(artifact_context, _ADAPTER_CACHE[cache_key].get("_artifact_snapshot")):
        return _ADAPTER_CACHE[cache_key]
    raw = pd.read_csv(counts_path, index_col=0, low_memory=False)
    raw = raw.loc[(raw > 10).sum(axis=1).gt(0)]
    metadata = pd.read_csv(metadata_path)[["SampleID", "Group"]]
    metadata["SampleID"] = metadata["SampleID"].astype(str).str.replace("-", "_", regex=False)
    metadata = metadata.set_index("SampleID")
    target = metadata.index.to_series().str.contains(r"^(?:9_|10_|3_|4_)", regex=True)
    metadata = metadata.loc[target, ["Group"]]
    metadata["Group"] = _categorical(metadata["Group"], ("DMSO", "DMSO_Serum_starvation"))
    samples = [sample for sample in metadata.index if sample in raw.columns]
    counts = raw.loc[:, samples].T
    metadata = metadata.loc[samples]
    result = run_deseq2_model(
        counts=counts,
        metadata=metadata,
        design="~Group",
        contrasts={
            "combo_vs_dmso": ("Group", "Cisplatin_IC50_CBD_IC50", "DMSO"),
        },
        source_files=[counts_path, metadata_path],
        cache_namespace="cisplatin_cbd_combo_group_v1",
        artifact_context=artifact_context,
    )
    _extend_contract(
        result,
        analysis_subset="combination and DMSO sample identifiers matching 9_, 10_, 3_, or 4_",
        prefilter="retain genes with count > 10 in at least one sample before treatment subsetting",
        prefilter_source="dataset_adapter_rule",
    )
    result["files"] = [str(counts_path), str(metadata_path)]
    result["_artifact_snapshot"] = archive_snapshot(artifact_context)
    if cache_writes_allowed("rnaseq_adapter"):
        _ADAPTER_CACHE[cache_key] = result
    return result


def knockdown_replicate_analysis(paths: Sequence[Path], *, artifact_context: Any = None) -> Dict[str, Any]:
    counts_path = _named(paths, "count")
    if not counts_path:
        raise ValueError("A count.csv table is required.")
    cache_key = _adapter_key("knockdown_replicates", [counts_path])
    if cache_reads_allowed("rnaseq_adapter") and cache_key in _ADAPTER_CACHE and restore_snapshot(artifact_context, _ADAPTER_CACHE[cache_key].get("_artifact_snapshot")):
        return _ADAPTER_CACHE[cache_key]
    genes_by_samples = pd.read_csv(counts_path, index_col=0, low_memory=False)
    genes_by_samples = genes_by_samples.loc[(genes_by_samples > 10).sum(axis=1).gt(0)]
    metadata = pd.DataFrame(
        {
            "condition": ["WT"] * 3 + ["KD"] * 3,
        },
        index=genes_by_samples.columns.astype(str),
    )
    metadata["condition"] = _categorical(metadata["condition"], ("KD", "WT"))

    models: Dict[str, Dict[str, Any]] = {}
    for name, sample_ids in {
        "all_replicates": list(genes_by_samples.columns.astype(str)),
        "without_third_replicates": ["KL1", "KL2", "WL1", "WL2"],
    }.items():
        samples = [sample for sample in sample_ids if sample in genes_by_samples.columns]
        models[name] = run_deseq2_model(
            counts=genes_by_samples.loc[:, samples].T,
            metadata=metadata.loc[samples],
            design="~condition",
            contrasts={"wt_vs_kd": ("condition", "WT", "KD")},
            shrink_coefficients={"wt_vs_kd": "condition[T.WT]"},
            source_files=[counts_path],
            cache_namespace=f"ube2m_{name}_v1",
            artifact_context=artifact_context,
        )
        _extend_contract(
            models[name],
            analysis_subset=name,
            prefilter="retain genes with count > 10 in at least one sample",
            prefilter_source="dataset_adapter_rule",
            excluded_samples=["KL3", "WL3"] if name == "without_third_replicates" else [],
            exclusion_source="explicit_user" if name == "without_third_replicates" else "none",
        )
    result = {"models": models, "files": [str(counts_path)]}
    result["_artifact_snapshot"] = archive_snapshot(artifact_context)
    if cache_writes_allowed("rnaseq_adapter"):
        _ADAPTER_CACHE[cache_key] = result
    return result
