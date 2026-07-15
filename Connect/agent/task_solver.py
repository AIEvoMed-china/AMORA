"""Constrained task solving helpers for Gene2DiseaseTools Agent.

This module sits after the read-only understanding layer. It does not execute
arbitrary code, read answer keys, or assume a BixBench-only layout. It solves
small deterministic tasks when the answer can be derived from local files with
Gene2DiseaseTools-supported table operations, and marks the rest explicitly as
unsupported with the missing requirement.
"""

from __future__ import annotations

import json
import math
import os
import re
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import pandas as pd

from .task_understanding import (
    assess_task_feasibility,
    extract_task_intent,
    inspect_task_bundle,
    inspect_task_collection,
    is_answer_key_path,
)

try:
    from Connect.function.pca_variance import (
        compute_pc1_variance_percent,
        infer_expression_log_state,
        resolve_pca_transform_from_intent_and_profile,
        sample_order_from_metadata_table,
    )
except Exception:  # pragma: no cover - supports running with Connect on sys.path.
    from function.pca_variance import (  # type: ignore
        compute_pc1_variance_percent,
        infer_expression_log_state,
        resolve_pca_transform_from_intent_and_profile,
        sample_order_from_metadata_table,
    )


SUPPORTED_STATUS = "answered"
UNSUPPORTED_STATUS = "unsupported"
ERROR_STATUS = "error"


def _as_path(value: Any) -> Path:
    if value in (None, ""):
        raise ValueError("A task path is required.")
    return Path(os.path.normpath(str(value).strip().strip('"').strip("'")))


def _norm_text(value: Any) -> str:
    return str(value or "").strip()


def _lower(value: Any) -> str:
    return _norm_text(value).lower()


def _clean_question_text(bundle: Dict[str, Any], user_request: str = "") -> str:
    parts = []
    preview = bundle.get("question_preview") or bundle.get("task_text_preview") or ""
    if preview:
        parts.append(str(preview))
    if user_request:
        parts.append(str(user_request))
    return "\n\n".join(parts).strip()


def _safe_float(value: Any) -> Optional[float]:
    try:
        if pd.isna(value):
            return None
        return float(value)
    except Exception:
        return None


def _format_number(value: Any, digits: Optional[int] = None, sigfigs: Optional[int] = None) -> str:
    numeric = _safe_float(value)
    if numeric is None:
        return str(value)
    if sigfigs:
        return f"{numeric:.{sigfigs}g}"
    if digits is not None:
        return f"{numeric:.{digits}f}"
    if abs(numeric) >= 1000 or (numeric != 0 and abs(numeric) < 0.001):
        return f"{numeric:.6g}"
    return f"{numeric:.6f}".rstrip("0").rstrip(".")


def _table_paths(bundle: Dict[str, Any]) -> List[Path]:
    paths: List[Path] = []
    for item in bundle.get("data_files") or []:
        path = item.get("path") if isinstance(item, dict) else item
        if not path:
            continue
        try:
            p = _as_path(path)
        except Exception:
            continue
        if p.exists() and p.is_file() and not is_answer_key_path(p):
            paths.append(p)
    return paths


def _read_table(path: Path, *, sheet_name: Optional[str] = None, nrows: Optional[int] = None) -> pd.DataFrame:
    suffix = path.suffix.lower()
    if suffix in {".xlsx", ".xls"}:
        return pd.read_excel(path, sheet_name=sheet_name or 0, nrows=nrows)
    if suffix == ".tsv":
        return pd.read_csv(path, sep="\t", nrows=nrows)
    if suffix == ".gmt":
        return pd.read_csv(path, sep="\t", header=None, nrows=nrows)
    return pd.read_csv(path, nrows=nrows)


def _iter_tables(paths: Iterable[Path]) -> Iterable[Tuple[Path, str, pd.DataFrame]]:
    for path in paths:
        suffix = path.suffix.lower()
        try:
            if suffix in {".xlsx", ".xls"}:
                excel = pd.ExcelFile(path)
                for sheet in excel.sheet_names:
                    try:
                        yield path, sheet, pd.read_excel(path, sheet_name=sheet)
                    except Exception:
                        continue
            else:
                yield path, "", _read_table(path)
        except Exception:
            continue


def _find_column(columns: Iterable[Any], candidates: Iterable[str]) -> Optional[str]:
    lowered = {str(col).strip().lower(): str(col) for col in columns}
    for cand in candidates:
        key = cand.strip().lower()
        if key in lowered:
            return lowered[key]
    for col in columns:
        text = str(col).strip().lower()
        if any(cand.strip().lower() in text for cand in candidates):
            return str(col)
    return None


def _find_exact_column(columns: Iterable[Any], candidates: Iterable[str]) -> Optional[str]:
    lowered = {str(col).strip().lower(): str(col) for col in columns}
    for cand in candidates:
        key = cand.strip().lower()
        if key in lowered:
            return lowered[key]
    return None


def _find_gene_row(df: pd.DataFrame, gene: str) -> Optional[pd.Series]:
    gene_upper = gene.upper()
    gene_cols = [
        col for col in df.columns
        if str(col).strip().lower() in {"gene", "gene_name", "gene symbol", "genesymbol", "symbol", "hgnc symbol", "gene_id", "protein"}
    ]
    for col in gene_cols:
        values = df[col].astype(str).str.upper().str.strip()
        exact = df[values == gene_upper]
        if not exact.empty:
            return exact.iloc[0]
        contains = df[values.str.contains(rf"\b{re.escape(gene_upper)}\b", regex=True, na=False)]
        if not contains.empty:
            return contains.iloc[0]
    return None


def _extract_gene_symbol(question: str) -> Optional[str]:
    upper = question.upper()
    known = re.findall(r"\b[A-Z][A-Z0-9]{1,9}\b", upper)
    skip = {
        "PCA", "KEGG", "GSEA", "GSVA", "DEG", "DEGS", "DGE", "DGES",
        "RNA", "DNA", "CBD", "DMSO", "FC", "FDR", "PC", "PC1", "LOG2",
        "TASK", "BIXBENCH", "BASED", "WHAT", "WHEN", "WHERE", "WHICH",
        "HOW", "MANY", "AFTER", "USING", "USE", "USED", "DATA", "ROUND",
        "YOUR", "ANSWER", "SAMPLE", "SAMPLES", "NORMAL", "TUMOR",
        "PROTEOMIC", "PROTEOMICS", "BETWEEN", "COMPARE", "COMPARING",
        "VALUE", "VALUES", "PLACE", "PLACES", "ACCORDING",
    }
    candidates: List[Tuple[int, str]] = []
    for token in known:
        if token in skip or token.startswith("BIX"):
            continue
        if re.fullmatch(r"Q\d+", token):
            continue
        if len(re.sub(r"[^A-Z]", "", token)) < 2:
            continue
        score = 0
        if any(ch.isdigit() for ch in token):
            score += 4
        if len(token) <= 6:
            score += 2
        if token.endswith(("ASE", "IN", "OR")):
            score += 1
        candidates.append((score, token))
    if not candidates:
        return None
    candidates.sort(key=lambda item: (-item[0], known.index(item[1])))
    return candidates[0][1]


def _solve_gene_table_lookup(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    task_intent = extract_task_intent(question)
    intent_genes = ((task_intent.get("target_entities") or {}).get("genes_or_proteins") or [])
    gene = str(intent_genes[0]).strip() if intent_genes else _extract_gene_symbol(question)
    if not gene:
        return None
    lower = question.lower()
    metric_name = str(((task_intent.get("primary_metric") or {}).get("name") or "")).strip()
    wants_adjusted_pvalue = metric_name == "adjusted_pvalue"
    wants_pvalue = metric_name == "pvalue"
    wants_log2fc = metric_name == "log2_fold_change"
    wants_normal = metric_name == "normal_level"
    wants_tumor = metric_name == "tumor_level"
    wants_fc = metric_name == "fold_change"
    if metric_name in ("", "unspecified"):
        wants_adjusted_pvalue = bool(
            re.search(r"\b(adjusted|adj\.?|padj|fdr|q[-\s]?value)\b", lower)
        ) and bool(re.search(r"\bp[-\s]?value\b|\bpvalue\b|\bp\.?val\b|padj|fdr|q[-\s]?value", lower))
        wants_pvalue = bool(
            re.search(r"\bp[-\s]?value\b|\bpvalue\b|\bp\.?val\b", lower)
        ) and not wants_adjusted_pvalue
        wants_log2fc = "log2" in lower and ("fold" in lower or "fc" in lower)
        wants_normal = "normal" in lower and bool(re.search(r"\b(base|basal|levels?)\b", lower))
        wants_tumor = "tumor" in lower and bool(re.search(r"\b(levels?|abundance)\b", lower))
        wants_fc = ("fold change" in lower or "fc" in lower or "ratio" in lower) and not wants_log2fc
    if not (wants_adjusted_pvalue or wants_pvalue or wants_log2fc or wants_normal or wants_tumor or wants_fc):
        return None

    tables = list(_iter_tables(_table_paths(bundle)))
    if "proteomic" in lower or "proteomics" in lower or "protein" in lower:
        tables.sort(key=lambda item: (0 if "protein" in item[0].name.lower() or "proteom" in item[0].name.lower() else 1, item[0].name))

    for path, sheet, df in tables:
        if df.empty:
            continue
        row = _find_gene_row(df, gene)
        if row is None:
            continue

        if wants_adjusted_pvalue:
            col = _find_exact_column(
                df.columns,
                [
                    "adj.Pval", "adj.P.Val", "adj.P.Value", "adj_pval", "adj_p_value",
                    "padj", "FDR", "qvalue", "q.value", "adjusted p-value", "adjusted p value",
                ],
            )
            if not col:
                col = _find_column(
                    df.columns,
                    [
                        "adj.Pval", "adj.P.Val", "adj.P.Value", "adjusted p-value",
                        "adjusted p value", "adjusted p", "padj", "FDR", "qvalue", "q.value",
                    ],
                )
            if col:
                answer = _format_number(row[col])
                return _answered(
                    answer=answer,
                    method="table_lookup_gene_adjusted_pvalue",
                    evidence=f"{gene} found in {path.name}" + (f" / sheet {sheet}" if sheet else "") + f"; column {col}={answer}.",
                    files=[str(path)],
                    details={"gene": gene, "column": col, "sheet": sheet, "task_intent": task_intent},
                )

        if wants_pvalue:
            col = _find_exact_column(
                df.columns,
                ["p.value", "P.Value", "pvalue", "PValue", "p-value", "p value", "pval", "Pval"],
            )
            if not col:
                col = _find_column(df.columns, ["p.value", "pvalue", "p-value", "p value", "pval"])
            if col:
                answer = _format_number(row[col])
                return _answered(
                    answer=answer,
                    method="table_lookup_gene_pvalue",
                    evidence=f"{gene} found in {path.name}" + (f" / sheet {sheet}" if sheet else "") + f"; column {col}={answer}.",
                    files=[str(path)],
                    details={"gene": gene, "column": col, "sheet": sheet, "task_intent": task_intent},
                )

        if wants_log2fc:
            col = _find_column(df.columns, ["log2FC", "log2 fold change", "log2_fold_change", "logFC"])
            if col:
                answer = _format_number(row[col], digits=2 if "rounded to 2" in lower or "2 decimal" in lower else None)
                return _answered(
                    answer=answer,
                    method="table_lookup_gene_log2fc",
                    evidence=f"{gene} found in {path.name}" + (f" / sheet {sheet}" if sheet else "") + f"; column {col}={answer}.",
                    files=[str(path)],
                    details={"gene": gene, "column": col, "sheet": sheet, "task_intent": task_intent},
                )

        if wants_normal:
            col = _find_column(df.columns, ["Normal", "normal", "base normal", "control"])
            if col:
                answer = _format_number(row[col], sigfigs=3 if "3 significant" in lower or "3 sig" in lower else None)
                return _answered(
                    answer=answer,
                    method="table_lookup_gene_normal_level",
                    evidence=f"{gene} found in {path.name}" + (f" / sheet {sheet}" if sheet else "") + f"; column {col}={answer}.",
                    files=[str(path)],
                    details={"gene": gene, "column": col, "sheet": sheet, "task_intent": task_intent},
                )

        if wants_tumor:
            col = _find_column(df.columns, ["Tumor", "tumor", "case", "disease"])
            if col:
                answer = _format_number(row[col], sigfigs=3 if "3 significant" in lower or "3 sig" in lower else None)
                return _answered(
                    answer=answer,
                    method="table_lookup_gene_tumor_level",
                    evidence=f"{gene} found in {path.name}" + (f" / sheet {sheet}" if sheet else "") + f"; column {col}={answer}.",
                    files=[str(path)],
                    details={"gene": gene, "column": col, "sheet": sheet, "task_intent": task_intent},
                )

        if wants_fc:
            col = _find_exact_column(df.columns, ["FC", "fold change", "Ratio", "ratio"])
            if not col:
                col = _find_column(
                    [col_name for col_name in df.columns if "log2" not in str(col_name).lower() and "logfc" not in str(col_name).lower()],
                    ["FC", "fold change", "Ratio", "ratio"],
                )
            if col:
                answer = _format_number(row[col])
                return _answered(
                    answer=answer,
                    method="table_lookup_gene_fold_change",
                    evidence=f"{gene} found in {path.name}" + (f" / sheet {sheet}" if sheet else "") + f"; column {col}={answer}.",
                    files=[str(path)],
                    details={"gene": gene, "column": col, "sheet": sheet, "task_intent": task_intent},
                )
    return None


def _looks_like_expression_matrix(df: pd.DataFrame) -> bool:
    if df.shape[0] < 3 or df.shape[1] < 4:
        return False
    numeric = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce")
    numeric_cols = numeric.notna().mean(axis=0) > 0.8
    return int(numeric_cols.sum()) >= 3


def _metadata_sample_order(paths: Iterable[Path]) -> List[str]:
    for path, _sheet, df in _iter_tables(paths):
        name = path.name.lower()
        columns = {str(col).strip().lower() for col in df.columns}
        if "meta" not in name and not columns.intersection({"sample", "sample_id", "sampleid", "projid"}):
            continue
        order = sample_order_from_metadata_table(df)
        if len(order) >= 2:
            return order
    return []


def _expression_table_candidates(paths: Iterable[Path]) -> List[Tuple[int, Path, str, pd.DataFrame]]:
    candidates: List[Tuple[int, Path, str, pd.DataFrame]] = []
    for path, sheet, df in _iter_tables(paths):
        if df.empty or "meta" in path.name.lower():
            continue
        if not _looks_like_expression_matrix(df):
            continue
        numeric = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce")
        numeric_col_count = int((numeric.notna().mean(axis=0) > 0.8).sum())
        score = int(df.shape[0]) * max(numeric_col_count, 1)
        first_col = str(df.columns[0]).strip().lower() if len(df.columns) else ""
        if first_col in {"gene", "genes", "gene_id", "gene_name", "symbol", "feature"}:
            score += 1_000_000
        if any(token in path.name.lower() for token in ("expr", "exp", "genexp", "expression", "matrix")):
            score += 500_000
        candidates.append((score, path, sheet, df))
    candidates.sort(key=lambda item: item[0], reverse=True)
    return candidates


def _solve_pca_pc1(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.lower()
    if "pca" not in lower and "principal component" not in lower:
        return None
    paths = _table_paths(bundle)
    for path, sheet, df in _iter_tables(paths):
        if df.empty:
            continue
        pc1_var_col = _find_column(
            df.columns,
            [
                "PC1_variance_percent", "pc1_variance_percent",
                "PC1 variance percent", "PC1 variance", "PC1_explained_variance_percent",
            ],
        )
        pc1_col = _find_column(df.columns, ["PC1", "pc1"])
        pc2_col = _find_column(df.columns, ["PC2", "pc2"])
        if pc1_var_col and pc1_col and pc2_col:
            values = pd.to_numeric(df[pc1_var_col], errors="coerce").dropna()
            if not values.empty:
                answer = _format_number(values.iloc[0])
                return _answered(
                    answer=answer,
                    method="pca_pc1_variance_from_software_pca_plot_data",
                    evidence=(
                        f"Read PC1 variance from software-generated PCA plot table {path.name}"
                        + (f" / sheet {sheet}" if sheet else "")
                        + f"; column {pc1_var_col}={answer}."
                    ),
                    files=[str(path)],
                    details={
                        "pca_plot_file": str(path),
                        "sheet": sheet,
                        "pc1_column": pc1_col,
                        "pc2_column": pc2_col,
                        "variance_column": pc1_var_col,
                        "software_boundary": "read/display PCA variance already generated for PCA Plot; no separate PCA/SVD calculation was run by the task solver",
                    },
                )

    expression_candidates = _expression_table_candidates(paths)
    if not expression_candidates:
        return _unsupported(
            reason=(
                "The task asks for PCA explained variance, but no expression matrix or PCA plot table "
                "was detected among the supplied files."
            ),
            method="pca_variance_input_not_found",
            evidence=(
                "Task text mentions PCA/principal component and asks for an explained-variance numeric answer; "
                "no PCA plot table with PC1_variance_percent/PC2_variance_percent and no expression matrix were found."
            ),
            files=[str(path) for path in paths],
        )

    _, expression_path, sheet, expression_df = expression_candidates[0]
    sample_order = _metadata_sample_order(paths)
    task_intent = extract_task_intent(question)
    pca_intent = task_intent.get("pca") or {}
    preprocessing = pca_intent.get("preprocessing") or {}
    denominator_intent = pca_intent.get("variance_denominator") or {}
    transform = str(preprocessing.get("apply_transform") or "raw")
    denominator = str(denominator_intent.get("mode") or "all")
    top_n = int(denominator_intent.get("top_n") or 5)
    scale_profile = infer_expression_log_state(expression_df, sample_order=sample_order)
    transform_resolution = resolve_pca_transform_from_intent_and_profile(preprocessing, scale_profile)
    resolved_transform = str(transform_resolution.get("resolved_transform") or transform)
    details: Dict[str, Any] = {
        "expression_file": str(expression_path),
        "sheet": sheet,
        "task_intent": task_intent,
        "input_transform_state": preprocessing.get("input_state", "as_provided"),
        "input_scale": preprocessing.get("input_scale", "unspecified"),
        "requested_transform": transform,
        "applied_transform": resolved_transform,
        "expression_scale_profile": scale_profile,
        "transform_resolution": transform_resolution,
        "transform_reason": preprocessing.get("reason", ""),
        "variance_denominator_reason": denominator_intent.get("reason", ""),
        "sample_order_source": "metadata" if sample_order else "expression_columns",
    }

    try:
        selected = compute_pc1_variance_percent(
            expression_df,
            transform=resolved_transform,
            denominator=denominator,
            top_n=top_n,
            sample_order=sample_order,
        )
        details["pca_variance"] = selected
        method = "pca_pc1_variance_gene2disease_builtin"
        evidence_suffix = (
            f"input_state={preprocessing.get('input_state', 'as_provided')}; "
            f"applied_transform={selected.get('transform')}; denominator={selected.get('denominator')}; "
            f"PC1={_format_number(selected.get('pc1_variance_percent'), digits=2)}%. "
            f"Data log profile={scale_profile.get('inferred_state')} ({scale_profile.get('confidence')}); "
            f"transform_resolution={transform_resolution.get('consistency')}. "
            f"Transform interpretation: {preprocessing.get('reason', '')} "
            f"Denominator interpretation: {denominator_intent.get('reason', '')}"
        )

        answer = _format_number(selected.get("pc1_variance_percent"), digits=2)
        return _answered(
            answer=answer,
            method=method,
            evidence=(
                f"Gene2DiseaseTools built-in PCA variance utility used {expression_path.name}"
                + (f" / sheet {sheet}" if sheet else "")
                + f"; {evidence_suffix}"
            ),
            files=[str(expression_path)],
            details=details,
        )
    except Exception as exc:
        return _unsupported(
            reason=f"PCA variance calculation failed in the Gene2DiseaseTools PCA utility: {exc}",
            method="pca_variance_calculation_failed",
            evidence=f"Expression matrix candidate was {expression_path}.",
            files=[str(expression_path)],
        )


def _detect_external_enrichment_gap(question: str, bundle: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    lower = question.lower()
    if not any(term in lower for term in ("gseapy", "kegg", "reactome", "pathway enrichment", "enrichment")):
        return None
    paths = _table_paths(bundle)
    has_local_gene_set = any(path.suffix.lower() == ".gmt" or "reactomepathways" in path.name.lower() for path in paths)
    if "refseq" in lower and has_local_gene_set:
        reason = "local gene-set mapping is present, but the task requires RefSeq-to-gene-symbol conversion that is not bundled locally."
    elif "gseapy" in lower or "kegg" in lower or "reactome_2022" in lower or "kegg_2019" in lower:
        reason = "the task requires an external gseapy gene-set library or DESeq2/lfc-shrinkage workflow that is not available in the constrained local solver."
    elif has_local_gene_set:
        reason = "local gene sets were detected, but this solver has no unambiguous gene-ID mapping and enrichment direction rule for this task."
    else:
        reason = "no local GMT/pathway membership file was detected for the requested enrichment analysis."
    return _unsupported(
        reason=reason,
        method="external_or_unmapped_pathway_enrichment",
        evidence="The task was understood, but a reproducible local pathway membership and ID mapping are required before computing the final enrichment answer.",
        files=[str(path) for path in paths],
    )


def _answered(*, answer: str, method: str, evidence: str, files: List[str], details: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    return {
        "status": SUPPORTED_STATUS,
        "answer": str(answer),
        "method": method,
        "evidence": evidence,
        "files_used": files,
        "details": details or {},
        "limitations": [],
    }


def _unsupported(*, reason: str, method: str = "", evidence: str = "", files: Optional[List[str]] = None) -> Dict[str, Any]:
    return {
        "status": UNSUPPORTED_STATUS,
        "answer": "",
        "method": method or "unsupported_in_current_gene2disease_tool_space",
        "evidence": evidence,
        "files_used": files or [],
        "details": {},
        "limitations": [reason],
    }


def solve_task_bundle(task_dir: Any, *, user_request: str = "") -> Dict[str, Any]:
    root = _as_path(task_dir)
    bundle = inspect_task_bundle(root, include_text_preview=True, max_text_chars=20000)
    question = _clean_question_text(bundle, user_request=user_request)
    task_id = root.name if root.is_dir() else root.parent.name

    try:
        solvers = (
            _solve_gene_table_lookup,
            _solve_pca_pc1,
            _detect_external_enrichment_gap,
        )
        solved = None
        for solver in solvers:
            solved = solver(question, bundle)
            if solved:
                break
        if not solved:
            feasibility = assess_task_feasibility(question_text=question, task_dir=str(root))
            solved = _unsupported(
                reason=(
                    "No deterministic local solver matched this request. "
                    "The task may require an unsupported statistical workflow, external database, "
                    "custom code, or a user-specified interpretation rule."
                ),
                method="no_matching_local_solver",
                evidence=f"Recommended tools from understanding layer: {', '.join(feasibility.get('recommended_tools') or [])}.",
                files=[item.get("path", "") for item in bundle.get("data_files") or [] if item.get("path")],
            )
    except Exception as exc:
        solved = {
            "status": ERROR_STATUS,
            "answer": "",
            "method": "solver_exception",
            "evidence": "",
            "files_used": [],
            "details": {"error": str(exc)},
            "limitations": [str(exc)],
        }

    solved.update(
        {
            "task_id": task_id,
            "task_dir": str(root),
            "primary_instruction_file": bundle.get("primary_instruction_file") or bundle.get("question_file", ""),
            "question_excerpt": question[:1200],
            "data_file_count": len(bundle.get("data_files") or []),
            "read_answer_keys": False,
        }
    )
    return solved


def _records_to_frame(records: List[Dict[str, Any]]) -> pd.DataFrame:
    rows = []
    for item in records:
        rows.append(
            {
                "task_id": item.get("task_id", ""),
                "status": item.get("status", ""),
                "answer": item.get("answer", ""),
                "method": item.get("method", ""),
                "evidence": item.get("evidence", ""),
                "limitations": "; ".join(map(str, item.get("limitations") or [])),
                "primary_instruction_file": item.get("primary_instruction_file", ""),
                "data_file_count": item.get("data_file_count", 0),
                "files_used": "; ".join(map(str, item.get("files_used") or [])),
                "task_dir": item.get("task_dir", ""),
            }
        )
    return pd.DataFrame(rows)


def _write_outputs(result: Dict[str, Any], output_dir: Any) -> List[str]:
    out = _as_path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    records = result.get("tasks") or []
    df = _records_to_frame(records)
    files: List[str] = []

    csv_path = out / "task_answers.csv"
    df.to_csv(csv_path, index=False, encoding="utf-8-sig")
    files.append(str(csv_path))

    json_path = out / "task_answers.json"
    json_path.write_text(json.dumps(result, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    files.append(str(json_path))

    txt_path = out / "task_answers.txt"
    lines = [
        "Gene2DiseaseTools Agent Task Answers",
        "====================================",
        "",
        f"Task root: {result.get('task_root', '')}",
        f"Task count: {result.get('task_count', 0)}",
        f"Answered: {result.get('answered_count', 0)}",
        f"Unsupported: {result.get('unsupported_count', 0)}",
        f"Errors: {result.get('error_count', 0)}",
        "",
    ]
    for item in records:
        lines.extend(
            [
                f"[{item.get('status', '')}] {item.get('task_id', '')}",
                f"Answer: {item.get('answer', '') or '(not computed)'}",
                f"Method: {item.get('method', '')}",
                f"Evidence: {item.get('evidence', '')}",
                f"Limitations: {'; '.join(map(str, item.get('limitations') or [])) or '(none)'}",
                "",
            ]
        )
    txt_path.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
    files.append(str(txt_path))

    try:
        xlsx_path = out / "task_answers.xlsx"
        with pd.ExcelWriter(xlsx_path) as writer:
            df.to_excel(writer, index=False, sheet_name="answers")
        files.append(str(xlsx_path))
    except Exception:
        pass

    return files


def solve_task_collection(
    task_root: Any,
    *,
    user_request: str = "",
    output_dir: Any = "",
    max_tasks: int = 500,
    max_files_per_task: int = 300,
) -> Dict[str, Any]:
    root = _as_path(task_root)
    collection = inspect_task_collection(
        root,
        max_tasks=max_tasks,
        max_files_per_task=max_files_per_task,
        include_text_preview=True,
        max_text_chars=4000,
    )
    task_dirs = [task.get("task_dir") for task in collection.get("tasks") or [] if task.get("task_dir")]
    if not task_dirs and root.exists():
        task_dirs = [str(root)]

    records = [solve_task_bundle(task_dir, user_request=user_request) for task_dir in task_dirs]
    answered_count = sum(1 for item in records if item.get("status") == SUPPORTED_STATUS)
    unsupported_count = sum(1 for item in records if item.get("status") == UNSUPPORTED_STATUS)
    error_count = sum(1 for item in records if item.get("status") == ERROR_STATUS)

    result: Dict[str, Any] = {
        "status": "ok",
        "task_root": str(root),
        "task_count": len(records),
        "answered_count": answered_count,
        "unsupported_count": unsupported_count,
        "error_count": error_count,
        "tasks": records,
        "collection_inventory": collection,
        "execution_boundary": (
            "Solved tasks only when local deterministic table lookup or mapping operations were sufficient. "
            "PCA explained-variance calculations are performed only through the built-in "
            "Gene2DiseaseTools PCA variance utility when the task explicitly asks for that metric. "
            "No answer-key/solution files were read. Unsupported tasks are explicitly labeled."
        ),
        "files": [],
    }
    if output_dir:
        result["files"] = _write_outputs(result, output_dir)
    return result


def _find_task_answers_file(search_root: Path) -> Optional[Path]:
    if search_root.is_file() and search_root.name.lower() == "task_answers.csv":
        return search_root
    if not search_root.exists():
        return None
    candidates: List[Path] = []
    try:
        candidates.extend(search_root.rglob("task_answers.csv"))
    except OSError:
        pass
    if not candidates:
        return None
    candidates.sort(key=lambda path: path.stat().st_mtime if path.exists() else 0, reverse=True)
    return candidates[0]


def _load_task_answers(answers_file: Any) -> pd.DataFrame:
    path = _as_path(answers_file)
    if not path.exists() or not path.is_file():
        raise ValueError(f"task_answers.csv does not exist: {path}")
    if path.suffix.lower() == ".xlsx":
        return pd.read_excel(path)
    return pd.read_csv(path)


def _infer_task_root_from_answers(df: pd.DataFrame, answers_path: Path) -> Optional[Path]:
    task_ids = {str(value).strip() for value in df.get("task_id", []) if str(value).strip()}
    task_dirs: List[Path] = []
    for column in ("task_dir", "primary_instruction_file"):
        if column not in df.columns:
            continue
        for value in df[column].dropna().astype(str).tolist():
            text = value.strip()
            if not text:
                continue
            path = _as_path(text)
            if column == "primary_instruction_file":
                path = path.parent
            task_dirs.append(path)
    if task_dirs:
        try:
            common = Path(os.path.commonpath([str(path) for path in task_dirs]))
        except ValueError:
            common = task_dirs[0]
        if common.name in task_ids:
            return common.parent
        return common

    # Fallback for manually supplied answer tables next to a collection root.
    parent = answers_path.parent
    for candidate in (parent, parent.parent, parent.parent.parent):
        if candidate.exists() and any((candidate / task_id / "answer_key.json").exists() for task_id in task_ids):
            return candidate
    return None


def _answer_key_value(data: Any) -> str:
    if isinstance(data, dict):
        for key in ("ideal_answer", "answer", "target", "gold", "expected"):
            if key in data:
                return str(data.get(key, ""))
        return json.dumps(data, ensure_ascii=False)
    return str(data)


def _write_answer_key_review_outputs(result: Dict[str, Any], output_dir: Any) -> List[str]:
    out = _as_path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    records = result.get("records") or []
    df = pd.DataFrame(records)
    files: List[str] = []

    csv_path = out / "answer_key_review.csv"
    df.to_csv(csv_path, index=False, encoding="utf-8-sig")
    files.append(str(csv_path))

    json_path = out / "answer_key_review.json"
    json_path.write_text(json.dumps(result, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    files.append(str(json_path))

    txt_path = out / "answer_key_review.txt"
    lines = [
        "Answer Key Review",
        "=================",
        "",
        f"Task root: {result.get('task_root', '')}",
        f"Answers file: {result.get('answers_file', '')}",
        f"Reviewed records: {len(records)}",
        "",
    ]
    for item in records:
        lines.extend(
            [
                f"{item.get('task_id', '')}",
                f"Predicted: {item.get('predicted_answer', '')}",
                f"Ideal: {item.get('ideal_answer', '')}",
                f"Answer key: {item.get('answer_key_file', '')}",
                "",
            ]
        )
    txt_path.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")
    files.append(str(txt_path))

    try:
        xlsx_path = out / "answer_key_review.xlsx"
        with pd.ExcelWriter(xlsx_path) as writer:
            df.to_excel(writer, index=False, sheet_name="answer_keys")
        files.append(str(xlsx_path))
    except Exception:
        pass

    return files


def inspect_answer_keys_for_solved_tasks(
    task_root: Any,
    *,
    answers_file: Any = "",
    output_dir: Any = "",
    status_filter: str = "answered",
) -> Dict[str, Any]:
    """Read answer keys for already solved/evaluated tasks when explicitly requested."""

    root_text = str(task_root or "").strip()
    root: Optional[Path] = _as_path(root_text) if root_text else None
    answers_path: Optional[Path]
    if answers_file:
        answers_path = _as_path(answers_file)
    else:
        answers_path = _find_task_answers_file(root) if root is not None and root.exists() else None
    if answers_path is None:
        raise ValueError("Could not find task_answers.csv. Run solve_task_collection first or provide answers_file.")

    df = _load_task_answers(answers_path)
    if "task_id" not in df.columns:
        raise ValueError(f"task_answers file has no task_id column: {answers_path}")

    if root is None or not root.exists() or not root.is_dir():
        inferred_root = _infer_task_root_from_answers(df, answers_path)
        if inferred_root is not None:
            root = inferred_root
    if root is None or not root.exists() or not root.is_dir():
        raise ValueError(f"Task root does not exist and could not be inferred from task_answers: {root}")

    if status_filter and "status" in df.columns:
        df = df[df["status"].astype(str).str.lower() == str(status_filter).lower()]

    records: List[Dict[str, Any]] = []
    for _, row in df.iterrows():
        task_id = str(row.get("task_id", "")).strip()
        if not task_id:
            continue
        key_path = root / task_id / "answer_key.json"
        if not key_path.exists() and root.name == task_id:
            key_path = root / "answer_key.json"
        key_data: Any = {}
        key_error = ""
        if key_path.exists() and key_path.is_file():
            try:
                key_data = json.loads(key_path.read_text(encoding="utf-8-sig"))
            except Exception as exc:
                key_error = str(exc)
        else:
            key_error = f"answer_key.json not found for {task_id}"
        records.append(
            {
                "task_id": task_id,
                "status": str(row.get("status", "")),
                "predicted_answer": str(row.get("answer", "")),
                "ideal_answer": _answer_key_value(key_data) if not key_error else "",
                "answer_key_file": str(key_path) if key_path.exists() else "",
                "answer_key_error": key_error,
                "answer_key_json": json.dumps(key_data, ensure_ascii=False) if key_data else "",
            }
        )

    result: Dict[str, Any] = {
        "status": "ok",
        "task_root": str(root),
        "answers_file": str(answers_path),
        "status_filter": status_filter,
        "record_count": len(records),
        "records": records,
        "purpose": "Review official answer_key.json files for tasks that already have computed task_answers rows.",
        "files": [],
    }
    if output_dir:
        result["files"] = _write_answer_key_review_outputs(result, output_dir)
    return result
