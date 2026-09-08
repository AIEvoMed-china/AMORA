"""Disposable process entry point for memory-heavy GSEA/ORA collections.

The GUI/Agent writes one trusted pickle job, launches this module, and reads a
compact result payload after the process exits.  GSEApy's full report, ranking,
GMT and running-score images are written directly to the requested output
directory, so process isolation changes memory lifetime rather than outputs.
"""

from __future__ import annotations

import argparse
import csv
import faulthandler
import json
import os
import pickle
import re
import sys
import time
import traceback
from typing import Any, Dict, Mapping


def _atomic_write_json(path: str, payload: Mapping[str, Any]) -> None:
    target = os.path.abspath(path)
    os.makedirs(os.path.dirname(target), exist_ok=True)
    temp_path = target + ".tmp"
    with open(temp_path, "w", encoding="utf-8") as handle:
        json.dump(dict(payload), handle, ensure_ascii=False, indent=2)
    os.replace(temp_path, target)


def _atomic_write_pickle(path: str, payload: Any) -> None:
    target = os.path.abspath(path)
    os.makedirs(os.path.dirname(target), exist_ok=True)
    temp_path = target + ".tmp"
    with open(temp_path, "wb") as handle:
        pickle.dump(payload, handle, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(temp_path, target)


def _compact_gsea_results(results: Any) -> Dict[str, Dict[str, Any]]:
    """Drop only transient running arrays after all original plots are saved."""
    if not isinstance(results, dict):
        raise RuntimeError("GSEApy did not return a pathway result dictionary.")
    fields = (
        "es",
        "nes",
        "pval",
        "fdr",
        "fwerp",
        "tag %",
        "gene %",
        "lead_genes",
        "matched_genes",
    )
    compact: Dict[str, Dict[str, Any]] = {}
    for term, raw in results.items():
        if not isinstance(raw, dict):
            continue
        row: Dict[str, Any] = {}
        for field in fields:
            if field not in raw:
                continue
            value = raw[field]
            if hasattr(value, "item"):
                try:
                    value = value.item()
                except Exception:
                    pass
            if isinstance(value, tuple):
                value = list(value)
            row[field] = value
        compact[str(term)] = row
    return compact


def _run_gsea(payload: Mapping[str, Any]) -> Dict[str, Dict[str, Any]]:
    import matplotlib

    matplotlib.use("Agg", force=True)
    import pandas as pd
    import gseapy as gp

    output_dir = os.path.abspath(str(payload["output_dir"]))
    os.makedirs(output_dir, exist_ok=True)
    rank = pd.Series(
        [float(value) for value in payload["rank_values"]],
        index=[str(value) for value in payload["rank_names"]],
        dtype=float,
    )
    result = gp.prerank(
        rnk=rank,
        gene_sets=dict(payload["gene_sets"]),
        permutation_num=int(payload.get("permutation_num", 1000)),
        weight=float(payload.get("weight", 1.0)),
        min_size=int(payload.get("min_size", 15)),
        max_size=int(payload.get("max_size", 500)),
        outdir=output_dir,
        format="png",
        graph_num=int(payload.get("graph_num", 20)),
        no_plot=False,
        threads=max(1, int(payload.get("threads", 1))),
        seed=int(payload.get("seed", 42)),
        verbose=True,
    )
    return _compact_gsea_results(getattr(result, "results", {}))


def _load_gmt_collection(gmt_file: str, collection: str) -> Dict[str, list]:
    try:
        from function.enrichment import infer_gene_set_collection
    except Exception:
        try:
            from Connect.function.enrichment import infer_gene_set_collection
        except Exception:
            from enrichment import infer_gene_set_collection
    last_error = None
    for encoding in ("utf-8-sig", "utf-8", "gbk", "latin-1"):
        gene_sets: Dict[str, list] = {}
        try:
            with open(gmt_file, "r", encoding=encoding) as handle:
                for line in handle:
                    parts = line.strip().split("\t")
                    if len(parts) < 3:
                        continue
                    term = parts[0].strip()
                    stable_id = parts[1].strip()
                    # Reactome_2022 GMT commonly embeds the stable ID in the
                    # pathway name and leaves the description field empty.
                    embedded = re.search(r"\b(R-[A-Z]{3}-\d+)\b", term, flags=re.IGNORECASE)
                    if embedded:
                        stable_id = embedded.group(1).upper()
                        term = term[:embedded.start()].strip() or term
                    if re.fullmatch(r"R-[A-Z]{3}-\d+", stable_id, flags=re.IGNORECASE):
                        term = f"{stable_id.upper()}|{term}"
                    if infer_gene_set_collection(term, default=collection) != collection:
                        continue
                    members = [value.strip() for value in parts[2:] if value.strip()]
                    if term and members:
                        gene_sets[term] = members
            return gene_sets
        except UnicodeDecodeError as exc:
            last_error = exc
    raise ValueError(f"Could not read GMT file encoding: {gmt_file}: {last_error}")


def _clean_gsea_gene_sets(raw_sets: Mapping[str, Any], rank_names, min_size: int, max_size: int):
    exact_lookup = {str(gene).strip(): str(gene).strip() for gene in rank_names if str(gene).strip()}
    lower_lookup = {gene.lower(): gene for gene in exact_lookup}
    cleaned = {}
    max_overlap = 0
    for term, raw_members in raw_sets.items():
        members = []
        seen = set()
        for raw_member in raw_members:
            text = str(raw_member or "").strip()
            if not text or text.lower() in ("nan", "none", "null"):
                continue
            for piece in re.split(r"[;,|/]\s*", text):
                piece = piece.strip()
                matched = exact_lookup.get(piece) or lower_lookup.get(piece.lower())
                if matched and matched not in seen:
                    members.append(matched)
                    seen.add(matched)
        max_overlap = max(max_overlap, len(members))
        if int(min_size) <= len(members) <= int(max_size):
            cleaned[str(term)] = members
    if not cleaned:
        raise ValueError(
            "No usable pathway sets remained after matching the GMT collection to the ranked table. "
            f"Checked {len(raw_sets)} sets; maximum matched members per pathway was {max_overlap}."
        )
    return cleaned


def _run_gsea_gmt(payload: Mapping[str, Any]) -> Dict[str, Dict[str, Any]]:
    import matplotlib

    matplotlib.use("Agg", force=True)
    import gseapy as gp
    import pandas as pd
    try:
        from function.enrichment import make_gseapy_safe_gene_sets
    except Exception:
        try:
            from Connect.function.enrichment import make_gseapy_safe_gene_sets
        except Exception:
            from enrichment import make_gseapy_safe_gene_sets

    rank_names = [str(value) for value in payload["rank_names"]]
    rank = pd.Series(
        [float(value) for value in payload["rank_values"]],
        index=rank_names,
        dtype=float,
    )
    raw_sets = _load_gmt_collection(str(payload["gmt_file"]), str(payload["collection"]))
    cleaned_sets = _clean_gsea_gene_sets(
        raw_sets,
        rank_names,
        int(payload.get("min_size", 15)),
        int(payload.get("max_size", 500)),
    )
    safe_sets, original_terms = make_gseapy_safe_gene_sets(cleaned_sets)
    output_dir = os.path.abspath(str(payload["output_dir"]))
    os.makedirs(output_dir, exist_ok=True)
    alias_path = os.path.join(output_dir, "gene_set_term_aliases.csv")
    with open(alias_path, "w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.writer(handle)
        writer.writerow(["safe_term", "original_term"])
        for safe_term, original_term in original_terms.items():
            writer.writerow([safe_term, original_term])

    result = gp.prerank(
        rnk=rank,
        gene_sets=safe_sets,
        permutation_num=int(payload.get("permutation_num", 1000)),
        weight=float(payload.get("weight", 1.0)),
        min_size=int(payload.get("min_size", 15)),
        max_size=int(payload.get("max_size", 500)),
        outdir=output_dir,
        format="png",
        graph_num=int(payload.get("graph_num", 20)),
        no_plot=False,
        threads=max(1, int(payload.get("threads", 1))),
        seed=int(payload.get("seed", 42)),
        verbose=True,
    )
    compact = _compact_gsea_results(getattr(result, "results", {}))
    for safe_term, row in compact.items():
        original_term = original_terms.get(safe_term, safe_term)
        row["original_term"] = original_term
        row["all_pathway_members"] = list(raw_sets.get(original_term, []))
        row["matched_pathway_members"] = list(cleaned_sets.get(original_term, []))
    return compact


def _load_ora_function():
    try:
        from function.enrichment import run_local_ora
    except Exception:
        try:
            from Connect.function.enrichment import run_local_ora
        except Exception:
            from enrichment import run_local_ora
    return run_local_ora


def _run_ora(payload: Mapping[str, Any]):
    run_local_ora = _load_ora_function()
    return run_local_ora(
        foreground_genes=payload["foreground_genes"],
        background_genes=payload["background_genes"],
        gene_sets=payload["gene_sets"],
        collection=str(payload["collection"]),
        direction=str(payload.get("direction", "all")),
        fdr_threshold=float(payload.get("fdr_threshold", 0.05)),
        min_size=int(payload.get("min_size", 2)),
        max_size=int(payload.get("max_size", 500)),
    )


def _run_ora_gmt(payload: Mapping[str, Any]):
    expanded_payload = dict(payload)
    expanded_payload["gene_sets"] = _load_gmt_collection(
        str(payload["gmt_file"]),
        str(payload["collection"]),
    )
    return _run_ora(expanded_payload)


def run_job(job_path: str) -> int:
    with open(job_path, "rb") as handle:
        job = pickle.load(handle)
    operation = str(job.get("operation") or "")
    payload = job.get("payload") or {}
    result_path = os.path.abspath(str(job["result_path"]))
    status_path = os.path.abspath(str(job["status_path"]))
    started_at = time.time()
    status: Dict[str, Any] = {
        "schema_version": 1,
        "status": "running",
        "stage": operation,
        "pid": os.getpid(),
        "started_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "python": sys.version,
    }
    _atomic_write_json(status_path, status)
    try:
        if operation == "gsea_prerank":
            result = _run_gsea(payload)
        elif operation == "gsea_prerank_gmt":
            result = _run_gsea_gmt(payload)
        elif operation == "local_ora":
            result = _run_ora(payload)
        elif operation == "local_ora_gmt":
            result = _run_ora_gmt(payload)
        else:
            raise ValueError(f"Unsupported enrichment worker operation: {operation}")
        _atomic_write_pickle(result_path, result)
        status.update({
            "status": "completed",
            "completed_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "elapsed_seconds": round(time.time() - started_at, 3),
            "result_rows": int(len(result)) if hasattr(result, "__len__") else None,
        })
        _atomic_write_json(status_path, status)
        return 0
    except BaseException as exc:
        status.update({
            "status": "failed",
            "failed_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "elapsed_seconds": round(time.time() - started_at, 3),
            "error_type": type(exc).__name__,
            "error": str(exc),
            "traceback": traceback.format_exc(),
        })
        try:
            _atomic_write_json(status_path, status)
        except Exception:
            pass
        traceback.print_exc()
        return 1


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Gene2DiseaseTools isolated enrichment worker")
    parser.add_argument("--job", required=True, help="Trusted pickle job written by the parent process")
    args = parser.parse_args(argv)
    # stderr is redirected by the parent to a persistent per-collection log;
    # using it for faulthandler also avoids a second Windows file handle.
    if sys.stderr is not None:
        try:
            faulthandler.enable(file=sys.stderr, all_threads=True)
        except (RuntimeError, OSError):
            pass
    return run_job(args.job)


if __name__ == "__main__":
    raise SystemExit(main())
