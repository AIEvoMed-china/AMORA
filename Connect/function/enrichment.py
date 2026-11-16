"""Shared, testable enrichment-analysis helpers.

This module deliberately contains no Qt dependencies so the GUI, CLI and Agent
can use identical ORA input preparation and result semantics.
"""

from __future__ import annotations

import hashlib
import json
import os
import pickle
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd


GeneResolver = Optional[Callable[[str], str]]


# gseapy/matplotlib jobs are intentionally serialized application-wide.  Each
# collection still runs in its own disposable process, but two GUI/Agent jobs
# cannot overlap and recreate the original virtual-memory spike.
_ENRICHMENT_SUBPROCESS_LOCK = threading.Lock()
_ACTIVE_ENRICHMENT_PROCESSES = set()
_ACTIVE_ENRICHMENT_PROCESSES_LOCK = threading.Lock()


def terminate_active_enrichment_workers() -> int:
    """Force-stop all currently running isolated enrichment children."""
    with _ACTIVE_ENRICHMENT_PROCESSES_LOCK:
        pids = list(_ACTIVE_ENRICHMENT_PROCESSES)
    for pid in pids:
        _terminate_windows_pid(int(pid))
    return len(pids)


def _atomic_write_json(path: str, payload: Mapping[str, Any]) -> None:
    """Write a small worker/status manifest without leaving a partial JSON file."""
    target = os.path.abspath(path)
    os.makedirs(os.path.dirname(target), exist_ok=True)
    temp_path = target + ".tmp"
    with open(temp_path, "w", encoding="utf-8") as handle:
        json.dump(dict(payload), handle, ensure_ascii=False, indent=2)
    os.replace(temp_path, target)


def _read_json_if_available(path: str) -> Dict[str, Any]:
    try:
        with open(path, "r", encoding="utf-8") as handle:
            value = json.load(handle)
        return value if isinstance(value, dict) else {}
    except Exception:
        return {}


def _worker_status_stem(value: str) -> str:
    text = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(value or "enrichment")).strip("._")
    return text[:100] or "enrichment"


def _enrichment_worker_command(job_path: str) -> List[str]:
    """Return the source-run or PyInstaller command for one isolated job."""
    if getattr(sys, "frozen", False):
        return [sys.executable, "--g2d-enrichment-worker", job_path]
    worker_script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "enrichment_worker.py")
    return [sys.executable, "-X", "utf8", worker_script, "--job", job_path]


def _windows_process_memory(pid: int) -> Dict[str, int]:
    """Return child working-set/private-byte counters without an extra package."""
    if sys.platform != "win32":
        return {}
    try:
        import ctypes
        from ctypes import wintypes

        class PROCESS_MEMORY_COUNTERS_EX(ctypes.Structure):
            _fields_ = [
                ("cb", wintypes.DWORD),
                ("PageFaultCount", wintypes.DWORD),
                ("PeakWorkingSetSize", ctypes.c_size_t),
                ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t),
                ("PeakPagefileUsage", ctypes.c_size_t),
                ("PrivateUsage", ctypes.c_size_t),
            ]

        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        psapi = ctypes.WinDLL("psapi", use_last_error=True)
        kernel32.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
        kernel32.OpenProcess.restype = wintypes.HANDLE
        kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
        # Do not bind argtypes to this locally defined Structure class. ctypes
        # caches the DLL function object; rebinding it on every poll makes the
        # next locally defined class fail type validation, leaving only the
        # tiny first-startup sample in the status file.
        psapi.GetProcessMemoryInfo.restype = wintypes.BOOL
        handle = kernel32.OpenProcess(0x0400 | 0x0010, False, int(pid))
        if not handle:
            return {}
        try:
            counters = PROCESS_MEMORY_COUNTERS_EX()
            counters.cb = ctypes.sizeof(counters)
            if not psapi.GetProcessMemoryInfo(handle, ctypes.byref(counters), counters.cb):
                return {}
            return {
                "working_set_bytes": int(counters.WorkingSetSize),
                "peak_working_set_bytes": int(counters.PeakWorkingSetSize),
                "private_bytes": int(counters.PrivateUsage),
                "peak_pagefile_bytes": int(counters.PeakPagefileUsage),
            }
        finally:
            kernel32.CloseHandle(handle)
    except Exception:
        return {}


def _terminate_windows_pid(pid: int) -> None:
    if sys.platform != "win32" or not pid:
        return
    try:
        import ctypes
        from ctypes import wintypes

        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel32.OpenProcess.argtypes = [wintypes.DWORD, wintypes.BOOL, wintypes.DWORD]
        kernel32.OpenProcess.restype = wintypes.HANDLE
        kernel32.TerminateProcess.argtypes = [wintypes.HANDLE, wintypes.UINT]
        kernel32.WaitForSingleObject.argtypes = [wintypes.HANDLE, wintypes.DWORD]
        kernel32.CloseHandle.argtypes = [wintypes.HANDLE]
        handle = kernel32.OpenProcess(0x0001 | 0x00100000, False, int(pid))
        if handle:
            try:
                kernel32.TerminateProcess(handle, 1)
                kernel32.WaitForSingleObject(handle, 5000)
            finally:
                kernel32.CloseHandle(handle)
    except Exception:
        pass


def _terminate_worker_process(
    process: subprocess.Popen,
    grace_seconds: float = 5.0,
    worker_pid: Optional[int] = None,
) -> None:
    # A Windows virtual-environment python.exe can be a small launcher that
    # waits for a second interpreter PID.  Terminate that real worker first.
    if worker_pid and int(worker_pid) != int(process.pid):
        _terminate_windows_pid(int(worker_pid))
    if process.poll() is not None:
        return
    try:
        process.terminate()
        process.wait(timeout=max(0.1, float(grace_seconds)))
    except Exception:
        try:
            process.kill()
            process.wait(timeout=5)
        except Exception:
            pass


def _run_isolated_enrichment_job_unlocked(
    operation: str,
    payload: Mapping[str, Any],
    worker_dir: str,
    status_label: str,
    cancel_check: Optional[Callable[[], None]] = None,
    progress_callback: Optional[Callable[[str, Optional[int]], None]] = None,
    release_input_callback: Optional[Callable[[], None]] = None,
) -> Tuple[Any, str]:
    """Execute one memory-heavy enrichment collection in a disposable process."""
    os.makedirs(worker_dir, exist_ok=True)
    stem = _worker_status_stem(status_label)
    status_path = os.path.join(worker_dir, f"{stem}_worker_status.json")
    stdout_path = os.path.join(worker_dir, f"{stem}_worker_stdout.log")
    stderr_path = os.path.join(worker_dir, f"{stem}_worker_stderr.log")
    temp_root = tempfile.mkdtemp(prefix=f".{stem}_", dir=worker_dir)
    job_path = os.path.join(temp_root, "job.pkl")
    result_path = os.path.join(temp_root, "result.pkl")
    job = {
        "schema_version": 1,
        "operation": str(operation),
        "payload": dict(payload),
        "result_path": result_path,
        "status_path": status_path,
    }
    with open(job_path, "wb") as handle:
        pickle.dump(job, handle, protocol=pickle.HIGHEST_PROTOCOL)

    command = _enrichment_worker_command(job_path)
    env = os.environ.copy()
    project_root = str(Path(__file__).resolve().parents[2])
    connect_root = str(Path(__file__).resolve().parents[1])
    python_path = [project_root, connect_root]
    if env.get("PYTHONPATH"):
        python_path.append(env["PYTHONPATH"])
    env["PYTHONPATH"] = os.pathsep.join(python_path)

    creationflags = 0
    startupinfo = None
    if sys.platform == "win32":
        creationflags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
        startupinfo = subprocess.STARTUPINFO()
        startupinfo.dwFlags |= subprocess.STARTF_USESHOWWINDOW

    started_at = time.time()
    peak_memory: Dict[str, int] = {}
    process = None
    cancellation_error: Optional[BaseException] = None
    try:
        with open(stdout_path, "w", encoding="utf-8", errors="replace") as stdout_handle, open(
            stderr_path, "w", encoding="utf-8", errors="replace"
        ) as stderr_handle:
            process = subprocess.Popen(
                command,
                cwd=project_root,
                env=env,
                stdout=stdout_handle,
                stderr=stderr_handle,
                creationflags=creationflags,
                startupinfo=startupinfo,
            )
            with _ACTIVE_ENRICHMENT_PROCESSES_LOCK:
                _ACTIVE_ENRICHMENT_PROCESSES.add(int(process.pid))
            if release_input_callback is not None:
                release_input_callback()
            last_progress_at = 0.0
            worker_pid = int(process.pid)
            while process.poll() is None:
                live_status = _read_json_if_available(status_path)
                try:
                    worker_pid = int(live_status.get("pid") or worker_pid)
                except Exception:
                    worker_pid = int(process.pid)
                with _ACTIVE_ENRICHMENT_PROCESSES_LOCK:
                    _ACTIVE_ENRICHMENT_PROCESSES.add(int(worker_pid))
                if cancel_check is not None:
                    try:
                        cancel_check()
                    except BaseException:
                        _terminate_worker_process(process, worker_pid=worker_pid)
                        status = _read_json_if_available(status_path)
                        status.update({
                            "status": "cancelled",
                            "stage": str(operation),
                            "pid": int(worker_pid),
                            "launcher_pid": int(process.pid),
                            "cancelled_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
                        })
                        _atomic_write_json(status_path, status)
                        cancellation_error = sys.exc_info()[1]
                        break
                memory = _windows_process_memory(worker_pid)
                for key, value in memory.items():
                    peak_memory[key] = max(int(value), int(peak_memory.get(key, 0)))
                now = time.monotonic()
                if progress_callback is not None and now - last_progress_at >= 5.0:
                    private_mb = peak_memory.get("private_bytes", 0) / (1024 * 1024)
                    suffix = f"; peak private memory {private_mb:.0f} MB" if private_mb else ""
                    progress_callback(f"Running isolated {status_label} process{suffix}...", None)
                    last_progress_at = now
                time.sleep(0.2)

        if cancellation_error is not None:
            raise cancellation_error

        exit_code = int(process.returncode or 0)
        status = _read_json_if_available(status_path)
        status.update({
            "parent_observed_exit_code": exit_code,
            "launcher_pid": int(process.pid),
            "worker_pid": int(status.get("pid") or process.pid),
            "elapsed_seconds": round(time.time() - started_at, 3),
            "peak_memory": peak_memory,
            "stdout_log": stdout_path,
            "stderr_log": stderr_path,
        })
        _atomic_write_json(status_path, status)
        if exit_code != 0:
            error = str(status.get("error") or "").strip()
            if not error:
                try:
                    with open(stderr_path, "r", encoding="utf-8", errors="replace") as handle:
                        error = handle.read().strip()[-4000:]
                except Exception:
                    error = ""
            raise RuntimeError(
                f"{status_label} isolated enrichment process failed with exit code {exit_code}. "
                f"Stage: {status.get('stage', operation)}. {error or 'See worker status and stderr logs.'}"
            )
        if not os.path.exists(result_path):
            raise RuntimeError(f"{status_label} worker completed without its result payload: {result_path}")
        with open(result_path, "rb") as handle:
            result = pickle.load(handle)
        return result, status_path
    finally:
        if process is not None:
            with _ACTIVE_ENRICHMENT_PROCESSES_LOCK:
                _ACTIVE_ENRICHMENT_PROCESSES.discard(int(process.pid))
                if 'worker_pid' in locals():
                    _ACTIVE_ENRICHMENT_PROCESSES.discard(int(worker_pid))
        if process is not None and process.poll() is None:
            final_status = _read_json_if_available(status_path)
            try:
                final_worker_pid = int(final_status.get("pid") or process.pid)
            except Exception:
                final_worker_pid = int(process.pid)
            _terminate_worker_process(process, worker_pid=final_worker_pid)
        shutil.rmtree(temp_root, ignore_errors=True)


def _run_isolated_enrichment_job(
    operation: str,
    payload: Mapping[str, Any],
    worker_dir: str,
    status_label: str,
    cancel_check: Optional[Callable[[], None]] = None,
    progress_callback: Optional[Callable[[str, Optional[int]], None]] = None,
    release_input_callback: Optional[Callable[[], None]] = None,
) -> Tuple[Any, str]:
    """Serialize disposable enrichment children without reducing their output."""
    while not _ENRICHMENT_SUBPROCESS_LOCK.acquire(timeout=0.2):
        if cancel_check is not None:
            cancel_check()
        if progress_callback is not None:
            progress_callback(f"Waiting for the previous enrichment process before {status_label}...", None)
    try:
        return _run_isolated_enrichment_job_unlocked(
            operation=operation,
            payload=payload,
            worker_dir=worker_dir,
            status_label=status_label,
            cancel_check=cancel_check,
            progress_callback=progress_callback,
            release_input_callback=release_input_callback,
        )
    finally:
        _ENRICHMENT_SUBPROCESS_LOCK.release()


def run_gseapy_prerank_isolated(
    gene_rank: pd.Series,
    gene_sets: Mapping[str, Sequence[str]],
    output_dir: str,
    *,
    permutation_num: int = 1000,
    weight: float = 1.0,
    min_size: int = 15,
    max_size: int = 500,
    graph_num: int = 20,
    threads: int = 1,
    seed: int = 42,
    cancel_check: Optional[Callable[[], None]] = None,
    progress_callback: Optional[Callable[[str, Optional[int]], None]] = None,
    status_label: str = "gsea",
    release_input_callback: Optional[Callable[[], None]] = None,
) -> Tuple[Dict[str, Dict[str, Any]], str]:
    """Run GSEApy prerank in a child while retaining every existing table/plot."""
    payload = {
        "rank_names": [str(value) for value in gene_rank.index.tolist()],
        "rank_values": [float(value) for value in gene_rank.tolist()],
        "gene_sets": {str(term): list(members) for term, members in gene_sets.items()},
        "output_dir": os.path.abspath(output_dir),
        "permutation_num": int(permutation_num),
        "weight": float(weight),
        "min_size": int(min_size),
        "max_size": int(max_size),
        "graph_num": int(graph_num),
        "threads": max(1, int(threads)),
        "seed": int(seed),
    }
    def release_serialized_input() -> None:
        payload_gene_sets = payload.get("gene_sets")
        if isinstance(payload_gene_sets, dict):
            payload_gene_sets.clear()
        if release_input_callback is not None:
            release_input_callback()

    result, status_path = _run_isolated_enrichment_job(
        "gsea_prerank",
        payload,
        worker_dir=os.path.abspath(output_dir),
        status_label=status_label,
        cancel_check=cancel_check,
        progress_callback=progress_callback,
        release_input_callback=release_serialized_input,
    )
    if not isinstance(result, dict):
        raise RuntimeError(f"{status_label} worker returned an invalid GSEA result payload.")
    return result, status_path


def run_gseapy_prerank_gmt_isolated(
    gene_rank: pd.Series,
    gmt_file: str,
    collection: str,
    output_dir: str,
    *,
    permutation_num: int = 1000,
    weight: float = 1.0,
    min_size: int = 15,
    max_size: int = 500,
    graph_num: int = 20,
    threads: int = 1,
    seed: int = 42,
    cancel_check: Optional[Callable[[], None]] = None,
    progress_callback: Optional[Callable[[str, Optional[int]], None]] = None,
    status_label: str = "gsea",
) -> Tuple[Dict[str, Dict[str, Any]], str]:
    """Let the disposable child read/filter one GMT collection itself."""
    payload = {
        "rank_names": [str(value) for value in gene_rank.index.tolist()],
        "rank_values": [float(value) for value in gene_rank.tolist()],
        "gmt_file": os.path.abspath(gmt_file),
        "collection": str(collection),
        "output_dir": os.path.abspath(output_dir),
        "permutation_num": int(permutation_num),
        "weight": float(weight),
        "min_size": int(min_size),
        "max_size": int(max_size),
        "graph_num": int(graph_num),
        "threads": max(1, int(threads)),
        "seed": int(seed),
    }
    result, status_path = _run_isolated_enrichment_job(
        "gsea_prerank_gmt",
        payload,
        worker_dir=os.path.abspath(output_dir),
        status_label=status_label,
        cancel_check=cancel_check,
        progress_callback=progress_callback,
    )
    if not isinstance(result, dict):
        raise RuntimeError(f"{status_label} worker returned an invalid GMT GSEA result payload.")
    return result, status_path


def run_local_ora_isolated(
    foreground_genes: Sequence[str],
    background_genes: Sequence[str],
    gene_sets: Mapping[str, Sequence[str]],
    collection: str,
    direction: str = "all",
    fdr_threshold: float = 0.05,
    min_size: int = 2,
    max_size: int = 500,
    *,
    worker_dir: Optional[str] = None,
    cancel_check: Optional[Callable[[], None]] = None,
    progress_callback: Optional[Callable[[str, Optional[int]], None]] = None,
    release_input_callback: Optional[Callable[[], None]] = None,
) -> Tuple[pd.DataFrame, str]:
    """Run one ORA collection/direction in a disposable process."""
    resolved_worker_dir = worker_dir or os.path.join(tempfile.gettempdir(), "Gene2DiseaseTools", "enrichment_workers")
    label = f"ora_{collection}_{direction}"
    payload = {
        "foreground_genes": list(foreground_genes),
        "background_genes": list(background_genes),
        "gene_sets": {str(term): list(members) for term, members in gene_sets.items()},
        "collection": str(collection),
        "direction": str(direction),
        "fdr_threshold": float(fdr_threshold),
        "min_size": int(min_size),
        "max_size": int(max_size),
    }
    def release_serialized_input() -> None:
        payload_gene_sets = payload.get("gene_sets")
        if isinstance(payload_gene_sets, dict):
            payload_gene_sets.clear()
        if release_input_callback is not None:
            release_input_callback()

    result, status_path = _run_isolated_enrichment_job(
        "local_ora",
        payload,
        worker_dir=os.path.abspath(resolved_worker_dir),
        status_label=label,
        cancel_check=cancel_check,
        progress_callback=progress_callback,
        release_input_callback=release_serialized_input,
    )
    if not isinstance(result, pd.DataFrame):
        raise RuntimeError(f"{label} worker returned an invalid ORA result payload.")
    return result, status_path


def run_local_ora_gmt_isolated(
    foreground_genes: Sequence[str],
    background_genes: Sequence[str],
    gmt_file: str,
    collection: str,
    direction: str = "all",
    fdr_threshold: float = 0.05,
    min_size: int = 2,
    max_size: int = 500,
    *,
    worker_dir: Optional[str] = None,
    cancel_check: Optional[Callable[[], None]] = None,
    progress_callback: Optional[Callable[[str, Optional[int]], None]] = None,
) -> Tuple[pd.DataFrame, str]:
    """Run ORA while the disposable child alone reads one GMT collection."""
    resolved_worker_dir = worker_dir or os.path.join(tempfile.gettempdir(), "Gene2DiseaseTools", "enrichment_workers")
    label = f"ora_{collection}_{direction}"
    payload = {
        "foreground_genes": list(foreground_genes),
        "background_genes": list(background_genes),
        "gmt_file": os.path.abspath(gmt_file),
        "collection": str(collection),
        "direction": str(direction),
        "fdr_threshold": float(fdr_threshold),
        "min_size": int(min_size),
        "max_size": int(max_size),
    }
    result, status_path = _run_isolated_enrichment_job(
        "local_ora_gmt",
        payload,
        worker_dir=os.path.abspath(resolved_worker_dir),
        status_label=label,
        cancel_check=cancel_check,
        progress_callback=progress_callback,
    )
    if not isinstance(result, pd.DataFrame):
        raise RuntimeError(f"{label} worker returned an invalid GMT ORA result payload.")
    return result, status_path


def write_dataframe_xlsx_streaming(data: pd.DataFrame, output_path: str) -> None:
    """Write every DataFrame cell to XLSX with bounded workbook memory."""
    from openpyxl import Workbook

    target = os.path.abspath(output_path)
    os.makedirs(os.path.dirname(target), exist_ok=True)
    temp_path = target + ".tmp.xlsx"
    workbook = Workbook(write_only=True)
    worksheet = workbook.create_sheet("Sheet1")
    default_sheet = workbook["Sheet"] if "Sheet" in workbook.sheetnames else None
    if default_sheet is not None:
        workbook.remove(default_sheet)
    worksheet.append([str(column) for column in data.columns])
    for row in data.itertuples(index=False, name=None):
        values = []
        for value in row:
            if isinstance(value, np.generic):
                value = value.item()
            try:
                if pd.isna(value):
                    value = None
            except Exception:
                pass
            values.append(value)
        worksheet.append(values)
    workbook.save(temp_path)
    os.replace(temp_path, target)


_FILTERED_GSEA_STEM_MARKERS = (
    "significant",
    "filtered",
    "downstream",
    "pvalue_le",
    "p_value_le",
    "pval_le",
    "padj_le",
    "fdr_le",
    "abslog2fc",
    "abs_log2fc",
    "upregulated",
    "downregulated",
    "up_regulated",
    "down_regulated",
)

_COMPLETE_GSEA_TABLE_STEMS = (
    "pvalue_result",
    "pvalue_results",
    "differential_expression_all_genes",
    "differential_expression_full",
    "differential_expression_all",
    "all_genes",
    "ranked_genes_for_gsea",
)


def is_probably_filtered_gsea_input(file_path: str, input_role: str = "") -> bool:
    """Return whether an input is explicitly a threshold-filtered gene table.

    GSEA must operate on the complete ranked result, while filtered/significant
    tables are foreground inputs for ORA or gene-list annotation.  The role check
    is authoritative; filename markers cover G2D's generated downstream files and
    common third-party exports.
    """
    role = str(input_role or "").strip().lower()
    if role in {"foreground_list", "significant_list", "significant_genes"}:
        return True
    stem = re.sub(r"[^a-z0-9]+", "_", Path(str(file_path or "")).stem.lower()).strip("_")
    exact_deg_stems = {
        "deg",
        "degs",
        "deg_list",
        "deg_results",
        "differentially_expressed_genes",
    }
    return stem in exact_deg_stems or any(marker in stem for marker in _FILTERED_GSEA_STEM_MARKERS)


def complete_gsea_sibling_candidates(file_path: str) -> List[str]:
    """Return likely complete ranked tables near a filtered result file.

    Paths are returned in deterministic preference order.  Existence and column
    validation are intentionally left to the caller so this helper stays usable
    by both the Qt GUI and the headless Agent/CLI paths.
    """
    source = Path(str(file_path or ""))
    if not source.name:
        return []
    directories = [source.parent]
    if source.parent.parent != source.parent:
        directories.append(source.parent.parent)
    suffixes = [source.suffix.lower()] if source.suffix else []
    for suffix in (".csv", ".tsv", ".txt", ".xlsx", ".xls"):
        if suffix not in suffixes:
            suffixes.append(suffix)

    candidates: List[str] = []
    seen = {str(source.resolve(strict=False)).lower()}
    for directory in directories:
        for stem in _COMPLETE_GSEA_TABLE_STEMS:
            for suffix in suffixes:
                candidate = directory / f"{stem}{suffix}"
                key = str(candidate.resolve(strict=False)).lower()
                if key not in seen:
                    seen.add(key)
                    candidates.append(str(candidate))
    return candidates


def _clean_gene(value, resolver: GeneResolver = None) -> str:
    gene = str(value or "").strip()
    if not gene or gene.lower() in {"nan", "none", "null"}:
        return ""
    if resolver is not None:
        gene = str(resolver(gene) or "").strip()
    return gene.upper()


def _unique_genes(values: Iterable, resolver: GeneResolver = None) -> List[str]:
    genes: List[str] = []
    seen = set()
    for value in values:
        gene = _clean_gene(value, resolver=resolver)
        if gene and gene not in seen:
            seen.add(gene)
            genes.append(gene)
    return genes


def split_pathway_term(term: str) -> Tuple[str, str]:
    """Return a stable pathway ID when one is embedded in a term label."""
    text = str(term or "").strip()
    ontology_match = re.match(
        r"^(?:BP|CC|MF):(GO:\d+)\s*[|:_-]?\s*(.*)$",
        text,
        flags=re.IGNORECASE,
    )
    if ontology_match:
        pathway_id = ontology_match.group(1).upper()
        pathway_name = ontology_match.group(2).strip() or text
        return pathway_id, pathway_name
    patterns = (
        r"^(GO:\d+)\s*[|:_-]?\s*(.*)$",
        r"^(R-[A-Z]{3}-\d+)\s*[|:_-]?\s*(.*)$",
        r"^((?:hsa|mmu|rno)\d{5})\s*[|:_-]?\s*(.*)$",
        r"^(\d{5})\s+(.+)$",
    )
    for pattern in patterns:
        match = re.match(pattern, text, flags=re.IGNORECASE)
        if match:
            pathway_id = match.group(1)
            pathway_name = match.group(2).strip() or text
            return pathway_id, pathway_name
    return text, text


def infer_gene_set_collection(term: str, default: str = "custom") -> str:
    """Infer GO ontology from prefixed local terms while preserving other sources."""
    text = str(term or "").strip().upper()
    fallback = str(default or "custom").strip()
    for prefix, label in (("BP:", "GO_BP"), ("CC:", "GO_CC"), ("MF:", "GO_MF")):
        if text.startswith(prefix):
            return label
    if re.match(r"^R-[A-Z]{3}-\d+", text):
        return "Reactome"
    return fallback


def make_gseapy_safe_gene_sets(
    gene_sets: Mapping[str, Sequence[str]],
) -> Tuple[Dict[str, Sequence[str]], Dict[str, str]]:
    """Return Windows-safe GSEApy term aliases and their original labels.

    GSEApy uses gene-set labels as running-score plot filenames.  Local GO
    labels contain characters such as ``:`` and ``|`` that Windows rejects.
    Stable hashed aliases keep those internal files safe and collision-free;
    callers must restore the original labels in user-facing result tables.
    """
    safe_gene_sets: Dict[str, Sequence[str]] = {}
    original_terms: Dict[str, str] = {}
    for raw_term, members in (gene_sets or {}).items():
        term = str(raw_term or "").strip()
        if not term:
            continue
        digest = hashlib.sha256(term.encode("utf-8")).hexdigest()[:10]
        base = re.sub(r'[<>:"/\\|?*\x00-\x1f]+', "_", term)
        base = re.sub(r"\s+", " ", base).strip(" ._")[:100] or "pathway"
        safe_term = f"{base}__{digest}"
        safe_gene_sets[safe_term] = members
        original_terms[safe_term] = term
    return safe_gene_sets, original_terms


def prepare_ora_inputs(
    data: pd.DataFrame,
    gene_col: str,
    significance_col: Optional[str],
    log2fc_col: Optional[str] = None,
    significance_threshold: float = 0.05,
    abs_log2fc_threshold: Optional[float] = 1.0,
    direction: str = "separate",
    background_genes: Optional[Iterable[str]] = None,
    resolver: GeneResolver = None,
    apply_gene_filter: bool = True,
    allow_empty_foreground: bool = False,
    base_mean_col: Optional[str] = None,
    base_mean_threshold: Optional[float] = None,
    significance_policy: Optional[Mapping[str, Any]] = None,
) -> Tuple[Dict[str, List[str]], List[str], Dict[str, object]]:
    """Derive ORA foreground(s) and experiment-specific background.

    The background defaults to every valid gene in the full statistical table.
    Foregrounds are derived only after that background has been established.
    """
    if data is None or data.empty:
        raise ValueError("ORA requires a non-empty statistical result table.")
    if gene_col not in data.columns:
        raise ValueError(f"ORA gene column was not found: {gene_col}")
    apply_gene_filter = bool(apply_gene_filter)
    if apply_gene_filter and significance_policy is None:
        if not significance_col or significance_col not in data.columns:
            raise ValueError(
                "ORA gene filtering requires a selected raw P-value or adjusted P/FDR column."
            )
        if not 0 <= float(significance_threshold) <= 1:
            raise ValueError("ORA significance threshold must be between 0 and 1.")

    work_values = {
        "gene": data[gene_col].map(lambda value: _clean_gene(value, resolver=resolver)),
    }
    if apply_gene_filter and significance_col in data.columns:
        work_values["significance"] = pd.to_numeric(
            data[significance_col], errors="coerce"
        )
    else:
        work_values["significance"] = pd.Series(
            np.nan, index=data.index, dtype=float
        )
    work = pd.DataFrame(work_values)
    if log2fc_col and log2fc_col in data.columns:
        work["log2fc"] = pd.to_numeric(data[log2fc_col], errors="coerce")
    else:
        work["log2fc"] = np.nan
    if apply_gene_filter and base_mean_threshold is not None:
        if not base_mean_col or base_mean_col not in data.columns:
            raise ValueError("ORA baseMean filtering requires a valid baseMean column.")
        work["base_mean"] = pd.to_numeric(data[base_mean_col], errors="coerce")
    work = work[work["gene"] != ""].copy()
    if apply_gene_filter and significance_policy is None:
        work = work[work["significance"].notna()].copy()

    tested_genes = _unique_genes(data[gene_col], resolver=resolver)
    requested_background_count = None
    if background_genes is None:
        background = tested_genes
        background_source = "all_valid_genes_in_full_statistical_table"
    else:
        requested_background = _unique_genes(background_genes, resolver=resolver)
        requested_background_count = len(requested_background)
        if apply_gene_filter:
            tested_gene_set = set(tested_genes)
            background = [gene for gene in requested_background if gene in tested_gene_set]
            background_source = "custom_background_intersected_with_tested_genes"
        else:
            # An already screened foreground list may contain only a small
            # subset of the experiment.  In no-filter mode the explicit
            # background is therefore allowed to expand beyond the input rows.
            background = requested_background
            background_source = "custom_background_for_unfiltered_foreground"
    background_set = set(background)
    if not background:
        raise ValueError("ORA background is empty after identifier cleaning.")

    selection_audit = None
    if apply_gene_filter and significance_policy is not None:
        try:
            from function.significance_policy import select_rows
        except ImportError:
            from Connect.function.significance_policy import select_rows
        candidate_mask = data[gene_col].map(lambda value: _clean_gene(value, resolver=resolver)).isin(background_set)
        if str(direction).lower() in ('up', 'down'):
            if not log2fc_col or log2fc_col not in data.columns:
                raise ValueError('ORA direction filtering requires a valid log2FC column.')
            effects = pd.to_numeric(data[log2fc_col], errors='coerce')
            candidate_mask &= effects.gt(0) if str(direction).lower() == 'up' else effects.lt(0)
        preferred = {'lfc': log2fc_col, 'base_mean': base_mean_col}
        preferred.update(significance_policy.get('columns') or {})
        policy_selected, selection_audit = select_rows(
            data, significance_policy, base_mask=candidate_mask, columns=preferred)
        selected = work.loc[work.index.isin(policy_selected.index)].copy()
    elif apply_gene_filter:
        selected = work[
            work["significance"] <= float(significance_threshold)
        ].copy()
        if base_mean_threshold is not None:
            selected = selected[selected["base_mean"] > float(base_mean_threshold)].copy()
    else:
        selected = work.copy()
    if apply_gene_filter and significance_policy is None and abs_log2fc_threshold not in (None, ""):
        if not log2fc_col or log2fc_col not in data.columns:
            raise ValueError("ORA |log2FC| filtering requires a valid log2FC column.")
        abs_threshold = float(abs_log2fc_threshold)
        if abs_threshold < 0:
            raise ValueError("ORA |log2FC| threshold cannot be negative.")
        selected = selected[selected["log2fc"].abs() >= abs_threshold].copy()
    else:
        abs_threshold = None

    selected = selected[selected["gene"].isin(background_set)].copy()
    requested_direction = str(direction or "separate").strip().lower()
    if requested_direction not in {"all", "up", "down", "separate"}:
        raise ValueError("ORA direction must be all, up, down, or separate.")
    if not apply_gene_filter and requested_direction != "all" and (
        not log2fc_col or log2fc_col not in data.columns
    ):
        raise ValueError(
            "ORA direction splitting without gene filtering requires a valid log2FC column."
        )

    foregrounds: Dict[str, List[str]] = {}
    if requested_direction == "all":
        foregrounds["all"] = _unique_genes(selected["gene"])
    elif requested_direction == "up":
        foregrounds["up"] = _unique_genes(selected.loc[selected["log2fc"] > 0, "gene"])
    elif requested_direction == "down":
        foregrounds["down"] = _unique_genes(selected.loc[selected["log2fc"] < 0, "gene"])
    else:
        foregrounds["up"] = _unique_genes(selected.loc[selected["log2fc"] > 0, "gene"])
        foregrounds["down"] = _unique_genes(selected.loc[selected["log2fc"] < 0, "gene"])

    foregrounds = {key: genes for key, genes in foregrounds.items() if genes}
    if (
        not apply_gene_filter
        and requested_direction == "all"
        and foregrounds.get("all")
        and set(foregrounds["all"]) == background_set
    ):
        raise ValueError(
            "ORA without gene filtering cannot use the same genes as both foreground and background. "
            "Select a custom background containing the larger experiment-wide tested-gene universe."
        )

    audit = {
        "input_rows": int(len(data)),
        "valid_statistical_rows": int(len(work)),
        "tested_genes": int(len(tested_genes)),
        "requested_custom_background_genes": requested_background_count,
        "background_genes": int(len(background)),
        "background_source": background_source,
        "apply_gene_filter": apply_gene_filter,
        "foreground_selection_mode": (
            "p_or_fdr_and_optional_log2fc_thresholds"
            if apply_gene_filter else
            "all_input_rows_without_significance_or_effect_thresholds"
        ),
        "significance_col": significance_col or "",
        "significance_threshold": (
            float(significance_threshold) if apply_gene_filter else None
        ),
        "log2fc_col": log2fc_col or "",
        "abs_log2fc_threshold": abs_threshold,
        "direction": requested_direction,
        "foreground_counts": {key: int(len(genes)) for key, genes in foregrounds.items()},
        "foreground_status": "nonempty" if foregrounds else "empty_after_thresholds",
        "significance_selection": selection_audit,
    }
    if not foregrounds and not allow_empty_foreground:
        raise ValueError("No ORA foreground genes remain after applying the selected thresholds.")
    return foregrounds, background, audit


def _normalized_gene_sets(
    gene_sets: Mapping[str, Sequence[str]],
    background: Sequence[str],
    min_size: int,
    max_size: int,
) -> Dict[str, List[str]]:
    background_set = set(background)
    # Gene symbols are conventionally case-insensitive.  User mapping files
    # and GMT releases may differ only in letter case; normalize matching while
    # retaining the canonical background spelling in output tables.
    background_lookup = {str(gene).strip().casefold(): gene for gene in background_set}
    normalized: Dict[str, List[str]] = {}
    for term, members in (gene_sets or {}).items():
        cleaned = _unique_genes(members)
        matched = [background_lookup[str(gene).strip().casefold()] for gene in cleaned
                   if str(gene).strip().casefold() in background_lookup]
        if int(min_size) <= len(matched) <= int(max_size):
            normalized[str(term).strip()] = matched
    return normalized


def _benjamini_hochberg(pvalues: Sequence[float]) -> List[float]:
    """Return monotone Benjamini-Hochberg adjusted p-values."""
    values = np.asarray(pvalues, dtype=float)
    if values.size == 0:
        return []
    order = np.argsort(values)
    ranked = values[order]
    adjusted = ranked * values.size / np.arange(1, values.size + 1, dtype=float)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.clip(adjusted, 0.0, 1.0)
    restored = np.empty_like(adjusted)
    restored[order] = adjusted
    return restored.tolist()


def _haldane_odds_ratio(k: int, n: int, pathway_size: int, background_size: int) -> float:
    """Calculate a stable 2x2 odds ratio with correction only when needed."""
    cells = np.asarray([
        k,
        n - k,
        pathway_size - k,
        background_size - pathway_size - n + k,
    ], dtype=float)
    if np.any(cells < 0):
        return np.nan
    if np.any(cells == 0):
        cells = cells + 0.5
    return float((cells[0] * cells[3]) / (cells[1] * cells[2]))


def run_local_ora(
    foreground_genes: Sequence[str],
    background_genes: Sequence[str],
    gene_sets: Mapping[str, Sequence[str]],
    collection: str,
    direction: str = "all",
    fdr_threshold: float = 0.05,
    min_size: int = 2,
    max_size: int = 500,
) -> pd.DataFrame:
    """Run offline ORA and return explicit counts, hypergeometric p-values, and BH FDR.

    ``gseapy.enrich`` is still invoked for package-compatible ancillary scores,
    while p-values and multiple-testing correction are recomputed transparently
    over every retained pathway in each collection (including zero-hit terms).
    """
    import gseapy as gp
    from scipy.stats import hypergeom

    background = _unique_genes(background_genes)
    background_set = set(background)
    background_lookup = {str(gene).strip().casefold(): gene for gene in background_set}
    foreground = [background_lookup[str(gene).strip().casefold()]
                  for gene in _unique_genes(foreground_genes)
                  if str(gene).strip().casefold() in background_lookup]
    if not foreground:
        raise ValueError(f"ORA {direction} foreground is empty after background intersection.")

    filtered_sets = _normalized_gene_sets(gene_sets, background, min_size, max_size)
    if not filtered_sets:
        raise ValueError("No pathway sets remain after ORA background matching and size filtering.")

    foreground_set = set(foreground)
    rows = []
    grouped_sets: Dict[str, Dict[str, List[str]]] = {}
    for term, members in filtered_sets.items():
        term_collection = infer_gene_set_collection(term, default=collection)
        grouped_sets.setdefault(term_collection, {})[term] = members

    # GO_BP, GO_CC and GO_MF are separate hypothesis families.
    for result_collection, collection_sets in grouped_sets.items():
        raw_by_term = {}
        if any(foreground_set.intersection(members) for members in collection_sets.values()):
            try:
                enrichment = gp.enrich(
                    gene_list=foreground,
                    gene_sets=collection_sets,
                    background=background,
                    outdir=None,
                    cutoff=float(fdr_threshold),
                    no_plot=True,
                    verbose=False,
                )
                raw = getattr(enrichment, "results", None)
                if raw is None or getattr(raw, "empty", True):
                    raw = getattr(enrichment, "res2d", None)
                if raw is not None and not getattr(raw, "empty", True):
                    raw = raw.copy()
                    term_col = "Term" if "Term" in raw.columns else raw.columns[0]
                    raw_by_term = {
                        str(raw_row.get(term_col, "")).strip(): raw_row
                        for _, raw_row in raw.iterrows()
                    }
            except Exception:
                raw_by_term = {}

        collection_start = len(rows)
        for term, members in collection_sets.items():
            raw_row = raw_by_term.get(term)
            all_members = _unique_genes(gene_sets.get(term, members))
            hits = sorted(foreground_set & set(members))
            k = len(hits)
            n = len(foreground)
            K = len(members)
            N = len(background)
            fold_enrichment = (k / n) / (K / N) if n and K and N else np.nan
            pathway_id, pathway_name = split_pathway_term(term)
            pvalue = float(hypergeom.sf(k - 1, N, K, n))
            odds_ratio = _haldane_odds_ratio(k, n, K, N)
            combined_score = (
                float(raw_row.get("Combined Score", np.nan))
                if raw_row is not None and "Combined Score" in raw_row else np.nan
            )
            rows.append({
                "analysis_method": "ora",
                "collection": result_collection,
                "direction": str(direction or "all"),
                "pathway_id": pathway_id,
                "pathway_name": pathway_name,
                "Term": term,
                "overlap_k": k,
                "foreground_n": n,
                "pathway_background_K": K,
                "background_N": N,
                "GeneRatio": f"{k}/{n}",
                "BgRatio": f"{K}/{N}",
                "FoldEnrichment": fold_enrichment,
                "OddsRatio": odds_ratio,
                "CombinedScore": combined_score,
                "pval": pvalue,
                "fdr": np.nan,
                "genes_in_pathway": K,
                "database_gene_set_size": len(all_members),
                "matched_size": K,
                "total_genes": N,
                "hits": k,
                "hit_genes": hits,
                "matched_genes": members,
                "all_pathway_members": all_members,
                "details": hits,
            })

        collection_rows = rows[collection_start:]
        adjusted_values = _benjamini_hochberg([row["pval"] for row in collection_rows])
        for row, adjusted in zip(collection_rows, adjusted_values):
            row["fdr"] = float(adjusted)

    result = pd.DataFrame(rows)
    if not result.empty:
        result = result.sort_values(
            ["fdr", "pval", "FoldEnrichment"],
            ascending=[True, True, False],
        ).reset_index(drop=True)
    return result
