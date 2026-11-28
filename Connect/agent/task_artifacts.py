"""Durable, per-question analysis records, independent of the GUI.

Contexts are passed explicitly. Only named scientific values are captured: no
frame inspection, process-wide tracing, or implicit current-output directory.
"""
from __future__ import annotations

import hashlib
import html
import importlib.metadata
import json
import math
import os
import re
import shutil
import time
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import pandas as pd


ARCHIVE_SCHEMA = 1
CATEGORIES = ("01_inputs", "02_results", "03_figures", "04_parameters", "05_reports", "06_logs")

# Explicit material contracts. Adding a solver requires declaring its evidence
# here and calling capture_scope at its calculation/return boundaries.
EVIDENCE_FIELDS = {
    "_solve_excel_replicate_spearman": "analysis pair selected",
    "_excel_replicate_correlations": "frame correlations sheet",
    "_solve_excel_replicate_reactome_enrichment": "inputs identifier_mapping condition_rows condition_details intersection selected_row analysis_contract",
    "_solve_gene_table_lookup": "matches details",
    "_solve_methylation_expression_categories": "frame valid hyper hypo up identifiers contingency expected common_details details",
    "_solve_mirna_two_group_testing": "frame tests raw_mask bh_mask by_mask bonferroni_mask details",
    "_solve_excel_worksheet_group_aggregation": "group_counts group_tables entity_results rule tables",
    "_solve_multimodal_patient_overlap_or_skew": "moments clinical_patients expression_patients methylation_patients common",
    "_solve_legacy_gene_length_expression_correlation": "metadata annotation summaries group_samples lengths retained_ids correlations sample_counts global_lengths global_expression",
    "_solve_gene_length_expression_correlation": "metadata annotation group_summaries groups_to_calculate lengths correlations feature_counts details",
    "_mirna_pairwise_lfc_analysis": "counts metadata coefficients lfc result",
    "_solve_mirna_immune_celltype_analysis": "analysis",
    "_depmap_expression_essentiality_analysis": "common_lines common_genes result_frame result",
    "_solve_depmap_expression_essentiality": "analysis moments",
    "_control_tissue_deseq_analysis": "control_counts control_metadata deg_sets comparison_counts result",
    "_solve_control_tissue_deseq": "analysis",
    "_tissue_response_deseq_analysis": "metadata comparison_sets comparison_counts category_logfc result",
    "_solve_tissue_response_deseq": "analysis",
    "_solve_binary_logistic_regression": "model_frame design_with_intercept y model prediction_frame numeric_value",
    "_swarming_spline_summary": "modeling quadratic_design cubic_design natural_train quadratic cubic natural grid result",
    "_solve_swarming_group_statistics": "frame group_summary model_summary ratio_summary pvalues details",
    "_solve_neun_statistics": "frame kd control anova model cohen_d pooled_sd required details",
    "_solve_busco_single_copy_amino_acid_total": "targets total sequence_count per_archive archive_group_totals",
    "_blm_chip_cohort_summary": "metadata variants nonreference functional somatic comparisons nonreference_counts carrier_filtered_values carrier_somatic_values result",
    "_solve_blm_chip_cohort_statistics": "summary",
    "_bcg_covid_ordinal_summary": "frame model expected_table extended main_effect_model extended_model result",
    "_solve_bcg_covid_ordinal_and_chisquare": "summary",
    "_vcf_variant_summary": "result filter_counts total_records transitions transversions",
    "_solve_vcf_variant_statistics": "summaries",
    "_chromosome_methylation_summary": "all_sites filtered_sites length_map all_counts all_density filtered_counts filtered_density result",
    "_solve_chromosome_cpg_statistics": "summary",
    "_solve_pca_pc1": "stored_variance expression_df sample_order selected details",
    "_solve_strain_mutant_deseq": "basic fold_filtered single_not_double union_all details",
    "_solve_immune_sex_deseq": "details cd_selected other_selected cd_protein other_protein cd_all_protein cd_nonprotein significant",
    "_solve_combination_treatment_deseq": "analysis details foreground",
    "_solve_combination_treatment_reactome_overlap": "analysis details foreground",
    "_solve_combination_treatment_current_enrichment": "analysis details foreground background result",
    "_solve_asxl1_go_enrichment": "foreground model_frame go_result details",
    "_solve_asxl1_deseq": "details significant p_significant",
    "_solve_knockdown_replicate_deseq": "counts adjusted_counts before after",
    "_solve_ranked_differential_result": "work tested directional ranking_pool top significance_rule top_rows",
    "_detect_external_enrichment_gap": "",
}


def timestamp() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def safe_name(value: Any, limit: int = 65) -> str:
    raw = str(value)
    name = re.sub(r"[^\w.-]+", "_", raw, flags=re.UNICODE).strip(" ._") or "task"
    if name.upper().split(".")[0] in {"CON", "PRN", "AUX", "NUL", *[f"{p}{i}" for p in ("COM", "LPT") for i in range(1, 10)]}:
        name = "task_" + name
    if len(name) > limit:
        name = name[:limit - 11] + "_" + hashlib.sha256(raw.encode()).hexdigest()[:10]
    return name


def json_value(value: Any) -> Any:
    if isinstance(value, Mapping):
        return {str(k): json_value(v) for k, v in value.items() if not str(k).startswith("_artifact")}
    if isinstance(value, (list, tuple, set, pd.Index)):
        values = sorted(value, key=str) if isinstance(value, set) else value
        return [json_value(v) for v in values]
    if isinstance(value, np.ndarray):
        return json_value(value.tolist())
    if isinstance(value, np.generic):
        return json_value(value.item())
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if value is pd.NA or value is pd.NaT:
        return None
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (pd.DataFrame, pd.Series)):
        raise TypeError("Tables must be written as artifacts, not stringified into JSON.")
    return str(value)


def atomic_text(path: Path, content: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
    try:
        temporary.write_text(content, encoding="utf-8")
        replace_file(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def atomic_json(path: Path, payload: Any) -> None:
    atomic_text(path, json.dumps(json_value(payload), ensure_ascii=False, indent=2, allow_nan=False) + "\n")


def replace_file(source: Path, destination: Path) -> None:
    """Tolerate brief Windows reader/virus-scanner locks, never partial writes."""
    for attempt in range(6):
        try:
            os.replace(source, destination)
            return
        except PermissionError:
            if attempt == 5:
                raise
            time.sleep(0.02 * (attempt + 1))


def file_digest(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def context_of(context: Any) -> Any:
    return context.get("_artifact_context") if isinstance(context, Mapping) else context


def record_stage(context: Any, name: str, **values: Any) -> None:
    archive = context_of(context)
    if archive is not None:
        archive.capture(name, values)


def capture_scope(context: Any, name: str, scope: Mapping[str, Any]) -> None:
    """Capture only the declared material for a known scientific processor."""
    archive = context_of(context)
    if archive is None:
        return
    fields = EVIDENCE_FIELDS.get(name)
    if fields is None:
        archive.errors.append(f"No material contract is registered for {name}.")
        return
    values = {field: scope[field] for field in fields.split() if field in scope}
    if values:
        archive.capture(name.lstrip("_"), values)


def archive_snapshot(context: Any) -> dict:
    archive = context_of(context)
    return archive.snapshot() if archive is not None else {}


def restore_snapshot(context: Any, snapshot: Any) -> bool:
    archive = context_of(context)
    return archive.restore(snapshot) if archive is not None else True


class ArtifactStore:
    """Reuse file digests within one run, including shared input files."""
    def __init__(self) -> None:
        self.digests: dict[tuple, str] = {}

    def digest(self, path: Path) -> str:
        stat = path.stat()
        key = (str(path.resolve()), stat.st_size, stat.st_mtime_ns)
        if key not in self.digests:
            self.digests[key] = file_digest(path)
        return self.digests[key]


class TaskArchive:
    def __init__(self, directory: Path, bundle: Mapping[str, Any], *, store: ArtifactStore | None = None, detail_mode: str = "auto") -> None:
        self.root = Path(directory).resolve()
        self.bundle = dict(bundle)
        self.store = store or ArtifactStore()
        self.detail_mode = detail_mode
        self.detail_recorder = None
        self.artifacts: list[dict] = []
        self.errors: list[str] = []
        self.steps: list[dict] = []
        self.started = time.perf_counter()
        self.started_at = timestamp()
        self.export_seconds = 0.0
        self.restored = set()
        for category in CATEGORIES:
            (self.root / category).mkdir(parents=True, exist_ok=True)
        self.write_json("04_parameters/task_summary.json", {"task_id": bundle.get("task_unit_id") or bundle.get("task_id"), "status": "pending", "archive_status": "pending"})
        self.write_text("README.txt", "Task queued. Analysis has not started.\n")

    def write_text(self, relative: str, content: str) -> None:
        atomic_text(self.root / relative, content)

    def write_json(self, relative: str, value: Any) -> None:
        atomic_json(self.root / relative, value)

    def event(self, name: str, **details: Any) -> None:
        event = {"time": timestamp(), "event": name, **details}
        with (self.root / "06_logs/steps.jsonl").open("a", encoding="utf-8") as handle:
            handle.write(json.dumps(json_value(event), ensure_ascii=False) + "\n")
        with (self.root / "06_logs/run_log.txt").open("a", encoding="utf-8") as handle:
            handle.write(f"{event['time']} {name}: {json.dumps(json_value(details), ensure_ascii=False)}\n")

    def begin(self, question: str, user_request: str, solver_policy: str) -> None:
        from .task_understanding import is_answer_key_path
        # Directory creation precedes execution for all tasks. Do not include
        # time spent waiting for earlier questions in this question's runtime.
        self.started = time.perf_counter()
        self.started_at = timestamp()
        sources = self.bundle.get("source_instruction_files") or [self.bundle.get("primary_instruction_file") or self.bundle.get("question_file")]
        full_texts = []
        for index, source in enumerate(dict.fromkeys(str(p) for p in sources if p), 1):
            path = Path(source)
            if is_answer_key_path(path):
                continue
            if path.is_file():
                text = path.read_text(encoding="utf-8-sig", errors="replace")
                self.write_text(f"01_inputs/instructions/{index:02d}_{safe_name(path.name)}", text)
                full_texts.append(text)
        self.write_text("01_inputs/question.txt", "\n\n".join(full_texts) or question)
        self.write_text("01_inputs/executed_question.txt", question)
        self.write_json("04_parameters/request.json", {"user_request": user_request, "solver_policy": solver_policy, "instruction_sources": sources, "executed_question": question})
        self.write_json("01_inputs/input_manifest.json", {"discovered": [{"path": p.get("path"), "usage": "discovered"} for p in self.bundle.get("data_files", []) if p.get("path")], "used": []})
        self.write_json("04_parameters/task_summary.json", {"status": "running", "archive_status": "running", "started_at": self.started_at})
        self.event("task_started", solver_policy=solver_policy)
        from .detailed_record import DetailedRecorder, resolve_detail_policy
        policy = resolve_detail_policy(user_request, self.detail_mode, task_text=question)
        selector = policy.get("question_selector")
        if selector:
            digit = str("一二三四五六七八九十".find(selector) + 1) if selector in "一二三四五六七八九十" else selector
            policy["enabled"] = policy["enabled"] and digit == str(self.bundle.get("_detail_question_index", ""))
        if policy["enabled"]:
            self.detail_recorder = DetailedRecorder(self.root, question, policy=policy, question_id=str(self.bundle.get("task_unit_id") or self.bundle.get("task_id") or self.root.name))
            self.detail_recorder.plan({"summary": "根据问题、数据和既有分析能力匹配工作流；实际材料阶段逐步记录。", "steps": [{"id": "solve", "tool": "solve_task_bundle", "goal": question}]})
            self.detail_recorder.record["understanding"] = {"solver_policy": solver_policy, "user_request": user_request, "question": question, "inputs": self.bundle.get("data_files") or []}
            recorded = self.detail_recorder.start_step('inspect_question_inputs', goal='理解本题并登记输入')
            self.detail_recorder.parameters(recorded, {'question': question, 'discovered_data_file_count': len(self.bundle.get('data_files') or []), 'solver_policy': solver_policy}, source='question_and_discovery')
            for name in ('01_inputs/question.txt', '01_inputs/executed_question.txt', '01_inputs/input_manifest.json'):
                self.detail_recorder.artifact(self.root / name, role='question_input', consumed=True)
            self.detail_recorder.process(recorded, '已读取本题完整要求并登记发现的数据文件，后续按实际方法保存每个科学阶段。')
            self.detail_recorder.finish_step(recorded, 'completed')

    def _register(self, path: Path, step: str, kind: str, **extra: Any) -> dict:
        item = {"path": path.relative_to(self.root).as_posix(), "step": step, "kind": kind, "bytes": path.stat().st_size, "sha256": self.store.digest(path), **extra}
        self.artifacts.append(item)
        if self.detail_recorder is not None and self.detail_recorder.current:
            self.detail_recorder.artifact(path, role=kind, **extra)
        return {"artifact": item["path"], **extra}

    def _value(self, value: Any, directory: Path, label: str, step: str) -> Any:
        label = safe_name(label, 48) + "_" + hashlib.sha256(str(label).encode()).hexdigest()[:8]
        if isinstance(value, pd.Series):
            value = value.to_frame(name=value.name if value.name is not None else "value")
        if isinstance(value, np.ndarray) and value.ndim in (1, 2):
            value = pd.DataFrame(value)
        if isinstance(value, pd.DataFrame):
            suffix = ".csv.gz" if value.size > 50000 else ".csv"
            path = directory / (label + suffix)
            # CSV preserves actual index values, including genes and sample IDs.
            temporary = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
            try:
                value.to_csv(temporary, encoding="utf-8-sig", index=True, compression={"method": "gzip", "compresslevel": 1, "mtime": 0} if suffix.endswith("gz") else None)
                replace_file(temporary, path)
            finally:
                temporary.unlink(missing_ok=True)
            return self._register(path, step, "table", rows=len(value), columns=[str(c) for c in value.columns], index_names=[str(n) for n in value.index.names])
        if isinstance(value, Mapping):
            # Keep stage paths short on Windows, with collision-resistant labels.
            return {str(k): self._value(v, directory, label + "_" + str(k), step) for k, v in value.items() if not str(k).startswith("_artifact")}
        if isinstance(value, (list, tuple, set, pd.Index)):
            values = sorted(value, key=str) if isinstance(value, set) else list(value)
            if values and all(isinstance(v, Mapping) and not any(isinstance(x, (pd.DataFrame, pd.Series)) for x in v.values()) for v in values):
                return self._value(pd.DataFrame([json_value(v) for v in values]), directory, label, step)
            if values and all(v is None or isinstance(v, (str, int, float, bool, np.generic)) for v in values):
                return self._value(pd.DataFrame({"value": values}), directory, label, step)
            return [self._value(v, directory, f"{label}_{i}", step) for i, v in enumerate(values)]
        # statsmodels fits: retain actual model inputs and estimated parameters.
        if hasattr(value, "params") and hasattr(value, "pvalues") and hasattr(value, "model"):
            model = value.model
            exog = np.asarray(model.exog)
            # OrderedModel appends category thresholds to exog_names although
            # those parameters are not columns in the predictor matrix.
            exog_names = list(getattr(model, "exog_names", []) or [])[:exog.shape[1]]
            if len(exog_names) != exog.shape[1]:
                exog_names = [f"x{i}" for i in range(exog.shape[1])]
            return self._value({"coefficients": pd.DataFrame({"estimate": value.params, "p_value": value.pvalues}), "design_matrix": pd.DataFrame(exog, columns=exog_names), "response": np.asarray(model.endog), "aic": getattr(value, "aic", None), "log_likelihood": getattr(value, "llf", None)}, directory, label, step)
        return json_value(value)

    def capture(self, name: str, values: Mapping[str, Any]) -> None:
        start = time.perf_counter()
        step = f"step_{len(self.steps) + 1:03d}_{safe_name(name, 48)}"
        category = "01_inputs" if name.endswith("_inputs") or name == "pca_prepared_matrix" else "02_results"
        directory = self.root / category / step
        detailed_step = self.detail_recorder.start_step("scientific_stage", goal=name, requested={"stage": name}) if self.detail_recorder else None
        before_errors = len(self.errors)
        try:
            directory.mkdir(exist_ok=False)
            metadata = {str(key): self._value(value, directory, str(key), step) for key, value in values.items()}
            path = directory / "stage.json"
            atomic_json(path, metadata)
            self._register(path, step, "stage_record")
            self.steps.append({"id": step, "name": name, "status": "completed", "record": path.relative_to(self.root).as_posix()})
            if detailed_step:
                self.detail_recorder.parameters(detailed_step, metadata, source="saved_scientific_stage")
                from .readable_report import explain_step
                explanation = explain_step(detailed_step)
                detailed_step['narrative'] = explanation
                self.detail_recorder.process(detailed_step, '本步登记已完成科学阶段的实际材料；阶段记录时间对应材料保存。')
                self.detail_recorder.process(detailed_step, explanation['paragraphs'][0])
            self.event("stage_saved", stage=step)
            self.write_json("05_reports/artifact_manifest.json", {"schema": ARCHIVE_SCHEMA, "artifacts": self.artifacts, "steps": self.steps, "errors": self.errors})
        except (OSError, ValueError, TypeError) as exc:
            self.errors.append(f"{name}: {type(exc).__name__}: {exc}")
        finally:
            self.export_seconds += time.perf_counter() - start
            if detailed_step:
                self.detail_recorder.finish_step(detailed_step, "completed" if len(self.errors) == before_errors else "failed", {"message": "已保存阶段实际数据、参数和材料索引。"}, error="; ".join(self.errors[before_errors:]))

    def snapshot(self) -> dict:
        artifacts = list(self.artifacts)
        known = {item['path'] for item in artifacts}
        by_path = {item['path']: item for item in artifacts}
        if self.detail_recorder:
            for item in self.detail_recorder.artifacts:
                if item['path'] in by_path:
                    by_path[item['path']] = {**by_path[item['path']], 'id': item['id'], 'role': item['role']}
                if not item['external'] and item['path'] not in known and item['role'] != 'question_input':
                    artifacts.append({**item, 'kind': item['role'], 'step': item['producer_step_id']})
                    known.add(item['path'])
        return {"schema": ARCHIVE_SCHEMA, "root": str(self.root), "artifacts": [by_path.get(item["path"], item) for item in artifacts], "steps": list(self.steps), "complete": not self.errors and not (self.detail_recorder and self.detail_recorder.errors), "detail_capability": 2 if self.detail_recorder else 0, "detailed_steps": json_value([step for step in self.detail_recorder.steps if step["tool"] not in {"inspect_question_inputs", "answer_derivation"}]) if self.detail_recorder else []}

    def restore(self, snapshot: Any) -> bool:
        if not isinstance(snapshot, Mapping) or snapshot.get("schema") != ARCHIVE_SCHEMA or not snapshot.get("complete"):
            return False
        if self.detail_recorder and snapshot.get("detail_capability") != 2:
            return False
        source_root = Path(str(snapshot.get("root") or "")).resolve()
        entries = snapshot.get("artifacts") or []
        identity = hashlib.sha256(json.dumps(json_value(snapshot), sort_keys=True).encode()).hexdigest()
        if identity in self.restored:
            return True
        try:
            for entry in entries:
                source = (source_root / entry["path"]).resolve()
                source.relative_to(source_root)
                if not source.is_file() or self.store.digest(source) != entry["sha256"]:
                    return False
        except (OSError, ValueError, KeyError):
            return False
        if source_root == self.root:
            return True
        # Flatten restored stages to avoid recursively growing paths on Windows.
        # Remap embedded artifact references alongside the physical files.
        directories = {}
        path_map = {}
        for entry in entries:
            parent = str(Path(entry["path"]).parent)
            if parent not in directories:
                directories[parent] = f"step_{len(self.steps) + len(directories) + 1:03d}_cached_{identity[:8]}"
            original_category = Path(entry["path"]).parts[0]
            category = original_category if original_category in CATEGORIES else "02_results"
            path_map[entry["path"]] = (Path(category) / directories[parent] / Path(entry["path"]).name).as_posix()

        def remap(value):
            if isinstance(value, dict):
                return {key: remap(item) for key, item in value.items()}
            if isinstance(value, list):
                return [remap(item) for item in value]
            return path_map.get(value, value) if isinstance(value, str) else value

        cached_step = self.detail_recorder.start_step("cache_restore", goal="校验并恢复已保存的分析材料", requested={"cache_source_root": str(source_root)}) if self.detail_recorder else None
        try:
            for entry in entries:
                source = source_root / entry["path"]
                dest = self.root / path_map[entry["path"]]
                dest.parent.mkdir(parents=True, exist_ok=True)
                if entry.get("kind") == "stage_record":
                    atomic_json(dest, remap(json.loads(source.read_text(encoding="utf-8"))))
                else:
                    shutil.copy2(source, dest)
                self._register(dest, dest.parent.name, entry.get("kind", "file"), **{k: v for k, v in entry.items() if k in {"rows", "columns", "index_names"}})
            self.steps.extend({"id": name, "name": "Restored persisted analysis materials", "status": "completed"} for name in directories.values())
            self.restored.add(identity)
            self.event("cache_materials_restored", artifact_count=len(entries))
            if cached_step:
                old_artifacts = {item.get('id'): item for item in entries if item.get('id')}
                id_map = {}
                for original in snapshot.get('detailed_steps') or []:
                    restored_step = self.detail_recorder.start_step('cached:' + original['tool'], goal='缓存阶段：' + original['goal'], requested=remap(original.get('requested_parameters') or {}))
                    id_map[original['id']] = restored_step['id']
                    restored_step['parent_step_id'] = id_map.get(original.get('parent_step_id'), cached_step['id'])
                    restored_step['record_origin'] = 'cache_restored; 本次未重新执行原始计算'
                    restored_step['parameters'] = remap(original.get('parameters') or [])
                    restored_step['summary'] = {'historical_status': original.get('status'), 'historical_started_at': original.get('started_at'), 'historical_duration_seconds': original.get('duration_seconds'), 'historical_summary': remap(original.get('summary') or {})}
                    restored_step['process'] = ['从校验通过的材料缓存恢复此阶段。'] + ['[历史事件] ' + str(message) for message in original.get('process') or []]
                    for identifier in original.get('outputs') or []:
                        artifact = old_artifacts.get(identifier)
                        if artifact:
                            self.detail_recorder.artifact(self.root / path_map[artifact['path']], step=restored_step, role=artifact.get('role', artifact.get('kind', 'cache_material')))
                    self.detail_recorder.finish_step(restored_step, 'restored', {'message': '原始阶段与已保存材料对应关系已恢复。'})
                self.detail_recorder.finish_step(cached_step, "completed", {"message": f"校验并恢复 {len(entries)} 个材料；本次未重新计算。"})
            return True
        except (OSError, ValueError, TypeError) as exc:
            self.errors.append(f"Cache material export failed: {exc}")
            if cached_step:
                self.detail_recorder.finish_step(cached_step, "failed", error=str(exc))
            return False

    def finish(self, result: dict) -> dict:
        from .task_understanding import is_answer_key_path
        files_used = []
        for raw in dict.fromkeys(result.get("files_used") or []):
            path = Path(raw)
            if is_answer_key_path(path):
                continue
            entry = {"path": str(path), "usage": "used"}
            try:
                stat = path.stat()
                entry.update(bytes=stat.st_size, mtime_ns=stat.st_mtime_ns, sha256=self.store.digest(path))
            except OSError as exc:
                entry["error"] = str(exc)
                self.errors.append(f"Input provenance unavailable: {path}: {exc}")
            files_used.append(entry)
        self.write_json("01_inputs/input_manifest.json", {"discovered": self.bundle.get("data_files") or [], "used": files_used, "source_mode": "external_originals_with_checksums"})
        for raw in list(result.get("output_files") or []):
            path = Path(raw)
            if not path.is_file():
                self.errors.append(f"Expected tool output is missing: {path}")
                continue
            if path.is_file() and not is_answer_key_path(path):
                try:
                    try:
                        path.resolve().relative_to(self.root)
                        dest = path
                    except ValueError:
                        dest = self.root / "02_results" / "tool_outputs" / (hashlib.sha256(str(path.resolve()).encode()).hexdigest()[:8] + "_" + path.name)
                        dest.parent.mkdir(parents=True, exist_ok=True)
                        shutil.copy2(path, dest)
                    self._register(dest, "built_in_tool", "tool_output")
                except (OSError, ValueError) as exc:
                    self.errors.append(f"Tool output export failed: {path}: {exc}")
        details = result.get("details") or {}
        self.write_json("04_parameters/analysis_spec.json", result.get("analysis_spec") or {})
        self.write_json("04_parameters/effective_parameters.json", {"method": result.get("method"), "details": details, "audit_manifest": result.get("audit_manifest") or {}})
        versions = {}
        for package in ("pandas", "numpy", "scipy", "statsmodels", "pydeseq2"):
            try:
                versions[package] = importlib.metadata.version(package)
            except importlib.metadata.PackageNotFoundError:
                versions[package] = "not-installed"
        reproducibility = {"task_id": result.get("task_id"), "solver_policy": result.get("solver_policy"), "method": result.get("method"), "solver_code_fingerprint": result.get("solver_code_fingerprint"), "runtime_versions": versions, "inputs": files_used, "specification": result.get("analysis_spec") or {}, "audit": result.get("audit_manifest") or {}, "cache_source": details.get("task_result_cache", "computed")}
        self.write_json("04_parameters/ai_reproducibility.json", reproducibility)
        self.write_text("04_parameters/ai_reproducibility.txt", json.dumps(json_value(reproducibility), ensure_ascii=False, indent=2))
        self.write_text("02_results/answer.txt", str(result.get("answer") or "No final answer: " + str(result.get("status"))) + "\n")
        # The evidence row points to the real stage tables, never just an answer.
        evidence = pd.DataFrame([{"answer": result.get("answer", ""), "candidate_answer": result.get("candidate_answer", ""), "method": result.get("method", ""), "evidence": result.get("evidence", ""), "stage_files": ";".join(a["path"] for a in self.artifacts)}])
        evidence.to_csv(self.root / "02_results/answer_evidence.csv", index=False, encoding="utf-8-sig")
        computational = result.get("execution_status") == "success" or result.get("status") in {"answered", "answered_with_assumptions", "no_significant_result", "partially_completed"}
        if computational and not self.artifacts:
            self.errors.append("No computational materials were recorded for this result.")
        status = "incomplete" if self.errors else "complete"
        result.update(task_output_dir=str(self.root), report_path=str(self.root / "05_reports/analysis_report.md"), archive_status=status, artifact_count=len(self.artifacts), elapsed_seconds=round(time.perf_counter() - self.started, 6), cache_source=details.get("task_result_cache", "computed"))
        result["archive_errors"] = list(self.errors)
        lines = [f"Task: {result.get('task_id', '')}", f"Result status: {result.get('status', '')}", f"Archive status: {status}", f"Answer: {result.get('answer') or '(no final answer)'}", "", "Start with 05_reports/analysis_report.md, then 02_results/answer_evidence.csv.", "Original instruction: 01_inputs/question.txt", "Executed instruction: 01_inputs/executed_question.txt", "Effective parameters: 04_parameters/effective_parameters.json", "", "Warnings / incomplete stages:", *[str(x) for x in result.get("limitations", [])], *self.errors]
        self.write_text("README.txt", "\n".join(lines) + "\n")
        report = [f"# {result.get('task_id', 'Task')}", "", *lines[1:6], "", str(result.get("evidence") or ""), "", "## Saved analysis materials", ""]
        report.extend(f"- [{a['path']}](../{a['path']})" for a in self.artifacts)
        report.extend(["", "## Unfinished work / limitations", "", *[str(x) for x in result.get("limitations", [])], json.dumps(json_value(result.get("unfulfilled_parts") or []), ensure_ascii=False), *self.errors])
        self.write_text("05_reports/analysis_report.md", "\n".join(report) + "\n")
        self.write_text("05_reports/ai_manual_reproduction_guide.md", "# Reproduction guide\n\n1. Read the exact executed question in `../01_inputs/executed_question.txt`.\n2. Verify input paths and SHA-256 values in `../01_inputs/input_manifest.json`. Original inputs are referenced, not duplicated.\n3. Use the recorded method, effective parameters and runtime versions in `../04_parameters/`.\n4. Inspect each saved stage table and its stage.json. Compare the recorded evidence and final answer.\n5. To rerun, select this question's original instruction and data in AMORA and execute the task in a new output directory with the recorded solver policy.\n\n" + "\n".join(self.errors))
        for name, field in (("trace.md", "trace_markdown"),):
            if details.get(field):
                self.write_text("05_reports/" + name, str(details[field]))
        result["elapsed_seconds"] = round(time.perf_counter() - self.started, 6)
        self.event("task_finished", status=result.get("status"), archive_status=status)
        self.write_json("06_logs/run_timing.json", {"started_at": self.started_at, "finished_at": timestamp(), "duration_seconds": result["elapsed_seconds"], "material_export_seconds": round(self.export_seconds, 6)})
        self.write_json("05_reports/artifact_manifest.json", {"schema": ARCHIVE_SCHEMA, "archive_status": status, "artifacts": self.artifacts, "steps": self.steps, "errors": self.errors})
        if self.detail_recorder:
            self.detail_recorder.record["method"] = result.get("method")
            self.detail_recorder.record["analysis_spec"] = result.get("analysis_spec") or {}
            self.detail_recorder.errors.extend(self.errors)
            recorded = self.detail_recorder.start_step('answer_derivation', goal='汇总本题的答案与依据')
            self.detail_recorder.parameters(recorded, {key: result.get(key) for key in ('method', 'answer', 'candidate_answer', 'details', 'analysis_spec', 'evidence', 'limitations', 'status')}, source='actual_question_result')
            for name in ('02_results/answer.txt', '02_results/answer_evidence.csv', '04_parameters/effective_parameters.json', '04_parameters/analysis_spec.json', '01_inputs/input_manifest.json'):
                self.detail_recorder.artifact(self.root / name, role='answer_evidence')
            if result.get('evidence'):
                self.detail_recorder.process(recorded, str(result['evidence']))
            self.detail_recorder.finish_step(recorded, 'completed', {'answer': result.get('answer'), 'message': '本题结果已汇总，假设与限制单独列出。'})
            result.update(self.detail_recorder.finalize(result))
        outputs = [str(p) for p in self.root.rglob("*") if p.is_file()]
        outputs.extend(str(self.root / p) for p in ("02_results/result.json", "04_parameters/task_summary.json", "05_reports/output_index.txt"))
        result["output_files"] = list(dict.fromkeys(outputs))
        self.write_json("02_results/result.json", result)
        self.write_json("04_parameters/task_summary.json", result)
        self.write_text("05_reports/output_index.txt", "\n".join(sorted(Path(p).relative_to(self.root).as_posix() for p in result["output_files"])) + "\n")
        return result


class CollectionArchive:
    def __init__(self, output_dir: Path, task_units: list, tasks_root: Path | None = None, *, detail_mode: str = "auto") -> None:
        self.output = Path(output_dir).resolve()
        self.root = Path(tasks_root).resolve() if tasks_root else self.output / "tasks"
        self.root.mkdir(parents=True, exist_ok=True)
        self.store = ArtifactStore()
        self.tasks = []
        self.records = []
        names = set()
        for index, unit in enumerate(task_units):
            task_id = str(unit.get("task_unit_id") or unit.get("task_id") or Path(unit["task_dir"]).name)
            base = safe_name(task_id)
            name = base
            if name.casefold() in names or (self.root / name).exists():
                name = base + "_" + uuid.uuid4().hex[:10]
            names.add(name.casefold())
            archive = TaskArchive(self.root / name, dict(unit, _detail_question_index=index + 1), store=self.store, detail_mode=detail_mode)
            self.tasks.append(archive)
            self.records.append({"task_id": task_id, "status": "pending", "archive_status": "pending", "task_output_dir": str(archive.root), "report_path": ""})
        self.write_index()

    def write_index(self) -> None:
        atomic_json(self.output / "collection_manifest.json", {"schema": ARCHIVE_SCHEMA, "task_count": len(self.records), "tasks": self.records})
        rows = []
        for record in self.records:
            path = Path(record.get("readable_report_path") or record["detailed_report_path"]) if record.get("detailed_report_path") else Path(record["task_output_dir"]) / "README.txt"
            relative = Path(os.path.relpath(path, self.output)).as_posix()
            values = [record.get(k, "") for k in ("task_id", "status", "archive_status", "answer")]
            rows.append("<tr>" + "".join("<td>" + html.escape(str(v)) + "</td>" for v in values) + '<td><a href="' + html.escape(relative, quote=True) + '">Open task</a></td></tr>')
        atomic_text(self.output / "task_index.html", '<!doctype html><html><meta charset="utf-8"><title>AMORA task index</title><style>body{font:15px system-ui;margin:2rem}table{border-collapse:collapse}td,th{border:1px solid #ddd;padding:.5rem}input{padding:.5rem;margin:1rem 0}</style><h1>AMORA task index</h1><input id="filter" placeholder="Filter task, status or answer" oninput="for(const r of document.querySelectorAll(\'tbody tr\'))r.hidden=!r.textContent.toLowerCase().includes(this.value.toLowerCase())"><table><thead><tr><th>Task</th><th>Result</th><th>Archive</th><th>Answer</th><th>Files</th></tr></thead><tbody>' + "".join(rows) + '</tbody></table></html>')

    def update(self, index: int, record: dict) -> None:
        self.records[index] = {k: record.get(k, "") for k in ("task_id", "status", "archive_status", "answer", "task_output_dir", "report_path", "elapsed_seconds", "detail_record_status", "detailed_report_path", "readable_report_path")}
        self.write_index()
        with (self.output / "collection_events.jsonl").open("a", encoding="utf-8") as handle:
            handle.write(json.dumps({"time": timestamp(), **self.records[index]}, ensure_ascii=False) + "\n")
