"""Explicit, durable workflow records shared by GUI, solvers, CLI and MCP.

Records describe observed operations and artifacts, never inferred model thoughts.
Recording failures are isolated from scientific execution and reported separately.
"""
from __future__ import annotations

import csv
import functools
import hashlib
import inspect
import json
import math
import os
import re
import time
import uuid
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping


SCHEMA_VERSION = 1
MODES = ("auto", "detailed", "standard")
_POSITIVE = re.compile(
    r"详细(?:步骤|过程|流程|记录|信息|输出)|详细说明.{0,8}(?:每|过程|步骤)|(?:步骤|过程|流程)(?:详细|记录)|"
    r"完整(?:的)?(?:(?:分析|运行|执行)(?:的)?)?(?:过程|流程|记录|日志)|全过程|逐步(?:说明|记录|输出)|"
    r"(?:说明|记录|输出).{0,8}(?:工具选择原因|参数依据|筛选过程|下一步处理)|"
    r"每个基因.{0,8}完整统计(?:参数|结果)|"
    r"每(?:一)?步.{0,16}(?:记录|说明|输出|工具|参数)|"
    r"(?:保存|保留|输出).{0,12}(?:中间(?:文件|结果)|完整统计|全部统计)|"
    r"(?:detailed\s+(?:steps|report|workflow|output|process)|step[- ]by[- ]step|"
    r"(?:full|complete)\s+(?:workflow|process|analysis|run|running|execution)\s+(?:record|report|log)|"
    r"(?:save|preserve|export)\s+(?:all\s+)?intermediate\s+(?:results|files))", re.I)
_NEGATIVE = re.compile(
    r"(?:只|仅)(?:需要)?(?:输出|给出|解释)(?:最终)?结果|(?:不要|无需|不需要|不用|不必).{0,8}(?:详细(?:步骤|过程|记录|输出)|完整(?:的)?(?:(?:分析|运行|执行)(?:的)?)?(?:过程|流程|记录|日志)|过程记录|中间文件)|"
    r"(?:do\s+not|don't|no|without)\s+(?:(?:provide|save|show|output|export)\s+)?(?:a\s+)?(?:detailed\s+(?:steps|report|output)|step[- ]by[- ]step|(?:full|complete)\s+(?:workflow|process|analysis|run|running|execution)\s+(?:record|report|log))", re.I)


def resolve_detail_policy(request: str = "", mode: str = "auto", *, task_text: str = "") -> dict:
    if mode not in MODES:
        raise ValueError("detail_mode must be auto, detailed, or standard")
    text = str(request or "")
    # Natural-language commands override settings, but not strings inside paths.
    semantic = re.sub(r"(?:[A-Za-z]:[\\/]|/)[^\s\n，；]*", "", text)
    neg = list(_NEGATIVE.finditer(semantic))
    cleaned = _NEGATIVE.sub("", semantic)
    pos = list(_POSITIVE.finditer(cleaned))
    source = "invocation_setting" if mode != "auto" else "default_auto"
    enabled = mode == "detailed"
    if pos:
        enabled, source = True, "explicit_user"
    elif neg:
        enabled, source = False, "explicit_user"
    elif mode == "auto" and task_text:
        inherited = resolve_detail_policy(task_text)
        enabled, source = inherited["enabled"], "task_instruction" if inherited["enabled"] else source
    scope = re.search(r"(?:只|仅).{0,10}第\s*([一二三四五六七八九十\d]+)\s*(?:个)?问题", semantic)
    return {"mode": mode, "enabled": enabled, "source": source,
            "scope": "question" if scope else "run", "question_selector": scope.group(1) if scope else "",
            "persist_requested": bool(re.search(r"(?:以后|今后|默认).{0,8}(?:都|详细|记录)", semantic))}


def safe_value(value: Any) -> Any:
    """Serialize factual metadata, excluding credentials and runtime objects."""
    if isinstance(value, Mapping):
        return {str(k): safe_value(v) for k, v in value.items()
                if not str(k).startswith("_") and not re.search(r"api.?key|secret|password|authorization|access.?token", str(k), re.I)}
    if isinstance(value, (list, tuple, set)):
        return [safe_value(v) for v in (sorted(value, key=str) if isinstance(value, set) else value)]
    if isinstance(value, Path):
        return str(value)
    if hasattr(value, "columns") and hasattr(value, "shape"):
        return {"rows": int(value.shape[0]), "columns": list(map(str, value.columns)), "material": "table_not_embedded"}
    if hasattr(value, "item"):
        try:
            return safe_value(value.item())
        except (ValueError, TypeError):
            pass
    if value is None or isinstance(value, (str, int, bool)):
        return value
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    return str(value)


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="milliseconds")


def relative_path(path: Any, base: Any) -> str:
    """Keep absolute originals when Windows inputs are on another drive."""
    source = Path(path).resolve()
    if not source.is_relative_to(Path(base).resolve()):
        return source.as_posix()
    try:
        return os.path.relpath(source, base).replace('\\', '/')
    except ValueError:
        return source.as_posix()


def recorder_for(state: Any = None, host: Any = None):
    if isinstance(state, Mapping):
        archive = state.get("_artifact_context")
        if archive is not None:
            return getattr(archive, 'detail_recorder', None)
        if state.get("_detail_recorder") is not None:
            return state["_detail_recorder"]
    if host is None:
        return None
    # Recorder handles are Python instance state. Avoid Qt's __getattr__,
    # which accesses the C++ object even for an uninitialized wrapper.
    try:
        return object.__getattribute__(host, "__dict__").get("_ai_detail_recorder")
    except AttributeError:
        return None


def recorded_tool(tool: str):
    """Wrap explicit tool boundaries, including nested direct tool calls."""
    def decorate(function):
        @functools.wraps(function)
        def wrapped(host, args, state, *rest, **kwargs):
            recorder = recorder_for(state, host)
            if recorder is None:
                if isinstance(state, Mapping) and state.get('_artifact_context') is not None:
                    previous_recorder = getattr(host, '_ai_detail_recorder', None)
                    host._ai_detail_recorder = None
                    try:
                        return function(host, args, state, *rest, **kwargs)
                    finally:
                        host._ai_detail_recorder = previous_recorder
                return function(host, args, state, *rest, **kwargs)
            owns = not recorder.current or recorder.current["tool"] != tool or recorder.current.get("tool_entered")
            step = recorder.start_step(tool, goal=tool, requested=args) if owns else recorder.current
            step["tool_entered"] = True
            previous_recorder = getattr(host, '_ai_detail_recorder', None)
            host._ai_detail_recorder = recorder
            actual = host._merge_ai_agent_args_with_user_params(args) if hasattr(host, "_merge_ai_agent_args_with_user_params") else args
            recorder.parameters(step, actual, source="merged_runtime")
            call_rest = list(rest)
            if call_rest and callable(call_rest[0]):
                original_log = call_rest[0]
                def logged(message, *more):
                    recorder.process(recorder.current or step, str(message))
                    return original_log(message, *more)
                call_rest[0] = logged
            try:
                result = function(host, args, state, *call_rest, **kwargs)
                recorder._guard(lambda: recorder.tool_result(step, result, actual))
                if owns:
                    recorder.finish_step(step, (result or {}).get("status", "completed"), result)
                return result
            except BaseException as exc:
                recorder.finish_step(step, "cancelled" if not isinstance(exc, Exception) or "cancel" in str(exc).lower() else "failed", error=str(exc))
                raise
            finally:
                host._ai_detail_recorder = previous_recorder
        return wrapped
    return decorate


def recorded_computation(recorder, tool: str):
    """Explicit wrapper for inner computations with varied signatures."""
    def decorate(function):
        signature = inspect.signature(function)
        @functools.wraps(function)
        def wrapped(*args, **kwargs):
            if recorder is None:
                return function(*args, **kwargs)
            arguments = signature.bind(*args, **kwargs)
            arguments.apply_defaults()
            parameters = {key: value for key, value in arguments.arguments.items() if key not in {'self', 'state', 'log', 'artifact_context'}}
            step = recorder.start_step(tool, goal=tool, requested=parameters)
            try:
                result = function(*args, **kwargs)
                if hasattr(result, 'columns'):
                    recorder.table('full_computation_result', result, role='full_statistics', index=True)
                    recorder.parameters(step, {'result_rows': len(result), 'result_columns': list(map(str, result.columns))})
                    for name, value in (result.attrs.get('detail_materials') or {}).items():
                        if hasattr(value, 'columns'):
                            recorder.table(name, value, role='model_diagnostics', index=True)
                        else:
                            recorder.parameters(step, {name: value})
                elif isinstance(result, Mapping):
                    recorder._guard(lambda: recorder.tool_result(step, result, parameters))
                elif isinstance(result, tuple) and tool == 'gsea_permutations':
                    import pandas as pd
                    recorder.table('gsea_engine_all_results', pd.DataFrame(result[0]), role='statistical_results')
                    recorder.table('gsea_engine_significant_results', pd.DataFrame(result[1]), role='significant_results')
                recorder.finish_step(step, 'completed', {'message': '计算已完成；实际输入和输出见本步材料。'})
                return result
            except BaseException as exc:
                recorder.finish_step(step, 'cancelled' if 'cancel' in str(exc).lower() else 'failed', error=str(exc))
                raise
        return wrapped
    return decorate


def recorded_operation(tool: str):
    """Find the active recorder for a method with a non-tool signature."""
    def decorate(function):
        signature = inspect.signature(function)
        @functools.wraps(function)
        def wrapped(*args, **kwargs):
            bound = signature.bind(*args, **kwargs)
            recorder = recorder_for(bound.arguments.get('state'), bound.arguments.get('self'))
            if recorder is None:
                return function(*args, **kwargs)
            return recorded_computation(recorder, tool)(function)(*args, **kwargs)
        return wrapped
    return decorate


class DetailedRecorder:
    def __init__(self, root: Any, request: str, *, policy: dict | None = None, question_id: str = "q001"):
        self.root = Path(root).resolve()
        self.directory = self.root / "08_detailed_record"
        self.steps: list[dict] = []
        self.stack: list[dict] = []
        self.artifacts: list[dict] = []
        self.errors: list[str] = []
        self._artifacts_by_path: dict[str, dict] = {}
        self._ticks: dict[str, float] = {}
        self.record = {"schema_version": SCHEMA_VERSION, "run_id": uuid.uuid4().hex[:16],
                       "question_id": question_id, "request": request, "policy": policy or {"enabled": True},
                       "started_at": now(), "status": "planning", "plans": [], "steps": self.steps,
                       "artifacts": self.artifacts, "errors": self.errors, "child_reports": []}
        self.parameter_origins = {}
        self.table_export_seconds = 0.0
        self._guard(self._initialize)

    @property
    def current(self):
        return self.stack[-1] if self.stack else None

    def _guard(self, operation):
        try:
            return operation()
        except Exception as exc:
            message = f"{type(exc).__name__}: {exc}"
            if message not in self.errors:
                self.errors.append(message)
            return None

    def _initialize(self):
        import platform
        import importlib.metadata
        versions = {'python': platform.python_version(), 'platform': platform.platform()}
        for package in ('numpy', 'pandas', 'scipy', 'statsmodels', 'gseapy', 'PyQt5'):
            try:
                versions[package] = importlib.metadata.version(package)
            except importlib.metadata.PackageNotFoundError:
                versions[package] = 'not_installed'
        self.record['environment'] = versions
        self.directory.mkdir(parents=True, exist_ok=True)
        (self.root / "06_logs").mkdir(parents=True, exist_ok=True)
        from .task_artifacts import atomic_text
        atomic_text(self.directory / "原始请求.txt", str(self.record["request"]) + "\n")
        self.event("run_started", policy=self.record["policy"])
        self.checkpoint()

    def event(self, name: str, **details):
        def write():
            with (self.root / "06_logs/detailed_events.jsonl").open("a", encoding="utf-8") as handle:
                handle.write(json.dumps(safe_value({"time": now(), "event": name, **details}), ensure_ascii=False) + "\n")
        self._guard(write)

    def checkpoint(self):
        def write():
            from .task_artifacts import atomic_json
            atomic_json(self.directory / "workflow_record.json", safe_value(self.record))
        self._guard(write)

    def plan(self, plan: Mapping, reason: str = "initial"):
        self.record["plans"].append({"revision": len(self.record["plans"]) + 1, "time": now(), "reason": reason, "plan": safe_value(plan)})
        self.record["planned_step_count"] = len(plan.get("steps") or [])
        self.event("plan_saved", revision=len(self.record["plans"]), step_count=self.record["planned_step_count"])
        self.checkpoint()

    def start_step(self, tool: str, *, goal: str = "", requested: Any = None, planned_id: str = "", reasoning: str = "") -> dict:
        parent = self.current
        identifier = f"s{len(self.steps) + 1:04d}"
        step = {"id": identifier, "question_id": self.record["question_id"], "planned_id": planned_id,
                "parent_step_id": parent["id"] if parent else "", "goal": goal or tool, "tool": tool,
                "status": "running", "started_at": now(), "requested_parameters": safe_value(requested or {}),
                "parameters": [], "inputs": [], "outputs": [], "process": [], "decisions": [],
                "reasoning": reasoning or "依据本次任务要求调用已注册的软件工具；具体判断以实际参数和材料为准。",
                "summary": {}, "next_step": "待后续步骤确认", "material_gaps": []}
        self.steps.append(step)
        self.stack.append(step)
        self._ticks[identifier] = time.perf_counter()
        self.parameters(step, requested or {}, source="planned")
        self.event("step_started", step_id=identifier, tool=tool, goal=step["goal"])
        self.checkpoint()
        return step

    def parameters(self, step: dict, values: Any, *, source: str = "actual_execution"):
        if not isinstance(values, Mapping):
            return
        requested = step.get("requested_parameters") or {}
        for name, value in safe_value(values).items():
            previous = next((p for p in step["parameters"] if p["name"] == name), None)
            item = {"name": name, "requested": requested.get(name), "actual": value, "source": source,
                    "origin": self.parameter_origins.get(name) or ('plan_argument' if name in requested else 'tool_default_or_resolved')}
            if previous:
                item["history"] = previous.get("history", []) + ([{"value": previous["actual"], "source": previous["source"]}] if previous["actual"] != value else [])
                step["parameters"].remove(previous)
            step["parameters"].append(item)
        self.event("parameters_resolved", step_id=step["id"], values=values, source=source)

    def process(self, step: dict, message: str):
        step["process"].append(message)
        self.event("operation", step_id=step["id"], message=message)

    def decision(self, description: str, *, evidence: Any = None):
        if self.current:
            self.current["decisions"].append({"description": description, "evidence": safe_value(evidence)})
            self.event("decision", step_id=self.current["id"], description=description, evidence=evidence)

    def artifact(self, path: Any, *, role: str = "tool_output", step: dict | None = None, consumed: bool = False, **metadata):
        step = step or self.current
        if step is None or not path:
            return None
        def register():
            source = Path(path).resolve()
            if not source.is_file():
                raise OSError(f"Expected material does not exist: {source}")
            key = os.path.normcase(str(source))
            item = self._artifacts_by_path.get(key)
            if item is None:
                from .task_artifacts import file_digest
                relative = relative_path(source, self.root)
                item = {"id": f"a{len(self.artifacts) + 1:05d}", "path": relative,
                        "external": relative.startswith("../") or Path(relative).is_absolute(), "role": role,
                        "producer_step_id": "" if consumed else step["id"], "consumer_step_ids": [],
                        "bytes": source.stat().st_size, "mtime_ns": source.stat().st_mtime_ns, "sha256": file_digest(source), **safe_value(metadata)}
                self.artifacts.append(item)
                self._artifacts_by_path[key] = item
            collection = "inputs" if consumed else "outputs"
            if item["id"] not in step[collection]:
                step[collection].append(item["id"])
            if consumed and step["id"] not in item["consumer_step_ids"]:
                item["consumer_step_ids"].append(step["id"])
            return item
        return self._guard(register)

    def table(self, name: str, frame: Any, *, role: str = "intermediate_table", index: bool = False):
        step = self.current
        if step is None:
            return None
        def save():
            from .task_artifacts import safe_name, replace_file
            suffix = ".csv.gz" if frame.size > 50000 else ".csv"
            path = self.directory / "steps" / step["id"] / (safe_name(name, 48) + suffix)
            path.parent.mkdir(parents=True, exist_ok=True)
            temporary = path.with_name(path.name + "." + uuid.uuid4().hex + ".tmp")
            try:
                frame.to_csv(temporary, index=index, encoding="utf-8-sig", compression={'method': 'gzip', 'compresslevel': 1, 'mtime': 0} if suffix.endswith("gz") else None)
                replace_file(temporary, path)
            finally:
                temporary.unlink(missing_ok=True)
            self.artifact(path, role=role, rows=len(frame), columns=list(map(str, frame.columns)))
            return str(path)
        started = time.perf_counter()
        try:
            return self._guard(save)
        finally:
            self.table_export_seconds += time.perf_counter() - started

    def capture(self, name: str, values: Mapping, *, tool: str = "processing_stage", reasoning: str = ""):
        step = self.start_step(tool, goal=name, reasoning=reasoning)
        for label, value in values.items():
            if hasattr(value, "columns"):
                self.table(str(label), value, index=True)
            elif hasattr(value, "to_frame"):
                self.table(str(label), value.to_frame(), index=True)
            else:
                self.parameters(step, {label: value})
        self.finish_step(step, "completed", {"message": name})

    def tool_result(self, step: dict, result: Any, args: Mapping | None = None):
        if not isinstance(result, Mapping):
            return
        step["summary"] = safe_value({key: result[key] for key in ("message", "status", "data", "audit", "unmet_items", "resource_version_audits") if key in result})
        if result.get("effective_parameters"):
            self.parameters(step, result["effective_parameters"])
        # Register declared inputs before returned file aliases so an unchanged
        # input GMT is never attributed to this step as a newly produced file.
        for name, value in (args or {}).items():
            if name.endswith(("file", "path", "files")) or name == "file_path":
                for path in (value if isinstance(value, list) else [value]):
                    if isinstance(path, str) and Path(path).is_file():
                        self.artifact(path, step=step, role="input", consumed=True)
        for path in result.get("files") or []:
            existing = self._artifacts_by_path.get(os.path.normcase(str(Path(path).resolve())))
            self.artifact(path, step=step, role=material_role(path), consumed=bool(existing and not existing['producer_step_id']))
        updates = result.get("state_updates") or {}
        for key, value in updates.items():
            if isinstance(value, str) and Path(value).is_file():
                self.artifact(value, step=step, role=material_role(value))
        for name, value in (args or {}).items():
            if name.endswith(("file", "path", "files")) or name == "file_path":
                for path in (value if isinstance(value, list) else [value]):
                    if isinstance(path, str) and Path(path).is_file():
                        self.artifact(path, step=step, role="input", consumed=True)
        # Runtime parameter files are authoritative for internal defaults and paths.
        for path in result.get("files") or []:
            if str(path).endswith(".json") and any(word in Path(path).name for word in ("parameters", "profile", "audit")):
                def read_parameters():
                    with Path(path).open(encoding="utf-8-sig") as handle:
                        values = json.load(handle)
                    if isinstance(values, Mapping):
                        self.parameters(step, values, source="tool_parameter_record")
                        for key in ("input_file", "input_files", "source_files", "gmt_file", "background_file"):
                            for source in values.get(key, []) if isinstance(values.get(key), list) else [values.get(key)]:
                                if isinstance(source, str) and Path(source).is_file():
                                    self.artifact(source, step=step, role="resolved_input", consumed=True)
                self._guard(read_parameters)
        if step["tool"] == "understand_user_request":
            self.record["understanding"] = safe_value(result.get("data") or updates)
        for child in (result.get("data") or {}).get("tasks", []) if isinstance(result.get("data"), Mapping) else []:
            if self.record.get("policy", {}).get("scope") != "question":
                expected = self.record.setdefault("expected_questions", [])
                question = {"question_id": child.get("task_id"), "task_output_dir": child.get("task_output_dir", "")}
                if question not in expected:
                    expected.append(question)
            if child.get("detailed_report_path"):
                self.record["child_reports"].append({"question_id": child.get("task_id"), "path": relative_path(child["detailed_report_path"], self.root), "status": child.get("detail_record_status")})
        if result.get('detailed_report_path') and Path(result['detailed_report_path']).resolve() != (self.directory / '完整分析记录.html').resolve():
            self.record['child_reports'].append({'question_id': 'saved_run', 'path': relative_path(result['detailed_report_path'], self.root), 'status': result.get('detail_record_status')})
        self.checkpoint()

    def finish_step(self, step: dict, status: str = "completed", result: Any = None, *, error: str = ""):
        if step.get("finished_at"):
            return
        step.update(status=status, finished_at=now(), duration_seconds=round(time.perf_counter() - self._ticks.pop(step["id"], time.perf_counter()), 6))
        if isinstance(result, Mapping):
            step["outcome"] = safe_value(result.get("message") or result.get("answer") or result.get("reason") or "")
        if error:
            step["error"] = error
        if step in self.stack:
            self.stack.remove(step)
        self.event("step_finished", step_id=step["id"], status=status, error=error)
        self.checkpoint()

    def remap(self, path_map: Mapping):
        def replace(value):
            if isinstance(value, dict):
                return {key: replace(item) for key, item in value.items()}
            if isinstance(value, list):
                return [replace(item) for item in value]
            if isinstance(value, str):
                return path_map.get(value, value)
            return value
        for artifact in self.artifacts:
            old = str((self.root / artifact["path"]).resolve())
            new = path_map.get(old)
            if new:
                artifact["path"] = os.path.relpath(new, self.root).replace("\\", "/")
        for step in self.steps:
            step.update(replace(step))
        self._artifacts_by_path = {os.path.normcase(str((self.root / item["path"]).resolve())): item for item in self.artifacts}

    def finalize(self, result: Mapping | None = None, *, status: str = "") -> dict:
        finalization_started = time.perf_counter()
        result = result or {}
        from .readable_report import unique_children
        self.record["child_reports"] = unique_children(self.record)
        for step in list(reversed(self.stack)):
            self.finish_step(step, "interrupted", error="Execution ended before a completion event was received.")
        self.record.update(status=status or result.get("status", "completed"), finished_at=now(),
                           execution_result=safe_value({key: result[key] for key in ("status", "answer", "candidate_answer", "method", "details", "evidence", "analysis_spec", "completion", "limitations", "cache_source", "results", "warnings", "unfulfilled_requirements", "unfulfilled_parts") if key in result}),
                           actual_step_count=len(self.steps))
        for step in self.steps:
            descendants = {step['id']}
            for candidate in self.steps:
                if candidate.get('parent_step_id') in descendants:
                    descendants.add(candidate['id'])
            roles = {artifact['role'] for artifact in self.artifacts if artifact['producer_step_id'] in descendants}
            required = set()
            if step['status'] in {'completed', 'answered', 'answered_with_assumptions'}:
                if step['tool'] == 'run_pvalue_analysis':
                    required = {'full_statistics', 'model_input', 'sample_groups'}
                elif step['tool'] == 'run_pathway_enrichment':
                    method = (step.get('requested_parameters') or {}).get('method', 'gsea')
                    if method in {'ora', 'both'}:
                        required.update({'foreground', 'background', 'filter_audit'})
                    if method in {'gsea', 'both'}:
                        required.add('ranked_input')
                elif step['tool'] == 'expression_pca':
                    required = {'model_input'}
            for role in sorted(required - roles):
                gap = 'Missing required method material: ' + role
                if gap not in step['material_gaps']:
                    step['material_gaps'].append(gap)
            next_steps = []
            for artifact in self.artifacts:
                if artifact["id"] in step["outputs"]:
                    next_steps.extend(artifact["consumer_step_ids"])
            step["next_step"] = ", ".join(dict.fromkeys(next_steps)) or ("参见后续计划步骤；没有已记录的材料读取。" if step != self.steps[-1] else "汇总为最终答案及完成情况报告。")
        missing = []
        for expected in self.record.get('expected_questions', []):
            child = next((c for c in self.record['child_reports'] if c.get('question_id') == expected['question_id']), None)
            if not child or not (self.root / child['path']).is_file():
                missing.append('Missing independent question report: ' + str(expected['question_id']))
            elif child.get('status') != 'complete':
                missing.append('Independent question record is incomplete: ' + str(expected['question_id']))
        for artifact in self.artifacts:
            source = self.root / artifact['path']
            if not source.is_file():
                missing.append(f"Missing artifact: {artifact['path']}")
            else:
                def validate_file():
                    stat = source.stat()
                    if stat.st_size != artifact['bytes'] or stat.st_mtime_ns != artifact.get('mtime_ns'):
                        from .task_artifacts import file_digest
                        artifact['capture_sha256'] = artifact['sha256']
                        artifact.update(bytes=stat.st_size, mtime_ns=stat.st_mtime_ns, sha256=file_digest(source))
                        if artifact['external'] and artifact['sha256'] != artifact['capture_sha256']:
                            missing.append('Input changed during execution: ' + artifact['path'])
                self._guard(validate_file)
        if not self.steps:
            missing.append("No execution steps have been recorded; only planning information is available.")
        for step in self.steps:
            if step["status"] in {"completed", "answered", "answered_with_assumptions"} and not step["outputs"] and step["tool"] not in {"understand_user_request", "read_text_file", "read_text_files", "assess_task_feasibility", "inspect_table_columns", "inspect_task_bundle", "inspect_task_collection", "inspect_question_inputs"}:
                gap = "No saved output material was returned for this completed operation."
                if gap not in step['material_gaps']:
                    step["material_gaps"].append(gap)
            missing.extend(f"{step['id']}: {gap}" for gap in step["material_gaps"])
        self.record["validation"] = {"status": "incomplete" if self.errors or missing else "complete", "missing": missing, "errors": self.errors}
        self.record['table_export_seconds'] = round(getattr(self, 'table_export_seconds', 0.0), 6)
        self.checkpoint()
        self._guard(lambda: __import__(__package__ + ".detailed_report", fromlist=["write_reports"]).write_reports(self))
        if self.errors:
            self.record["validation"]["status"] = "incomplete"
            self.checkpoint()
        files = self._guard(lambda: [str(p) for p in self.directory.rglob("*") if p.is_file()]) or []
        return {"detail_record_status": self.record["validation"]["status"], "detail_record_errors": self.errors + missing,
                "detail_table_export_seconds": self.record['table_export_seconds'], "detail_finalize_seconds": round(time.perf_counter() - finalization_started, 6),
                "detailed_report_path": str(self.directory / "完整分析记录.html") if (self.directory / "完整分析记录.html").is_file() else "", "detailed_record_dir": str(self.directory),
                "readable_report_path": str(self.directory / "分析过程说明.html") if (self.directory / "分析过程说明.html").is_file() else "",
                "readable_report_markdown_path": str(self.directory / "分析过程说明.md") if (self.directory / "分析过程说明.md").is_file() else "",
                "detail_step_count": len(self.steps), "detail_output_files": files}


def material_role(path: Any) -> str:
    name = Path(path).name.lower()
    for token, role in (("all_gene_statistics", "full_statistics"), ("model", "model_diagnostics"), ("filter_audit", "filter_audit"),
                        ("foreground", "foreground"), ("background", "background"), ("mapping", "identifier_mapping"),
                        ("rank", "ranked_input"), ("plotting", "plot_source_data"), ("parameter", "parameters"),
                        ("significant", "significant_results"), ("result", "statistical_results")):
        if token in name:
            return role
    return "figure" if Path(path).suffix.lower() in {".png", ".pdf", ".svg"} else "tool_output"


def rebuild_from_saved_run(task_dir: Any, *, request: str = '') -> dict:
    """Re-render saved evidence; never invoke an analysis or infer missing stages."""
    root = Path(task_dir).resolve()
    source = root / '08_detailed_record/workflow_record.json'
    if source.is_file():
        record = json.loads(source.read_text(encoding='utf-8-sig'))
        if record.get('schema_version') != SCHEMA_VERSION:
            raise ValueError('Unsupported workflow record version')
        recorder = DetailedRecorder.__new__(DetailedRecorder)
        recorder.root, recorder.directory = root, source.parent
        recorder.record = record
        recorder.steps, recorder.artifacts, recorder.errors = record['steps'], record['artifacts'], record['errors']
        recorder.stack, recorder._ticks, recorder.parameter_origins = [], {}, {}
        recorder._artifacts_by_path = {os.path.normcase(str((root / a['path']).resolve())): a for a in recorder.artifacts}
        recorder.record.setdefault('report_revisions', []).append({'time': now(), 'request': request, 'source': 'saved_workflow_record'})
        for child in record.get('child_reports', []):
            child_root = (root / child['path']).parent.parent
            if child_root != root and (child_root / '08_detailed_record/workflow_record.json').is_file():
                rebuild_from_saved_run(child_root, request=request)
        result = recorder.finalize(record.get('execution_result') or {}, status=record['status'])
    else:
        from .detailed_reconstruction import reconstruct_saved_evidence
        return reconstruct_saved_evidence(root, request=request)
    return {'status': 'completed', 'message': '已根据已保存证据生成详细报告；本次没有重新运行分析。', 'files': result['detail_output_files'], **result}
