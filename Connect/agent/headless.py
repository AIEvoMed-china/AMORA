"""Headless execution bridge for Gene2DiseaseTools Agent tools.

The current GUI already owns the mature Agent executor.  This bridge lets
external callers reuse that executor without showing the desktop window.  It is
intentionally thin: once the tool surface is stable, individual methods can be
moved from ``MainWindow.py`` into pure core modules behind the same interface.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional

from .outcomes import build_completion_summary
from .schemas import AGENT_TOOL_SCHEMAS, list_tool_schemas
from .task_understanding import (
    assess_task_feasibility,
    inspect_task_bundle,
    inspect_task_collection,
    read_text_file,
    understand_user_request,
)


ProgressCallback = Callable[[str], None]


SENTINEL_PATHS = {
    "ATTACHED_FILE",
    "ATTACHED_FILES",
    "ATTACHED_INPUT",
    "ATTACHED_INPUTS",
    "LAST_QUESTION_FILE",
    "LAST_TASK_DIR",
    "LAST_TASK_COLLECTION_ROOT",
    "LAST_TASK_DIRS",
    "LAST_TEXT_FILE",
    "LAST_PVALUE_RESULT",
    "LAST_ENRICHMENT_RESULT",
    "LAST_REACTOME_RESULT",
    "LAST_GSEA_RESULT",
    "LAST_TABLE_FILE",
    "LAST_NETWORK_RESULT",
    "LAST_PATHWAY_MAPPING",
    "LAST_PATHWAY_GMT",
    "LAST_GO_MAPPING",
    "LAST_GO_GMT",
    "LAST_PLOT_FILES",
    "LAST_MULTIOMICS_CANDIDATES",
    "LAST_MULTIOMICS_EVIDENCE_MATRIX",
    "LAST_MULTIOMICS_COMMON_MECHANISM_TABLE",
    "LAST_COMMON_MECHANISM_TABLE",
    "LAST_MULTIOMICS_CORRELATION_PAIRS",
    "LAST_MULTIOMICS_NETWORK_EDGES",
    "LAST_MULTIOMICS_VENN",
    "LAST_MULTIOMICS_UPSET",
}


FILE_ARG_KEYS = {
    "task_root",
    "task_dir",
    "authorized_roots",
    "file_path",
    "input_file",
    "input_files",
    "data_files",
    "question_file",
    "answers_file",
    "task_answers_file",
    "output_dir",
    "gmt_file",
    "pvalue_file",
    "image_files",
}


READ_ONLY_TOOLS = {
    "understand_user_request",
    "read_text_file",
    "inspect_task_bundle",
    "inspect_task_collection",
    "assess_task_feasibility",
}


def project_root() -> Path:
    return Path(__file__).resolve().parents[2]


class Gene2DiseaseHeadlessRunner:
    """Run Gene2DiseaseTools Agent plans from CLI, MCP, or future APIs."""

    def __init__(
        self,
        output_root: Optional[str] = None,
        allow_external_paths: bool = False,
        progress_callback: Optional[ProgressCallback] = None,
    ) -> None:
        self.output_root = output_root or ""
        self.allow_external_paths = allow_external_paths
        self.progress_callback = progress_callback
        self._app = None
        self._window = None

    @property
    def window(self):
        if self._window is None:
            self._window = self._create_hidden_window()
        return self._window

    def list_tools(self) -> List[Dict[str, Any]]:
        return list_tool_schemas()

    def call_tool(
        self,
        name: str,
        arguments: Optional[Dict[str, Any]] = None,
        *,
        input_files: Optional[Iterable[str]] = None,
        output_root: Optional[str] = None,
        runtime_params: Optional[Dict[str, Any]] = None,
        user_request: str = "",
        progress_callback: Optional[ProgressCallback] = None,
    ) -> Dict[str, Any]:
        """Execute one registered tool or a full ``run_agent_plan`` call."""

        arguments = dict(arguments or {})
        if name == "run_agent_plan":
            plan = {
                "summary": arguments.get("summary", "External Agent plan"),
                "partial_execution_policy": arguments.get("partial_execution_policy", "best_effort"),
                "steps": arguments.get("steps") or [],
                "unfulfilled_requirements": arguments.get("unfulfilled_requirements") or [],
            }
        else:
            if name not in AGENT_TOOL_SCHEMAS:
                raise ValueError(f"Unsupported Gene2DiseaseTools Agent tool: {name}")
            plan = {
                "summary": f"External Agent call: {name}",
                "steps": [{"tool": name, "args": arguments}],
            }
            if name in READ_ONLY_TOOLS:
                resolved_output_root = output_root if output_root is not None else self.output_root
                self._validate_plan(plan)
                self._validate_runtime_paths(plan, input_files or [], resolved_output_root)
                return self._execute_read_only_plan(plan, input_files=input_files, user_request=user_request)
        return self.execute_plan(
            plan,
            input_files=input_files,
            output_root=output_root,
            runtime_params=runtime_params,
            user_request=user_request,
            progress_callback=progress_callback,
        )

    def execute_plan(
        self,
        plan: Dict[str, Any],
        *,
        input_files: Optional[Iterable[str]] = None,
        output_root: Optional[str] = None,
        runtime_params: Optional[Dict[str, Any]] = None,
        user_request: str = "",
        runtime_guidance: Optional[Iterable[str]] = None,
        ai_settings: Optional[Dict[str, Any]] = None,
        progress_callback: Optional[ProgressCallback] = None,
    ) -> Dict[str, Any]:
        """Execute a Gene2DiseaseTools Agent plan and return a JSON result."""

        self._validate_plan(plan)
        resolved_output_root = output_root if output_root is not None else self.output_root
        self._validate_runtime_paths(plan, input_files or [], resolved_output_root)

        if self._plan_is_read_only(plan):
            return self._execute_read_only_plan(plan, input_files=input_files, user_request=user_request)

        progress_events: List[str] = []
        callback = progress_callback or self.progress_callback

        def progress(message: str, percent: Optional[int] = None) -> None:
            text = str(message)
            if percent is not None:
                text = f"{percent}% {text}"
            progress_events.append(text)
            if callback:
                callback(text)

        def check_cancelled() -> None:
            return None

        window = self.window
        normalized_input_files = self._normalize_file_list(input_files or [])
        window.ai_agent_runtime_params = dict(runtime_params or {})
        window.ai_agent_runtime_input_files = normalized_input_files
        window.ai_agent_runtime_input_file = window._format_ai_agent_file_list(normalized_input_files)
        window.ai_agent_runtime_output_root = resolved_output_root or ""
        window.ai_agent_runtime_guidance = list(runtime_guidance or [])
        window.ai_agent_last_question = user_request or plan.get("summary", "")
        window.ai_agent_runtime_ai_settings = self._default_ai_settings(resolved_output_root, ai_settings)

        summary = window._execute_ai_agent_plan(plan, progress, check_cancelled)
        visible_files = window._ai_user_visible_output_files(summary.get("output_files", []))
        return {
            "status": summary.get("status", "completed"),
            "completion": summary.get("completion", {}),
            "task_dir": summary.get("task_dir", ""),
            "output_files": summary.get("output_files", []),
            "visible_output_files": visible_files,
            "results": summary.get("results", []),
            "progress": progress_events,
            "summary": summary,
        }

    def _create_hidden_window(self):
        # Avoid a visible Qt window for command-line callers.  On Windows the
        # default qwindows platform is usually safer than forcing offscreen.
        if sys.platform != "win32":
            os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

        root = str(project_root())
        connect_dir = str(project_root() / "Connect")
        if root not in sys.path:
            sys.path.insert(0, root)
        if connect_dir not in sys.path:
            sys.path.insert(0, connect_dir)

        from Connect.page import MainWindow as mainwindow

        app = mainwindow.QApplication.instance()
        if app is None:
            app = mainwindow.QApplication([sys.argv[0] or "gene2disease-agent"])
        self._app = app
        window = mainwindow.GeneDiseaseApp()
        window.hide()
        return window

    def _plan_is_read_only(self, plan: Dict[str, Any]) -> bool:
        steps = plan.get("steps") or []
        return bool(steps) and all(
            isinstance(step, dict) and str(step.get("tool", "")).strip() in READ_ONLY_TOOLS
            for step in steps
        )

    def _resolve_read_only_value(self, value: Any, state: Dict[str, Any], input_files: Iterable[str]) -> Any:
        if isinstance(value, dict):
            return {
                key: self._resolve_read_only_value(child, state, input_files)
                for key, child in value.items()
            }
        if isinstance(value, list):
            return [self._resolve_read_only_value(child, state, input_files) for child in value]
        if not isinstance(value, str):
            return value
        token = value.strip()
        upper = token.upper()
        if upper in {"ATTACHED_FILE", "ATTACHED_FILES", "ATTACHED_INPUT", "ATTACHED_INPUTS"}:
            return self._format_read_only_input_files(input_files)
        if upper == "LAST_USER_REQUEST":
            return state.get("last_user_request", "")
        if upper == "LAST_INPUT_FILES":
            return state.get("last_input_files", [])
        if upper == "LAST_TASK_DIR":
            return state.get("last_task_dir", "")
        if upper == "LAST_TASK_COLLECTION_ROOT":
            return state.get("last_task_collection_root", "")
        if upper == "LAST_TASK_DIRS":
            return state.get("last_task_dirs", [])
        if upper == "LAST_QUESTION_FILE":
            return state.get("last_question_file", "")
        if upper == "LAST_TEXT_FILE":
            return state.get("last_text_file", "")
        if upper == "LAST_TEXT_CONTENT":
            return state.get("last_text_content", "")
        return value

    def _format_read_only_input_files(self, input_files: Optional[Iterable[str]]) -> str:
        normalized = self._normalize_file_list(input_files or [])
        return ";".join(normalized)

    def _execute_read_only_step(self, tool: str, args: Dict[str, Any], state: Dict[str, Any]) -> Dict[str, Any]:
        if tool == "understand_user_request":
            result = understand_user_request(
                user_request=args.get("user_request") or state.get("last_user_request", ""),
                input_files=args.get("input_files") or state.get("last_input_files", []),
                task_dir=args.get("task_dir") or state.get("last_task_dir", ""),
                task_text=args.get("task_text") or state.get("last_text_content", ""),
                requirement_spec=args.get("requirement_spec"),
                authorized_roots=args.get("authorized_roots"),
                resolve_source_references=bool(args.get("resolve_source_references", True)),
                max_source_candidates=int(args.get("max_source_candidates") or 1000),
                include_content_profiles=bool(args.get("include_content_profiles", True)),
                max_profile_files=int(args.get("max_profile_files") or 100),
                max_preview_rows=int(args.get("max_preview_rows") or 5),
            )
            state["last_requirement_understanding"] = result
            state["last_requirement_spec"] = result.get("requirement_spec") or {}
            state["last_source_resolution"] = result.get("source_resolution") or {}
            collections = (result.get("input_context") or {}).get("task_collections") or []
            if collections:
                first_collection = collections[0]
                state["last_task_collection"] = first_collection
                state["last_task_collection_root"] = first_collection.get("root_dir", "")
                state["last_task_dirs"] = [
                    task.get("task_dir", "")
                    for task in first_collection.get("tasks") or []
                    if task.get("task_dir")
                ]
            bundles = (result.get("input_context") or {}).get("task_bundles") or []
            if bundles:
                first_bundle = bundles[0]
                state["last_task_dir"] = first_bundle.get("task_dir", state.get("last_task_dir", ""))
                state["last_question_file"] = first_bundle.get("question_file", state.get("last_question_file", ""))
                if first_bundle.get("question_preview"):
                    state["last_text_content"] = first_bundle.get("question_preview", "")
                state["last_data_files"] = [
                    item.get("path", "")
                    for item in first_bundle.get("data_files") or []
                    if item.get("path")
                ]
            return {
                "message": (
                    "User request understood: "
                    f"{(result.get('intent_summary') or {}).get('primary_intent', 'unknown')}."
                ),
                "data": result,
                "files": [],
                "state_updates": {
                    "last_requirement_understanding": result,
                    "last_requirement_spec": state.get("last_requirement_spec", {}),
                    "last_source_resolution": state.get("last_source_resolution", {}),
                    "last_task_dir": state.get("last_task_dir", ""),
                    "last_question_file": state.get("last_question_file", ""),
                    "last_text_content": state.get("last_text_content", ""),
                    "last_data_files": state.get("last_data_files", []),
                    "last_task_collection_root": state.get("last_task_collection_root", ""),
                    "last_task_dirs": state.get("last_task_dirs", []),
                },
            }

        if tool == "read_text_file":
            file_path = args.get("file_path") or state.get("last_question_file") or state.get("last_text_file")
            result = read_text_file(
                file_path,
                max_chars=int(args.get("max_chars") or 20000),
                start=int(args.get("start") or 0),
            )
            state["last_text_file"] = result.get("file_path", "")
            state["last_text_content"] = result.get("content", "")
            if str(result.get("file_name", "")).lower().startswith("question."):
                state["last_question_file"] = result.get("file_path", "")
            return {
                "message": f"Read text file: {result.get('file_name')} ({result.get('returned_chars')} chars).",
                "data": result,
                "files": [],
                "state_updates": {
                    "last_text_file": state.get("last_text_file", ""),
                    "last_text_content": state.get("last_text_content", ""),
                    "last_question_file": state.get("last_question_file", ""),
                },
            }

        if tool == "inspect_task_bundle":
            task_dir = args.get("task_dir") or args.get("file_path") or state.get("last_task_dir")
            result = inspect_task_bundle(
                task_dir,
                max_files=int(args.get("max_files") or 300),
                include_text_preview=bool(args.get("include_text_preview", True)),
                max_text_chars=int(args.get("max_text_chars") or 6000),
                include_table_profiles=bool(args.get("include_table_profiles", True)),
                max_profile_files=int(args.get("max_profile_files") or 100),
                max_preview_rows=int(args.get("max_preview_rows") or 5),
                user_request=state.get("last_user_request", ""),
            )
            state["last_task_dir"] = result.get("task_dir", "")
            state["last_question_file"] = result.get("question_file", "")
            state["last_data_files"] = [item.get("path", "") for item in result.get("data_files") or [] if item.get("path")]
            if result.get("question_preview"):
                state["last_text_content"] = result.get("question_preview", "")
            return {
                "message": (
                    f"Inspected task bundle: {result.get('file_count')} file(s), "
                    f"{len(result.get('data_files') or [])} supported data file(s)."
                ),
                "data": result,
                "files": [],
                "state_updates": {
                    "last_task_dir": state.get("last_task_dir", ""),
                    "last_question_file": state.get("last_question_file", ""),
                    "last_data_files": state.get("last_data_files", []),
                    "last_text_content": state.get("last_text_content", ""),
                },
            }

        if tool == "inspect_task_collection":
            task_root = (
                args.get("task_root")
                or args.get("task_dir")
                or args.get("file_path")
                or state.get("last_task_collection_root")
                or state.get("last_task_dir")
            )
            result = inspect_task_collection(
                task_root,
                max_tasks=int(args.get("max_tasks") or 300),
                max_files_per_task=int(args.get("max_files_per_task") or 300),
                include_text_preview=bool(args.get("include_text_preview", True)),
                max_text_chars=int(args.get("max_text_chars") or 2500),
                include_table_profiles=bool(args.get("include_table_profiles", True)),
                max_profile_files_per_task=int(args.get("max_profile_files_per_task") or 100),
                max_preview_rows=int(args.get("max_preview_rows") or 5),
                user_request=state.get("last_user_request", ""),
            )
            state["last_task_collection"] = result
            state["last_task_collection_root"] = result.get("root_dir", "")
            state["last_task_dirs"] = [
                task.get("task_dir", "")
                for task in result.get("tasks") or []
                if task.get("task_dir")
            ]
            tasks = result.get("tasks") or []
            if len(tasks) == 1:
                first_task = tasks[0]
                state["last_task_dir"] = first_task.get("task_dir", "")
                state["last_question_file"] = first_task.get("question_file", "")
                state["last_data_files"] = [
                    item.get("path", "")
                    for item in first_task.get("data_files") or []
                    if item.get("path")
                ]
                if first_task.get("question_preview"):
                    state["last_text_content"] = first_task.get("question_preview", "")
            return {
                "message": (
                    f"Inspected task collection: {result.get('task_count')} task folder(s), "
                    f"{result.get('supported_data_count')} supported data file(s), "
                    f"{result.get('unsupported_file_count')} unsupported file(s)."
                ),
                "data": result,
                "files": [],
                "state_updates": {
                    "last_task_collection": result,
                    "last_task_collection_root": state.get("last_task_collection_root", ""),
                    "last_task_dirs": state.get("last_task_dirs", []),
                    "last_task_dir": state.get("last_task_dir", ""),
                    "last_question_file": state.get("last_question_file", ""),
                    "last_data_files": state.get("last_data_files", []),
                    "last_text_content": state.get("last_text_content", ""),
                },
            }

        if tool == "assess_task_feasibility":
            result = assess_task_feasibility(
                question_text=args.get("question_text") or state.get("last_text_content", ""),
                task_dir=args.get("task_dir") or state.get("last_task_dir", ""),
                data_files=args.get("data_files") or state.get("last_data_files", []),
            )
            state["last_task_feasibility"] = result
            return {
                "message": f"Task feasibility: {result.get('status')}.",
                "data": result,
                "files": [],
                "state_updates": {"last_task_feasibility": result},
            }

        raise ValueError(f"Unsupported read-only Agent tool: {tool}")

    def _execute_read_only_plan(
        self,
        plan: Dict[str, Any],
        *,
        input_files: Optional[Iterable[str]] = None,
        user_request: str = "",
    ) -> Dict[str, Any]:
        state: Dict[str, Any] = {
            "last_user_request": user_request or plan.get("summary", ""),
            "last_input_files": self._normalize_file_list(input_files or []),
        }
        results: List[Dict[str, Any]] = []
        progress: List[str] = []
        for index, step in enumerate(plan.get("steps") or [], 1):
            tool = str(step.get("tool", "")).strip()
            args = self._resolve_read_only_value(step.get("args") or {}, state, input_files or [])
            progress.append(f"[{index}/{len(plan.get('steps') or [])}] {tool}")
            result = self._execute_read_only_step(tool, args, state)
            result.setdefault("status", "completed")
            state.update(result.get("state_updates", {}))
            progress.append(result.get("message", f"{tool} completed."))
            results.append(
                {
                    "step_id": str(step.get("id") or f"step_{index}"),
                    "goal": str(step.get("goal") or tool),
                    "tool": tool,
                    "step": step,
                    "result": result,
                }
            )
        completion = build_completion_summary(plan, results)
        summary = {
            "status": completion.get("status", "completed"),
            "completion": completion,
            "plan": plan,
            "results": results,
            "output_files": [],
            "task_dir": state.get("last_task_dir", ""),
            "read_only": True,
        }
        return {
            "status": summary["status"],
            "completion": completion,
            "task_dir": state.get("last_task_dir", ""),
            "output_files": [],
            "visible_output_files": [],
            "results": results,
            "progress": progress,
            "summary": summary,
        }

    def _default_ai_settings(
        self,
        output_root: Optional[str],
        override: Optional[Dict[str, Any]],
    ) -> Dict[str, Any]:
        settings = {
            "api_base": "external-agent",
            "model": "external-agent",
            "model_choice": "external-agent",
            "custom_model": "",
            "output_folder_setting": output_root or "",
            "default_output_folder": str(project_root() / "outputs" / "ai_tasks"),
            "local_settings_file": "",
            "api_key_configured": False,
            "api_key": "",
            "caller": "headless",
        }
        if override:
            for key, value in override.items():
                if key.lower() in {"api_key", "apikey", "token", "authorization"}:
                    settings[key] = "[redacted]" if value else ""
                else:
                    settings[key] = value
        return settings

    def _validate_plan(self, plan: Dict[str, Any]) -> None:
        if not isinstance(plan, dict):
            raise ValueError("Agent plan must be a JSON object.")
        steps = plan.get("steps")
        unfulfilled = plan.get("unfulfilled_requirements") or []
        if not isinstance(steps, list):
            raise ValueError("Agent plan steps must be an array.")
        if not steps and not unfulfilled:
            raise ValueError("Agent plan must include executable steps or unfulfilled requirements.")
        if not isinstance(unfulfilled, list):
            raise ValueError("Agent plan unfulfilled_requirements must be an array.")
        policy = str(plan.get("partial_execution_policy") or "best_effort")
        if policy not in {"best_effort", "stop_on_error"}:
            raise ValueError(f"Unsupported partial_execution_policy: {policy}")
        allowed = set(AGENT_TOOL_SCHEMAS) - {"run_agent_plan"}
        seen_ids = set()
        for index, step in enumerate(steps, 1):
            if not isinstance(step, dict):
                raise ValueError(f"Plan step {index} must be an object.")
            current_id = str(step.get("id") or f"step_{index}").strip()
            if current_id in seen_ids:
                raise ValueError(f"Duplicate Agent plan step id: {current_id}")
            tool = str(step.get("tool", "")).strip()
            if tool not in allowed:
                raise ValueError(f"Unsupported Agent tool in step {index}: {tool}")
            args = step.get("args", {})
            if args is not None and not isinstance(args, dict):
                raise ValueError(f"Plan step {index} args must be an object.")
            depends_on = step.get("depends_on") or []
            if isinstance(depends_on, str):
                depends_on = [depends_on]
            if not isinstance(depends_on, list):
                raise ValueError(f"Plan step {index} depends_on must be an array.")
            missing_dependencies = [str(item) for item in depends_on if str(item) not in seen_ids]
            if missing_dependencies:
                raise ValueError(
                    f"Plan step {index} depends on missing or later step(s): {', '.join(missing_dependencies)}"
                )
            seen_ids.add(current_id)
        for index, item in enumerate(unfulfilled, 1):
            if not isinstance(item, dict) or not str(item.get("goal") or "").strip():
                raise ValueError(f"Unfulfilled requirement {index} must include a goal.")
            if not str(item.get("reason") or "").strip():
                raise ValueError(f"Unfulfilled requirement {index} must include a reason.")

    def _validate_runtime_paths(
        self,
        plan: Dict[str, Any],
        input_files: Iterable[str],
        output_root: Optional[str],
    ) -> None:
        if self.allow_external_paths:
            return
        allowed_roots = [project_root()]
        if output_root:
            output_path = Path(output_root).expanduser()
            self._ensure_under_allowed_roots(output_path, allowed_roots, "output_root")
            allowed_roots.append(output_path)

        for file_path in self._normalize_file_list(input_files):
            self._ensure_under_allowed_roots(Path(file_path), allowed_roots, "input file")

        for file_path in self._iter_plan_file_args(plan):
            self._ensure_under_allowed_roots(Path(file_path), allowed_roots, "plan file argument")

    def _ensure_under_allowed_roots(self, path: Path, roots: Iterable[Path], label: str) -> None:
        resolved = path.expanduser().resolve(strict=False)
        for root in roots:
            root_resolved = root.expanduser().resolve(strict=False)
            try:
                os.path.commonpath([str(resolved), str(root_resolved)])
            except ValueError:
                continue
            if os.path.commonpath([str(resolved), str(root_resolved)]) == str(root_resolved):
                return
        roots_text = ", ".join(str(root) for root in roots)
        raise ValueError(
            f"{label} is outside the allowed roots: {resolved}. "
            f"Allowed roots: {roots_text}. Use --allow-external-paths if this is intentional."
        )

    def _iter_plan_file_args(self, plan: Dict[str, Any]) -> Iterable[str]:
        for step in plan.get("steps") or []:
            args = step.get("args") or {}
            yield from self._iter_file_args_from_object(args)

    def _iter_file_args_from_object(self, value: Any, key: str = "") -> Iterable[str]:
        if isinstance(value, dict):
            for child_key, child_value in value.items():
                yield from self._iter_file_args_from_object(child_value, str(child_key))
            return
        if key not in FILE_ARG_KEYS:
            return
        for path in self._normalize_file_list(value):
            if str(path).strip().upper() in SENTINEL_PATHS:
                continue
            yield path

    def _normalize_file_list(self, value: Any) -> List[str]:
        if value in (None, ""):
            return []
        if isinstance(value, (list, tuple, set)):
            paths: List[str] = []
            for item in value:
                paths.extend(self._normalize_file_list(item))
        else:
            paths = []
            text = str(value).replace("\r\n", "\n").replace("\r", "\n")
            for part in text.replace("\n", ";").split(";"):
                cleaned = part.strip().strip('"').strip("'")
                if cleaned.lower().startswith("file:"):
                    cleaned = cleaned.split(":", 1)[1].strip().strip('"').strip("'")
                if cleaned:
                    paths.append(cleaned)

        normalized: List[str] = []
        seen = set()
        for item in paths:
            if str(item).strip().upper() in SENTINEL_PATHS:
                normalized.append(str(item).strip())
                continue
            path = os.path.normpath(str(item).strip())
            key = os.path.normcase(os.path.abspath(path))
            if key not in seen:
                normalized.append(path)
                seen.add(key)
        return normalized


def to_json(data: Dict[str, Any], *, pretty: bool = False) -> str:
    """Serialize a runner result for stdout or MCP text content."""

    return json.dumps(
        data,
        ensure_ascii=False,
        indent=2 if pretty else None,
        default=str,
    )
