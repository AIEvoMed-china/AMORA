"""Headless execution bridge for AMORA Agent tools.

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
from .cache_policy import cache_controlled, cache_scope, cache_policy_record
from .task_understanding import (
    assess_task_feasibility,
    build_source_resolution_execution_report,
    inspect_task_bundle,
    inspect_task_collection,
    inspect_selected_task_collection,
    inspect_selected_task_files,
    normalize_path_list,
    read_text_file,
    read_text_files,
    understand_user_request,
)


ProgressCallback = Callable[[str], None]


SENTINEL_PATHS = {
    "ATTACHED_FILE",
    "ATTACHED_FILES",
    "ATTACHED_INPUT",
    "ATTACHED_INPUTS",
    "SELECTED_SOURCES",
    "LAST_QUESTION_FILE",
    "LAST_TASK_DIR",
    "LAST_TASK_COLLECTION_ROOT",
    "LAST_TASK_DIRS",
    "LAST_TEXT_FILE",
    "LAST_PVALUE_RESULT",
    "LAST_FISHER_RESULT",
    "LAST_FISHER_SIGNIFICANT_RESULT",
    "LAST_ENRICHMENT_RESULT",
    "LAST_REACTOME_RESULT",
    "LAST_GSEA_RESULT",
    "LAST_METABOLITE_MSEA_RESULT",
    "LAST_METABOLITE_MSEA_MAPPED_STATISTICS",
    "LAST_METABOLITE_MSEA_GMT",
    "LAST_TABLE_FILE",
    "LAST_TABLE_QUERY_RESULT",
    "LAST_TABLE_QUERY_RESULTS",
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
    "LAST_MULTIOMICS_FIGURE_PLAN",
    "LAST_MULTIOMICS_FIGURE_MANIFEST",
    "LAST_MULTIOMICS_PLOT_FILES",
}


FILE_ARG_KEYS = {
    "task_root",
    "task_dir",
    "authorized_roots",
    "file_path",
    "rna_file",
    "protein_file",
    "annotation_file",
    "secondary_file",
    "input_file",
    "input_files",
    "file_paths",
    "data_files",
    "question_file",
    "answers_file",
    "task_answers_file",
    "output_dir",
    "gmt_file",
    "mapping_file",
    "annotation_manifest",
    "full_de_file",
    "pvalue_file",
    "image_files",
}


READ_ONLY_TOOLS = {
    "understand_user_request",
    "read_text_file",
    "read_text_files",
    "inspect_task_bundle",
    "inspect_task_collection",
    "assess_task_feasibility",
}


def project_root() -> Path:
    return Path(__file__).resolve().parents[2]


class AmoraHeadlessRunner:
    """Run AMORA Agent plans from CLI, MCP, or future APIs."""

    def __init__(
        self,
        output_root: Optional[str] = None,
        allow_external_paths: bool = False,
        progress_callback: Optional[ProgressCallback] = None,
        detail_mode: str = "auto",
    ) -> None:
        self.output_root = output_root or ""
        self.allow_external_paths = allow_external_paths
        self.progress_callback = progress_callback
        from .detailed_record import resolve_detail_policy
        resolve_detail_policy(mode=detail_mode)
        self.detail_mode = detail_mode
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
        reporting_mode = arguments.pop("detail_mode", self.detail_mode)
        request_from_args = arguments.pop("user_request", "")
        user_request = request_from_args or user_request
        if name == "build_detailed_report":
            from .detailed_record import rebuild_from_saved_run
            self._validate_runtime_paths({'steps': [{'tool': name, 'args': arguments}]}, [], output_root or self.output_root)
            return rebuild_from_saved_run(arguments.get('task_dir'), request=user_request)
        if name == "run_agent_plan":
            plan = {
                "summary": arguments.get("summary", "External Agent plan"),
                "partial_execution_policy": arguments.get("partial_execution_policy", "best_effort"),
                "steps": arguments.get("steps") or [],
                "unfulfilled_requirements": arguments.get("unfulfilled_requirements") or [],
            }
            plan.update({key: arguments[key] for key in ('force_recompute', 'use_cache') if key in arguments})
        else:
            if name not in AGENT_TOOL_SCHEMAS:
                raise ValueError(f"Unsupported AMORA Agent tool: {name}")
            plan = {
                "summary": f"External Agent call: {name}",
                "steps": [{"tool": name, "args": arguments}],
            }
            plan["detail_mode"] = reporting_mode
            if name in READ_ONLY_TOOLS:
                resolved_output_root = output_root if output_root is not None else self.output_root
                self._validate_plan(plan)
                self._validate_runtime_paths(plan, input_files or [], resolved_output_root)
                return self.execute_plan(plan, input_files=input_files, user_request=user_request,
                                         output_root=resolved_output_root, runtime_params=runtime_params)
        plan["detail_mode"] = reporting_mode
        return self.execute_plan(
            plan,
            input_files=input_files,
            output_root=output_root,
            runtime_params=runtime_params,
            user_request=user_request,
            progress_callback=progress_callback,
        )

    @cache_controlled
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
        """Execute an AMORA Agent plan and return a JSON result."""

        self._validate_plan(plan)
        resolved_output_root = output_root if output_root is not None else self.output_root
        self._validate_runtime_paths(plan, input_files or [], resolved_output_root)

        if self._plan_is_read_only(plan):
            return self._execute_read_only_plan(plan, input_files=input_files, user_request=user_request, output_root=resolved_output_root)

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
        window.ai_agent_runtime_detail_mode = plan.get("detail_mode", self.detail_mode)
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
            **{key: summary[key] for key in ("detail_record_status", "detailed_report_path", "readable_report_path", "readable_report_markdown_path", "detailed_record_dir", "detail_step_count", "detail_record_errors") if key in summary},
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
            app = mainwindow.QApplication([sys.argv[0] or "amora-agent"])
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
        if upper == "SELECTED_SOURCES":
            selection = state.get("last_source_selection") or {}
            return ";".join(
                str(path) for path in selection.get("selected_paths") or [] if str(path).strip()
            )
        if upper.startswith("SOURCE_ROLE:"):
            role = token.split(":", 1)[1].strip().casefold()
            paths = [
                str(binding.get("resolved_path") or "")
                for binding in state.get("last_source_bindings", [])
                if str(binding.get("role") or "").casefold() == role
                and str(binding.get("resolved_path") or "").strip()
            ]
            return ";".join(dict.fromkeys(paths))
        if upper.startswith("SOURCE_BINDING:"):
            binding_key = token.split(":", 1)[1].strip().casefold()
            paths = [
                str(binding.get("resolved_path") or "")
                for binding in state.get("last_source_bindings", [])
                if binding_key in {
                    str(binding.get("binding_id") or "").casefold(),
                    str(binding.get("source_hint") or "").casefold(),
                }
                and str(binding.get("resolved_path") or "").strip()
            ]
            return ";".join(dict.fromkeys(paths))
        return value

    def _format_read_only_input_files(self, input_files: Optional[Iterable[str]]) -> str:
        normalized = self._normalize_file_list(input_files or [])
        return ";".join(normalized)

    def _execute_read_only_step(self, tool: str, args: Dict[str, Any], state: Dict[str, Any]) -> Dict[str, Any]:
        with cache_scope(args, state.get('last_user_request', '')):
            result = self._execute_read_only_step_with_cache_policy(tool, args, state)
            result['cache_policy'] = cache_policy_record()
            return result

    def _execute_read_only_step_with_cache_policy(self, tool: str, args: Dict[str, Any], state: Dict[str, Any]) -> Dict[str, Any]:
        if tool == "understand_user_request":
            result = understand_user_request(
                user_request=args.get("user_request") or state.get("last_user_request", ""),
                input_files=args.get("input_files") or state.get("last_input_files", []),
                task_dir=args.get("task_dir") or state.get("last_task_dir", ""),
                task_text=args.get("task_text") or state.get("last_text_content", ""),
                requirement_spec=args.get("requirement_spec"),
                authorized_roots=args.get("authorized_roots"),
                resolve_source_references=bool(args.get("resolve_source_references", True)),
                max_source_candidates=int(args.get("max_source_candidates") or 0),
                include_content_profiles=bool(args.get("include_content_profiles", True)),
                max_profile_files=int(args.get("max_profile_files") or 100),
                max_preview_rows=int(args.get("max_preview_rows") or 5),
            )
            state["last_requirement_understanding"] = result
            state["last_requirement_spec"] = result.get("requirement_spec") or {}
            state["last_source_resolution"] = result.get("source_resolution") or {}
            state["last_source_selection"] = (result.get("source_resolution") or {}).get("selection_manifest") or {}
            state["last_source_binding_manifest"] = (result.get("source_resolution") or {}).get("binding_manifest") or {}
            state["last_source_bindings"] = list(state["last_source_binding_manifest"].get("resolved_bindings") or [])
            resolution_report = build_source_resolution_execution_report(result.get("source_resolution") or {})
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
                state["last_task_units"] = list(first_collection.get("tasks") or [])
                state["last_instruction_files"] = list(dict.fromkeys(
                    str(path)
                    for task in state["last_task_units"]
                    for path in (task.get("source_instruction_files") or [task.get("primary_instruction_file")])
                    if str(path or "").strip()
                ))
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
                # Requirement resolution itself succeeded even when a requested
                # source is missing; unmet_items truthfully carries that gap so
                # best-effort execution can still process the available files.
                "status": "completed",
                "message": (
                    "User request understood: "
                    f"{(result.get('intent_summary') or {}).get('primary_intent', 'unknown')}."
                ),
                "data": result,
                "files": [],
                "coverage": resolution_report["coverage"],
                "unmet_items": resolution_report["unmet_items"],
                "state_updates": {
                    "last_requirement_understanding": result,
                    "last_requirement_spec": state.get("last_requirement_spec", {}),
                    "last_source_resolution": state.get("last_source_resolution", {}),
                    "last_source_selection": state.get("last_source_selection", {}),
                    "last_source_binding_manifest": state.get("last_source_binding_manifest", {}),
                    "last_source_bindings": state.get("last_source_bindings", []),
                    "last_task_dir": state.get("last_task_dir", ""),
                    "last_question_file": state.get("last_question_file", ""),
                    "last_text_content": state.get("last_text_content", ""),
                    "last_data_files": state.get("last_data_files", []),
                    "last_task_collection_root": state.get("last_task_collection_root", ""),
                    "last_task_dirs": state.get("last_task_dirs", []),
                    "last_task_units": state.get("last_task_units", []),
                    "last_instruction_files": state.get("last_instruction_files", []),
                },
            }

        if tool == "read_text_files":
            selection = state.get("last_source_selection") or {}
            if selection.get("enforce_coverage"):
                file_paths = list(selection.get("selected_paths") or [])
            else:
                file_paths = (
                    args.get("file_paths")
                    or selection.get("selected_paths")
                    or state.get("last_input_files", [])
                )
            result = read_text_files(
                file_paths,
                pattern=str(args.get("pattern") or "*.txt"),
                recursive=bool(args.get("recursive", selection.get("recursive", False))),
                per_file_max_chars=int(args.get("per_file_max_chars") or 20000),
                total_context_budget=int(args.get("total_context_budget") or 80000),
                source_bindings=args.get("source_bindings") or state.get("last_source_bindings", []),
            )
            state["last_text_documents"] = result.get("documents") or []
            state["last_text_files"] = result.get("consumed_paths") or []
            if result.get("documents"):
                state["last_text_file"] = result["documents"][-1].get("file_path", "")
                state["last_text_content"] = "\n\n".join(
                    f"[{item.get('file_name', '')}]\n{item.get('content', '')}"
                    for item in result.get("documents") or []
                )
            completed_items = [
                {
                    "id": f"read_text_{index}",
                    "goal": f"Read {item.get('file_name', '')}",
                    "status": "completed",
                    "message": f"Read {item.get('total_chars', 0)} characters.",
                }
                for index, item in enumerate(result.get("documents") or [], 1)
            ]
            unmet = [
                {
                    "id": f"read_failed_{index}",
                    "goal": f"Read {item.get('file_path', '')}",
                    "status": "failed",
                    "reason": item.get("error", "Text file could not be read."),
                }
                for index, item in enumerate(result.get("failures") or [], 1)
            ]
            for index, missing in enumerate(selection.get("missing_explicit_sources") or [], 1):
                unmet.append({
                    "id": f"missing_source_{index}",
                    "goal": f"Read {missing}",
                    "status": "failed",
                    "reason_code": "explicit_source_missing",
                    "reason": "The explicitly requested source was not found in the authorized input set.",
                })
            for index, ambiguous in enumerate(selection.get("ambiguous_explicit_sources") or [], 1):
                unmet.append({
                    "id": f"ambiguous_source_{index}",
                    "goal": f"Resolve {ambiguous.get('declared_value', '')}",
                    "status": "needs_input",
                    "reason_code": "explicit_source_ambiguous",
                    "reason": "The explicitly requested source matched more than one input file.",
                })
            for index, position in enumerate(selection.get("out_of_range_indices") or [], 1):
                unmet.append({
                    "id": f"file_position_out_of_range_{index}",
                    "goal": f"Read file at one-based position {position}",
                    "status": "failed",
                    "reason_code": "source_index_out_of_range",
                    "reason": "The requested file position is outside the naturally sorted candidate set.",
                })
            binding_manifest = state.get("last_source_binding_manifest") or {}
            for index, binding in enumerate(binding_manifest.get("missing_bindings") or [], 1):
                unmet.append({
                    "id": f"missing_binding_{index}",
                    "goal": f"Bind {binding.get('source_hint', '')} as {binding.get('role', 'custom')}",
                    "status": "failed",
                    "reason_code": "source_binding_missing",
                    "reason": "The file named in the user-declared role binding was not found.",
                })
            for index, binding in enumerate(binding_manifest.get("ambiguous_bindings") or [], 1):
                unmet.append({
                    "id": f"ambiguous_binding_{index}",
                    "goal": f"Bind {binding.get('source_hint', '')} as {binding.get('role', 'custom')}",
                    "status": "needs_input",
                    "reason_code": "source_binding_ambiguous",
                    "reason": "The file-role binding matched more than one file.",
                })
            inventory_truncated = bool(
                ((state.get("last_source_resolution") or {}).get("summary") or {}).get("inventory_truncated")
            )
            coverage_complete = bool(result.get("coverage_complete"))
            if selection.get("enforce_coverage"):
                coverage_complete = coverage_complete and bool(selection.get("selection_complete"))
            if binding_manifest.get("binding_count"):
                coverage_complete = coverage_complete and bool(binding_manifest.get("binding_complete"))
            coverage_complete = coverage_complete and not inventory_truncated
            requested_count = selection.get("expected_count")
            if requested_count in (None, ""):
                requested_count = int(result.get("requested_count") or 0) + len(selection.get("missing_explicit_sources") or [])
            return {
                "status": "completed" if coverage_complete else "failed",
                "message": (
                    f"Read {result.get('read_count', 0)}/{requested_count} selected text file(s)."
                ),
                "data": result,
                "files": [],
                "completed_items": completed_items,
                "completed_deliverable_count": int(result.get("read_count") or 0),
                "unmet_items": unmet,
                "coverage": {
                    "requested_count": requested_count,
                    "consumed_count": result.get("read_count", 0),
                    "coverage_complete": coverage_complete,
                    "requested_paths": [str(path) for path in file_paths] if isinstance(file_paths, list) else normalize_path_list(file_paths),
                    "consumed_paths": result.get("consumed_paths") or [],
                    "missing_explicit_sources": selection.get("missing_explicit_sources") or [],
                    "ambiguous_explicit_sources": selection.get("ambiguous_explicit_sources") or [],
                    "inventory_truncated": inventory_truncated,
                    "binding_complete": binding_manifest.get("binding_complete", True),
                    "resolved_bindings": binding_manifest.get("resolved_bindings") or [],
                },
                "state_updates": {
                    "last_text_documents": state.get("last_text_documents", []),
                    "last_text_files": state.get("last_text_files", []),
                    "last_text_file": state.get("last_text_file", ""),
                    "last_text_content": state.get("last_text_content", ""),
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
            task_paths = normalize_path_list(task_dir)
            exact_selected_files = len(task_paths) > 1 and all(Path(path).is_file() for path in task_paths)
            inspector = inspect_selected_task_files if exact_selected_files else inspect_task_bundle
            result = inspector(
                task_paths if exact_selected_files else task_dir,
                include_text_preview=bool(args.get("include_text_preview", True)),
                max_text_chars=int(args.get("max_text_chars") or 6000),
                include_table_profiles=bool(args.get("include_table_profiles", True)),
                max_profile_files=int(args.get("max_profile_files") or 100),
                max_preview_rows=int(args.get("max_preview_rows") or 5),
                user_request=state.get("last_user_request", ""),
                **({} if exact_selected_files else {"max_files": int(args.get("max_files") or 0)}),
            )
            state["last_task_dir"] = result.get("task_dir", "")
            state["last_question_file"] = result.get("question_file", "")
            state["last_data_files"] = [item.get("path", "") for item in result.get("data_files") or [] if item.get("path")]
            state["last_instruction_files"] = [
                item.get("path", "") for item in result.get("instruction_files") or [] if item.get("path")
            ]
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
                    "last_instruction_files": state.get("last_instruction_files", []),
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
            task_paths = normalize_path_list(task_root)
            exact_selected_files = len(task_paths) > 1 and all(Path(path).is_file() for path in task_paths)
            inspector = inspect_selected_task_collection if exact_selected_files else inspect_task_collection
            result = inspector(
                task_paths if exact_selected_files else task_root,
                include_text_preview=bool(args.get("include_text_preview", True)),
                max_text_chars=int(args.get("max_text_chars") or 2500),
                include_table_profiles=bool(args.get("include_table_profiles", True)),
                max_profile_files_per_task=int(args.get("max_profile_files_per_task") or 100),
                max_preview_rows=int(args.get("max_preview_rows") or 5),
                user_request=state.get("last_user_request", ""),
                **({} if exact_selected_files else {
                    "max_tasks": int(args.get("max_tasks") or 0),
                    "max_files_per_task": int(args.get("max_files_per_task") or 0),
                }),
            )
            state["last_task_collection"] = result
            state["last_task_collection_root"] = result.get("root_dir", "")
            state["last_task_dirs"] = [
                task.get("task_dir", "")
                for task in result.get("tasks") or []
                if task.get("task_dir")
            ]
            tasks = result.get("tasks") or []
            state["last_task_units"] = list(tasks)
            state["last_instruction_files"] = list(dict.fromkeys(
                str(path)
                for task in tasks
                for path in (task.get("source_instruction_files") or [task.get("primary_instruction_file")])
                if str(path or "").strip()
            ))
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
                    "last_task_units": state.get("last_task_units", []),
                    "last_instruction_files": state.get("last_instruction_files", []),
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
        output_root: Optional[str] = None,
    ) -> Dict[str, Any]:
        from .detailed_record import DetailedRecorder, resolve_detail_policy
        from datetime import datetime
        import uuid
        policy = resolve_detail_policy(user_request, plan.get("detail_mode", self.detail_mode))
        recorder = None
        if policy["enabled"]:
            destination = Path(output_root or project_root() / "outputs/ai_tasks") / (datetime.now().strftime("%Y%m%d_%H%M%S") + "_" + uuid.uuid4().hex[:8])
            self._ensure_under_allowed_roots(destination, [project_root(), Path(output_root)] if output_root else [project_root()], "detailed output")
            recorder = DetailedRecorder(destination, user_request, policy=policy)
            recorder.plan(plan)
        state: Dict[str, Any] = {
            "last_user_request": user_request or plan.get("summary", ""),
            "last_input_files": self._normalize_file_list(input_files or []),
        }
        results: List[Dict[str, Any]] = []
        progress: List[str] = []
        for index, step in enumerate(plan.get("steps") or [], 1):
            tool = str(step.get("tool", "")).strip()
            raw_args = dict(step.get("args") or {})
            selection = state.get("last_source_selection") or {}
            if (
                tool == "read_text_file"
                and selection.get("enforce_coverage")
                and int(selection.get("selected_count") or 0) > 1
            ):
                tool = "read_text_files"
                raw_args = {
                    "file_paths": "SELECTED_SOURCES",
                    "pattern": raw_args.get("pattern") or "*.txt",
                    "recursive": bool(raw_args.get("recursive", selection.get("recursive", False))),
                    "per_file_max_chars": int(raw_args.get("max_chars") or raw_args.get("per_file_max_chars") or 20000),
                    "total_context_budget": int(raw_args.get("total_context_budget") or 80000),
                }
            args = self._resolve_read_only_value(raw_args, state, input_files or [])
            progress.append(f"[{index}/{len(plan.get('steps') or [])}] {tool}")
            recorded_step = recorder.start_step(tool, goal=str(step.get("goal") or tool), requested=raw_args, planned_id=str(step.get("id") or index)) if recorder else None
            try:
                result = self._execute_read_only_step(tool, args, state)
            except BaseException as exc:
                if recorder:
                    recorder.finish_step(recorded_step, "failed", error=str(exc))
                    recorder.finalize(status="failed")
                raise
            if recorder:
                recorder.parameters(recorded_step, args, source="resolved_runtime")
                recorder.tool_result(recorded_step, result, args)
                recorder.finish_step(recorded_step, result.get("status", "completed"), result)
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
            "cache_policy": cache_policy_record(),
            "completion": completion,
            "plan": plan,
            "results": results,
            "output_files": [],
            "task_dir": state.get("last_task_dir", ""),
            "read_only": True,
        }
        detail = recorder.finalize(summary) if recorder else {}
        if recorder:
            summary.update(detail)
            summary["task_dir"] = str(recorder.root)
            summary["output_files"] = detail["detail_output_files"]
        return {
            **detail,
            "status": summary["status"],
            "completion": completion,
            "task_dir": summary["task_dir"],
            "output_files": summary["output_files"],
            "visible_output_files": [path for path in summary["output_files"] if not path.endswith(".json")],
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
            upper_path = str(path).strip().upper()
            if upper_path in SENTINEL_PATHS or upper_path.startswith(
                ("SOURCE_ROLE:", "SOURCE_BINDING:", "STEP_RESULT:")
            ):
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
            upper_item = str(item).strip().upper()
            if upper_item in SENTINEL_PATHS or upper_item.startswith(("SOURCE_ROLE:", "SOURCE_BINDING:")):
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


# Compatibility for existing Python clients.
Gene2DiseaseHeadlessRunner = AmoraHeadlessRunner
