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

from .schemas import AGENT_TOOL_SCHEMAS, list_tool_schemas


ProgressCallback = Callable[[str], None]


SENTINEL_PATHS = {
    "ATTACHED_FILE",
    "ATTACHED_FILES",
    "ATTACHED_INPUT",
    "ATTACHED_INPUTS",
    "LAST_PVALUE_RESULT",
    "LAST_ENRICHMENT_RESULT",
    "LAST_GSEA_RESULT",
    "LAST_TABLE_FILE",
    "LAST_NETWORK_RESULT",
    "LAST_PATHWAY_MAPPING",
    "LAST_PATHWAY_GMT",
    "LAST_PLOT_FILES",
}


FILE_ARG_KEYS = {
    "file_path",
    "input_file",
    "input_files",
    "gmt_file",
    "pvalue_file",
    "image_files",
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
                "steps": arguments.get("steps") or [],
            }
        else:
            if name not in AGENT_TOOL_SCHEMAS:
                raise ValueError(f"Unsupported Gene2DiseaseTools Agent tool: {name}")
            plan = {
                "summary": f"External Agent call: {name}",
                "steps": [{"tool": name, "args": arguments}],
            }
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
            "status": "ok",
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
        if not isinstance(steps, list) or not steps:
            raise ValueError("Agent plan must include a non-empty steps array.")
        allowed = set(AGENT_TOOL_SCHEMAS) - {"run_agent_plan"}
        for index, step in enumerate(steps, 1):
            if not isinstance(step, dict):
                raise ValueError(f"Plan step {index} must be an object.")
            tool = str(step.get("tool", "")).strip()
            if tool not in allowed:
                raise ValueError(f"Unsupported Agent tool in step {index}: {tool}")
            args = step.get("args", {})
            if args is not None and not isinstance(args, dict):
                raise ValueError(f"Plan step {index} args must be an object.")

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
