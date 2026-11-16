"""Command-line harness for external Agent access.

Examples:
    python -m Connect.agent.cli list-tools --pretty
    python -m Connect.agent.cli call inspect_table_columns --args-json "{\"file_path\":\"data.csv\"}" --pretty
    python -m Connect.agent.cli inspect-table data.csv --pretty
    python -m Connect.agent.cli run-plan plan.json --pretty
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Dict

from .headless import Gene2DiseaseHeadlessRunner, to_json
from .schemas import list_tool_schemas
from .cache_policy import cache_scope


def _load_json_arg(value: str, label: str) -> Dict[str, Any]:
    if not value:
        return {}
    try:
        path = Path(value)
        if path.exists() and path.is_file():
            return json.loads(path.read_text(encoding="utf-8-sig"))
    except OSError:
        pass
    try:
        parsed = json.loads(value)
    except json.JSONDecodeError as exc:
        raise SystemExit(f"{label} must be valid JSON or a path to a JSON file: {exc}") from exc
    if not isinstance(parsed, dict):
        raise SystemExit(f"{label} must decode to a JSON object.")
    return parsed


def _print(data: Dict[str, Any], pretty: bool) -> None:
    text = to_json(data, pretty=pretty) + "\n"
    try:
        sys.stdout.write(text)
    except UnicodeEncodeError:
        # Windows terminals commonly inherit a GBK stream. Preserve the JSON
        # and complete the command even when task text contains symbols such
        # as delta (\u0394) that the active code page cannot encode.
        encoding = getattr(sys.stdout, "encoding", None) or "utf-8"
        safe_text = text.encode(encoding, errors="backslashreplace").decode(encoding)
        sys.stdout.write(safe_text)


def _runner_from_args(args: argparse.Namespace) -> Gene2DiseaseHeadlessRunner:
    progress = None
    if getattr(args, "show_progress", False):
        progress = lambda message: print(f"[gene2disease] {message}", file=sys.stderr)
    return Gene2DiseaseHeadlessRunner(
        output_root=getattr(args, "output_root", "") or "",
        allow_external_paths=getattr(args, "allow_external_paths", False),
        progress_callback=progress,
        detail_mode=getattr(args, "detail_mode", "auto"),
    )


def cmd_list_tools(args: argparse.Namespace) -> int:
    _print({"status": "ok", "tools": list_tool_schemas()}, args.pretty)
    return 0


def cmd_call(args: argparse.Namespace) -> int:
    runner = _runner_from_args(args)
    arguments = _load_json_arg(args.args_json or "{}", "--args-json")
    runtime_params = _load_json_arg(args.params_json or "{}", "--params-json")
    result = runner.call_tool(
        args.tool,
        arguments,
        input_files=args.input_file or [],
        runtime_params=runtime_params,
        user_request=args.user_request or f"CLI call: {args.tool}",
    )
    _print(result, args.pretty)
    return 0


def cmd_run_plan(args: argparse.Namespace) -> int:
    runner = _runner_from_args(args)
    plan = _load_json_arg(args.plan, "plan")
    runtime_params = _load_json_arg(args.params_json or "{}", "--params-json")
    result = runner.execute_plan(
        plan,
        input_files=args.input_file or [],
        runtime_params=runtime_params,
        user_request=args.user_request or plan.get("summary", "CLI Agent plan"),
    )
    _print(result, args.pretty)
    return 0


def cmd_inspect_table(args: argparse.Namespace) -> int:
    runner = _runner_from_args(args)
    result = runner.call_tool(
        "inspect_table_columns",
        {
            "file_path": args.file_path,
            "sheet_name": args.sheet_name or "",
            "table_name": args.table_name or "",
            "table_index": args.table_index,
            "max_preview_rows": args.max_preview_rows,
        },
        input_files=[args.file_path],
        user_request=args.user_request or "CLI inspect table",
    )
    _print(result, args.pretty)
    return 0


def cmd_read_text(args: argparse.Namespace) -> int:
    runner = _runner_from_args(args)
    result = runner.call_tool(
        "read_text_file",
        {
            "file_path": args.file_path,
            "max_chars": args.max_chars,
            "start": args.start,
        },
        input_files=[args.file_path],
        user_request=args.user_request or "CLI read task text",
    )
    _print(result, args.pretty)
    return 0


def cmd_understand_request(args: argparse.Namespace) -> int:
    runner = _runner_from_args(args)
    input_files = args.input_file or []
    result = runner.call_tool(
        "understand_user_request",
        {
            "user_request": args.request,
            "input_files": input_files,
            "task_dir": args.task_dir or "",
            "task_text": args.task_text or "",
            "include_content_profiles": args.include_content_profiles,
            "max_profile_files": args.max_profile_files,
            "max_preview_rows": args.max_preview_rows,
            "force_continue": args.force_continue,
        },
        input_files=input_files + ([args.task_dir] if args.task_dir else []),
        user_request=args.request,
    )
    _print(result, args.pretty)
    return 0


def cmd_inspect_task(args: argparse.Namespace) -> int:
    runner = _runner_from_args(args)
    result = runner.call_tool(
        "inspect_task_bundle",
        {
            "task_dir": args.task_dir,
            "max_files": args.max_files,
            "include_text_preview": args.include_text_preview,
            "max_text_chars": args.max_text_chars,
            "include_table_profiles": args.include_table_profiles,
            "max_profile_files": args.max_profile_files,
            "max_preview_rows": args.max_preview_rows,
        },
        input_files=[args.task_dir],
        user_request=args.user_request or "CLI inspect task bundle",
    )
    _print(result, args.pretty)
    return 0


def cmd_inspect_collection(args: argparse.Namespace) -> int:
    runner = _runner_from_args(args)
    result = runner.call_tool(
        "inspect_task_collection",
        {
            "task_root": args.task_root,
            "max_tasks": args.max_tasks,
            "max_files_per_task": args.max_files_per_task,
            "include_text_preview": args.include_text_preview,
            "max_text_chars": args.max_text_chars,
            "include_table_profiles": args.include_table_profiles,
            "max_profile_files_per_task": args.max_profile_files_per_task,
            "max_preview_rows": args.max_preview_rows,
        },
        input_files=[args.task_root],
        user_request=args.user_request or "CLI inspect task collection",
    )
    _print(result, args.pretty)
    return 0


def cmd_solve_collection(args: argparse.Namespace) -> int:
    runner = _runner_from_args(args)
    result = runner.call_tool(
        "solve_task_collection",
        {
            "task_root": args.task_root,
            "max_tasks": args.max_tasks,
            "max_files_per_task": args.max_files_per_task,
        },
        input_files=[args.task_root],
        user_request=args.user_request or "CLI solve task collection",
    )
    _print(result, args.pretty)
    return 0


def cmd_review_answer_keys(args: argparse.Namespace) -> int:
    runner = _runner_from_args(args)
    result = runner.call_tool(
        "inspect_answer_keys_for_solved_tasks",
        {
            "task_root": args.task_root,
            "answers_file": args.answers_file or "",
            "status_filter": args.status_filter or "answered",
        },
        input_files=[args.task_root] + ([args.answers_file] if args.answers_file else []),
        user_request=args.user_request or "CLI review answer keys for solved tasks",
    )
    _print(result, args.pretty)
    return 0


def cmd_auto_analyze(args: argparse.Namespace) -> int:
    runner = _runner_from_args(args)
    tool_args: Dict[str, Any] = {
        "file_path": args.file_path,
        "top_n": args.top_n,
        "fdr_threshold": args.fdr_threshold,
        "pvalue_threshold": args.pvalue_threshold,
        "log2fc_threshold": args.log2fc_threshold,
        "run_downstream": args.run_downstream,
    }
    if args.sheet_name:
        tool_args["sheet_name"] = args.sheet_name
    if args.table_name:
        tool_args["table_name"] = args.table_name
    if args.table_index is not None:
        tool_args["table_index"] = args.table_index
    if args.data_scale:
        tool_args["data_scale"] = args.data_scale
    if args.force_continue:
        tool_args.update(
            {
                "force_continue": True,
                "assume_if_ambiguous": True,
                "allow_inferred_groups": True,
            }
        )
    result = runner.call_tool(
        "auto_analyze_dataset",
        tool_args,
        input_files=[args.file_path],
        user_request=args.user_request or "CLI auto analyze dataset",
    )
    _print(result, args.pretty)
    return 0


def _add_common_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument('--force-recompute', action='store_true', help='Skip existing cache reads; save fresh valid results.')
    parser.add_argument('--no-cache', dest='use_cache', action='store_false', default=True, help='Disable cache reads and writes for this execution.')
    parser.add_argument("--output-root", default="", help="Agent output root. Defaults to outputs/ai_tasks.")
    parser.add_argument(
        "--allow-external-paths",
        action="store_true",
        help="Allow input/output paths outside the Gene2DiseaseTools workspace.",
    )
    parser.add_argument("--detail-mode", choices=["auto", "detailed", "standard"], default="auto", help="Save detailed steps, parameters and intermediate results; auto follows the request.")
    parser.add_argument("--pretty", action="store_true", help="Pretty-print JSON output.")
    parser.add_argument("--show-progress", action="store_true", help="Write progress events to stderr.")
    parser.add_argument("--user-request", default="", help="Original natural-language request for reproducibility records.")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="gene2disease-agent",
        description="External-agent CLI harness for Gene2DiseaseTools.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    list_parser = subparsers.add_parser("list-tools", help="List callable Agent tools and JSON schemas.")
    list_parser.add_argument("--pretty", action="store_true", help="Pretty-print JSON output.")
    list_parser.set_defaults(func=cmd_list_tools)

    call_parser = subparsers.add_parser("call", help="Call one Agent tool by name.")
    _add_common_args(call_parser)
    call_parser.add_argument("tool", help="Tool name, for example inspect_table_columns.")
    call_parser.add_argument("--args-json", default="{}", help="JSON object or path to a JSON file.")
    call_parser.add_argument("--params-json", default="{}", help="Runtime parameter JSON object or file.")
    call_parser.add_argument("--input-file", action="append", help="Input file path. Can be used multiple times.")
    call_parser.set_defaults(func=cmd_call)

    plan_parser = subparsers.add_parser("run-plan", help="Run a multi-step Agent plan JSON file/object.")
    _add_common_args(plan_parser)
    plan_parser.add_argument("plan", help="Plan JSON object or path to a JSON file.")
    plan_parser.add_argument("--params-json", default="{}", help="Runtime parameter JSON object or file.")
    plan_parser.add_argument("--input-file", action="append", help="Input file path. Can be used multiple times.")
    plan_parser.set_defaults(func=cmd_run_plan)

    inspect_parser = subparsers.add_parser("inspect-table", help="Convenience command for inspect_table_columns.")
    _add_common_args(inspect_parser)
    inspect_parser.add_argument("file_path", help="Input CSV/TSV/table-like TXT/XLS/XLSX/XLXS/GMT file.")
    inspect_parser.add_argument("--sheet-name", default="", help="Optional Excel worksheet to select after all worksheets are inspected.")
    inspect_parser.add_argument("--table-name", default="", help="Optional logical table to select after all tables are inspected.")
    inspect_parser.add_argument("--table-index", type=int, default=None, help="Optional zero-based logical table index.")
    inspect_parser.add_argument("--max-preview-rows", type=int, default=8)
    inspect_parser.set_defaults(func=cmd_inspect_table)

    understand_parser = subparsers.add_parser("understand-request", help="Understand user requirements before analysis.")
    _add_common_args(understand_parser)
    understand_parser.add_argument("request", help="Natural-language user request.")
    understand_parser.add_argument("--input-file", action="append", help="Input file path. Can be used multiple times.")
    understand_parser.add_argument("--task-dir", default="", help="Optional task/data directory.")
    understand_parser.add_argument("--task-text", default="", help="Optional task text already available in the conversation.")
    understand_parser.add_argument("--include-content-profiles", action=argparse.BooleanOptionalAction, default=True)
    understand_parser.add_argument("--max-profile-files", type=int, default=100)
    understand_parser.add_argument("--max-preview-rows", type=int, default=5)
    understand_parser.add_argument("--force-continue", action="store_true", help="Record that the user explicitly asked to continue despite ambiguity.")
    understand_parser.set_defaults(func=cmd_understand_request)

    text_parser = subparsers.add_parser("read-text", help="Read question/README/task text in read-only mode.")
    _add_common_args(text_parser)
    text_parser.add_argument("file_path", help="Input question.txt, README.txt, task.json, or similar text file.")
    text_parser.add_argument("--max-chars", type=int, default=20000)
    text_parser.add_argument("--start", type=int, default=0)
    text_parser.set_defaults(func=cmd_read_text)

    task_parser = subparsers.add_parser("inspect-task", help="Inspect a task folder in read-only mode.")
    _add_common_args(task_parser)
    task_parser.add_argument("task_dir", help="Task directory path.")
    task_parser.add_argument("--max-files", type=int, default=300)
    task_parser.add_argument("--include-text-preview", action=argparse.BooleanOptionalAction, default=True)
    task_parser.add_argument("--max-text-chars", type=int, default=6000)
    task_parser.add_argument("--include-table-profiles", action=argparse.BooleanOptionalAction, default=True)
    task_parser.add_argument("--max-profile-files", type=int, default=100)
    task_parser.add_argument("--max-preview-rows", type=int, default=5)
    task_parser.set_defaults(func=cmd_inspect_task)

    collection_parser = subparsers.add_parser("inspect-collection", help="Inspect a root containing task subfolders in read-only mode.")
    _add_common_args(collection_parser)
    collection_parser.add_argument("task_root", help="Task collection root directory path.")
    collection_parser.add_argument("--max-tasks", type=int, default=300)
    collection_parser.add_argument("--max-files-per-task", type=int, default=2000)
    collection_parser.add_argument("--include-text-preview", action=argparse.BooleanOptionalAction, default=True)
    collection_parser.add_argument("--max-text-chars", type=int, default=2500)
    collection_parser.add_argument("--include-table-profiles", action=argparse.BooleanOptionalAction, default=True)
    collection_parser.add_argument("--max-profile-files-per-task", type=int, default=100)
    collection_parser.add_argument("--max-preview-rows", type=int, default=5)
    collection_parser.set_defaults(func=cmd_inspect_collection)

    solve_collection_parser = subparsers.add_parser("solve-collection", help="Solve supported tasks in a task collection and write task_answers files.")
    _add_common_args(solve_collection_parser)
    solve_collection_parser.add_argument("task_root", help="Task collection root directory path.")
    solve_collection_parser.add_argument("--max-tasks", type=int, default=500)
    solve_collection_parser.add_argument("--max-files-per-task", type=int, default=2000)
    solve_collection_parser.set_defaults(func=cmd_solve_collection)

    review_keys_parser = subparsers.add_parser("review-answer-keys", help="Review answer_key.json for tasks listed in task_answers.")
    _add_common_args(review_keys_parser)
    review_keys_parser.add_argument("task_root", help="Task collection root directory path.")
    review_keys_parser.add_argument("--answers-file", default="", help="task_answers.csv/xlsx from solve-collection.")
    review_keys_parser.add_argument("--status-filter", default="answered", help="Only review rows with this status; use 'all' for every result. Default: answered.")
    review_keys_parser.set_defaults(func=cmd_review_answer_keys)

    analyze_parser = subparsers.add_parser("auto-analyze", help="Convenience command for auto_analyze_dataset.")
    _add_common_args(analyze_parser)
    analyze_parser.add_argument("file_path", help="Input CSV/TSV/TXT/XLS/XLSX/GMT file.")
    analyze_parser.add_argument("--top-n", type=int, default=20)
    analyze_parser.add_argument("--fdr-threshold", type=float, default=0.25)
    analyze_parser.add_argument("--pvalue-threshold", type=float, default=0.05)
    analyze_parser.add_argument("--log2fc-threshold", type=float, default=1.0)
    analyze_parser.add_argument("--data-scale", default="", help="raw_count, log2, or normalized_unlogged.")
    analyze_parser.add_argument("--sheet-name", default="")
    analyze_parser.add_argument("--table-name", default="")
    analyze_parser.add_argument("--table-index", type=int, default=None)
    analyze_parser.add_argument("--run-downstream", action=argparse.BooleanOptionalAction, default=True)
    analyze_parser.add_argument(
        "--force-continue",
        action="store_true",
        help="Proceed with recorded assumptions when groups/data scale are ambiguous.",
    )
    analyze_parser.set_defaults(func=cmd_auto_analyze)
    return parser


def main(argv: Any = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        with cache_scope(vars(args)):
            return int(args.func(args) or 0)
    except Exception as exc:
        _print({"status": "error", "error": str(exc)}, getattr(args, "pretty", False))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
