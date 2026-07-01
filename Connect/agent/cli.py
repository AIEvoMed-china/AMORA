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
    sys.stdout.write(to_json(data, pretty=pretty))
    sys.stdout.write("\n")


def _runner_from_args(args: argparse.Namespace) -> Gene2DiseaseHeadlessRunner:
    progress = None
    if getattr(args, "show_progress", False):
        progress = lambda message: print(f"[gene2disease] {message}", file=sys.stderr)
    return Gene2DiseaseHeadlessRunner(
        output_root=getattr(args, "output_root", "") or "",
        allow_external_paths=getattr(args, "allow_external_paths", False),
        progress_callback=progress,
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
        {"file_path": args.file_path},
        input_files=[args.file_path],
        user_request=args.user_request or "CLI inspect table",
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
    parser.add_argument("--output-root", default="", help="Agent output root. Defaults to outputs/ai_tasks.")
    parser.add_argument(
        "--allow-external-paths",
        action="store_true",
        help="Allow input/output paths outside the Gene2DiseaseTools workspace.",
    )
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
    inspect_parser.add_argument("file_path", help="Input CSV/TSV/TXT/XLS/XLSX/GMT file.")
    inspect_parser.set_defaults(func=cmd_inspect_table)

    analyze_parser = subparsers.add_parser("auto-analyze", help="Convenience command for auto_analyze_dataset.")
    _add_common_args(analyze_parser)
    analyze_parser.add_argument("file_path", help="Input CSV/TSV/TXT/XLS/XLSX/GMT file.")
    analyze_parser.add_argument("--top-n", type=int, default=20)
    analyze_parser.add_argument("--fdr-threshold", type=float, default=0.25)
    analyze_parser.add_argument("--pvalue-threshold", type=float, default=0.05)
    analyze_parser.add_argument("--log2fc-threshold", type=float, default=1.0)
    analyze_parser.add_argument("--data-scale", default="", help="raw_count, log2, or normalized_unlogged.")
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
        return int(args.func(args) or 0)
    except Exception as exc:
        _print({"status": "error", "error": str(exc)}, getattr(args, "pretty", False))
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
