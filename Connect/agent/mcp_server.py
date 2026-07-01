"""Minimal MCP stdio server for Gene2DiseaseTools Agent tools.

This module avoids an external MCP dependency so the packaged desktop project
can expose tools immediately.  It implements the core JSON-RPC methods used by
MCP clients: initialize, tools/list, and tools/call.
"""

from __future__ import annotations

import argparse
import json
import sys
import traceback
from typing import Any, Dict, Optional

from .headless import Gene2DiseaseHeadlessRunner, to_json


PROTOCOL_VERSION = "2025-06-18"
SERVER_INFO = {"name": "gene2disease-tools", "version": "0.1.0"}


class JsonRpcError(Exception):
    def __init__(self, code: int, message: str, data: Any = None) -> None:
        super().__init__(message)
        self.code = code
        self.message = message
        self.data = data


def read_message() -> Optional[Dict[str, Any]]:
    headers: Dict[str, str] = {}
    while True:
        line = sys.stdin.buffer.readline()
        if not line:
            return None
        line = line.strip()
        if not line:
            break
        try:
            key, value = line.decode("ascii").split(":", 1)
        except ValueError as exc:
            raise JsonRpcError(-32700, f"Invalid MCP header: {line!r}") from exc
        headers[key.lower()] = value.strip()

    try:
        content_length = int(headers.get("content-length", "0"))
    except ValueError as exc:
        raise JsonRpcError(-32700, "Invalid Content-Length header.") from exc
    if content_length <= 0:
        raise JsonRpcError(-32700, "Missing Content-Length header.")
    body = sys.stdin.buffer.read(content_length)
    try:
        message = json.loads(body.decode("utf-8"))
    except json.JSONDecodeError as exc:
        raise JsonRpcError(-32700, f"Invalid JSON-RPC body: {exc}") from exc
    if not isinstance(message, dict):
        raise JsonRpcError(-32600, "JSON-RPC message must be an object.")
    return message


def write_message(message: Dict[str, Any]) -> None:
    body = json.dumps(message, ensure_ascii=False, separators=(",", ":"), default=str).encode("utf-8")
    header = f"Content-Length: {len(body)}\r\n\r\n".encode("ascii")
    sys.stdout.buffer.write(header)
    sys.stdout.buffer.write(body)
    sys.stdout.buffer.flush()


def success_response(request_id: Any, result: Any) -> Dict[str, Any]:
    return {"jsonrpc": "2.0", "id": request_id, "result": result}


def error_response(request_id: Any, error: JsonRpcError) -> Dict[str, Any]:
    payload = {"code": error.code, "message": error.message}
    if error.data is not None:
        payload["data"] = error.data
    return {"jsonrpc": "2.0", "id": request_id, "error": payload}


def handle_request(message: Dict[str, Any], runner: Gene2DiseaseHeadlessRunner, pretty: bool = False) -> Optional[Dict[str, Any]]:
    method = message.get("method")
    request_id = message.get("id")
    params = message.get("params") or {}
    is_notification = "id" not in message

    if method in {"notifications/initialized", "notifications/cancelled"}:
        return None
    if is_notification:
        return None

    if method == "initialize":
        return success_response(
            request_id,
            {
                "protocolVersion": PROTOCOL_VERSION,
                "capabilities": {"tools": {"listChanged": False}},
                "serverInfo": SERVER_INFO,
                "instructions": (
                    "Use tools/list to discover Gene2DiseaseTools Agent tools. "
                    "Use run_agent_plan for multi-step workflows that pass outputs between steps."
                ),
            },
        )
    if method == "ping":
        return success_response(request_id, {})
    if method == "tools/list":
        return success_response(request_id, {"tools": runner.list_tools()})
    if method == "tools/call":
        if not isinstance(params, dict):
            raise JsonRpcError(-32602, "tools/call params must be an object.")
        name = str(params.get("name", "")).strip()
        arguments = params.get("arguments") or {}
        if not name:
            raise JsonRpcError(-32602, "tools/call requires params.name.")
        if not isinstance(arguments, dict):
            raise JsonRpcError(-32602, "tools/call params.arguments must be an object.")
        result = runner.call_tool(
            name,
            arguments,
            user_request=f"MCP tools/call: {name}",
        )
        text = to_json(result, pretty=pretty)
        return success_response(
            request_id,
            {
                "content": [{"type": "text", "text": text}],
                "structuredContent": result,
                "isError": False,
            },
        )

    raise JsonRpcError(-32601, f"Method not found: {method}")


def serve(args: argparse.Namespace) -> int:
    def progress(message: str) -> None:
        if args.show_progress:
            print(f"[gene2disease-mcp] {message}", file=sys.stderr, flush=True)

    runner = Gene2DiseaseHeadlessRunner(
        output_root=args.output_root or "",
        allow_external_paths=args.allow_external_paths,
        progress_callback=progress,
    )
    while True:
        try:
            message = read_message()
            if message is None:
                return 0
            response = handle_request(message, runner, pretty=args.pretty)
            if response is not None:
                write_message(response)
        except JsonRpcError as exc:
            request_id = None
            try:
                request_id = message.get("id")  # type: ignore[name-defined]
            except Exception:
                pass
            write_message(error_response(request_id, exc))
        except Exception as exc:
            request_id = None
            try:
                request_id = message.get("id")  # type: ignore[name-defined]
            except Exception:
                pass
            data = traceback.format_exc() if args.debug else None
            write_message(error_response(request_id, JsonRpcError(-32603, str(exc), data=data)))


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="MCP stdio server for Gene2DiseaseTools.")
    parser.add_argument("--output-root", default="", help="Agent output root. Defaults to outputs/ai_tasks.")
    parser.add_argument(
        "--allow-external-paths",
        action="store_true",
        help="Allow input/output paths outside the Gene2DiseaseTools workspace.",
    )
    parser.add_argument("--show-progress", action="store_true", help="Write progress events to stderr.")
    parser.add_argument("--pretty", action="store_true", help="Pretty-print tool result JSON in MCP text content.")
    parser.add_argument("--debug", action="store_true", help="Include Python traceback in JSON-RPC internal errors.")
    return parser


def main(argv: Any = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return serve(args)


if __name__ == "__main__":
    raise SystemExit(main())
