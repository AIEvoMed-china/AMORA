"""Outcome aggregation and reporting for partially completed Agent plans.

The GUI, CLI, and MCP surfaces all execute the same logical plans.  This
module keeps their completion semantics independent from Qt so a plan can
return useful work even when another requested operation is unavailable.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping


STEP_COMPLETED = "completed"
STEP_FAILED = "failed"
STEP_UNSUPPORTED = "unsupported"
STEP_NEEDS_INPUT = "needs_input"
STEP_SKIPPED_DEPENDENCY = "skipped_dependency"
STEP_NOT_APPLICABLE = "not_applicable"
STEP_CANCELLED = "cancelled"

RUN_COMPLETED = "completed"
RUN_PARTIALLY_COMPLETED = "partially_completed"
RUN_NEEDS_INPUT = "needs_input"
RUN_BLOCKED = "blocked"
RUN_FAILED = "failed"
RUN_CANCELLED = "cancelled"

READ_ONLY_TOOLS = {
    "understand_user_request",
    "read_text_file",
    "read_text_files",
    "inspect_task_bundle",
    "inspect_task_collection",
    "assess_task_feasibility",
}

VALID_STEP_STATUSES = {
    STEP_COMPLETED,
    STEP_FAILED,
    STEP_UNSUPPORTED,
    STEP_NEEDS_INPUT,
    STEP_SKIPPED_DEPENDENCY,
    STEP_NOT_APPLICABLE,
    STEP_CANCELLED,
}


def step_id(step: Mapping[str, Any], index: int) -> str:
    return str(step.get("id") or f"step_{index}").strip() or f"step_{index}"


def step_goal(step: Mapping[str, Any], index: int) -> str:
    return str(step.get("goal") or step.get("title") or step.get("tool") or step_id(step, index)).strip()


def normalize_step_status(result: Mapping[str, Any]) -> str:
    raw = str(result.get("status") or "").strip().lower()
    aliases = {
        "ok": STEP_COMPLETED,
        "answered": STEP_COMPLETED,
        "answered_with_assumptions": STEP_COMPLETED,
        "needs_clarification": STEP_NEEDS_INPUT,
        "no_significant_result": STEP_COMPLETED,
        "partial": STEP_COMPLETED,
        "error": STEP_FAILED,
        "needs_user_input": STEP_NEEDS_INPUT,
        "skipped": STEP_SKIPPED_DEPENDENCY,
    }
    status = aliases.get(raw, raw)
    if status in VALID_STEP_STATUSES:
        return status
    if result.get("needs_user_input"):
        return STEP_NEEDS_INPUT
    if result.get("error"):
        return STEP_FAILED
    return STEP_COMPLETED


def _string_list(value: Any) -> List[str]:
    if value is None:
        return []
    if isinstance(value, (str, Path)):
        return [str(value)] if str(value).strip() else []
    if isinstance(value, Iterable):
        return [str(item) for item in value if str(item).strip()]
    return [str(value)]


def _normal_item(
    item: Mapping[str, Any],
    *,
    fallback_id: str,
    fallback_goal: str,
    fallback_status: str,
) -> Dict[str, Any]:
    status = str(item.get("status") or fallback_status).strip().lower()
    return {
        "id": str(item.get("id") or fallback_id),
        "goal": str(item.get("goal") or item.get("name") or fallback_goal),
        "status": status,
        "reason_code": str(item.get("reason_code") or ""),
        "reason": str(item.get("reason") or item.get("message") or ""),
        "outputs": _string_list(item.get("outputs") or item.get("files")),
        "expected_outputs": _string_list(item.get("expected_outputs")),
        "next_action": str(item.get("next_action") or ""),
        "affects_completion": bool(item.get("affects_completion", True)),
    }


def build_completion_summary(plan: Mapping[str, Any], results: Iterable[Mapping[str, Any]]) -> Dict[str, Any]:
    """Build one truthful run status from step results and unmet requirements."""

    steps = [step for step in (plan.get("steps") or []) if isinstance(step, Mapping)]
    result_rows = [row for row in results if isinstance(row, Mapping)]
    has_execution_steps = any(str(step.get("tool") or "") not in READ_ONLY_TOOLS for step in steps)

    completed: List[Dict[str, Any]] = []
    incomplete: List[Dict[str, Any]] = []
    step_outcomes: List[Dict[str, Any]] = []
    completed_units = 0
    coverage_checks: List[Dict[str, Any]] = []
    run_warnings: List[Dict[str, Any]] = []

    def add_warning(value: Any, *, fallback_id: str, tool: str = "") -> None:
        if isinstance(value, Mapping):
            status = str(value.get("status") or "warning").strip().lower()
            if status == "matched":
                return
            message = str(
                value.get("notice")
                or value.get("warning")
                or value.get("message")
                or value.get("reason")
                or ""
            ).strip()
            warning = {
                "id": str(value.get("id") or fallback_id),
                "category": str(value.get("category") or (
                    "resource_version" if value.get("requested_version") else "warning"
                )),
                "status": status or "warning",
                "resource": str(value.get("resource") or ""),
                "requested_version": str(value.get("requested_version") or ""),
                "actual_version": str(value.get("actual_version") or ""),
                "message": message,
                "next_action": str(value.get("next_action") or ""),
                "tool": tool,
                "affects_completion": bool(value.get("affects_completion", False)),
            }
        else:
            message = str(value or "").strip()
            warning = {
                "id": fallback_id,
                "category": "warning",
                "status": "warning",
                "resource": "",
                "requested_version": "",
                "actual_version": "",
                "message": message,
                "next_action": "",
                "tool": tool,
                "affects_completion": False,
            }
        if not warning["message"]:
            return
        identity = (
            warning["category"].casefold(),
            warning["message"].casefold(),
            warning["next_action"].casefold(),
        )
        if identity not in {
            (item["category"].casefold(), item["message"].casefold(), item["next_action"].casefold())
            for item in run_warnings
        }:
            run_warnings.append(warning)

    def nested_resource_audits(value: Any, depth: int = 0) -> Iterable[Mapping[str, Any]]:
        if depth > 10:
            return
        if isinstance(value, Mapping):
            audits = value.get("resource_version_audits")
            if isinstance(audits, (list, tuple)):
                for audit_item in audits:
                    if isinstance(audit_item, Mapping):
                        yield audit_item
            for key, item in value.items():
                if key != "resource_version_audits":
                    yield from nested_resource_audits(item, depth + 1)
        elif isinstance(value, (list, tuple)):
            for item in value:
                yield from nested_resource_audits(item, depth + 1)

    plan_warnings = plan.get("warnings") or []
    if isinstance(plan_warnings, (str, Mapping)):
        plan_warnings = [plan_warnings]
    for index, warning in enumerate(plan_warnings, 1):
        add_warning(warning, fallback_id=f"plan_warning_{index}")

    for position, row in enumerate(result_rows, 1):
        result = row.get("result") if isinstance(row.get("result"), Mapping) else {}
        plan_step = row.get("step") if isinstance(row.get("step"), Mapping) else {}
        sid = str(row.get("step_id") or step_id(plan_step, position))
        goal = str(row.get("goal") or step_goal(plan_step, position))
        tool = str(row.get("tool") or plan_step.get("tool") or "")
        status = normalize_step_status(result)
        files = _string_list(result.get("files"))
        message = str(result.get("message") or "")
        warning_values = result.get("warnings") or []
        if isinstance(warning_values, (str, Mapping)):
            warning_values = [warning_values]
        for warning_index, warning in enumerate(warning_values, 1):
            add_warning(warning, fallback_id=f"{sid}_warning_{warning_index}", tool=tool)
        audit_values = result.get("resource_version_audits") or []
        if isinstance(audit_values, Mapping):
            audit_values = [audit_values]
        for audit_index, audit_item in enumerate(audit_values, 1):
            add_warning(audit_item, fallback_id=f"{sid}_resource_version_{audit_index}", tool=tool)
        for audit_index, audit_item in enumerate(nested_resource_audits(result), 1):
            add_warning(audit_item, fallback_id=f"{sid}_nested_resource_version_{audit_index}", tool=tool)
        expected_outputs = _string_list(plan_step.get("expected_outputs"))
        # Requirement parsing is an internal prerequisite, never a user-facing
        # deliverable by itself. Other read-only tools may be the requested
        # output when the whole plan is an inspection/read workflow.
        deliverable_step = tool != "understand_user_request" and (
            not has_execution_steps or tool not in READ_ONLY_TOOLS
        )
        coverage = result.get("coverage") if isinstance(result.get("coverage"), Mapping) else {}
        if coverage:
            coverage_row = {"step_id": sid, "tool": tool, **dict(coverage)}
            coverage_checks.append(coverage_row)
            coverage_reason_codes = {
                str(item.get("reason_code") or "")
                for item in (result.get("unmet_items") or [])
                if isinstance(item, Mapping)
            }
            source_coverage_already_explained = bool(coverage_reason_codes.intersection({
                "explicit_source_missing",
                "explicit_source_ambiguous",
                "source_index_out_of_range",
                "source_binding_missing",
                "source_binding_ambiguous",
                "incomplete_source_coverage",
                "source_discovery_truncated",
            }))
            if not bool(coverage.get("coverage_complete", True)) and not source_coverage_already_explained:
                incomplete.append({
                    "id": f"{sid}_coverage",
                    "goal": f"Consume every source requested by {goal}",
                    "status": STEP_FAILED,
                    "reason_code": "incomplete_source_coverage",
                    "reason": "The operation did not consume every selected source.",
                    "outputs": files,
                    "expected_outputs": expected_outputs,
                    "next_action": "Process the unconsumed sources and rerun the completion audit.",
                    "affects_completion": True,
                })

        outcome = {
            "id": sid,
            "goal": goal,
            "tool": tool,
            "status": status,
            "message": message,
            "outputs": files,
            "expected_outputs": expected_outputs,
        }
        step_outcomes.append(outcome)

        explicit_completed = result.get("completed_items") or []
        if explicit_completed:
            for item_index, item in enumerate(explicit_completed, 1):
                if isinstance(item, Mapping):
                    completed.append(
                        _normal_item(
                            item,
                            fallback_id=f"{sid}_completed_{item_index}",
                            fallback_goal=goal,
                            fallback_status=STEP_COMPLETED,
                        )
                    )
            completed_units += int(result.get("completed_deliverable_count") or len(explicit_completed))
        elif status == STEP_COMPLETED and deliverable_step:
            units = int(result.get("completed_deliverable_count", 1) or 0)
            if units > 0:
                completed_units += units
                completed.append(
                    {
                        "id": sid,
                        "goal": goal,
                        "status": STEP_COMPLETED,
                        "message": message,
                        "outputs": files,
                        "completed_units": units,
                    }
                )

        explicit_unmet = result.get("unmet_items") or []
        for item_index, item in enumerate(explicit_unmet, 1):
            if isinstance(item, Mapping):
                incomplete.append(
                    _normal_item(
                        item,
                        fallback_id=f"{sid}_unmet_{item_index}",
                        fallback_goal=goal,
                        fallback_status=STEP_FAILED,
                    )
                )

        if status != STEP_COMPLETED and not explicit_unmet:
            incomplete.append(
                {
                    "id": sid,
                    "goal": goal,
                    "status": status,
                    "reason_code": str(result.get("reason_code") or ""),
                    "reason": str(result.get("reason") or result.get("error") or message),
                    "outputs": files,
                    "expected_outputs": expected_outputs,
                    "next_action": str(result.get("next_action") or ""),
                    "affects_completion": True,
                }
            )

    for item_index, item in enumerate(plan.get("unfulfilled_requirements") or [], 1):
        if not isinstance(item, Mapping):
            continue
        incomplete.append(
            _normal_item(
                item,
                fallback_id=f"unfulfilled_{item_index}",
                fallback_goal="Unfulfilled requested operation",
                fallback_status=STEP_UNSUPPORTED,
            )
        )

    # Calculations alone do not satisfy requested saved-result answers.
    for requirement in plan.get('requested_result_queries') or []:
        sid, operation = requirement['step_id'], requirement['operation']
        answer = next((row.get('result') or {} for row in result_rows
                       if str(row.get('step_id') or '') == sid), {})
        if not (answer.get('answer_operation') == operation and answer.get('answer_verified')
                and answer.get('files') and normalize_step_status(answer) == STEP_COMPLETED):
            if not any(item.get('id') == sid for item in incomplete):
                incomplete.append({'id': sid, 'goal': 'Deliver requested pathway query: ' + operation,
                    'status': STEP_FAILED, 'reason_code': 'requested_answer_missing',
                    'reason': 'The requested count or gene-pathway answer was not verified and exported.',
                    'outputs': [], 'expected_outputs': ['answer table and query audit'],
                    'next_action': 'Run query_pathway_results on the saved analysis outputs.',
                    'affects_completion': True})

    # Do not inflate the incomplete count when the same requested item was
    # surfaced both by a tool result and by the plan-level capability list.
    deduped_incomplete: List[Dict[str, Any]] = []
    seen = set()
    for item in incomplete:
        key = (item.get("id"), item.get("status"), item.get("reason"))
        if key in seen:
            continue
        seen.add(key)
        deduped_incomplete.append(item)
    incomplete = deduped_incomplete

    affecting = [item for item in incomplete if item.get("affects_completion", True)]
    statuses = {str(item.get("status") or "") for item in affecting}
    if STEP_CANCELLED in statuses:
        run_status = RUN_PARTIALLY_COMPLETED if completed_units else RUN_CANCELLED
    elif completed_units and affecting:
        run_status = RUN_PARTIALLY_COMPLETED
    elif completed_units:
        run_status = RUN_COMPLETED
    elif STEP_NEEDS_INPUT in statuses:
        run_status = RUN_NEEDS_INPUT
    elif STEP_FAILED in statuses:
        run_status = RUN_FAILED
    elif affecting:
        run_status = RUN_BLOCKED
    else:
        # A read-only inspection can itself be the requested deliverable.
        read_only_completed = any(item.get("status") == STEP_COMPLETED for item in step_outcomes)
        run_status = RUN_COMPLETED if read_only_completed else RUN_BLOCKED

    return {
        "status": run_status,
        "requested_item_count": completed_units + len(affecting),
        "completed_item_count": completed_units,
        "incomplete_item_count": len(affecting),
        "completed": completed,
        "incomplete": incomplete,
        "step_outcomes": step_outcomes,
        "coverage_checks": coverage_checks,
        "warning_count": len(run_warnings),
        "warnings": run_warnings,
    }


def format_completion_report(completion: Mapping[str, Any]) -> str:
    lines = [
        "Gene2DiseaseTools Agent Completion Report",
        "===========================================",
        "",
        f"Overall status: {completion.get('status', RUN_BLOCKED)}",
        f"Requested deliverables: {completion.get('requested_item_count', 0)}",
        f"Completed deliverables: {completion.get('completed_item_count', 0)}",
        f"Incomplete requested items: {completion.get('incomplete_item_count', 0)}",
        "",
        "Completed",
        "---------",
    ]
    completed = completion.get("completed") or []
    if not completed:
        lines.append("(none)")
    for item in completed:
        lines.append(f"- [{item.get('id', '')}] {item.get('goal', '')}")
        if item.get("message"):
            lines.append(f"  Result: {item.get('message')}")
        if item.get("outputs"):
            lines.append(f"  Outputs: {'; '.join(_string_list(item.get('outputs')))}")

    lines.extend(["", "Not completed", "-------------"])
    incomplete = [item for item in (completion.get("incomplete") or []) if item.get("affects_completion", True)]
    if not incomplete:
        lines.append("(none)")
    for item in incomplete:
        lines.append(f"- [{item.get('status', '')}] {item.get('goal', '')}")
        if item.get("reason"):
            lines.append(f"  Reason: {item.get('reason')}")
        if item.get("expected_outputs"):
            lines.append(f"  Missing outputs: {'; '.join(_string_list(item.get('expected_outputs')))}")
        if item.get("next_action"):
            lines.append(f"  To continue: {item.get('next_action')}")
    lines.extend(["", "Warnings", "--------"])
    warnings = completion.get("warnings") or []
    if not warnings:
        lines.append("(none)")
    for item in warnings:
        lines.append(f"- [{item.get('category', 'warning')}] {item.get('message', '')}")
        if item.get("next_action"):
            lines.append(f"  Next action: {item.get('next_action')}")
    return "\n".join(lines).rstrip() + "\n"


def write_completion_reports(completion: Mapping[str, Any], output_dir: Any) -> List[str]:
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    json_path = out / "completion_report.json"
    txt_path = out / "completion_report.txt"
    csv_path = out / "completion_report.csv"

    json_path.write_text(json.dumps(completion, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    txt_path.write_text(format_completion_report(completion), encoding="utf-8")
    with csv_path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["category", "id", "goal", "status", "reason", "outputs", "expected_outputs", "next_action"],
        )
        writer.writeheader()
        for category in ("completed", "incomplete", "warnings"):
            for item in completion.get(category) or []:
                writer.writerow(
                    {
                        "category": category,
                        "id": item.get("id", ""),
                        "goal": item.get("goal") or item.get("resource", ""),
                        "status": item.get("status", ""),
                        "reason": item.get("reason") or item.get("message", ""),
                        "outputs": "; ".join(_string_list(item.get("outputs"))),
                        "expected_outputs": "; ".join(_string_list(item.get("expected_outputs"))),
                        "next_action": item.get("next_action", ""),
                    }
                )
    return [str(json_path), str(txt_path), str(csv_path)]
