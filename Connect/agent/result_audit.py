"""Truthful result-state governance for deterministic task solvers."""

from __future__ import annotations

from typing import Any, Dict, Mapping

from .analysis_spec import (
    SPEC_AMBIGUOUS,
    SPEC_CONTRADICTORY,
    SPEC_INCOMPLETE,
    build_analysis_spec,
)


ANSWERED = "answered"
ANSWERED_WITH_ASSUMPTIONS = "answered_with_assumptions"
NEEDS_CLARIFICATION = "needs_clarification"
NO_SIGNIFICANT_RESULT = "no_significant_result"


def finalize_solver_result(question: str, result: Mapping[str, Any]) -> Dict[str, Any]:
    """Attach a manifest while distinguishing recorded inference from conflicts."""

    output = dict(result)
    details = dict(output.get("details") or {})
    audit = dict(details.pop("_audit", {}) or {})
    execution_contract = dict(details.get("analysis_contract") or audit.get("analysis_contract") or {})
    spec = build_analysis_spec(question, execution_contract=execution_contract, audit=audit)
    output["details"] = details
    output["analysis_spec"] = spec

    original_status = str(output.get("status") or "")
    execution_status = "success" if original_status in {
        ANSWERED, ANSWERED_WITH_ASSUMPTIONS, NO_SIGNIFICANT_RESULT,
    } else original_status
    verification = "unverified"
    governed_status = original_status

    has_unresolved_choice = bool(
        spec["spec_status"] in {SPEC_CONTRADICTORY, SPEC_AMBIGUOUS, SPEC_INCOMPLETE}
        or spec["execution_mismatches"]
        or spec["assumptions"]
    )
    has_hard_conflict = bool(
        spec["spec_status"] == SPEC_CONTRADICTORY
        or spec["execution_mismatches"]
        or any(
            "unapproved or missing source" in str(item).casefold()
            for item in spec["missing_information"]
        )
    )
    if original_status == NO_SIGNIFICANT_RESULT:
        if has_hard_conflict:
            governed_status = NEEDS_CLARIFICATION
            verification = "conflicts_with_question"
        elif has_unresolved_choice:
            governed_status = NO_SIGNIFICANT_RESULT
            verification = "no_significant_result_with_assumptions"
        else:
            verification = "verified_no_significant_result"
    elif original_status in {ANSWERED, ANSWERED_WITH_ASSUMPTIONS}:
        if has_hard_conflict:
            governed_status = NEEDS_CLARIFICATION
            if spec["spec_status"] == SPEC_CONTRADICTORY:
                verification = "conflicts_with_question"
            else:
                verification = "requested_method_not_executed"
            if output.get("answer") not in (None, ""):
                output["candidate_answer"] = str(output.get("answer"))
                output["answer"] = ""
        elif has_unresolved_choice:
            governed_status = ANSWERED_WITH_ASSUMPTIONS
            verification = "inferred_with_recorded_assumptions"
        else:
            governed_status = ANSWERED
            verification = "internally_verified"

    limitations = list(output.get("limitations") or [])
    limitations.extend(spec["missing_information"])
    limitations.extend(spec["ambiguities"])
    limitations.extend(spec["contradictions"])
    limitations.extend(spec["execution_mismatches"])
    limitations.extend(spec.get("resource_version_warnings") or [])
    output["limitations"] = list(dict.fromkeys(str(item) for item in limitations if str(item).strip()))
    output["status"] = governed_status
    output["spec_status"] = spec["spec_status"]
    output["execution_status"] = execution_status
    output["verification_status"] = verification
    output["audit_manifest"] = {
        "schema_version": "1.2",
        "method": output.get("method", ""),
        "files_used": list(output.get("files_used") or []),
        "analysis_contract": execution_contract,
        "assumptions": list(dict.fromkeys([
            *spec["assumptions"],
            *([] if has_hard_conflict else spec["missing_information"]),
            *([] if has_hard_conflict else spec["ambiguities"]),
        ])),
        "warnings": list(dict.fromkeys([
            *(str(item) for item in (audit.get("warnings") or []) if str(item).strip()),
            *(str(item) for item in (spec.get("resource_version_warnings") or []) if str(item).strip()),
        ])),
        "resource_version_audits": list(spec.get("resource_version_audits") or []),
        "candidate_answer_present": bool(output.get("candidate_answer")),
    }
    return output
