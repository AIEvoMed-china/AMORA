"""Executable analysis specifications derived from questions and solver traces.

The requirement parser describes *what* a user asks for.  This module adds the
scientific execution fields that must be fixed before a numerical result can be
called reproducible. It is deliberately collection-agnostic: the same checks
apply to ordinary user datasets and never inspect an answer key.
"""

from __future__ import annotations

import re
from typing import Any, Dict, Iterable, Mapping, Optional

from .resource_versioning import (
    build_resource_version_audits,
    parse_resource_requirements,
    resource_usages_from_execution_contract,
    resource_version_warning_text,
    resource_version_warnings,
)


SPEC_SUFFICIENT = "sufficient"
SPEC_INCOMPLETE = "incomplete"
SPEC_AMBIGUOUS = "ambiguous"
SPEC_CONTRADICTORY = "contradictory"

APPROVED_PARAMETER_SOURCES = frozenset({
    "explicit_user",
    "data_schema",
    "input_data",
    "mathematical_definition",
    "domain_standard",
    "not_requested",
})
INFERRED_PARAMETER_SOURCES = frozenset({
    "inferred_default",
    "inferred_from_data",
})


def _parameter_assumption(name: str, descriptor: Mapping[str, Any]) -> str:
    declared = str(descriptor.get("assumption") or descriptor.get("reason") or "").strip()
    if declared:
        return declared
    value = descriptor.get("value")
    source = str(descriptor.get("source") or "").strip()
    basis = "the available input data" if source == "inferred_from_data" else "a general analysis default"
    return f"Parameter '{name}' was inferred as {value!r} from {basis} because it was not explicit in the request."


def _dedupe(values: Iterable[Any]) -> list[str]:
    output: list[str] = []
    seen: set[str] = set()
    for value in values:
        text = str(value or "").strip()
        key = text.casefold()
        if text and key not in seen:
            output.append(text)
            seen.add(key)
    return output


def _number(pattern: str, text: str) -> Optional[float]:
    match = re.search(pattern, text, flags=re.IGNORECASE)
    if not match:
        return None
    try:
        return float(match.group(1))
    except (TypeError, ValueError):
        return None


def _thresholds(question: str) -> Dict[str, Dict[str, Any]]:
    fields: Dict[str, Dict[str, Any]] = {}
    padj = _number(
        r"(?:padj|adjusted\s+p[-\s]?value|fdr)(?:\s+correction\s+threshold\s+of)?\s*(?:<=|<|=)?\s*([0-9.eE+-]+)",
        question,
    )
    raw_p = _number(r"(?<!adjusted\s)(?<!adj\.\s)\bp(?:-?value)?\s*(?:<=|<|=)\s*([0-9.eE+-]+)", question)
    lfc = _number(
        r"(?:absolute\s+|abs\s*)?(?:log2?\s*(?:fold\s*change|fc)|lfc)\s*(?:\|\s*)?(?:>=|>)\s*([0-9.eE+-]+)",
        question,
    )
    if lfc is None:
        lfc = _number(r"logfold\s+cutoff[^0-9]{0,30}>\s*([0-9.eE+-]+)", question)
    base_mean = _number(r"base\s*mean\s*(?:>=|>)\s*([0-9.eE+-]+)", question)
    if padj is not None:
        fields["adjusted_pvalue"] = {"value": padj, "source": "explicit_user"}
    if raw_p is not None and padj is None:
        fields["raw_pvalue"] = {"value": raw_p, "source": "explicit_user"}
    if lfc is not None:
        fields["absolute_log2_fold_change"] = {"value": lfc, "source": "explicit_user"}
    if base_mean is not None:
        fields["base_mean"] = {"value": base_mean, "source": "explicit_user"}
    return fields


def _operation(question: str, execution: Mapping[str, Any]) -> str:
    lower = question.casefold()
    declared = str(execution.get("operation") or "")
    if declared in {
        "overrepresentation_analysis",
        "pathway_membership_overlap",
        "differential_expression",
        "statistical_test",
    }:
        return declared
    if "enrich" in lower or "gene ontology" in lower or "go process" in lower:
        return "overrepresentation_analysis"
    if "deseq" in lower or "differential expression" in lower or execution.get("design"):
        return "differential_expression"
    if "t-test" in lower or "t test" in lower or "welch" in lower:
        return "statistical_test"
    if "percentage" in lower or "percent" in lower:
        return "percentage"
    return str(execution.get("operation") or "deterministic_table_analysis")


def _explicit_percentage_denominator(question: str) -> str:
    """Return the population explicitly introduced by 'percentage of ... in X'."""

    if re.search(
        r"percent(?:age)?\s+of\s+(?:the\s+)?total\s+variance.{0,120}?(?:first\s+principal\s+component|pc1)",
        question,
        flags=re.IGNORECASE | re.DOTALL,
    ) or re.search(
        r"(?:first\s+principal\s+component|pc1).{0,120}?percent(?:age)?\s+of\s+(?:the\s+)?total\s+variance",
        question,
        flags=re.IGNORECASE | re.DOTALL,
    ):
        return "total variance across all principal components"

    match = re.search(
        r"percent(?:age)?\s+of\s+(?:the\s+)?genes.{0,180}?\bin\s+([^,?.]+?)\s+are\s+also\b",
        question,
        flags=re.IGNORECASE | re.DOTALL,
    )
    if match:
        return str(match.group(1)).strip()
    general = re.search(
        r"percent(?:age)?\s+of\s+(?:the\s+)?(.{1,120}?)\s+(?:show|are|have|exhibit|remain)\b",
        question,
        flags=re.IGNORECASE | re.DOTALL,
    )
    if not general:
        return ""
    population = str(general.group(1)).strip(" ,")
    # Bare "genes that ..." does not identify whether the universe is all
    # assayed, expressed, mapped, or significant genes.
    if population.casefold() in {"gene", "genes", "all genes"} or population.casefold().endswith("genes that"):
        return ""
    return population


def build_analysis_spec(
    question: str,
    *,
    execution_contract: Optional[Mapping[str, Any]] = None,
    audit: Optional[Mapping[str, Any]] = None,
) -> Dict[str, Any]:
    """Build a JSON-safe scientific contract and classify information quality."""

    execution = dict(execution_contract or {})
    model_execution = dict(execution.get("upstream_differential_expression") or execution)
    trace = dict(audit or {})
    lower = str(question or "").casefold()
    fields: Dict[str, Dict[str, Any]] = _thresholds(question)
    missing = list(trace.get("missing_information") or [])
    ambiguities = list(trace.get("ambiguities") or [])
    contradictions = list(trace.get("contradictions") or [])
    assumptions = list(trace.get("assumptions") or [])

    parameters = execution.get("parameters") or {}
    if execution.get("strict_parameter_provenance"):
        if not isinstance(parameters, Mapping) or not parameters:
            missing.append("The analysis does not provide a parameter provenance manifest.")
        else:
            for name, descriptor in parameters.items():
                if not isinstance(descriptor, Mapping):
                    missing.append(f"Parameter '{name}' has no structured value/source record.")
                    continue
                source = str(descriptor.get("source") or "").strip()
                if source in INFERRED_PARAMETER_SOURCES:
                    assumptions.append(_parameter_assumption(str(name), descriptor))
                elif source not in APPROVED_PARAMETER_SOURCES:
                    missing.append(
                        f"Parameter '{name}' has an unapproved or missing source: {source or 'unspecified'}."
                    )
                fields[str(name)] = {
                    "value": descriptor.get("value"),
                    "source": source or "unspecified",
                }

    if model_execution.get("design"):
        design_source = str(model_execution.get("design_source") or "unresolved")
        fields["model_design"] = {"value": model_execution["design"], "source": design_source}
        if design_source in INFERRED_PARAMETER_SOURCES:
            assumptions.append(_parameter_assumption(
                "model_design",
                {"value": model_execution["design"], "source": design_source},
            ))
        elif design_source not in APPROVED_PARAMETER_SOURCES:
            missing.append("The model design is not traceable to the request, input schema, or a declared standard.")
        design_terms = [term.strip().casefold() for term in str(model_execution["design"]).lstrip("~").split("+")]
        unmentioned = []
        for term in design_terms:
            if not term or term in lower:
                continue
            if term == "condition" and any(token in lower for token in (" compared to ", " comparing ", " vs ", " versus ")):
                continue
            unmentioned.append(term)
        if unmentioned and len(design_terms) > 1:
            missing.append("Model covariates are not fully specified in the question: " + ", ".join(unmentioned))

    contrasts = model_execution.get("contrasts") or {}
    if contrasts:
        contrast_source = str(model_execution.get("contrast_source") or "unresolved")
        fields["contrasts"] = {
            "value": contrasts,
            "source": contrast_source,
        }
        if contrast_source in INFERRED_PARAMETER_SOURCES:
            assumptions.append(_parameter_assumption(
                "contrasts",
                {"value": contrasts, "source": contrast_source},
            ))
        elif contrast_source not in APPROVED_PARAMETER_SOURCES:
            missing.append("The model contrast is not traceable to the request or input schema.")

    excluded = list(model_execution.get("excluded_samples") or [])
    if excluded:
        exclusion_source = str(model_execution.get("exclusion_source") or "unresolved")
        fields["excluded_samples"] = {
            "value": excluded,
            "source": exclusion_source,
        }
        if exclusion_source in INFERRED_PARAMETER_SOURCES:
            assumptions.append(_parameter_assumption(
                "excluded_samples",
                {"value": excluded, "source": exclusion_source},
            ))
        elif exclusion_source not in APPROVED_PARAMETER_SOURCES:
            missing.append("The sample-exclusion rule has no approved parameter source.")
        if not all(str(sample).casefold() in lower for sample in excluded):
            missing.append("Sample exclusions used by the analysis are not specified in the question.")

    prefilter = model_execution.get("prefilter")
    if prefilter:
        prefilter_source = str(model_execution.get("prefilter_source") or "unresolved")
        fields["prefilter"] = {
            "value": prefilter,
            "source": prefilter_source,
        }
        if prefilter_source in INFERRED_PARAMETER_SOURCES:
            assumptions.append(_parameter_assumption(
                "prefilter",
                {"value": prefilter, "source": prefilter_source},
            ))
        elif prefilter_source not in APPROVED_PARAMETER_SOURCES:
            missing.append("The prefilter has no approved parameter source.")
        if not any(token in lower for token in ("prefilter", "at least one count", "low-expression", "low expression")):
            missing.append("The low-expression prefilter used by the analysis is not specified in the question.")

    shrink_requested = "shrink" in lower or "shrunken" in lower or "apeglm" in lower
    requested_shrink = "apeglm" if "apeglm" in lower else ("unspecified" if shrink_requested else "none")
    executed_shrink = str(model_execution.get("shrinkage_method") or "none")
    if shrink_requested:
        fields["requested_shrinkage"] = {"value": requested_shrink, "source": "explicit_user"}
    if executed_shrink != "none":
        fields["executed_shrinkage"] = {"value": executed_shrink, "source": "execution_trace"}

    capabilities = dict(execution.get("engine_capabilities") or {})
    if model_execution is not execution and model_execution.get("engine_capabilities"):
        capabilities["upstream_differential_expression"] = dict(model_execution["engine_capabilities"])
    execution_mismatches = list(trace.get("execution_mismatches") or [])
    audit_language = "zh" if re.search(r"[\u3400-\u9fff]", str(question or "")) else "en"
    resource_version_audits = build_resource_version_audits(
        parse_resource_requirements(question),
        resource_usages_from_execution_contract(execution),
        language=audit_language,
    )
    resource_warnings = resource_version_warnings(
        resource_version_audits,
        language=audit_language,
    )
    # Version fallback is non-blocking by default. Only explicitly strict
    # wording (for example "no fallback") becomes an execution mismatch.
    for resource_audit in resource_version_audits:
        if resource_audit.get("status") != "matched" and resource_audit.get("strict"):
            execution_mismatches.append(resource_version_warning_text(resource_audit))
    if requested_shrink == "apeglm" and executed_shrink != "apeglm":
        execution_mismatches.append(
            f"The question requests apeglm shrinkage, but the active Python backend executed {executed_shrink or 'no shrinkage'}."
        )
    if shrink_requested and str(trace.get("result_lfc_source") or "shrunk") != "shrunk":
        contradictions.append("The question requests LFC shrinkage, but the reported value was taken from a pre-shrink result.")

    if "percentage" in lower or "percent" in lower:
        denominator = str(
            trace.get("percentage_denominator")
            or execution.get("percentage_denominator")
            or ""
        )
        source = "execution_trace"
        explicit_denominator = _explicit_percentage_denominator(question)
        if explicit_denominator:
            denominator = explicit_denominator
            source = "explicit_user"
        if denominator:
            fields["percentage_denominator"] = {"value": denominator, "source": source}
        elif not any("denominator" in str(item).casefold() for item in ambiguities):
            ambiguities.append("The requested percentage does not define its denominator population.")

    operation = _operation(question, execution)
    if operation == "overrepresentation_analysis":
        background_explicit = any(token in lower for token in ("background", "universe", "all tested genes"))
        if execution.get("background"):
            background_source = "explicit_user" if background_explicit else "inferred_from_data"
            fields["enrichment_background"] = {
                "value": execution["background"],
                "source": background_source,
            }
            if not background_explicit:
                assumptions.append(
                    "The enrichment background was inferred from the mapped/tested genes available in the input data."
                )
        if not background_explicit:
            if not execution.get("background"):
                missing.append("The enrichment background/universe is not specified in the question.")
        if "most enriched" in lower and not any(token in lower for token in ("lowest adjusted", "smallest adjusted", "fold enrichment")):
            ambiguities.append("'Most enriched' does not define the ranking metric or tie-break rule.")

    missing = _dedupe(missing)
    ambiguities = _dedupe(ambiguities)
    contradictions = _dedupe(contradictions)
    assumptions = _dedupe(assumptions)
    execution_mismatches = _dedupe(execution_mismatches)
    if contradictions:
        status = SPEC_CONTRADICTORY
    elif ambiguities:
        status = SPEC_AMBIGUOUS
    elif missing or assumptions:
        status = SPEC_INCOMPLETE
    else:
        status = SPEC_SUFFICIENT

    return {
        "schema_version": "1.2",
        "mode": "scientific_question",
        "operation": operation,
        "spec_status": status,
        "fields": fields,
        "missing_information": missing,
        "ambiguities": ambiguities,
        "contradictions": contradictions,
        "assumptions": assumptions,
        "execution_mismatches": execution_mismatches,
        "resource_version_audits": resource_version_audits,
        "resource_version_warnings": resource_warnings,
        "engine_capabilities": capabilities,
    }
