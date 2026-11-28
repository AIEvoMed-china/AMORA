"""Validated bridge from model-understood plot intent to executable Agent plans.

The language model chooses the semantic chart type.  This module keeps that
choice inside the application's supported plot vocabulary, adds lightweight
input profiles to the model context, and compiles direct plotting requests into
deterministic ``generate_visualization_plot`` steps.
"""

from __future__ import annotations

import csv
import os
import re
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence


SUPPORTED_PLOT_TYPES = (
    "volcano",
    "heatmap",
    "sex_grouped_expression_heatmap",
    "multi_dataset_sex_annotated_expression_heatmap",
    "pca",
    "omics_correlation",
    "multiomics_evidence_heatmap",
    "multiomics_priority_plot",
    "pathway_evidence_heatmap",
    "pathway_priority_plot",
    "pathway_omics_correlation",
    "multi_dataset_clustered_bubble_matrix",
    "gene_clustered_bubble_matrix",
    "pathway_clustered_bubble_matrix",
    "venn",
    "upset",
    "bubble",
    "ridge",
    "pvalue_ridge",
    "network",
    "functional_evidence_network",
    "four_method_hub_network",
    "gene_pathway_interaction_network",
    "functional_gene_network",
    "pathway",
    "up_down_pathway",
    "chord_diagram",
    "network_pathway",
    "box",
    "violin",
    "chord_chart",
    "pie",
    "line",
    "bar",
    "feature_signal_burden",
    "pathway_overlap_upset",
    "pathway_omics_enrichment_matrix",
    "group_state_comparison",
    "group_effect_correlation",
    "top_group_divergent_features",
    "group_response_composition",
    "pathway_significance_map",
    "cross_omics_evidence_flow",
    "pathway_similarity_network",
    "leading_edge_group_heatmap",
    "cross_layer_nes_profiles",
    "multiomics_pathway_state_marker_matrix",
    "multiomics_state_trajectory",
    "protein_acetylation_logfc_scatter_male",
    "protein_acetylation_logfc_scatter_female",
    "protein_acetylation_logfc_scatter_sex_panels",
    "sirt3_sirt4_timecourse_with_significance",
    "nad_nadh_ratio_timecourse",
    "common_direction_metabolome_transcriptome_scatter",
    "common_direction_proteome_acetylome_scatter",
    "common_direction_pathway_scatter",
    "ptmsea_enrichment_bubble_matrix",
    "multi_tissue_differential_gene_upset",
    "assay_tissue_differential_analyte_matrix",
)


SUPPORTED_ANALYSIS_TOOLS = (
    "query_result_table",
    "auto_analyze_dataset",
    "run_pvalue_analysis",
    "run_gene_os_survival",
    "run_gene_cox_analysis",
    "run_joint_pca_analysis",
    "run_robust_rank_aggregation",
    "combine_differential_pvalues",
    "meta_analyze_differential_results",
    "run_rna_protein_spearman",
    "integrate_multiomics_results",
    "run_pathway_enrichment",
    "run_pathway_crosstalk",
    "run_metabolite_msea",
    "query_reactome",
    "query_gene_list",
    "search_single_gene",
)


_MODEL_PLAN_ALLOWED_TOOLS = frozenset({
    "understand_user_request",
    "read_text_file",
    "read_text_files",
    "inspect_task_bundle",
    "inspect_task_collection",
    "assess_task_feasibility",
    "inspect_table_columns",
    "solve_task_collection",
    "inspect_answer_keys_for_solved_tasks",
    "generate_visualization_plot",
    "compose_figure_panels",
    "create_custom_plot_template",
    *SUPPORTED_ANALYSIS_TOOLS,
})


_PLOT_TYPE_ALIASES = {
    "volcano_plot": "volcano",
    "expression_heatmap": "heatmap",
    "pca_plot": "pca",
    "upset_plot": "upset",
    "upset_diagram": "upset",
    "venn_plot": "venn",
    "venn_diagram": "venn",
    "bubble_plot": "bubble",
    "ridge_plot": "ridge",
    "network_chart": "network",
    "box_plot": "box",
    "violin_plot": "violin",
    "pie_chart": "pie",
    "line_chart": "line",
    "bar_chart": "bar",
    "kegg_gene_pathway_interaction_network": "gene_pathway_interaction_network",
    "shared_pathway_gene_network": "gene_pathway_interaction_network",
    "evidence_network": "functional_evidence_network",
    "genemania_network": "functional_evidence_network",
    "functional_relation_network": "functional_evidence_network",
    "functional_network": "functional_gene_network",
    "hub_network": "functional_gene_network",
    "gene_function_network": "functional_gene_network",
    "multiomics_heatmap": "multiomics_evidence_heatmap",
    "omics_evidence_heatmap": "multiomics_evidence_heatmap",
    "candidate_priority_plot": "multiomics_priority_plot",
    "multiomics_candidate_plot": "multiomics_priority_plot",
    "multiomics_pathway_evidence_heatmap": "pathway_evidence_heatmap",
    "multiomics_pathway_priority_plot": "pathway_priority_plot",
    "pathway_correlation_plot": "pathway_omics_correlation",
    "multiomics_pathway_correlation": "pathway_omics_correlation",
}


_COLUMN_REQUIREMENTS = {
    "volcano": (
        {"gene", "gene_name", "symbol", "feature", "feature_id"},
        {"log2fc", "log2_fc", "effect", "estimate", "fold_change"},
        {"padj", "fdr", "pvalue", "p_value", "pval"},
    ),
    "gene_pathway_interaction_network": (
        {"gene", "gene_name", "symbol", "source"},
        {"pathway", "pathway_name", "term", "target"},
    ),
    "bubble": (
        {"term", "pathway", "pathway_name"},
        {"nes", "enrichment_score", "score"},
        {"fdr", "padj", "pvalue", "p_value", "pval"},
    ),
    "network": (
        {"gene", "gene_name", "source"},
        {"disease", "disease_name", "target"},
        {"score", "association_score", "weight"},
    ),
}


def _column_compatibility(
    plot_type: str,
    input_files: Iterable[str],
    arguments: Mapping[str, Any],
) -> Dict[str, Any]:
    """Check decisive table signatures without guessing unprofiled formats."""

    requirements = _COLUMN_REQUIREMENTS.get(plot_type)
    matrix_plot = plot_type in {"heatmap", "pca", "box", "violin"}
    if not requirements and not matrix_plot:
        return {"status": "not_required"}
    source_paths = list(input_files or [])
    if len(source_paths) != 1 or not os.path.isfile(source_paths[0]):
        return {"status": "not_checked", "reason": "no_unique_local_primary_table"}
    profile = build_plot_intent_context(source_paths)["source_profiles"][0]
    columns = {
        str(column).strip().casefold().replace("-", "_").replace(" ", "_")
        for column in (profile.get("all_column_names") or profile.get("columns") or [])
    }
    if not columns:
        return {"status": "not_checked", "reason": "columns_unavailable"}

    if matrix_plot:
        numeric_columns = profile.get("numeric_columns") or []
        if len(columns) < 3 or len(numeric_columns) < 2:
            return {
                "status": "incompatible",
                "columns": sorted(columns),
                "numeric_columns": list(numeric_columns),
                "reason": "expression_matrix_needs_at_least_two_numeric_sample_columns",
            }
        return {
            "status": "compatible",
            "columns": sorted(columns),
            "numeric_columns": list(numeric_columns),
        }

    explicit_columns = {
        str(arguments.get(key) or "").strip().casefold().replace("-", "_").replace(" ", "_")
        for key in (
            "gene_col", "feature_col", "effect_col", "significance_col", "pvalue_col",
            "pathway_col", "term_col", "source_col", "target_col", "score_col", "weight_col",
        )
        if arguments.get(key)
    }
    available = columns | explicit_columns
    missing_groups = [sorted(group) for group in requirements if not (group & available)]
    if missing_groups:
        return {
            "status": "incompatible",
            "columns": sorted(columns),
            "missing_column_alias_groups": missing_groups,
        }
    return {"status": "compatible", "columns": sorted(columns)}


def canonicalize_plot_type(value: Any) -> Optional[str]:
    """Return the canonical supported plot type or ``None``."""

    normalized = str(value or "").strip().casefold().replace("-", "_").replace(" ", "_")
    normalized = _PLOT_TYPE_ALIASES.get(normalized, normalized)
    return normalized if normalized in SUPPORTED_PLOT_TYPES else None


def _as_bool(value: Any, default: bool = False) -> bool:
    if isinstance(value, bool):
        return value
    if value is None:
        return default
    return str(value).strip().casefold() in {"1", "true", "yes", "y", "是", "需要"}


def _as_confidence(value: Any, default: float = 0.0) -> float:
    try:
        number = float(value)
    except (TypeError, ValueError):
        number = default
    return max(0.0, min(1.0, number))


def _visualization_cue_present(text: str) -> bool:
    lowered = str(text or "").casefold()
    return any(token in lowered for token in (
        "图", "绘制", "画", "可视化", "展示", "plot", "chart", "diagram",
        "heatmap", "pca", "upset", "venn", "network", "volcano",
    ))


def _model_plot_steps(plan: Mapping[str, Any]) -> List[Dict[str, Any]]:
    return [
        step for step in (plan.get("steps") or [])
        if isinstance(step, dict) and step.get("tool") == "generate_visualization_plot"
    ]


def _normalize_evidence(value: Any) -> List[str]:
    if isinstance(value, str):
        return [value.strip()] if value.strip() else []
    if isinstance(value, Sequence) and not isinstance(value, (bytes, bytearray)):
        return [str(item).strip() for item in value if str(item).strip()][:12]
    return []


def _deferred_intent_warning(kind: str, decision: Mapping[str, Any]) -> Dict[str, Any]:
    """Keep provisional choices visible in the final report, without a prompt."""
    selection = str(decision.get("plot_type") or decision.get("primary_tool") or "")
    details = _normalize_evidence(decision.get("ambiguities"))
    question = str(decision.get("clarification_question") or "").strip()
    detail_text = "; ".join(details + ([question] if question else []))
    message = (
        f"模型计划中的 {selection or kind} 未通过校验，已保留其余可执行步骤。"
        if decision.get("status") == "rejected" else
        f"已选择可用的 {selection or kind} 方案；模型提出的待确认事项已随结果记录。"
    )
    return {
        "id": f"deferred_{kind}_clarification",
        "category": "planning_assumption",
        "status": "warning",
        "reason_code": decision.get("reason") or "model_reported_ambiguity",
        "selection": selection,
        "confidence": decision.get("confidence"),
        "candidates": list(decision.get("candidates") or []),
        "ambiguities": details,
        "clarification_question": question,
        "message": (
            message
            + (f" 待确认事项：{detail_text}" if detail_text else "")
        ),
        "affects_completion": False,
    }


def _attach_deferred_warning(plan: Dict[str, Any], kind: str, decision: Mapping[str, Any]) -> None:
    existing = plan.get("warnings") or []
    warnings = [existing] if isinstance(existing, (str, Mapping)) else list(existing)
    warning = _deferred_intent_warning(kind, decision)
    if warning not in warnings:
        warnings.append(warning)
    plan["warnings"] = warnings
    plan["clarification_policy"] = "continue_and_report"


def preserve_executable_intent_steps(plan: Mapping[str, Any], decision: Mapping[str, Any], kind: str) -> Dict[str, Any]:
    """Retain valid independent work when one intent cannot be compiled."""
    prepared = dict(plan)
    steps = []
    unmet = list(plan.get("unfulfilled_requirements") or [])
    for index, original in enumerate(plan.get("steps") or [], 1):
        if not isinstance(original, Mapping):
            continue
        tool = str(original.get("tool") or "")
        args = original.get("args") or {}
        valid = tool in _MODEL_PLAN_ALLOWED_TOOLS and isinstance(args, Mapping)
        if tool == "generate_visualization_plot" and valid:
            valid = canonicalize_plot_type(args.get("plot_type")) is not None
        if valid:
            step = dict(original)
            step.setdefault("id", f"step_{index}")
            step["args"] = dict(args)
            if tool == "generate_visualization_plot":
                step["args"]["plot_type"] = canonicalize_plot_type(args.get("plot_type"))
            steps.append(step)
        else:
            unmet.append({
                "id": str(original.get("id") or f"step_{index}"),
                "goal": original.get("goal") or tool,
                "status": "unsupported", "reason": "Unsupported tool, plot type, or invalid arguments.",
                "affects_completion": True,
            })
    prepared["steps"] = steps
    prepared["partial_execution_policy"] = "best_effort"
    prepared["unfulfilled_requirements"] = unmet
    prepared[f"{kind}_intent_validation"] = dict(decision)
    _attach_deferred_warning(prepared, kind, decision)
    return prepared


def validate_model_visualization_intent(
    plan: Mapping[str, Any],
    user_request: str,
    *,
    input_files: Optional[Iterable[str]] = None,
    minimum_confidence: float = 0.80,
    defer_clarification: bool = True,
) -> Dict[str, Any]:
    """Validate and compile an LLM plot classification.

    The result contains ``status`` and, for accepted decisions, ``plan``.  It
    never derives a semantic plot type from keywords.  Backward compatibility
    is limited to accepting an already model-generated, valid plotting step.
    """

    if not isinstance(plan, Mapping):
        return {"status": "ignored", "reason": "model_plan_is_not_an_object"}

    plot_steps = _model_plot_steps(plan)
    raw_intent = plan.get("visualization_intent")
    inferred_from_step = False
    if not isinstance(raw_intent, Mapping):
        if not plot_steps or not _visualization_cue_present(user_request):
            return {"status": "ignored", "reason": "no_model_visualization_intent"}
        first_args = plot_steps[0].get("args") or {}
        raw_intent = {
            "requested": True,
            "selected_plot_type": first_args.get("plot_type"),
            "confidence": minimum_confidence,
            "evidence": ["model_generated_a_supported_plot_step"],
            "requires_analysis_first": any(
                isinstance(step, Mapping)
                and step.get("tool") not in {"understand_user_request", "generate_visualization_plot"}
                for step in (plan.get("steps") or [])
            ),
            "arguments": first_args,
        }
        inferred_from_step = True

    requested = _as_bool(raw_intent.get("requested"), default=True)
    if not requested:
        return {"status": "ignored", "reason": "model_classified_non_visualization"}

    selected = canonicalize_plot_type(
        raw_intent.get("selected_plot_type") or raw_intent.get("plot_type")
    )
    if not selected:
        return {
            "status": "rejected",
            "reason": "unsupported_or_missing_plot_type",
            "model_plot_type": raw_intent.get("selected_plot_type") or raw_intent.get("plot_type"),
        }

    confidence = _as_confidence(
        raw_intent.get("confidence"),
        default=minimum_confidence if inferred_from_step else 0.0,
    )
    ambiguities = _normalize_evidence(raw_intent.get("ambiguities"))
    needs_clarification = _as_bool(raw_intent.get("needs_clarification"))
    candidates = []
    for item in (raw_intent.get("candidates") or []):
        if not isinstance(item, Mapping):
            continue
        candidate_type = canonicalize_plot_type(
            item.get("plot_type") or item.get("selected_plot_type")
        )
        if not candidate_type:
            continue
        candidates.append({
            "plot_type": candidate_type,
            "confidence": _as_confidence(item.get("confidence")),
        })
    candidates.sort(key=lambda item: item["confidence"], reverse=True)
    close_candidates = (
        len(candidates) >= 2
        and candidates[0]["plot_type"] != candidates[1]["plot_type"]
        and candidates[0]["confidence"] - candidates[1]["confidence"] < 0.12
    )
    deferred = None
    if confidence < minimum_confidence or needs_clarification or close_candidates:
        deferred = {
            "status": "needs_clarification",
            "reason": (
                "low_confidence" if confidence < minimum_confidence
                else "top_plot_candidates_too_close" if close_candidates
                else "model_reported_ambiguity"
            ),
            "plot_type": selected,
            "confidence": confidence,
            "ambiguities": ambiguities,
            "candidates": candidates[:5],
            "clarification_question": str(raw_intent.get("clarification_question") or "").strip(),
        }
        if not defer_clarification:
            return deferred

    if any(
        not isinstance(step, Mapping)
        or step.get("tool") not in _MODEL_PLAN_ALLOWED_TOOLS
        or not isinstance(step.get("args") or {}, Mapping)
        for step in (plan.get("steps") or [])
    ):
        return {"status": "rejected", "reason": "model_plan_contains_unsupported_tools_or_arguments", "plot_type": selected}

    normalized_plot_steps: List[Dict[str, Any]] = []
    for step in plot_steps:
        args = step.get("args") if isinstance(step.get("args"), Mapping) else {}
        canonical = canonicalize_plot_type(args.get("plot_type"))
        if not canonical:
            return {
                "status": "rejected",
                "reason": "model_plan_contains_unsupported_plot_type",
                "model_plot_type": args.get("plot_type"),
            }
        copied = dict(step)
        copied["args"] = dict(args)
        copied["args"]["plot_type"] = canonical
        normalized_plot_steps.append(copied)

    # Specific analysis steps and real dependencies are authoritative even if
    # the model omits its boolean. A generic placeholder alone may still be
    # replaced by a direct plot for an already plot-ready input.
    has_analysis_steps = any(
        step.get("tool") in set(SUPPORTED_ANALYSIS_TOOLS) - {"auto_analyze_dataset"}
        or (step.get("tool") == "auto_analyze_dataset" and normalized_plot_steps)
        for step in (plan.get("steps") or [])
    )
    requires_analysis = _as_bool(raw_intent.get("requires_analysis_first")) or has_analysis_steps
    preserve_chain = requires_analysis or len(normalized_plot_steps) > 1
    intent_args = raw_intent.get("arguments")
    intent_args = dict(intent_args) if isinstance(intent_args, Mapping) else {}
    intent_args.pop("plot_type", None)

    if preserve_chain:
        if not normalized_plot_steps or selected not in {
            step["args"]["plot_type"] for step in normalized_plot_steps
        }:
            return {
                "status": "rejected",
                "reason": "analysis_chain_has_no_matching_plot_step",
                "plot_type": selected,
                "confidence": confidence,
            }
        prepared = dict(plan)
        steps = []
        normalized_plot_index = 0
        for original in (plan.get("steps") or []):
            if not isinstance(original, Mapping):
                continue
            if original.get("tool") == "generate_visualization_plot":
                steps.append(normalized_plot_steps[normalized_plot_index])
                normalized_plot_index += 1
            else:
                steps.append(dict(original))
        if not any(step.get("tool") == "understand_user_request" for step in steps):
            steps.insert(0, {
                "id": "understand_request",
                "tool": "understand_user_request",
                "goal": "Confirm the requested analysis, plot, and input sources.",
                "args": {"user_request": user_request, "input_files": "ATTACHED_FILE"},
            })
        prepared["steps"] = steps
    else:
        matching = next(
            (step for step in normalized_plot_steps if step["args"]["plot_type"] == selected),
            None,
        )
        plot_args = dict(intent_args)
        if matching:
            plot_args.update(matching.get("args") or {})
        plot_args["plot_type"] = selected
        file_keys = {
            "file_path", "file_paths", "input_file", "input_files", "result_files",
            "expression_files", "gsea_files", "de_files",
        }
        if input_files and not any(plot_args.get(key) for key in file_keys):
            plot_args["file_path"] = "ATTACHED_FILE"
        plot_args.setdefault("export_formats", ["png", "pdf", "svg"])
        source_compatibility = _column_compatibility(selected, input_files or [], plot_args)
        if source_compatibility.get("status") == "incompatible":
            return {
                "status": "rejected",
                "reason": "source_columns_incompatible_with_plot_type",
                "plot_type": selected,
                "confidence": confidence,
                "source_compatibility": source_compatibility,
            }
        prepared = {**dict(plan),
            "summary": plan.get("summary") or f"Generate {selected} from the selected input.",
            "partial_execution_policy": plan.get("partial_execution_policy") or "best_effort",
            "steps": [
                {
                    "id": "understand_request",
                    "tool": "understand_user_request",
                    "goal": "Confirm the requested plot and input sources.",
                    "args": {
                        "user_request": user_request,
                        "input_files": "ATTACHED_FILE",
                        "include_content_profiles": False,
                    },
                },
                {
                    "id": (matching or {}).get("id") or "render_plot",
                    "tool": "generate_visualization_plot",
                    "goal": (matching or {}).get("goal") or f"Render the model-selected {selected} plot.",
                    "args": plot_args,
                    "depends_on": ["understand_request"],
                },
            ],
            "unfulfilled_requirements": list(plan.get("unfulfilled_requirements") or []),
        }

    prepared["visualization_intent"] = dict(raw_intent)
    prepared["visualization_intent"]["selected_plot_type"] = selected
    prepared["visualization_intent_validation"] = {
        "status": "accepted",
        "plot_type": selected,
        "confidence": confidence,
        "minimum_confidence": minimum_confidence,
        "evidence": _normalize_evidence(raw_intent.get("evidence")),
        "ambiguities": ambiguities,
        "source": "model_plot_step" if inferred_from_step else "model_visualization_intent",
    }
    if not preserve_chain:
        prepared["visualization_intent_validation"]["source_compatibility"] = source_compatibility
    if deferred:
        _attach_deferred_warning(prepared, "visualization", deferred)
        prepared["visualization_intent_validation"]["deferred_clarification"] = deferred
    return {
        "status": "accepted",
        "plot_type": selected,
        "confidence": confidence,
        "plan": prepared,
    }


def validate_model_analysis_intent(
    plan: Mapping[str, Any],
    user_request: str,
    *,
    minimum_confidence: float = 0.80,
    defer_clarification: bool = True,
) -> Dict[str, Any]:
    """Validate an LLM-selected analysis workflow without reclassifying it locally."""

    if not isinstance(plan, Mapping):
        return {"status": "ignored", "reason": "model_plan_is_not_an_object"}
    steps = [dict(step) for step in (plan.get("steps") or []) if isinstance(step, Mapping)]
    analysis_steps = [step for step in steps if step.get("tool") in SUPPORTED_ANALYSIS_TOOLS]
    raw_intent = plan.get("analysis_intent")
    inferred_from_step = False
    if not isinstance(raw_intent, Mapping):
        if not analysis_steps:
            return {"status": "ignored", "reason": "no_model_analysis_intent"}
        raw_intent = {
            "requested": True,
            "primary_tool": analysis_steps[0].get("tool"),
            "confidence": minimum_confidence,
            "candidates": [{
                "tool": analysis_steps[0].get("tool"),
                "confidence": minimum_confidence,
            }],
            "evidence": ["model_generated_a_supported_analysis_step"],
            "needs_clarification": False,
        }
        inferred_from_step = True

    if not _as_bool(raw_intent.get("requested"), default=True):
        return {"status": "ignored", "reason": "model_classified_non_analysis"}
    primary_tool = str(
        raw_intent.get("primary_tool") or raw_intent.get("selected_tool") or ""
    ).strip()
    if primary_tool not in SUPPORTED_ANALYSIS_TOOLS:
        return {
            "status": "rejected",
            "reason": "unsupported_or_missing_analysis_tool",
            "model_tool": primary_tool,
        }

    confidence = _as_confidence(
        raw_intent.get("confidence"),
        default=minimum_confidence if inferred_from_step else 0.0,
    )
    candidates = []
    for item in (raw_intent.get("candidates") or []):
        if not isinstance(item, Mapping):
            continue
        tool = str(item.get("tool") or item.get("primary_tool") or "").strip()
        if tool in SUPPORTED_ANALYSIS_TOOLS:
            candidates.append({"tool": tool, "confidence": _as_confidence(item.get("confidence"))})
    candidates.sort(key=lambda item: item["confidence"], reverse=True)
    close_candidates = (
        len(candidates) >= 2
        and candidates[0]["tool"] != candidates[1]["tool"]
        and candidates[0]["confidence"] - candidates[1]["confidence"] < 0.12
    )
    needs_clarification = _as_bool(raw_intent.get("needs_clarification"))
    deferred = None
    if confidence < minimum_confidence or close_candidates or needs_clarification:
        deferred = {
            "status": "needs_clarification",
            "reason": (
                "low_confidence" if confidence < minimum_confidence
                else "top_analysis_candidates_too_close" if close_candidates
                else "model_reported_ambiguity"
            ),
            "primary_tool": primary_tool,
            "confidence": confidence,
            "candidates": candidates[:5],
            "ambiguities": _normalize_evidence(raw_intent.get("ambiguities")),
            "clarification_question": str(raw_intent.get("clarification_question") or "").strip(),
        }
        if not defer_clarification:
            return deferred

    unsupported_steps = [
        str(step.get("tool") or "") for step in steps
        if str(step.get("tool") or "") not in _MODEL_PLAN_ALLOWED_TOOLS
    ]
    if unsupported_steps:
        return {
            "status": "rejected",
            "reason": "model_plan_contains_unsupported_tools",
            "unsupported_tools": unsupported_steps,
            "primary_tool": primary_tool,
            "confidence": confidence,
        }
    if not any(step.get("tool") == primary_tool for step in analysis_steps):
        return {
            "status": "rejected",
            "reason": "model_plan_has_no_primary_analysis_step",
            "primary_tool": primary_tool,
            "confidence": confidence,
        }

    for step in steps:
        args = step.get("args")
        if args is None:
            step["args"] = {}
        elif not isinstance(args, Mapping):
            return {
                "status": "rejected",
                "reason": "analysis_step_arguments_are_not_an_object",
                "tool": step.get("tool"),
            }
        else:
            normalized_args = dict(args)
            for key in ("file_path", "file_paths", "input_file", "input_files"):
                value = normalized_args.get(key)
                if isinstance(value, str) and value.strip().upper() in {
                    "ATTACHED_FILE", "ATTACHED_FILES", "ATTACHED_INPUT", "ATTACHED_INPUTS"
                }:
                    normalized_args[key] = "ATTACHED_FILE"
            step["args"] = normalized_args

    if not any(step.get("tool") == "understand_user_request" for step in steps):
        steps.insert(0, {
            "id": "understand_request",
            "tool": "understand_user_request",
            "goal": "Confirm the requested analysis, parameters, and input sources.",
            "args": {
                "user_request": user_request,
                "input_files": "ATTACHED_FILE",
                "include_content_profiles": False,
            },
        })

    prepared = dict(plan)
    prepared["steps"] = steps
    prepared.setdefault("partial_execution_policy", "best_effort")
    prepared.setdefault("unfulfilled_requirements", [])
    prepared["analysis_intent"] = dict(raw_intent)
    prepared["analysis_intent"]["primary_tool"] = primary_tool
    prepared["analysis_intent_validation"] = {
        "status": "accepted",
        "primary_tool": primary_tool,
        "confidence": confidence,
        "minimum_confidence": minimum_confidence,
        "evidence": _normalize_evidence(raw_intent.get("evidence")),
        "ambiguities": _normalize_evidence(raw_intent.get("ambiguities")),
        "source": "model_analysis_step" if inferred_from_step else "model_analysis_intent",
    }
    if deferred:
        _attach_deferred_warning(prepared, "analysis", deferred)
        prepared["analysis_intent_validation"]["deferred_clarification"] = deferred
    return {
        "status": "accepted",
        "primary_tool": primary_tool,
        "confidence": confidence,
        "plan": prepared,
    }


def build_blocked_analysis_plan(decision: Mapping[str, Any]) -> Dict[str, Any]:
    """Convert an unsafe or ambiguous model analysis decision into a safe plan."""

    status = str(decision.get("status") or "rejected")
    tool = str(decision.get("primary_tool") or decision.get("model_tool") or "unknown")
    confidence = _as_confidence(decision.get("confidence"))
    question = str(decision.get("clarification_question") or "").strip()
    if status == "needs_clarification":
        summary = question or (
            f"The requested analysis is ambiguous (candidate: {tool}, confidence: "
            f"{confidence:.2f}). Please clarify the analysis goal or required method."
        )
        requirement_status = "needs_input"
    else:
        summary = (
            f"The model-selected analysis tool '{tool}' did not pass the local tool/plan "
            "validation, so no analysis was executed."
        )
        requirement_status = "unsupported"
    return {
        "summary": summary,
        "partial_execution_policy": "best_effort",
        "steps": [],
        "analysis_intent_validation": dict(decision),
        "unfulfilled_requirements": [{
            "id": "resolve_analysis_method",
            "status": requirement_status,
            "reason": decision.get("reason") or status,
            "expected_outputs": ["validated analysis result"],
            "next_action": question or "Clarify the intended analysis or choose a supported method.",
        }],
    }


def build_blocked_visualization_plan(decision: Mapping[str, Any]) -> Dict[str, Any]:
    """Convert a rejected or ambiguous model classification into a safe plan."""

    status = str(decision.get("status") or "rejected")
    plot_type = str(decision.get("plot_type") or decision.get("model_plot_type") or "unknown")
    confidence = _as_confidence(decision.get("confidence"))
    question = str(decision.get("clarification_question") or "").strip()
    if status == "needs_clarification":
        summary = question or (
            f"The requested figure is ambiguous (candidate: {plot_type}, confidence: "
            f"{confidence:.2f}). Please clarify the intended chart type."
        )
        requirement_status = "needs_input"
    else:
        summary = (
            f"The model-selected plot type '{plot_type}' is not a supported AMORA "
            "plot type, so no figure was executed."
        )
        requirement_status = "unsupported"
    return {
        "summary": summary,
        "partial_execution_policy": "best_effort",
        "steps": [],
        "visualization_intent_validation": dict(decision),
        "unfulfilled_requirements": [{
            "id": "resolve_plot_type",
            "status": requirement_status,
            "reason": decision.get("reason") or status,
            "expected_outputs": ["validated visualization plot"],
            "next_action": question or "Clarify the intended chart type or choose a supported plot type.",
        }],
    }


def _profile_delimited_file(path: str, maximum_columns: int) -> Dict[str, Any]:
    suffix = Path(path).suffix.casefold()
    delimiter = "\t" if suffix in {".tsv", ".tab"} else ","
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        sample = handle.read(262144)
    if not sample:
        return {"columns": []}
    try:
        dialect = csv.Sniffer().sniff(sample[:16384], delimiters=",\t;")
        delimiter = dialect.delimiter
    except csv.Error:
        pass
    # Scan a few complete records. A byte/column preview limit must never
    # turn a wide expression matrix into a false single-group dataset.
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        rows = []
        for _ in range(4):
            row = next(reader, None)
            if row is None:
                break
            rows.append(row)
    if not rows:
        return {"columns": []}
    all_columns = [str(column).strip() for column in rows[0]]
    columns = all_columns[:maximum_columns]
    data_rows = rows[1:4]
    numeric_columns = []
    for index, column in enumerate(all_columns):
        values = [row[index].strip() for row in data_rows if index < len(row) and row[index].strip()]
        if values:
            try:
                for value in values:
                    float(value)
            except ValueError:
                continue
            numeric_columns.append(column)
    preview_rows = [
        {column: row[index] if index < len(row) else "" for index, column in enumerate(columns[:12])}
        for row in data_rows[:3]
    ]
    groups = {}
    for column in numeric_columns:
        group = column.split('_', 1)[0] if '_' in column else re.sub(r'[-_\s.]+$', '', re.sub(r'\d+$', '', column))
        groups.setdefault(group or 'Sample', []).append(column)
    return {
        "columns": columns,
        "column_count": len(all_columns),
        "all_column_names": all_columns[:4096],
        "all_column_names_truncated": len(all_columns) > 4096,
        "column_preview_truncated": len(all_columns) > len(columns),
        "numeric_column_count": len(numeric_columns),
        "numeric_columns": numeric_columns[:4096],
        "sample_group_candidates": [
            {"label": group, "count": len(samples), "examples": list(dict.fromkeys(samples[:3] + samples[-3:]))}
            for group, samples in groups.items()
        ],
        "profile_note": "Column preview is bounded; counts and sample groups scan the full header. Never infer missing controls from the first columns alone. Group labels are inferred from names, not clinical metadata.",
        "sample_values": preview_rows,
    }


def build_plot_intent_context(
    input_files: Iterable[str],
    *,
    maximum_files: int = 16,
    maximum_columns: int = 80,
) -> Dict[str, Any]:
    """Build bounded, read-only file profiles for the planner model."""

    source_paths = list(input_files or [])
    profiles: List[Dict[str, Any]] = []
    for raw_path in source_paths[:maximum_files]:
        path = os.path.normpath(str(raw_path))
        profile: Dict[str, Any] = {
            "path": path,
            "name": os.path.basename(path),
            "extension": Path(path).suffix.casefold(),
            "exists": os.path.exists(path),
            "kind": "directory" if os.path.isdir(path) else "file",
        }
        try:
            if os.path.isfile(path):
                profile["size_bytes"] = os.path.getsize(path)
                if profile["extension"] in {".csv", ".tsv", ".tab", ".txt"}:
                    profile.update(_profile_delimited_file(path, maximum_columns))
        except OSError as exc:
            profile["profile_error"] = str(exc)
        profiles.append(profile)
    return {
        "supported_plot_types": list(SUPPORTED_PLOT_TYPES),
        "supported_analysis_tools": list(SUPPORTED_ANALYSIS_TOOLS),
        "confidence_policy": {
            "record_uncertainty_below": 0.80,
            "clarification_policy": "continue_and_report",
            "multiple_requested_plots": "preserve_all_supported_deliverables",
            "omit_executable_steps_for_low_confidence": False,
        },
        "source_profiles": profiles,
        "truncated_source_count": max(0, len(source_paths) - maximum_files),
    }
