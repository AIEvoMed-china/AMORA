"""Machine-readable tool schemas for external agent callers.

The built-in AI Assistant already documents these tools in ``Connect/ai``.
This module keeps the callable surface in plain Python data so CLI, MCP, and a
future HTTP API can share one registry.
"""

from __future__ import annotations

from copy import deepcopy
from typing import Any, Dict, List


JSON_OBJECT_SCHEMA: Dict[str, Any] = {
    "type": "object",
    "additionalProperties": True,
}


FILE_PATH_SCHEMA: Dict[str, Any] = {
    "oneOf": [
        {"type": "string"},
        {"type": "array", "items": {"type": "string"}},
    ],
    "description": "Input file path, semicolon-separated file paths, or a list of paths.",
}


AGENT_TOOL_SCHEMAS: Dict[str, Dict[str, Any]] = {
    "run_agent_plan": {
        "name": "run_agent_plan",
        "description": (
            "Execute a multi-step Gene2DiseaseTools Agent plan. Use this when "
            "steps need to pass last_pvalue_result, last_enrichment_result, or "
            "other in-run artifacts to later steps."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "summary": {"type": "string"},
                "partial_execution_policy": {
                    "type": "string",
                    "enum": ["best_effort", "stop_on_error"],
                    "default": "best_effort",
                    "description": "Run useful supported operations even when another requested operation cannot be completed.",
                },
                "steps": {
                    "type": "array",
                    "items": {
                        "type": "object",
                        "required": ["tool"],
                        "properties": {
                            "id": {"type": "string"},
                            "goal": {"type": "string"},
                            "tool": {"type": "string"},
                            "args": JSON_OBJECT_SCHEMA,
                            "depends_on": {
                                "type": "array",
                                "items": {"type": "string"},
                            },
                            "expected_outputs": {
                                "type": "array",
                                "items": {"type": "string"},
                            },
                            "on_error": {
                                "type": "string",
                                "enum": ["continue_independent", "block_dependents", "stop"],
                                "default": "continue_independent",
                            },
                        },
                        "additionalProperties": True,
                    },
                },
                "unfulfilled_requirements": {
                    "type": "array",
                    "description": "Requested operations or deliverables with no executable local tool. These remain visible in the final partial-completion report.",
                    "items": {
                        "type": "object",
                        "required": ["goal", "reason"],
                        "properties": {
                            "id": {"type": "string"},
                            "goal": {"type": "string"},
                            "status": {
                                "type": "string",
                                "enum": ["unsupported", "needs_input", "not_applicable"],
                                "default": "unsupported",
                            },
                            "reason_code": {"type": "string"},
                            "reason": {"type": "string"},
                            "expected_outputs": {
                                "type": "array",
                                "items": {"type": "string"},
                            },
                            "next_action": {"type": "string"},
                        },
                        "additionalProperties": True,
                    },
                },
            },
            "required": ["steps"],
            "additionalProperties": True,
        },
    },
    "understand_user_request": {
        "name": "understand_user_request",
        "description": (
            "Understand the user's goal, requested outputs, constraints, missing "
            "information, and suitable Gene2DiseaseTools tool space before any "
            "data processing. It reads bounded text previews and profiles every "
            "detected worksheet/logical table so routing is based on content, not "
            "only filenames. This read-only routing tool does not run analysis, "
            "generate plots, execute code, or read answer keys."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "user_request": {"type": "string"},
                "input_files": FILE_PATH_SCHEMA,
                "task_dir": {"type": "string"},
                "task_text": {"type": "string"},
                "requirement_spec": {
                    "type": "object",
                    "description": "Optional model-produced RequirementSpec proposal; explicit wording in the request remains authoritative.",
                    "additionalProperties": True,
                },
                "authorized_roots": {
                    "type": "array",
                    "items": {"type": "string"},
                    "description": "Optional bounded roots for resolving referenced paths. Each root is subject to the runner's path policy.",
                },
                "resolve_source_references": {"type": "boolean", "default": True},
                "max_source_candidates": {"type": "integer", "default": 1000},
                "include_content_profiles": {"type": "boolean", "default": True},
                "max_profile_files": {"type": "integer", "default": 100},
                "max_preview_rows": {"type": "integer", "default": 5},
                "force_continue": {"type": "boolean"},
            },
            "additionalProperties": True,
        },
    },
    "read_text_file": {
        "name": "read_text_file",
        "description": (
            "Read a small preview from a task instruction text file such as "
            "question.txt, README.txt, or task.json. This is a read-only task "
            "understanding tool; it does not inspect table columns, execute "
            "analysis, generate plots, or read answer key files."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": {"type": "string"},
                "max_chars": {"type": "integer", "default": 20000},
                "start": {"type": "integer", "default": 0},
            },
            "required": ["file_path"],
            "additionalProperties": True,
        },
    },
    "inspect_task_bundle": {
        "name": "inspect_task_bundle",
        "description": (
            "Inspect a task directory in read-only mode: locate question.txt/"
            "question.md, README, data files, profile every worksheet/logical "
            "table, and exclude answer keys. Use "
            "this before running any directory-based task collection."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "task_dir": {"type": "string"},
                "max_files": {"type": "integer", "default": 300},
                "include_text_preview": {"type": "boolean", "default": True},
                "max_text_chars": {"type": "integer", "default": 6000},
                "include_table_profiles": {"type": "boolean", "default": True},
                "max_profile_files": {"type": "integer", "default": 100},
                "max_preview_rows": {"type": "integer", "default": 5},
            },
            "required": ["task_dir"],
            "additionalProperties": True,
        },
    },
    "inspect_task_collection": {
        "name": "inspect_task_collection",
        "description": (
            "Inspect a root directory containing one or many task subfolders "
            "in read-only mode. It automatically discovers child folders with "
            "question.txt/question.md/task.txt/task.md, previews each question, "
            "lists per-task data files, and reports excluded answer keys without "
            "reading them. Use this when the user provides a batch task root "
            "or asks to handle every subfolder."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "task_root": {"type": "string"},
                "task_dir": {"type": "string"},
                "max_tasks": {"type": "integer", "default": 300},
                "max_files_per_task": {"type": "integer", "default": 300},
                "include_text_preview": {"type": "boolean", "default": True},
                "max_text_chars": {"type": "integer", "default": 2500},
                "include_table_profiles": {"type": "boolean", "default": True},
                "max_profile_files_per_task": {"type": "integer", "default": 100},
                "max_preview_rows": {"type": "integer", "default": 5},
            },
            "additionalProperties": True,
        },
    },
    "assess_task_feasibility": {
        "name": "assess_task_feasibility",
        "description": (
            "Read-only feasibility assessment for a task question and local "
            "data files. It suggests which existing Gene2DiseaseTools tools "
            "may apply, but does not run calculations or plots."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "question_text": {"type": "string"},
                "task_dir": {"type": "string"},
                "data_files": FILE_PATH_SCHEMA,
            },
            "additionalProperties": True,
        },
    },
    "solve_task_collection": {
        "name": "solve_task_collection",
        "description": (
            "Solve supported tasks in a task collection using constrained local "
            "Gene2DiseaseTools table operations and the built-in PCA variance "
            "utility. It first relies on the "
            "general task-understanding layer, never reads answer keys, writes "
            "task_answers.csv/xlsx/txt/json. Material parameters come from the request, input schema, "
            "a declared standard, or a recorded general inference. Computed values that require a "
            "transparent default remain in the answer field with answered_with_assumptions status; "
            "explicit method conflicts still become clarification requests. "
            "It separates internally verified answers, clarification requests, "
            "no-significant-result outcomes, unsupported workflows, and errors."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "task_root": {"type": "string"},
                "task_dir": {"type": "string"},
                "output_dir": {"type": "string"},
                "max_tasks": {"type": "integer", "default": 500},
                "max_files_per_task": {"type": "integer", "default": 300},
            },
            "additionalProperties": True,
        },
    },
    "inspect_answer_keys_for_solved_tasks": {
        "name": "inspect_answer_keys_for_solved_tasks",
        "description": (
            "After task solving, explicitly review answer_key.json files for "
            "tasks that already have rows in task_answers.csv/xlsx. This is "
            "for evaluation and comparison, not for solving. It writes "
            "answer_key_review.csv/xlsx/txt/json with predicted and official "
            "answers plus normalized text/numeric/range comparison results."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "task_root": {"type": "string"},
                "task_dir": {"type": "string"},
                "answers_file": {"type": "string"},
                "status_filter": {"type": "string", "default": "answered"},
                "output_dir": {"type": "string"},
            },
            "additionalProperties": True,
        },
    },
    "inspect_table_columns": {
        "name": "inspect_table_columns",
        "description": (
            "Inspect one CSV/TSV/table-like TXT/XLS/XLSX/XLXS/GMT data table, or "
            "merge multiple raw expression tables with the same Raw Data "
            "Analysis merge behavior. It reads every Excel worksheet and every "
            "detected logical delimited-table block, then writes per-table shape, "
            "columns, dtypes, useful-field analysis, and preview files. Do not use this for question.txt, README.txt, or "
            "other task-instruction text; use read_text_file instead."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "sheet_name": {"type": "string", "description": "Optional Excel worksheet name to select for downstream use; inspection still reads every worksheet."},
                "table_name": {"type": "string", "description": "Optional logical table name to select after all tables are inspected."},
                "table_index": {"type": "integer", "description": "Optional zero-based logical table index within the selected worksheet/file."},
                "max_preview_rows": {"type": "integer", "default": 8},
                "max_profile_columns": {"type": "integer", "default": 250},
            },
            "required": ["file_path"],
            "additionalProperties": True,
        },
    },
    "auto_analyze_dataset": {
        "name": "auto_analyze_dataset",
        "description": (
            "Classify a dataset and run every supported Gene2DiseaseTools "
            "analysis or plot that matches the detected columns."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "sheet_name": {"type": "string"},
                "table_name": {"type": "string"},
                "table_index": {"type": "integer", "description": "Zero-based logical table index."},
                "full_de_file": {
                    **FILE_PATH_SCHEMA,
                    "description": "Optional complete unfiltered differential-expression table for automatic GSEA.",
                },
                "top_n": {"type": "integer", "default": 20},
                "fdr_threshold": {"type": "number", "default": 0.05},
                "pvalue_threshold": {"type": "number", "default": 0.05},
                "log2fc_threshold": {"type": "number", "default": 1.0},
                "rank_col": {"type": "string", "description": "Optional continuous rank statistic for complete-list GSEA."},
                "padj_col": {"type": "string", "description": "Adjusted P/FDR column used to derive the ORA foreground."},
                "padj_threshold": {"type": "number", "default": 0.05},
                "abs_log2fc_threshold": {"type": ["number", "null"], "default": 1.0},
                "ora_direction": {"type": "string", "enum": ["all", "up", "down", "separate"], "default": "separate"},
                "ora_fdr_threshold": {"type": "number", "default": 0.05},
                "allow_raw_p_for_ora": {"type": "boolean", "default": False},
                "run_downstream": {"type": "boolean", "default": True},
                "include_go": {"type": "boolean", "default": True, "description": "When downstream enrichment runs, also run GO GSEA and GO ORA. The executor prefers the bundled local GO GMT and falls back to the built-in GO query if needed."},
                "allow_inferred_groups": {"type": "boolean"},
                "force_continue": {"type": "boolean"},
                "assume_if_ambiguous": {"type": "boolean"},
                "data_scale": {"type": "string"},
                "conditions": JSON_OBJECT_SCHEMA,
            },
            "required": ["file_path"],
            "additionalProperties": True,
        },
    },
    "run_pvalue_analysis": {
        "name": "run_pvalue_analysis",
        "description": (
            "Calculate differential-expression p-values from an expression "
            "matrix using the same logic as Raw Data Analysis."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "sheet_name": {"type": "string"},
                "table_name": {"type": "string"},
                "table_index": {"type": "integer", "description": "Zero-based logical table index."},
                "gene_col": {"type": "string"},
                "conditions": JSON_OBJECT_SCHEMA,
                "test_group": {"type": "string"},
                "control_group": {"type": "string"},
                "test_method": {
                    "type": "string",
                    "enum": [
                        "ttest_ind",
                        "ttest_paired",
                        "anova",
                        "mannwhitneyu",
                        "wilcoxon",
                        "kruskal",
                        "deseq2",
                        "limma",
                    ],
                },
                "omnibus_method": {"type": "string"},
                "posthoc_method": {"type": "string"},
                "is_log2": {"type": "boolean"},
                "data_scale": {"type": "string"},
                "write_xlsx": {"type": "boolean"},
                "xlsx_row_limit": {"type": "integer"},
            },
            "required": ["file_path"],
            "additionalProperties": True,
        },
    },
    "query_gene_list": {
        "name": "query_gene_list",
        "description": (
            "Run Gene List Query disease/pathway lookup for a typed gene list "
            "or a gene-list file."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "sheet_name": {"type": "string"},
                "table_name": {"type": "string"},
                "table_index": {"type": "integer", "description": "Zero-based logical table index."},
                "gene_col": {"type": "string"},
                "genes": {"type": "array", "items": {"type": "string"}},
                "species": {"type": "string", "default": "Human"},
                "disease_filter": {"type": "string"},
                "include_pathways": {"type": "boolean", "default": True},
                "include_go": {"type": "boolean", "default": True, "description": "Also call the software built-in GO annotation query and export gene_go_mapping.csv/gmt."},
                "include_reactome": {"type": "boolean", "default": False, "description": "Also submit the genes to the official Reactome Analysis Service; falls back to the bundled Reactome GMT when the API is unavailable."},
                "reactome_page_size": {"type": "integer", "default": 100, "minimum": 1, "maximum": 500},
            },
            "additionalProperties": True,
        },
    },
    "query_reactome": {
        "name": "query_reactome",
        "description": (
            "Query the current official Reactome Content or Analysis Service. Supports database-version lookup, "
            "stable pathway IDs, keyword search, gene/identifier-list pathway analysis, and retrieval by analysis token."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "mode": {
                    "type": "string",
                    "enum": ["auto", "version", "pathway", "search", "analyze", "token"],
                    "default": "auto",
                },
                "query": {"type": "string", "description": "Keyword search text, or a Reactome stable ID in auto mode."},
                "stable_id": {"type": "string", "description": "Reactome stable ID such as R-HSA-6791312."},
                "token": {"type": "string", "description": "Previously returned Reactome Analysis Service token."},
                "identifiers": {"type": "array", "items": {"type": "string"}},
                "genes": {"type": "array", "items": {"type": "string"}},
                "file_path": FILE_PATH_SCHEMA,
                "sheet_name": {"type": "string"},
                "table_name": {"type": "string"},
                "table_index": {"type": "integer", "description": "Zero-based logical table index."},
                "gene_col": {"type": "string"},
                "species": {"type": "string", "default": "Homo sapiens"},
                "types": {"type": "array", "items": {"type": "string"}, "default": ["Pathway"]},
                "include_participants": {"type": "boolean", "default": False},
                "project_to_human": {"type": "boolean", "default": True},
                "include_disease": {"type": "boolean", "default": True},
                "include_interactors": {"type": "boolean", "default": False},
                "page_size": {"type": "integer", "default": 100, "minimum": 1, "maximum": 500},
                "page": {"type": "integer", "default": 1, "minimum": 1},
                "pvalue": {"type": "number", "default": 1.0, "minimum": 0.0, "maximum": 1.0},
                "timeout": {"type": "number", "default": 30.0, "minimum": 5.0, "maximum": 120.0},
                "fallback_local": {"type": "boolean", "default": True},
            },
            "additionalProperties": True,
        },
    },
    "search_single_gene": {
        "name": "search_single_gene",
        "description": "Run Single Gene Search for one gene.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "gene": {"type": "string"},
                "species": {"type": "string", "default": "Human"},
                "disease_filter": {"type": "string"},
                "include_pathways": {"type": "boolean", "default": True},
                "include_go": {"type": "boolean", "default": True, "description": "Also call the software built-in GO annotation query."},
                "include_reactome": {"type": "boolean", "default": False, "description": "Also query the official Reactome Analysis Service."},
                "reactome_page_size": {"type": "integer", "default": 100, "minimum": 1, "maximum": 500},
            },
            "required": ["gene"],
            "additionalProperties": True,
        },
    },
    "run_pathway_enrichment": {
        "name": "run_pathway_enrichment",
        "description": (
            "Run pathway enrichment from a differential-expression table. GSEA uses the complete ranked table; "
            "ORA derives a foreground from significance/effect thresholds and uses all valid tested genes as background."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "sheet_name": {"type": "string"},
                "table_name": {"type": "string"},
                "table_index": {"type": "integer", "description": "Zero-based logical table index."},
                "full_de_file": {
                    **FILE_PATH_SCHEMA,
                    "description": (
                        "Optional complete unfiltered differential-expression table. Supply this when file_path "
                        "is a significant/filtered table; GSEA will automatically use this full table."
                    ),
                },
                "gmt_file": {"type": "string"},
                "gene_set_source": {
                    "type": "string",
                    "description": (
                        "Select a built-in collection when no gmt_file is supplied: Reactome uses the "
                        "bundled human Reactome V97 GMT, GO/Gene Ontology uses the local GO resource, "
                        "and an omitted value defaults to built-in human KEGG."
                    ),
                },
                "include_go": {"type": "boolean", "default": False, "description": "When true and no gmt_file is supplied, use the bundled local GO GMT for enrichment, falling back to the built-in GO query if needed."},
                "output_subdir": {"type": "string", "description": "Optional subfolder under the task output directory. Use this when running multiple enrichments in one task so KEGG and GO files do not overwrite each other."},
                "method": {"type": "string", "enum": ["gsea", "ora", "both", "gsva"], "default": "gsea"},
                "input_role": {
                    "type": "string",
                    "enum": ["full_de_result", "ranked_list", "foreground_list"],
                    "default": "full_de_result",
                    "description": (
                        "Use full_de_result for automatic GSEA ranking and ORA foreground/background derivation. "
                        "GSEA rejects threshold-filtered foreground_list input unless a complete full_de_file is available."
                    ),
                },
                "gene_col": {"type": "string"},
                "rank_col": {"type": "string", "description": "Continuous statistic used to rank all valid genes for GSEA."},
                "log2fc_col": {"type": "string"},
                "padj_col": {"type": "string"},
                "pvalue_col": {"type": "string"},
                "padj_threshold": {"type": "number", "default": 0.05},
                "abs_log2fc_threshold": {"type": ["number", "null"], "default": 1.0},
                "direction": {"type": "string", "enum": ["all", "up", "down", "separate"], "default": "separate"},
                "background_file": FILE_PATH_SCHEMA,
                "background_gene_col": {"type": "string"},
                "min_size": {"type": "integer"},
                "max_size": {"type": "integer", "default": 500},
                "permutation_num": {"type": "integer", "default": 1000},
                "weight": {
                    "type": "number",
                    "default": 1.0,
                    "description": "GSEA enrichment-score weighting exponent passed to GSEApy prerank.",
                },
                "threads": {
                    "type": "integer",
                    "default": 1,
                    "description": "GSEA worker threads inside the isolated collection process.",
                },
                "seed": {"type": "integer", "default": 42},
                "fdr_threshold": {"type": "number", "default": 0.05},
                "threshold_metric": {
                    "type": "string",
                    "description": (
                        "Result filter metric. GSEA supports fdr_le, pval_le, "
                        "fwerp_le, abs_nes_ge, nes_ge, nes_le, hits_ge. "
                        "ORA supports fdr_le, pval_le, fold_enrichment_ge, hits_ge. "
                        "Single-profile ssGSEA supports abs_gsva_score_ge, gsva_score_ge, "
                        "gsva_score_le, hits_ge and does not fabricate p-values or FDR."
                    ),
                    "default": "fdr_le",
                },
                "top_n": {"type": "integer", "default": 20},
                "target_pathways": {
                    "oneOf": [
                        {"type": "string"},
                        {"type": "array", "items": {"type": "string"}},
                    ],
                    "description": (
                        "Optional pathway names to plot, for example cell cycle. "
                        "Matching is case-insensitive and defaults to related-name/substring matching."
                    ),
                },
                "pathway_match": {
                    "type": "string",
                    "enum": ["contains", "exact"],
                    "default": "contains",
                },
                "plot_types": {
                    "type": "array",
                    "items": {"type": "string", "enum": ["bubble", "ridge"]},
                    "default": ["bubble"],
                    "description": "Supported enrichment figures to generate from the selected pathway results.",
                },
                "include_nonsignificant_targets": {
                    "type": "boolean",
                    "default": True,
                    "description": "Keep explicitly requested pathways in targeted figures even when FDR exceeds the display threshold.",
                },
                "title": {"type": "string"},
            },
            "required": ["file_path"],
            "additionalProperties": True,
        },
    },
    "generate_visualization_plot": {
        "name": "generate_visualization_plot",
        "description": (
            "Generate a built-in Visualization Plotting figure from a table or "
            "from an artifact produced earlier in the same plan."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "sheet_name": {"type": "string"},
                "table_name": {"type": "string"},
                "table_index": {"type": "integer", "description": "Zero-based logical table index."},
                "plot_type": {
                    "type": "string",
                    "description": (
                        "volcano, heatmap, pca, omics_correlation, multiomics_evidence_heatmap, "
                        "multiomics_priority_plot, pathway_evidence_heatmap, pathway_priority_plot, "
                        "pathway_omics_correlation, venn, upset, bubble, ridge, pvalue_ridge, "
                        "network, functional_evidence_network, four_method_hub_network, "
                        "functional_gene_network, pathway, up_down_pathway, chord_diagram, "
                        "network_pathway, box, violin, chord_chart, pie, line, bar"
                    ),
                },
                "title": {"type": "string"},
                "export_formats": {
                    "type": "array",
                    "items": {"type": "string", "enum": ["png", "pdf", "svg"]},
                },
                "top_n": {"type": "integer"},
                "regulation_type": {
                    "type": "string",
                    "enum": ["Up-regulated", "Down-regulated", "Both"],
                },
                "rank_by": {
                    "type": "string",
                    "enum": ["log2fc", "padj"],
                    "description": "Ranking metric for Top N genes/features.",
                },
                "both_top_mode": {
                    "type": "string",
                    "enum": ["overall", "per_direction"],
                    "description": (
                        "For regulation_type=Both, choose N total features or "
                        "N up-regulated plus N down-regulated features."
                    ),
                },
                "pvalue_threshold": {"type": "number"},
                "fdr_threshold": {"type": "number"},
                "log2fc_threshold": {"type": "number"},
                "padj_fontsize": {
                    "type": "integer",
                    "description": "Font size for the gene padj annotation in Box and Violin plots.",
                },
                "pathway_filter": {
                    "oneOf": [
                        {"type": "string"},
                        {"type": "array", "items": {"type": "string"}},
                    ],
                    "description": (
                        "Optional pathway name(s), such as cell cycle and apoptosis. Supported by Bubble, Pathway, "
                        "Ridge, Up-Down Pathway, Chord Diagram, Network Pathway, and Chord Chart. "
                        "Separate multiple names with commas/semicolons or provide an array."
                    ),
                },
                "target_pathways": {
                    "oneOf": [
                        {"type": "string"},
                        {"type": "array", "items": {"type": "string"}},
                    ],
                    "description": "Alias of pathway_filter for selecting one or multiple pathways.",
                },
                "pathway_match": {
                    "type": "string",
                    "enum": ["contains", "exact"],
                    "default": "contains",
                },
                "include_nonsignificant_targets": {
                    "type": "boolean",
                    "default": True,
                },
                "show_label_connectors": {
                    "type": "boolean",
                    "description": "Show leader lines from gene/node names to their network nodes for functional evidence and four-method hub networks.",
                },
                "label_connector_color": {
                    "type": "string",
                    "description": "Leader-line color for functional evidence and four-method hub network labels, for example #8C98A4.",
                },
                "gene_color": {"type": "string"},
                "disease_color": {"type": "string"},
                "dg_edge_color": {"type": "string"},
                "gg_edge_color": {"type": "string"},
                "gene_node_size": {"type": "number"},
                "disease_node_size": {"type": "number"},
                "edge_width": {"type": "number"},
                "node_label_fontsize": {"type": "number"},
                "legend_spacing": {"type": "number"},
                "conditions": JSON_OBJECT_SCHEMA,
            },
            "required": ["file_path", "plot_type"],
            "additionalProperties": True,
        },
    },
    "compose_figure_panels": {
        "name": "compose_figure_panels",
        "description": "Compose generated or user-provided images into a panel figure.",
        "inputSchema": {
            "type": "object",
            "properties": {
                "image_files": FILE_PATH_SCHEMA,
                "grid": JSON_OBJECT_SCHEMA,
                "panel_labels": {"type": "array", "items": {"type": "string"}},
                "panel_titles": {"type": "array", "items": {"type": "string"}},
                "figure_title": {"type": "string"},
                "export_formats": {
                    "type": "array",
                    "items": {"type": "string", "enum": ["png", "pdf", "svg"]},
                },
            },
            "required": ["image_files"],
            "additionalProperties": True,
        },
    },
    "create_custom_plot_template": {
        "name": "create_custom_plot_template",
        "description": (
            "Create a reviewable custom plotting template and parameter file "
            "when built-in plots do not cover the request. It does not execute "
            "arbitrary user code."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "plot_type": {"type": "string"},
                "input_table": {"type": "string"},
                "x_col": {"type": "string"},
                "y_col": {"type": "string"},
                "group_col": {"type": "string"},
                "title": {"type": "string"},
                "fig_width": {"type": "number"},
                "fig_height": {"type": "number"},
                "dpi": {"type": "integer"},
                "export_formats": {
                    "type": "array",
                    "items": {"type": "string", "enum": ["png", "pdf", "svg"]},
                },
            },
            "additionalProperties": True,
        },
    },
}


def list_tool_schemas() -> List[Dict[str, Any]]:
    """Return schemas in a stable display order."""

    return [deepcopy(tool) for tool in AGENT_TOOL_SCHEMAS.values()]


def get_tool_schema(name: str) -> Dict[str, Any]:
    """Return one schema by tool name."""

    if name not in AGENT_TOOL_SCHEMAS:
        raise KeyError(f"Unknown Gene2DiseaseTools agent tool: {name}")
    return deepcopy(AGENT_TOOL_SCHEMAS[name])
