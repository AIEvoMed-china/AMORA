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
            "Execute a multi-step AMORA Agent plan. Use this when "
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
            "information, and suitable AMORA tool space before any "
            "data processing. It reads bounded text previews and profiles every "
            "detected worksheet/logical table so routing is based on content, not "
            "only filenames. It preserves all/listed/numeric source cardinality "
            "and resolves user-declared file-role bindings. This read-only routing tool does not run analysis, "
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
                "max_source_candidates": {"type": "integer", "default": 0, "description": "0 inventories all authorized source candidates."},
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
                "max_files": {"type": "integer", "default": 0, "description": "0 scans all selected inputs."},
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
            "Inspect a root directory containing one or many task subfolders, or a flat directory "
            "containing multiple numbered instruction files, in read-only mode. It automatically "
            "creates file-level task units, previews each exact question, "
            "lists per-task data files, and reports excluded answer keys without "
            "reading them. Use this when the user provides a batch task root "
            "or asks to handle every subfolder."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "task_root": {"type": "string"},
                "task_dir": {"type": "string"},
                "max_tasks": {"type": "integer", "default": 0, "description": "0 scans all selected inputs."},
                "max_files_per_task": {"type": "integer", "default": 0, "description": "0 inventories all selected files; positive values are an explicit caller limit."},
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
            "data files. It suggests which existing AMORA tools "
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
            "AMORA table operations and the built-in PCA variance "
            "utility. It first relies on the "
            "general task-understanding layer, never reads answer keys, writes "
            "task_answers.csv/xlsx/txt/json and per-question archives of actual intermediate "
            "tables, parameters, evidence and logs, saved as tasks finish, plus an HTML task index. "
            "Material parameters come from the request, input schema, "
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
                "max_tasks": {"type": "integer", "default": 0, "description": "0 discovers all selected tasks; positive values are an explicit caller limit."},
                "max_files_per_task": {"type": "integer", "default": 0, "description": "0 inventories all selected files; positive values are an explicit caller limit."},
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
            "Classify a dataset and run every supported AMORA "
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
                "top_gene_count": {
                    "type": "integer", "minimum": 1, "maximum": 100,
                    "description": "Optional significant-gene count for box and violin plots, ranked by descending signed log2FC after strict padj and absolute log2FC filtering. The legacy representative-gene charts are retained.",
                },
                "fdr_threshold": {"type": "number", "default": 0.05},
                "pvalue_threshold": {"type": "number", "default": 0.05},
                "significance_col": {
                    "type": "string",
                    "enum": ["auto", "pvalue", "padj"],
                    "default": "auto",
                    "description": (
                        "Significance semantics for feature membership. Use pvalue for an explicit "
                        "raw-P request, padj for adjusted P/FDR, or auto to prefer padj."
                    ),
                },
                "significance_operator": {
                    "type": "string",
                    "enum": ["<", "<="],
                    "default": "<=",
                    "description": "Exact comparison used for feature membership; preserve < versus <=.",
                },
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
            "matrix using the same logic as Raw Data Analysis. For normalized/log2 "
            "two-group data, limma uses one shared feature-wise NaN-aware linear-model "
            "core: finite observations are selected independently per feature without "
            "imputation, and the output records observation counts, residual degrees "
            "of freedom, fit status, and missing-value policy. "
            "Explicit test_method=voom runs native R limma-voom on raw counts using "
            "edgeR normalization and observation-weighted lmFit/eBayes; R, limma and edgeR are required."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "sheet_name": {"type": "string"},
                "table_name": {"type": "string"},
                "table_index": {"type": "integer", "description": "Zero-based logical table index."},
                "gene_col": {"type": "string"},
                "metadata_file": FILE_PATH_SCHEMA,
                "metadata_sample_col": {"type": "string"},
                "metadata_group_col": {"type": "string"},
                "continuous_covariates": {
                    "type": "array", "items": {"type": "string"},
                    "description": "Optional numeric metadata columns included in the fitted model.",
                },
                "categorical_covariates": {
                    "type": "array", "items": {"type": "string"},
                    "description": "Optional categorical metadata columns included in the fitted model.",
                },
                "standardize_covariates": {"type": "boolean", "default": True},
                "conditions": JSON_OBJECT_SCHEMA,
                "test_group": {"type": "string"},
                "control_group": {"type": "string"},
                "deseq2_fit_groups": {
                    "type": "array",
                    "items": {"type": "string"},
                    "description": (
                        "For a DESeq2 contrast, fit all listed metadata groups in one "
                        "negative-binomial model while returning the requested test_group "
                        "versus control_group result. Use the same list for repeated "
                        "time-point contrasts so size factors and dispersions share the "
                        "full model scope."
                    ),
                },
                "deseq2_joint_model_id": {
                    "type": "string",
                    "description": (
                        "Stable identifier used to reuse one fitted multi-level DESeq2 "
                        "model across repeated contrast calls in the same process."
                    ),
                },
                "rscript_path": {
                    "type": "string",
                    "description": "Optional Rscript executable for test_method=deseq2_r or voom; otherwise uses AMORA_RSCRIPT, R_HOME or PATH. Requires DESeq2 for deseq2_r, or limma and edgeR for voom.",
                },
                "deseq2_alpha": {
                    "type": "number", "exclusiveMinimum": 0, "exclusiveMaximum": 1,
                    "default": 0.05,
                    "description": "R DESeq2 results alpha for native independent filtering. Native pvalue/padj including NA are preserved.",
                },
                "deseq2_engine": {
                    "type": "string", "enum": ["r", "pydeseq2"], "default": "pydeseq2",
                    "description": "DESeq2 normalization engine for multi-group count workflows. PyDESeq2 is the default; r selects the retained R/Bioconductor DESeq2 implementation explicitly.",
                },
                "lfc_shrinkage": {
                    "type": "string",
                    "enum": [
                        "none",
                        "pydeseq2_adaptive_map",
                        "limma_predfcm_style",
                    ],
                    "default": "none",
                    "description": (
                        "Optional method-specific LFC shrinkage. Use "
                        "pydeseq2_adaptive_map with explicit test_method=pydeseq2 or "
                        "limma_predfcm_style with test_method=limma. When enabled, "
                        "canonical log2fc is shrunken while pvalue/padj remain from "
                        "the unshrunk model test. Raw effects and standard errors can "
                        "be retained in the optional model-statistics export."
                    ),
                },
                "lfc_shrinkage_adapt": {
                    "type": "boolean",
                    "default": True,
                    "description": "Estimate the PyDESeq2 prior scale from the fitted LFCs.",
                },
                "lfc_shrinkage_coefficient": {
                    "type": "string",
                    "description": (
                        "Optional explicit fitted coefficient name. Normally omitted "
                        "because it is resolved safely from test_group/control_group."
                    ),
                },
                "test_method": {
                    "type": "string",
                    "description": "Raw counts default to PyDESeq2. Bare deseq2 follows the request engine preference and otherwise means pydeseq2. Use deseq2_r for an explicit R/Bioconductor DESeq2 request.",
                    "enum": [
                        "ttest_ind",
                        "ttest_paired",
                        "anova",
                        "mannwhitneyu",
                        "wilcoxon",
                        "kruskal",
                        "deseq2",
                        "deseq2_r",
                        "pydeseq2",
                        "limma",
                        "voom",
                    ],
                },
                "voom_normalization": {"type": "string", "enum": ["TMM", "TMMwsp", "RLE", "upperquartile", "none"], "default": "TMM"},
                "voom_normalize_method": {"type": "string", "enum": ["none", "scale", "quantile", "cyclicloess"], "default": "none"},
                "voom_span": {"type": "number", "exclusiveMinimum": 0, "maximum": 1, "default": 0.5},
                "voom_adaptive_span": {"type": "boolean", "default": True, "description": "Use limma's adaptive span; overrides voom_span when enabled."},
                "voom_filter_by_expr": {"type": "boolean", "default": True},
                "voom_min_count": {"type": "number", "minimum": 0, "default": 10},
                "voom_min_total_count": {"type": "number", "minimum": 0, "default": 15},
                "voom_large_n": {"type": "number", "exclusiveMinimum": 0, "default": 10},
                "voom_min_prop": {"type": "number", "exclusiveMinimum": 0, "maximum": 1, "default": 0.7},
                "voom_robust": {"type": "boolean", "default": False, "description": "Pass robust to native limma eBayes; may require statmod."},
                "voom_trend": {"type": "boolean", "default": False, "description": "Pass trend to eBayes; normally false because voom already models the mean-variance relationship."},
                "voom_timeout": {"type": "number", "exclusiveMinimum": 0, "default": 1800},
                "omnibus_method": {"type": "string"},
                "posthoc_method": {"type": "string"},
                "do_posthoc": {"type": "boolean"},
                "reference_group": {"type": "string"},
                "group_order": {
                    "type": "array",
                    "items": {"type": "string"},
                    "description": "Optional explicit group order controlling post-hoc contrast direction, for example [1w, 2w, 4w, 8w, control].",
                },
                "metadata_strata_col": {"type": "string"},
                "combine_method": {"type": "string", "enum": ["fisher"]},
                "p_adjust_method": {
                    "type": "string",
                    "enum": ["BH", "BY"],
                },
                "output_subdir": {
                    "type": "string",
                    "description": "Optional subfolder under the Agent task directory so independent omics runs do not overwrite one another.",
                },
                "is_log2": {"type": "boolean"},
                "data_scale": {"type": "string"},
                "write_xlsx": {"type": "boolean"},
                "xlsx_row_limit": {"type": "integer"},
                "export_model_statistics": {
                    "type": "boolean",
                    "default": False,
                    "description": (
                        "Also write pvalue_model_statistics.csv with unshrunk effect, "
                        "standard error, and shrinkage audit fields for downstream "
                        "inverse-variance meta-analysis. The main pvalue_result.csv "
                        "remains compact."
                    ),
                },
                "run_pca": {
                    "type": "boolean",
                    "default": True,
                    "description": "Automatically calculate and render sample-level PCA from the full expression matrix used for differential analysis.",
                },
                "pca_required": {
                    "type": "boolean",
                    "default": True,
                    "description": "Record PCA as an unmet deliverable if automatic PCA generation fails.",
                },
                "pca_transform": {
                    "type": "string",
                    "enum": ["auto", "identity", "log2p1", "log10p1", "log1p"],
                    "default": "auto",
                },
                "pca_max_missing_fraction": {"type": "number", "default": 0.2},
                "pca_show_labels": {"type": "boolean", "default": False},
                "pca_show_ellipse": {"type": "boolean", "default": True},
                "pca_export_formats": {
                    "type": "array",
                    "items": {"type": "string", "enum": ["png", "pdf", "svg"]},
                    "default": ["png", "pdf", "svg"],
                },
                "pca_dpi": {"type": "integer", "default": 300},
            },
            "required": ["file_path"],
            "additionalProperties": True,
        },
    },
    "run_gene_os_survival": {
        "name": "run_gene_os_survival",
        "description": (
            "Calculate gene-wise overall-survival associations from a gene-by-sample "
            "expression matrix and aligned clinical metadata. Each gene is split at "
            "the cohort median (High: expression > median; Low: expression <= median), "
            "tested with the two-sided log-rank test, and adjusted across genes by BH "
            "or BY. Kaplan-Meier curve points are exported for the leading genes."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "gene_col": {"type": "string"},
                "metadata_file": FILE_PATH_SCHEMA,
                "metadata_sample_col": {"type": "string"},
                "time_col": {"type": "string"},
                "event_col": {"type": "string"},
                "p_adjust_method": {
                    "type": "string",
                    "enum": ["BH", "BY"],
                    "default": "BH",
                },
                "min_group_size": {"type": "integer", "minimum": 2, "default": 5},
                "curve_top_n": {
                    "type": "integer",
                    "minimum": 0,
                    "default": 20,
                    "description": "Number of genes ranked by raw log-rank P to include in the KM step-point table; 0 disables that table.",
                },
                "output_subdir": {"type": "string"},
                "write_xlsx": {"type": "boolean"},
                "xlsx_row_limit": {"type": "integer"},
            },
            "required": [
                "file_path",
                "metadata_file",
                "metadata_sample_col",
                "time_col",
                "event_col",
            ],
            "additionalProperties": True,
        },
    },
    "run_gene_cox_analysis": {
        "name": "run_gene_cox_analysis",
        "description": (
            "Fit gene-wise Cox proportional-hazards models from normalized expression "
            "and aligned clinical metadata. Supports univariable expression-only and "
            "multivariable covariate-adjusted models, HR per within-cohort expression SD, "
            "95% confidence intervals, model-wise BH/BY correction, and optional "
            "inverse-variance meta-analysis across independent cohorts."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "gene_col": {"type": "string"},
                "metadata_file": FILE_PATH_SCHEMA,
                "metadata_sample_col": {"type": "string"},
                "time_col": {"type": "string"},
                "event_col": {"type": "string"},
                "cohort_label": {"type": "string"},
                "cohort_definitions": {
                    "type": "array",
                    "minItems": 2,
                    "items": {
                        "type": "object",
                        "properties": {
                            "label": {"type": "string"},
                            "file_path": FILE_PATH_SCHEMA,
                            "gene_col": {"type": "string"},
                            "metadata_file": FILE_PATH_SCHEMA,
                            "metadata_sample_col": {"type": "string"},
                            "time_col": {"type": "string"},
                            "event_col": {"type": "string"},
                            "continuous_covariates": {
                                "type": "array", "items": {"type": "string"}
                            },
                            "categorical_covariates": {
                                "type": "array", "items": {"type": "string"}
                            },
                        },
                        "required": [
                            "file_path", "metadata_file", "metadata_sample_col",
                            "time_col", "event_col"
                        ],
                        "additionalProperties": True,
                    },
                    "description": (
                        "Optional two-or-more independent cohorts. Each cohort is fitted "
                        "separately; log-HR and SE are then meta-analyzed without pooling matrices."
                    ),
                },
                "cohort_result_definitions": {
                    "type": "array",
                    "minItems": 2,
                    "items": {
                        "type": "object",
                        "required": ["label", "file_path"],
                        "properties": {
                            "label": {"type": "string"},
                            "file_path": FILE_PATH_SCHEMA,
                        },
                    },
                    "description": (
                        "Optional completed cohort-specific AMORA Cox result tables. "
                        "When supplied, skip model refitting and combine/meta-analyze "
                        "their gene-wise log-HR and SE values."
                    ),
                },
                "models": {
                    "type": "array",
                    "items": {"type": "string", "enum": ["univariable", "multivariable"]},
                    "default": ["univariable"],
                    "description": (
                        "Cox model families to fit. Request multivariable only when at "
                        "least one continuous_covariate or categorical_covariate is supplied."
                    ),
                },
                "continuous_covariates": {
                    "type": "array", "items": {"type": "string"},
                    "description": "Numeric adjustment variables, such as age."
                },
                "categorical_covariates": {
                    "type": "array", "items": {"type": "string"},
                    "description": "Categorical adjustment variables, such as sex and stage."
                },
                "standardize_expression": {"type": "boolean", "default": True},
                "standardize_continuous": {"type": "boolean", "default": True},
                "min_samples": {"type": "integer", "minimum": 3, "default": 20},
                "min_events": {"type": "integer", "minimum": 1, "default": 5},
                "ties": {"type": "string", "enum": ["efron", "breslow"], "default": "efron"},
                "p_adjust_method": {"type": "string", "enum": ["BH", "BY"], "default": "BH"},
                "run_meta": {"type": "boolean", "default": True},
                "meta_method": {"type": "string", "enum": ["PM", "DL"], "default": "PM"},
                "meta_min_studies": {"type": "integer", "minimum": 2, "default": 2},
                "fdr_threshold": {"type": "number", "minimum": 0.0, "maximum": 1.0, "default": 0.05},
                "output_subdir": {"type": "string"},
                "write_xlsx": {"type": "boolean"},
            },
            "anyOf": [
                {
                    "required": [
                        "file_path", "metadata_file", "metadata_sample_col",
                        "time_col", "event_col"
                    ]
                },
                {"required": ["cohort_definitions"]},
                {"required": ["cohort_result_definitions"]},
            ],
            "additionalProperties": True,
        },
    },
    "run_joint_pca_analysis": {
        "name": "run_joint_pca_analysis",
        "description": (
            "Calculate one joint PCA coordinate system from two or more independent "
            "expression datasets. Each dataset is transformed and gene-Z-standardized "
            "independently, common genes are aligned, all samples are concatenated, and "
            "PCA is calculated once. Never overlays independently calculated PCA scores."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "dataset_definitions": {
                    "type": "array",
                    "minItems": 2,
                    "items": {
                        "type": "object",
                        "properties": {
                            "dataset_label": {"type": "string"},
                            "file_path": FILE_PATH_SCHEMA,
                            "gene_col": {"type": "string"},
                            "conditions": JSON_OBJECT_SCHEMA,
                            "metadata_file": FILE_PATH_SCHEMA,
                            "metadata_sample_col": {"type": "string"},
                            "metadata_group_col": {"type": "string"},
                            "data_scale": {"type": "string"},
                            "omics_type": {"type": "string"},
                            "is_log2": {"type": "boolean"},
                            "pca_transform": {
                                "type": "string",
                                "enum": ["auto", "identity", "log2p1", "log10p1", "log1p"],
                            },
                        },
                        "required": ["dataset_label", "file_path"],
                        "additionalProperties": True,
                    },
                },
                "max_missing_fraction": {"type": "number", "default": 0.2},
                "min_common_features": {"type": "integer", "default": 2},
                "allow_cross_omics_joint": {
                    "type": "boolean",
                    "default": False,
                    "description": "Expert override only. Ordinary joint PCA should use compatible feature/omics spaces.",
                },
                "show_labels": {"type": "boolean", "default": False},
                "show_ellipse": {"type": "boolean", "default": True},
                "title": {"type": "string"},
                "colors": {"type": "array", "items": {"type": "string"}},
                "export_formats": {
                    "type": "array",
                    "items": {"type": "string", "enum": ["png", "pdf", "svg"]},
                    "default": ["png", "pdf", "svg"],
                },
                "dpi": {"type": "integer", "default": 300},
                "output_subdir": {"type": "string"},
            },
            "required": ["dataset_definitions"],
            "additionalProperties": True,
        },
    },
    "run_robust_rank_aggregation": {
        "name": "run_robust_rank_aggregation",
        "description": (
            "Aggregate two or more ranked evidence lists with the standard unweighted "
            "RobustRankAggreg RRA statistic. It reproduces the R package's beta "
            "order-statistic score and default approximate correction, reports optional "
            "exact correction only when explicitly requested, and adds BH adjustment as "
            "a separate result column. Rankings may be score columns in one wide table "
            "or ordered lists from multiple tables."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": {
                    **FILE_PATH_SCHEMA,
                    "description": "One wide table containing the item identifier and two or more ranking columns.",
                },
                "file_paths": {
                    **FILE_PATH_SCHEMA,
                    "description": "Two or more files, each representing one ordered ranking list.",
                },
                "item_col": {
                    "type": "string",
                    "description": "Item identifier column, for example gene or gene_name. Defaults to the first column.",
                },
                "rank_columns": {
                    "type": "array",
                    "minItems": 2,
                    "items": {"type": "string"},
                    "description": "Two or more numeric score/rank columns in file_path.",
                },
                "rank_directions": {
                    "oneOf": [
                        {
                            "type": "object",
                            "additionalProperties": {
                                "type": "string",
                                "enum": ["ascending", "descending", "asc", "desc"],
                            },
                        },
                        {
                            "type": "array",
                            "items": {
                                "type": "string",
                                "enum": ["ascending", "descending", "asc", "desc"],
                            },
                        },
                    ],
                    "description": "Per-column direction. Ascending means lower values rank first.",
                },
                "ranking_definitions": {
                    "type": "array",
                    "minItems": 2,
                    "items": {
                        "type": "object",
                        "properties": {
                            "file_path": FILE_PATH_SCHEMA,
                            "list_name": {"type": "string"},
                            "item_col": {"type": "string"},
                            "score_col": {"type": ["string", "null"]},
                            "ascending": {"type": "boolean", "default": True},
                            "sheet_name": {"type": "string"},
                            "table_name": {"type": "string"},
                            "table_index": {"type": "integer", "minimum": 0},
                        },
                        "required": ["file_path"],
                        "additionalProperties": False,
                    },
                    "description": (
                        "Advanced bindings for one ranking per table. If score_col is omitted, "
                        "the physical row order is treated as best-to-worst."
                    ),
                },
                "score_col": {
                    "type": ["string", "null"],
                    "description": "Shared score column for file_paths; omit to use existing row order.",
                },
                "ascending": {
                    "type": "boolean",
                    "default": True,
                    "description": "For score_col, true ranks lower values first and false ranks higher values first.",
                },
                "dataset_labels": {
                    "oneOf": [
                        {"type": "array", "items": {"type": "string"}},
                        {"type": "string"},
                    ]
                },
                "universe_size": {
                    "type": ["integer", "null"],
                    "minimum": 1,
                    "description": (
                        "Total rankable candidate count N. This strongly affects partial-list RRA; "
                        "omit only when the union of observed items is the defensible universe."
                    ),
                },
                "missing_policy": {
                    "type": "string",
                    "enum": ["bottom", "structural_na"],
                    "default": "bottom",
                    "description": (
                        "bottom treats missing items as omitted from a partial top list; "
                        "structural_na ignores genuine platform-coverage absence."
                    ),
                },
                "tie_method": {
                    "type": "string",
                    "enum": ["min", "average", "dense", "first", "max"],
                    "default": "min",
                },
                "exact": {
                    "type": "boolean",
                    "default": False,
                    "description": "Advanced, numerically unstable exact correction from the R package.",
                },
                "fdr_threshold": {
                    "type": "number",
                    "minimum": 0.0,
                    "maximum": 1.0,
                    "default": 0.05,
                },
                "output_subdir": {"type": "string"},
                "write_xlsx": {"type": "boolean", "default": False},
                "xlsx_row_limit": {"type": "integer", "minimum": 0, "default": 12000},
            },
            "anyOf": [
                {"required": ["file_path", "rank_columns"]},
                {"required": ["file_paths"]},
                {"required": ["ranking_definitions"]},
            ],
            "additionalProperties": True,
        },
    },
    "combine_differential_pvalues": {
        "name": "combine_differential_pvalues",
        "description": (
            "Combine gene-aligned raw p-values from two or more already computed "
            "differential-result tables with Fisher's method, then apply BH or BY "
            "multiple-testing correction. This tool does not rerun differential "
            "expression and does not treat adjusted p-values/FDR as raw p-values. "
            "When every input also has a log2 effect column, it reports descriptive "
            "mean log2FC and direction consistency; this is not an effect-size meta-analysis."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_paths": {
                    **FILE_PATH_SCHEMA,
                    "description": (
                        "Two or more differential-result table paths, a semicolon-separated "
                        "path string, or ATTACHED_FILE/SELECTED_SOURCES."
                    ),
                },
                "dataset_labels": {
                    "oneOf": [
                        {"type": "array", "items": {"type": "string"}},
                        {"type": "string"},
                    ],
                    "description": "Optional unique labels in the same order as file_paths.",
                },
                "result_definitions": {
                    "type": "array",
                    "minItems": 2,
                    "items": {
                        "type": "object",
                        "properties": {
                            "file_path": FILE_PATH_SCHEMA,
                            "dataset_label": {"type": "string"},
                            "sheet_name": {"type": "string"},
                            "table_name": {"type": "string"},
                            "table_index": {"type": "integer", "minimum": 0},
                            "gene_col": {"type": "string"},
                            "pvalue_col": {
                                "type": "string",
                                "description": "Raw/nominal p-value column; adjusted p-value or FDR columns are rejected.",
                            },
                            "effect_col": {
                                "type": ["string", "null"],
                                "description": "Optional log2 effect column used only for descriptive direction consistency.",
                            },
                        },
                        "required": ["file_path"],
                        "additionalProperties": False,
                    },
                    "description": (
                        "Advanced per-table bindings. Use this instead of file_paths when "
                        "worksheets or column names differ among input tables."
                    ),
                },
                "gene_col": {"type": "string", "description": "Shared gene identifier column override."},
                "pvalue_col": {
                    "type": "string",
                    "description": "Shared raw/nominal p-value column override; adjusted p-value/FDR columns are rejected.",
                },
                "effect_col": {
                    "type": ["string", "null"],
                    "description": "Shared log2 effect column override for descriptive direction auditing.",
                },
                "p_adjust_method": {"type": "string", "enum": ["BH", "BY"], "default": "BH"},
                "require_all": {
                    "type": "boolean",
                    "default": True,
                    "description": "Require a valid raw p-value from every dataset for a gene.",
                },
                "min_valid_results": {
                    "type": "integer",
                    "minimum": 2,
                    "description": "Minimum valid input p-values per gene when require_all=false; defaults to 2.",
                },
                "fdr_threshold": {"type": "number", "minimum": 0.0, "maximum": 1.0, "default": 0.05},
                "output_subdir": {
                    "type": "string",
                    "description": "Optional subfolder under the Agent task directory.",
                },
                "write_xlsx": {"type": "boolean"},
                "xlsx_row_limit": {"type": "integer", "minimum": 0, "default": 12000},
            },
            "anyOf": [
                {"required": ["file_paths"]},
                {"required": ["result_definitions"]},
            ],
            "additionalProperties": True,
        },
    },
    "meta_analyze_differential_results": {
        "name": "meta_analyze_differential_results",
        "description": (
            "Meta-analyze feature-aligned differential results from two or more independent "
            "datasets measuring the same omics layer and the same contrast direction. The "
            "primary analysis uses inverse-variance fixed and random effects from statsmodels "
            "with Paule-Mandel by default. Raw p-values additionally receive SciPy Fisher and "
            "direction-preserving signed Stouffer summaries. Inputs must contain an unshrunk "
            "effect estimate and its standard error on a common scale; adjusted p-values/FDR "
            "are not valid p-value-combination inputs. This tool combines differential-result "
            "tables and does not pool raw expression matrices or correct batch effects. It "
            "grades evidence conservatively: two-study results are limited/conflicting and "
            "cannot enter the high-confidence direction-concordant output."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_paths": {
                    **FILE_PATH_SCHEMA,
                    "description": (
                        "Two or more same-omics differential-result table paths, a semicolon-separated "
                        "path string, or ATTACHED_FILE/SELECTED_SOURCES."
                    ),
                },
                "dataset_labels": {
                    "oneOf": [
                        {"type": "array", "items": {"type": "string"}},
                        {"type": "string"},
                    ],
                    "description": "Optional unique study labels in file_paths order.",
                },
                "result_definitions": {
                    "type": "array",
                    "minItems": 2,
                    "items": {
                        "type": "object",
                        "properties": {
                            "file_path": FILE_PATH_SCHEMA,
                            "dataset_label": {"type": "string"},
                            "omics_type": {
                                "type": ["string", "null"],
                                "description": "Declared omics layer for same-omics validation, for example transcriptomics or proteomics.",
                            },
                            "sheet_name": {"type": "string"},
                            "table_name": {"type": "string"},
                            "table_index": {"type": "integer", "minimum": 0},
                            "gene_col": {"type": "string"},
                            "effect_col": {
                                "type": "string",
                                "description": "Unshrunk effect estimate on the common meta-analysis scale.",
                            },
                            "se_col": {
                                "type": "string",
                                "description": "Standard error of effect_col; must be strictly positive when present.",
                            },
                            "pvalue_col": {
                                "type": ["string", "null"],
                                "description": "Optional raw/nominal p-value column; padj/FDR columns are rejected.",
                            },
                            "sample_size_col": {
                                "type": ["string", "null"],
                                "description": "Optional per-feature total sample size used as sqrt(n) Stouffer weight.",
                            },
                            "sample_size": {
                                "type": ["number", "null"],
                                "exclusiveMinimum": 0,
                                "description": "Optional dataset-level total sample size used when no sample_size_col exists.",
                            },
                            "effect_multiplier": {
                                "type": "number",
                                "enum": [-1, 1],
                                "default": 1,
                                "description": "Set -1 only to reverse a table whose contrast is opposite to the target contrast.",
                            },
                        },
                        "required": ["file_path"],
                        "additionalProperties": False,
                    },
                    "description": "Per-table bindings for heterogeneous worksheet or column names.",
                },
                "gene_col": {"type": "string", "description": "Shared feature identifier column override."},
                "effect_col": {"type": "string", "description": "Shared unshrunk effect column override."},
                "se_col": {"type": "string", "description": "Shared standard-error column override."},
                "pvalue_col": {
                    "type": ["string", "null"],
                    "description": "Shared raw p-value column override. Set null to omit p-value summaries.",
                },
                "sample_size_col": {"type": ["string", "null"]},
                "omics_type": {
                    "type": ["string", "null"],
                    "description": (
                        "Shared omics layer declaration. It is required unless every result_definition "
                        "declares a layer; explicitly different layers are rejected."
                    ),
                },
                "independence_status": {
                    "type": "string",
                    "enum": ["confirmed", "assumed", "unknown", "overlapping"],
                    "default": "unknown",
                    "description": (
                        "Whether the datasets contain independent samples. overlapping is rejected; "
                        "unknown/assumed are retained with a warning in the audit record."
                    ),
                },
                "effect_metric": {
                    "type": "string",
                    "default": "log2fc",
                    "description": "Audited common effect scale, for example log2fc, hedges_g, or fisher_z.",
                },
                "target_contrast": {
                    "type": "string",
                    "description": "Audited effect direction, for example Disease_vs_Control.",
                },
                "random_effect_method": {
                    "type": "string",
                    "enum": ["PM", "DL"],
                    "default": "PM",
                    "description": "Paule-Mandel is recommended; DL is provided as a sensitivity analysis.",
                },
                "p_adjust_method": {"type": "string", "enum": ["BH", "BY"], "default": "BH"},
                "primary_pvalue": {
                    "type": "string",
                    "enum": ["random", "random_hksj", "fixed"],
                    "default": "random",
                    "description": (
                        "Effect-size result used for significance filtering and primary FDR. "
                        "Fisher and signed Stouffer remain auxiliary evidence only."
                    ),
                },
                "require_all": {
                    "type": "boolean",
                    "default": False,
                    "description": "Require effect and SE from every input dataset for a feature.",
                },
                "min_valid_results": {
                    "type": "integer",
                    "minimum": 2,
                    "description": "Minimum valid datasets per feature; defaults to 2.",
                },
                "fdr_threshold": {"type": "number", "minimum": 0.0, "maximum": 1.0, "default": 0.05},
                "output_subdir": {"type": "string"},
                "write_xlsx": {"type": "boolean"},
                "xlsx_row_limit": {"type": "integer", "minimum": 0, "default": 12000},
            },
            "anyOf": [
                {"required": ["file_paths"]},
                {"required": ["result_definitions"]},
            ],
            "additionalProperties": True,
        },
    },
    "run_rna_protein_spearman": {
        "name": "run_rna_protein_spearman",
        "description": (
            "Calculate sample-wise and gene-wise RNA-protein Spearman correlations and draw "
            "Supplementary Figure S3A/B-style figures. Accepts either one long table containing "
            "gene, sample, group, RNA, and protein columns, or separate RNA/protein wide matrices "
            "plus sample metadata. For paper-compatible sample-wise correlations, RNA is centered "
            "by each gene's median across all selected samples and group-specific strict missingness "
            "filters are used. It calculates raw p-values "
            "and group-wise Benjamini-Hochberg FDR, draws the sample correlation density panel and "
            "paired group scatter grid, and exports one paired scatter figure per selected gene."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "input_format": {
                    "type": "string",
                    "enum": ["auto", "long", "wide"],
                    "default": "auto",
                    "description": "auto uses long mode when file_path is supplied; otherwise it uses wide mode.",
                },
                "file_path": {
                    **FILE_PATH_SCHEMA,
                    "description": "Long-format table with one gene-sample row and RNA/protein value columns.",
                },
                "rna_file": {
                    **FILE_PATH_SCHEMA,
                    "description": "Wide RNA matrix with genes in rows and samples in columns.",
                },
                "protein_file": {
                    **FILE_PATH_SCHEMA,
                    "description": "Wide protein matrix with genes in rows and samples in columns.",
                },
                "metadata_file": {
                    **FILE_PATH_SCHEMA,
                    "description": "Sample metadata for wide mode; must contain sample and group columns.",
                },
                "sheet_name": {"type": "string", "description": "Worksheet for long-format file_path."},
                "rna_sheet_name": {"type": "string"},
                "protein_sheet_name": {"type": "string"},
                "metadata_sheet_name": {"type": "string"},
                "gene_col": {"type": "string", "description": "Gene column in long mode."},
                "sample_col": {"type": "string", "description": "Sample column in long mode."},
                "group_col": {"type": "string", "description": "Group column in long mode."},
                "pair_col": {"type": "string", "description": "Optional patient/pair column in long mode."},
                "rna_col": {"type": "string", "description": "RNA expression column in long mode."},
                "protein_col": {"type": "string", "description": "Protein expression column in long mode."},
                "rna_gene_col": {"type": "string", "description": "Gene identifier column in the wide RNA matrix."},
                "protein_gene_col": {"type": "string", "description": "Gene identifier column in the wide protein matrix."},
                "metadata_sample_col": {"type": "string"},
                "metadata_group_col": {"type": "string"},
                "metadata_pair_col": {"type": "string"},
                "group_a": {"type": "string", "default": "Tumor"},
                "group_b": {"type": "string", "default": "NAT"},
                "paired_only": {
                    "type": "boolean",
                    "default": False,
                    "description": "Keep only pair IDs represented in both groups; requires pair_col/metadata_pair_col.",
                },
                "gene_match_case_sensitive": {"type": "boolean", "default": False},
                "max_missing_fraction": {
                    "type": "number",
                    "minimum": 0.0,
                    "exclusiveMaximum": 1.0,
                    "default": 0.5,
                    "description": "A shared gene must not exceed this missing fraction in either omic.",
                },
                "min_pairs_sample": {"type": "integer", "minimum": 3, "default": 10},
                "min_pairs_gene": {"type": "integer", "minimum": 3, "default": 5},
                "fdr_threshold": {"type": "number", "exclusiveMinimum": 0.0, "maximum": 1.0, "default": 0.01},
                "paper_sfig3_mode": {
                    "type": "boolean",
                    "default": False,
                    "description": "Force the published CPTAC LUAD Figure S3A/B settings, fixed 24-gene order, and post-run numerical validation.",
                },
                "samplewise_rna_centering": {
                    "type": "string",
                    "enum": ["global_gene_median", "none"],
                    "default": "global_gene_median",
                    "description": "Panel A RNA transform. global_gene_median subtracts each gene's median across all selected samples, matching Figure S3A.",
                },
                "panel_b_rna_centering": {
                    "type": "string",
                    "enum": ["global_gene_median", "none"],
                    "default": "none",
                    "description": "Panel B x-axis RNA transform. Paper S3 mode forces global_gene_median and preserves raw RNA values in the exported point table.",
                },
                "samplewise_group_missing_filter": {
                    "type": "boolean",
                    "default": True,
                    "description": "Evaluate the Panel A RNA/protein missingness threshold independently within each group.",
                },
                "samplewise_missing_strict": {
                    "type": "boolean",
                    "default": True,
                    "description": "Use missing fraction strictly less than max_missing_fraction for Panel A, matching the paper.",
                },
                "selected_genes": {
                    "oneOf": [
                        {"type": "array", "items": {"type": "string"}},
                        {"type": "string"},
                    ],
                    "description": "Optional explicit Panel B gene order. When omitted, genes are selected from the correlation comparison.",
                },
                "selection_mode": {
                    "type": "string",
                    "enum": ["opposite_direction", "positive_in_group_a_negative_in_group_b", "largest_delta"],
                    "default": "opposite_direction",
                },
                "significance_scope": {
                    "type": "string",
                    "enum": ["both", "either", "none"],
                    "default": "either",
                    "description": "Require BH FDR significance in both groups, either group, or neither before automatic ranking.",
                },
                "max_genes": {"type": "integer", "minimum": 1, "maximum": 100, "default": 24},
                "annotation_file": {
                    **FILE_PATH_SCHEMA,
                    "description": "Optional gene/category/color table for the Panel B annotation strips and legend.",
                },
                "annotation_sheet_name": {"type": "string"},
                "annotation_gene_col": {"type": "string"},
                "annotation_category_col": {"type": "string"},
                "annotation_color_col": {"type": "string"},
                "group_a_color": {"type": "string", "default": "#EC4A96"},
                "group_b_color": {"type": "string", "default": "#16B7D8"},
                "genes_per_row": {"type": "integer", "minimum": 1, "maximum": 8, "default": 4},
                "export_formats": {
                    "type": "array",
                    "items": {"type": "string", "enum": ["png", "pdf", "svg"]},
                    "default": ["png", "pdf", "svg"],
                },
                "dpi": {"type": "integer", "minimum": 72, "maximum": 1200, "default": 300},
                "title_prefix": {"type": "string", "default": "RNA-protein Spearman correlation"},
            },
            "additionalProperties": True,
        },
    },
    "integrate_multiomics_results": {
        "name": "integrate_multiomics_results",
        "description": (
            "Integrate independently computed transcriptome, proteome, PTM, epigenome, and metabolome differential-result tables, "
            "preserve measured metabolite identities while using HMDB/KEGG mappings as annotations, "
            "and automatically generate the standard feature- and pathway-level multi-omics figures."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "file_paths": FILE_PATH_SCHEMA,
                "input_files": FILE_PATH_SCHEMA,
                "mapping_file": FILE_PATH_SCHEMA,
                "species": {
                    "type": "string",
                    "default": "Rat",
                    "description": "Species resource used for gene-level common-pathway annotation during integration.",
                },
                "omics_type_by_file": {
                    "type": "object",
                    "additionalProperties": {
                        "type": "string",
                        "enum": [
                            "transcriptome", "proteome", "acetylome",
                            "phosphoproteome", "ubiquitinome", "atac",
                            "methylation", "metabolome"
                        ],
                    },
                    "description": "Explicit result-file path to omics-layer mapping; recommended when result basenames are identical.",
                },
                "dataset_label_by_file": {
                    "type": "object",
                    "additionalProperties": {"type": "string"},
                    "description": (
                        "Optional result-file to dataset/condition label mapping. Unlike omics_type, "
                        "these labels remain separate heatmap columns, including multiple files from the same omics layer."
                    ),
                },
                "dataset_labels": {
                    "type": "array",
                    "items": {"type": "string"},
                    "description": "One dataset label per feature result file, in input order.",
                },
                "intersection_mode": {
                    "type": "string",
                    "enum": ["ranked", "all", "at_least_k", "union"],
                    "default": "ranked",
                    "description": (
                        "Feature/pathway heatmap row rule. Use all for a strict all-dataset intersection; "
                        "at_least_k with intersection_min_datasets for K-of-N; union for any dataset; "
                        "ranked preserves the existing cross-omics ranked overview."
                    ),
                },
                "intersection_basis": {
                    "type": "string",
                    "enum": ["candidate", "significant", "observed"],
                    "default": "candidate",
                    "description": "Membership definition used before calculating the feature intersection.",
                },
                "intersection_min_datasets": {
                    "type": "integer",
                    "minimum": 2,
                    "description": "Required K when intersection_mode is at_least_k.",
                },
                "intersection_required_datasets": {
                    "oneOf": [
                        {"type": "string"},
                        {"type": "array", "items": {"type": "string"}},
                    ],
                    "description": "Optional dataset labels/files defining the feature-intersection universe; defaults to all feature inputs.",
                },
                "pathway_result_files": {
                    **FILE_PATH_SCHEMA,
                    "description": "Optional independent GSEA-style pathway result tables with Term, NES, and p/FDR columns.",
                },
                "pathway_omics_type_by_file": {
                    "type": "object",
                    "additionalProperties": {"type": "string"},
                },
                "pathway_dataset_label_by_file": {
                    "type": "object",
                    "additionalProperties": {"type": "string"},
                    "description": "Optional pathway-result file to dataset label mapping for NES heatmap columns.",
                },
                "pathway_dataset_labels": {
                    "type": "array",
                    "items": {"type": "string"},
                    "description": "One dataset label per pathway result file, in input order.",
                },
                "pathway_intersection_basis": {
                    "type": "string",
                    "enum": ["candidate", "significant", "observed"],
                    "description": "Optional pathway membership rule; GSEA pathway intersections should normally use significant.",
                },
                "pathway_intersection_required_datasets": {
                    "oneOf": [
                        {"type": "string"},
                        {"type": "array", "items": {"type": "string"}},
                    ],
                    "description": "Optional dataset labels/files defining the pathway-intersection universe.",
                },
                "pvalue_threshold": {"type": "number", "default": 0.05},
                "significance_col": {
                    "type": "string",
                    "enum": ["auto", "pvalue", "padj"],
                    "default": "auto",
                    "description": (
                        "Significance semantics for feature membership. Use pvalue for an explicit "
                        "raw-P request, padj for adjusted P/FDR, or auto to prefer padj."
                    ),
                },
                "significance_operator": {
                    "type": "string",
                    "enum": ["<", "<="],
                    "default": "<=",
                    "description": "Exact comparison used for feature membership; preserve < versus <=.",
                },
                "log2fc_threshold": {"type": "number", "default": 1.0},
                "max_network_features": {"type": "integer", "default": 300},
                "prefix": {"type": "string", "default": "multiomics"},
                "generate_figures": {"type": "boolean", "default": True},
                "multiomics_figure_formats": {
                    "type": "array",
                    "items": {"type": "string", "enum": ["png", "pdf", "svg"]},
                    "default": ["png", "pdf"],
                },
                "multiomics_priority_top_n": {"type": "integer", "default": 25},
                "multiomics_heatmap_top_n": {"type": "integer", "default": 30},
                "multiomics_pathway_priority_top_n": {"type": "integer", "default": 25},
                "multiomics_pathway_heatmap_top_n": {"type": "integer", "default": 30},
            },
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
                "selection_mode": {
                    "type": "string",
                    "enum": ["none", "adjusted", "nominal", "any_stratum", "top_n"],
                    "default": "none",
                    "description": "Optional input-row selection before every disease/KEGG/GO/Reactome query. 'none' preserves the complete supplied list.",
                },
                "selection_column": {
                    "type": "string",
                    "description": "Optional statistic/ranking column; omit for automatic padj/pvalue detection.",
                },
                "selection_threshold": {"type": "number", "default": 0.05},
                "selection_top_n": {"type": "integer", "default": 500, "minimum": 1},
                "species": {"type": "string", "default": "Human"},
                "disease_filter": {"type": "string"},
                "include_pathways": {"type": "boolean", "default": True},
                "include_go": {"type": "boolean", "default": True, "description": "Also call the software built-in GO annotation query and export gene_go_mapping.csv/gmt."},
                "include_reactome": {"type": "boolean", "default": False, "description": "Also submit the genes to the official Reactome Analysis Service; falls back to the bundled Reactome GMT when the API is unavailable."},
                "reactome_project_to_human": {
                    "type": "boolean",
                    "description": "For non-human genes, false returns inferred native-species pathways (for rat: R-RNO-*); true explicitly projects orthologs to Human pathways (R-HSA-*). Rat defaults to false.",
                },
                "reactome_page_size": {"type": "integer", "default": 100, "minimum": 1, "maximum": 500},
                "resource_requirements": {
                    "type": "array",
                    "items": {"type": "object", "additionalProperties": True},
                    "description": "Structured database/version requirements. Exact-release gaps default to continue_with_warning unless strict fallback is explicitly disabled.",
                },
                "requested_resource_version": {"type": "string", "description": "Optional requested release for the primary pathway resource."},
                "allow_resource_version_fallback": {"type": "boolean", "default": True},
            },
            "additionalProperties": True,
        },
    },
    "read_text_files": {
        "name": "read_text_files",
        "description": (
            "Read every selected text file as a file-level batch. Accepts explicit files or directories, "
            "supports a bounded glob and optional recursion, and reports requested/read/failed counts so "
            "an all/every/each request cannot silently collapse to the first file. Answer keys remain excluded."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_paths": FILE_PATH_SCHEMA,
                "pattern": {"type": "string", "default": "*.txt"},
                "recursive": {"type": "boolean", "default": False},
                "per_file_max_chars": {"type": "integer", "default": 20000},
                "total_context_budget": {"type": "integer", "default": 80000},
                "source_bindings": {
                    "type": "array",
                    "items": {"type": "object", "additionalProperties": True},
                    "description": "Optional resolved file-role bindings from understand_user_request.",
                },
            },
            "required": ["file_paths"],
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
                "project_to_human": {
                    "type": "boolean",
                    "description": "For rat, false queries native R-RNO pathways and is the default; true explicitly projects orthologs to Human R-HSA pathways.",
                },
                "include_disease": {"type": "boolean", "default": True},
                "include_interactors": {"type": "boolean", "default": False},
                "page_size": {"type": "integer", "default": 100, "minimum": 1, "maximum": 500},
                "page": {"type": "integer", "default": 1, "minimum": 1},
                "pvalue": {"type": "number", "default": 1.0, "minimum": 0.0, "maximum": 1.0},
                "timeout": {"type": "number", "default": 30.0, "minimum": 5.0, "maximum": 120.0},
                "fallback_local": {"type": "boolean", "default": True},
                "resource_requirements": {
                    "type": "array",
                    "items": {"type": "object", "additionalProperties": True},
                    "description": "Structured Reactome release requirements; unavailable exact releases may continue with an explicit final warning.",
                },
                "requested_resource_version": {"type": "string"},
                "allow_resource_version_fallback": {"type": "boolean", "default": True},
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
                "reactome_project_to_human": {
                    "type": "boolean",
                    "description": "For rat, false queries native R-RNO pathways and true explicitly projects to Human R-HSA pathways.",
                },
                "reactome_page_size": {"type": "integer", "default": 100, "minimum": 1, "maximum": 500},
                "resource_requirements": {
                    "type": "array",
                    "items": {"type": "object", "additionalProperties": True},
                },
                "requested_resource_version": {"type": "string"},
                "allow_resource_version_fallback": {"type": "boolean", "default": True},
            },
            "required": ["gene"],
            "additionalProperties": True,
        },
    },
    "run_pathway_enrichment": {
        "name": "run_pathway_enrichment",
        "description": (
            "Run pathway enrichment from a differential-expression table. GSEA uses the complete ranked table; "
            "ORA can derive a foreground from a user-selected raw P or adjusted P/FDR column, or use every row "
            "of an already screened list when filtering is disabled and an explicit larger background is supplied."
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
                        "bundled human Reactome V97 GMT, GO/Gene Ontology uses the selected species, "
                        "and an omitted value defaults to the selected species KEGG resource."
                    ),
                },
                "species": {
                    "type": "string",
                    "description": "Species used for native KEGG and GO resources, for example Rat, Rattus norvegicus, or rno.",
                    "default": "Human",
                },
                "include_go": {"type": "boolean", "default": False, "description": "When true and no gmt_file is supplied, use the bundled local GO GMT for enrichment, falling back to the built-in GO query if needed."},
                "resource_requirements": {
                    "type": "array",
                    "items": {"type": "object", "additionalProperties": True},
                    "description": "Structured gene-set database/version requirements propagated from requirement understanding.",
                },
                "requested_resource_version": {"type": "string", "description": "Requested release for the selected KEGG, GO, Reactome, MSigDB, or custom resource."},
                "allow_resource_version_fallback": {"type": "boolean", "default": True, "description": "Continue with an available version and emit a final warning when exact-version provenance does not match."},
                "output_subdir": {"type": "string", "description": "Optional subfolder under the task output directory. Use this when running multiple enrichments in one task so KEGG and GO files do not overwrite each other."},
                "method": {"type": "string", "enum": ["gsea", "ora", "both", "gsva"], "default": "gsea"},
                "input_role": {
                    "type": "string",
                    "enum": ["full_de_result", "ranked_list", "foreground_list"],
                    "default": "full_de_result",
                    "description": (
                        "Use full_de_result for automatic GSEA ranking and ORA foreground/background derivation. "
                        "GSEA rejects threshold-filtered foreground_list input unless a complete full_de_file is available. "
                        "For ORA on an already screened foreground_list, set apply_gene_filter=false and supply a larger background_file."
                    ),
                },
                "gene_col": {"type": "string"},
                "rank_col": {"type": "string", "description": "Continuous statistic used to rank all valid genes for GSEA."},
                "log2fc_col": {"type": "string"},
                "padj_col": {"type": "string"},
                "pvalue_col": {"type": "string"},
                "significance_col": {
                    "type": "string",
                    "description": "Explicit raw P-value or adjusted P/FDR column used to derive the ORA foreground when apply_gene_filter=true.",
                },
                "significance_type": {
                    "type": "string",
                    "enum": ["pvalue", "padj"],
                    "description": "Choose raw pvalue or adjusted padj/FDR when significance_col is omitted.",
                },
                "significance_policy": {
                    "type": "object",
                    "description": "Question-directed ORA selection. Explicit constraints are never relaxed; prefer_bh uses BH<0.05, then raw p<0.05, then all candidates while preserving effect/expression constraints. mode=none applies no significance cutoff.",
                    "properties": {
                        "mode": {"type": "string", "enum": ["explicit", "prefer_bh", "none"]},
                        "scope": {"type": "string", "enum": ["gene", "pathway"]},
                        "default_threshold": {"type": "number"},
                        "constraints": {"type": "array", "items": {"type": "object"}},
                    },
                },
                "significance_threshold": {
                    "type": "number",
                    "default": 0.05,
                    "description": "Threshold applied to the selected ORA significance column.",
                },
                "apply_gene_filter": {
                    "type": "boolean",
                    "default": True,
                    "description": (
                        "When true, derive the ORA foreground from the selected P/FDR column and optional |log2FC| threshold. "
                        "When false, use all input rows as foreground; Direction=all requires a larger custom background_file."
                    ),
                },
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
                "generate_figures": {
                    "type": "boolean",
                    "default": True,
                    "description": "Set false to save enrichment statistics and audit files without rendering figures.",
                },
                "include_nonsignificant_targets": {
                    "type": "boolean",
                    "default": True,
                    "description": "Keep explicitly requested pathways in targeted figures even when FDR exceeds the display threshold.",
                },
                "redundancy_method": {
                    "type": "string",
                    "enum": ["none", "auto", "wang", "gene_overlap"],
                    "default": "none",
                    "description": (
                        "Optional post-enrichment redundancy reduction. The default none preserves the "
                        "complete original result. auto uses Wang semantic similarity for GO and gene "
                        "overlap for KEGG/Reactome/custom collections."
                    ),
                },
                "redundancy_scope": {
                    "type": "string",
                    "enum": ["significant", "all"],
                    "default": "significant",
                    "description": "Apply optional redundancy reduction to filtered significant pathways or all tested pathways.",
                },
                "redundancy_similarity_cutoff": {
                    "type": "number",
                    "minimum": 0,
                    "maximum": 1,
                    "default": 0.7,
                    "description": "Wang similarity cutoff; pairs are redundant only when similarity is strictly greater than this value.",
                },
                "redundancy_gene_basis": {
                    "type": "string",
                    "enum": ["auto", "leading_edge", "hit_genes", "matched_genes", "all_pathway_members"],
                    "default": "auto",
                    "description": "Gene evidence used by gene-overlap reduction. auto uses GSEA leading edge and ORA hit genes.",
                },
                "redundancy_jaccard_cutoff": {
                    "type": "number",
                    "minimum": 0,
                    "maximum": 1,
                    "default": 0.25,
                },
                "redundancy_overlap_cutoff": {
                    "type": "number",
                    "minimum": 0,
                    "maximum": 1,
                    "default": 0.5,
                },
                "redundancy_min_shared_genes": {
                    "type": "integer",
                    "minimum": 1,
                    "default": 3,
                },
                "redundancy_group_by_direction": {
                    "type": "boolean",
                    "default": True,
                    "description": "Never merge positive/negative GSEA or up/down ORA results when enabled.",
                },
                "redundancy_use_for_plots": {
                    "type": "boolean",
                    "default": True,
                    "description": "When optional reduction is enabled, use representatives for overview plots while preserving raw files.",
                },
                "title": {"type": "string"},
            },
            "required": ["file_path"],
            "additionalProperties": True,
        },
    },
    "run_pathway_crosstalk": {
        "name": "run_pathway_crosstalk",
        "description": (
            "Calculate cross-dataset pathway crosstalk from paired GSEA and "
            "differential-expression results. Retains significant GSEA leading-edge "
            "genes that also pass an optional gene-level raw-P or adjusted-P filter, "
            "requires configurable dataset and pathway support, and scores each gene "
            "as sum[-log10(pathway FDR + epsilon)] across unique gene-pathway-dataset rows."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "dataset_definitions": {
                    "type": "array",
                    "minItems": 2,
                    "items": {
                        "type": "object",
                        "properties": {
                            "label": {"type": "string"},
                            "gsea_file": FILE_PATH_SCHEMA,
                            "de_file": FILE_PATH_SCHEMA,
                        },
                        "required": ["label", "gsea_file"],
                        "additionalProperties": True,
                    },
                    "description": (
                        "Two or more independent datasets. With gene filtering enabled, "
                        "each GSEA file must have its paired differential-result file."
                    ),
                },
                "evidence_file": {
                    **FILE_PATH_SCHEMA,
                    "description": (
                        "Optional prebuilt long evidence table with gene, pathway, dataset, "
                        "and pathway_fdr. Use instead of dataset_definitions."
                    ),
                },
                "pathway_selection_file": {
                    **FILE_PATH_SCHEMA,
                    "description": "Optional common-pathway/intersection table restricting eligible pathways.",
                },
                "pathway_fdr_threshold": {"type": "number", "minimum": 0.0, "maximum": 1.0, "default": 0.05},
                "gene_significance_mode": {
                    "type": "string", "enum": ["adjusted", "raw", "none"], "default": "adjusted"
                },
                "gene_significance_threshold": {"type": "number", "minimum": 0.0, "maximum": 1.0, "default": 0.05},
                "min_dataset_support": {
                    "type": "integer", "minimum": 1,
                    "description": "Defaults to all supplied datasets; use 2 for at-least-two-dataset support."
                },
                "expected_dataset_count": {
                    "type": "integer", "minimum": 1,
                    "description": "Required only when a prebuilt evidence file omits a dataset entirely."
                },
                "min_common_pathways": {
                    "type": "integer", "minimum": 1, "default": 2,
                    "description": "Minimum eligible common pathways containing a retained crosstalk gene."
                },
                "epsilon": {"type": "number", "exclusiveMinimum": 0, "default": 1e-10},
                "output_subdir": {"type": "string"},
                "write_xlsx": {"type": "boolean"},
            },
            "oneOf": [
                {"required": ["dataset_definitions"]},
                {"required": ["evidence_file", "min_dataset_support"]},
            ],
            "additionalProperties": True,
        },
    },
    "run_metabolite_msea": {
        "name": "run_metabolite_msea",
        "description": (
            "Run metabolite-set enrichment (MSEA) independently from a complete metabolomics "
            "differential table. The tool preserves measured feature IDs, maps them to KEGG "
            "Compound IDs from a curated mapping or exact KEGG name lookup, uses all mapped "
            "tested compounds as the background, and writes a compound-level table/GMT for a "
            "separate downstream metabolite GSEA call. No figure is generated."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "full_de_file": FILE_PATH_SCHEMA,
                "feature_col": {"type": "string", "description": "Measured metabolite feature/name column."},
                "log2fc_col": {"type": "string", "description": "Signed effect-size column used for direction and downstream GSEA ranking."},
                "padj_col": {"type": "string", "description": "Adjusted P/FDR column used to define the MSEA foreground."},
                "mapping_file": {
                    **FILE_PATH_SCHEMA,
                    "description": "Optional curated source feature to KEGG Compound mapping table.",
                },
                "gmt_file": {
                    "type": "string",
                    "description": "Optional metabolite-compatible GMT/pathway table. If omitted, KEGG Compound pathways are queried and restricted to the selected species.",
                },
                "species": {"type": "string", "default": "Rat"},
                "auto_query_names": {"type": "boolean", "default": True},
                "max_name_queries": {"type": "integer", "default": 2000, "minimum": 0},
                "padj_threshold": {"type": "number", "default": 0.05},
                "abs_log2fc_threshold": {"type": ["number", "null"], "default": 1.0},
                "direction": {"type": "string", "enum": ["all", "up", "down", "separate"], "default": "separate"},
                "min_size": {"type": "integer", "default": 2, "minimum": 1},
                "max_size": {"type": "integer", "default": 500, "minimum": 1},
                "fdr_threshold": {"type": "number", "default": 0.05},
                "output_subdir": {"type": "string"},
            },
            "required": ["file_path"],
            "additionalProperties": True,
        },
    },
    "generate_visualization_plot": {
        "name": "generate_visualization_plot",
        "description": (
            "Generate a built-in Visualization Plotting figure from one or more tables, "
            "from explicitly supplied element sets, or from an artifact produced earlier "
            "in the same plan. Venn/UpSet can construct each set from its own file, "
            "worksheet, element column, row filters, and include/exclude element list."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "file_path": FILE_PATH_SCHEMA,
                "file_paths": {
                    **FILE_PATH_SCHEMA,
                    "description": (
                        "For Venn/UpSet, one or more source tables. Each file becomes an "
                        "independent set unless set_definitions is supplied."
                    ),
                },
                "set_definitions": {
                    "type": "array",
                    "description": (
                        "Exact Venn/UpSet set construction. Every object defines one set from "
                        "one table or an explicit elements list. Use this for different columns, "
                        "worksheets, filters, or named groups in the same table."
                    ),
                    "minItems": 2,
                    "items": {
                        "type": "object",
                        "properties": {
                            "set_name": {"type": "string"},
                            "file_path": FILE_PATH_SCHEMA,
                            "sheet_name": {"type": "string"},
                            "table_name": {"type": "string"},
                            "table_index": {"type": "integer"},
                            "element_col": {"type": "string"},
                            "elements": {
                                "oneOf": [
                                    {"type": "array", "items": {"type": ["string", "number"]}},
                                    {"type": "string"},
                                ],
                            },
                            "filters": {
                                "type": "array",
                                "items": {
                                    "type": "object",
                                    "required": ["column", "operator"],
                                    "properties": {
                                        "column": {"type": "string"},
                                        "operator": {
                                            "type": "string",
                                            "enum": [
                                                "<", "<=", ">", ">=", "==", "!=", "between", "not_between",
                                                "abs<", "abs<=", "abs>", "abs>=", "contains", "not_contains",
                                                "starts_with", "ends_with", "regex", "in", "not_in",
                                                "is_missing", "not_missing", "truthy", "falsy"
                                            ],
                                        },
                                        "value": {},
                                        "min": {"type": "number"},
                                        "max": {"type": "number"},
                                        "case_sensitive": {"type": "boolean", "default": False},
                                    },
                                    "additionalProperties": True,
                                },
                            },
                            "filter_logic": {"type": "string", "enum": ["and", "or"], "default": "and"},
                            "group_col": {"type": "string"},
                            "group_value": {},
                            "include_elements": {},
                            "exclude_elements": {},
                            "case_mode": {"type": "string", "enum": ["preserve", "upper", "lower"]},
                            "split_multi_value_cells": {"type": "boolean", "default": True},
                            "element_separator": {"type": "string"},
                        },
                        "required": ["set_name"],
                        "additionalProperties": True,
                    },
                },
                "elements_by_set": {
                    "type": "object",
                    "description": "Direct set-name to element-list mapping for Venn/UpSet without table filtering.",
                    "additionalProperties": {
                        "oneOf": [
                            {"type": "array", "items": {"type": ["string", "number"]}},
                            {"type": "string"},
                        ],
                    },
                },
                "element_col": {"type": "string", "description": "Common element/gene/feature column for file_paths."},
                "element_cols": {
                    "description": "Per-file element columns as an ordered array or path/name mapping.",
                    "oneOf": [
                        {"type": "array", "items": {"type": "string"}},
                        {"type": "object", "additionalProperties": {"type": "string"}},
                    ],
                },
                "set_cols": {
                    "oneOf": [
                        {"type": "array", "items": {"type": "string"}},
                        {"type": "string"},
                    ],
                    "description": "Existing wide-table set columns, or columns to turn into independently filtered sets.",
                },
                "set_names": {
                    "oneOf": [
                        {"type": "array", "items": {"type": "string"}},
                        {"type": "string"},
                    ],
                },
                "item_col": {"type": "string"},
                "group_col": {"type": "string"},
                "group_values": {
                    "oneOf": [
                        {"type": "array", "items": {"type": ["string", "number"]}},
                        {"type": "string"},
                    ],
                    "description": (
                        "For one long table, create one filtered set per listed group value. "
                        "Optional set_names must follow the same order."
                    ),
                },
                "filters": {
                    "type": "array",
                    "description": "Common row filters applied independently to every file-based set.",
                    "items": {"type": "object", "additionalProperties": True},
                },
                "filters_by_file": {
                    "description": "Per-file filters keyed by path, basename, set name, or one-based position.",
                    "oneOf": [
                        {"type": "object", "additionalProperties": {"type": "array", "items": {"type": "object"}}},
                        {"type": "array", "items": {"type": "array", "items": {"type": "object"}}},
                    ],
                },
                "filter_logic": {"type": "string", "enum": ["and", "or"], "default": "and"},
                "include_elements": {
                    "description": "Optional whitelist of elements retained after row filtering.",
                    "oneOf": [
                        {"type": "array", "items": {"type": ["string", "number"]}},
                        {"type": "string"},
                    ],
                },
                "exclude_elements": {
                    "description": "Optional blacklist of elements removed after row filtering.",
                    "oneOf": [
                        {"type": "array", "items": {"type": ["string", "number"]}},
                        {"type": "string"},
                    ],
                },
                "case_mode": {"type": "string", "enum": ["preserve", "upper", "lower"], "default": "preserve"},
                "split_multi_value_cells": {"type": "boolean", "default": True},
                "element_separator": {"type": "string"},
                "secondary_file": {
                    **FILE_PATH_SCHEMA,
                    "description": (
                        "Optional second plot-ready table. Required for pathway_overlap_upset "
                        "(set-size table), pathway_similarity_network (edge table), "
                        "multiomics_pathway_state_marker_matrix (selected pathways), and "
                        "protein_acetylation_logfc_scatter_sex_panels (female paired sites; male is primary)."
                    ),
                },
                "sheet_name": {"type": "string"},
                "table_name": {"type": "string"},
                "table_index": {"type": "integer", "description": "Zero-based logical table index."},
                "plot_type": {
                    "type": "string",
                    "description": (
                        "volcano, heatmap, sex_grouped_expression_heatmap, multi_dataset_sex_annotated_expression_heatmap, pca, omics_correlation, multiomics_evidence_heatmap, "
                        "multiomics_priority_plot, pathway_evidence_heatmap, pathway_priority_plot, "
                        "pathway_omics_correlation, multi_dataset_clustered_bubble_matrix, "
                        "gene_clustered_bubble_matrix, pathway_clustered_bubble_matrix, "
                        "venn, upset, bubble, ridge, pvalue_ridge, "
                        "network, functional_evidence_network, four_method_hub_network, "
                        "gene_pathway_interaction_network, "
                        "functional_gene_network, pathway, up_down_pathway, chord_diagram, "
                        "network_pathway, box, violin, chord_chart, pie, line, bar; or the "
                        "on-demand Multi-Omics Figures: feature_signal_burden, "
                        "pathway_overlap_upset, pathway_omics_enrichment_matrix, "
                        "group_state_comparison, group_effect_correlation, "
                        "top_group_divergent_features, group_response_composition, "
                        "pathway_significance_map, cross_omics_evidence_flow, "
                        "pathway_similarity_network, leading_edge_group_heatmap, and "
                        "cross_layer_nes_profiles; or one of the deterministic Arial specialized "
                        "plots indexed by function rather than paper panel: "
                        "multiomics_pathway_state_marker_matrix, multiomics_state_trajectory, "
                        "protein_acetylation_logfc_scatter_male, "
                        "protein_acetylation_logfc_scatter_female, "
                        "protein_acetylation_logfc_scatter_sex_panels, "
                        "sirt3_sirt4_timecourse_with_significance, nad_nadh_ratio_timecourse, "
                        "common_direction_metabolome_transcriptome_scatter, "
                        "common_direction_proteome_acetylome_scatter, "
                        "common_direction_pathway_scatter (omics_x/omics_y labels; common-direction "
                        "Spearman statistics with range from all input pairs), "
                        "ptmsea_enrichment_bubble_matrix, multi_tissue_differential_gene_upset, "
                        "and assay_tissue_differential_analyte_matrix"
                    ),
                },
                "output_basename": {
                    "type": "string",
                    "description": (
                        "Optional unique basename for this figure and its audit tables. "
                        "Use it when one Agent plan renders more than one plot of the same type."
                    ),
                },
                "title": {"type": "string"},
                "export_formats": {
                    "type": "array",
                    "items": {"type": "string", "enum": ["png", "pdf", "svg"]},
                },
                "top_n": {
                    "type": "integer",
                    "minimum": 1,
                    "description": (
                        "Maximum displayed node count for functional_evidence_network and the "
                        "main overview panel of four_method_hub_network. Use separate calls for "
                        "independent Top10, Top20, and Top50 figures."
                    ),
                },
                "hub_top_n": {
                    "type": "integer",
                    "minimum": 1,
                    "description": (
                        "Number of genes retained for each Degree/EPC/MCC/MNC panel in "
                        "four_method_hub_network. Top10 and Top20 show all gene labels; Top50 "
                        "retains all nodes while adaptively labeling priority genes."
                    ),
                },
                "method_top_n": {
                    "type": "integer",
                    "minimum": 1,
                    "description": "Alias of hub_top_n for four_method_hub_network.",
                },
                "consensus_min": {
                    "type": "integer",
                    "minimum": 1,
                    "maximum": 4,
                    "default": 4,
                    "description": "Minimum number of the four hub methods supporting a consensus gene.",
                },
                "ppi_query": {
                    "oneOf": [
                        {"type": "boolean"},
                        {"type": "string", "enum": ["auto", "always", "never"]},
                    ],
                    "default": "auto",
                    "description": (
                        "Four-Method only. auto queries STRING for a gene/protein list, "
                        "gene-pathway membership table, or annotated non-PPI feature network, "
                        "while preserving a supplied gene/protein edge table. always rebuilds "
                        "the PPI; never requires a valid supplied gene/protein edge table."
                    ),
                },
                "ppi_source": {
                    "type": "string",
                    "enum": ["STRING"],
                    "default": "STRING",
                },
                "ppi_species": {
                    "type": "string",
                    "enum": ["Human", "Mus musculus", "Rattus norvegicus", "9606", "10090", "10116"],
                    "default": "Human",
                    "description": "Species used for STRING identifier mapping and PPI retrieval.",
                },
                "ppi_required_score": {
                    "type": "integer",
                    "minimum": 0,
                    "maximum": 1000,
                    "default": 400,
                    "description": "Minimum STRING interaction confidence on the 0-1000 API scale.",
                },
                "ppi_network_type": {
                    "type": "string",
                    "enum": ["physical", "functional"],
                    "default": "physical",
                    "description": "Use physical for a strict PPI network or functional for STRING associations.",
                },
                "ppi_add_nodes": {
                    "type": "integer",
                    "minimum": 0,
                    "maximum": 500,
                    "default": 0,
                    "description": "Optional high-confidence STRING interaction partners added to the query proteins.",
                },
                "ppi_api_base": {
                    "type": "string",
                    "description": "Optional STRING API base; defaults to the pinned version-12-0 endpoint.",
                },
                "ppi_timeout": {
                    "type": "number",
                    "minimum": 1,
                    "maximum": 300,
                    "default": 60,
                },
                "ppi_large_list_mode": {
                    "type": "string",
                    "enum": ["auto", "api", "bulk"],
                    "default": "auto",
                    "description": (
                        "Four-Method only. auto uses the versioned STRING bulk links file "
                        "when the identifier count exceeds ppi_max_online_identifiers, "
                        "avoiding silent truncation and cross-batch edge loss."
                    ),
                },
                "ppi_max_identifiers": {
                    "type": "integer",
                    "minimum": 0,
                    "default": 0,
                    "description": (
                        "Deprecated optional identifier-count guard. The default 0 disables "
                        "the gene-count cap; topology workload is protected by node/edge limits."
                    ),
                },
                "ppi_max_online_identifiers": {
                    "type": "integer",
                    "minimum": 2,
                    "maximum": 2000,
                    "default": 2000,
                    "description": "Maximum identifier count sent to the online STRING network endpoint before auto switches to bulk links.",
                },
                "ppi_max_network_nodes": {
                    "type": "integer",
                    "minimum": 0,
                    "default": 30000,
                    "description": (
                        "Maximum connected PPI nodes retained for Four-Method scoring. "
                        "Use 0 only to disable this safety guard explicitly."
                    ),
                },
                "ppi_max_network_edges": {
                    "type": "integer",
                    "minimum": 0,
                    "default": 500000,
                    "description": (
                        "Maximum retained PPI edges for Four-Method scoring. Bulk parsing "
                        "stops as soon as this guard is exceeded; use 0 to disable explicitly."
                    ),
                },
                "four_method_score_all_nodes": {
                    "type": "boolean",
                    "default": True,
                    "description": "Score every connected protein in the retrieved PPI network; the figure can still display only top_n nodes.",
                },
                "four_method_layout_version": {
                    "type": "string",
                    "enum": ["expanded_v2"],
                    "default": "expanded_v2",
                    "description": (
                        "Shared GUI/Agent Four-Method layout with enlarged method panels, "
                        "reduced outer whitespace, and auditable layout-profile export."
                    ),
                },
                "top_n_per_omics": {
                    "type": "boolean",
                    "default": False,
                    "description": (
                        "For trajectory_cluster mode, select top_n complete trajectories "
                        "independently within every omics layer instead of globally."
                    ),
                },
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
                "group_a": {
                    "type": "string",
                    "description": "First selected group for a group-comparison Multi-Omics Figure.",
                },
                "group_b": {
                    "type": "string",
                    "description": "Second selected group for a group-comparison Multi-Omics Figure.",
                },
                "comparison_mode": {
                    "type": "string",
                    "enum": ["pairwise", "time_course", "trajectory_cluster", "cyclic"],
                    "default": "pairwise",
                    "description": (
                        "Mode for group_state_comparison. pairwise preserves Group A→Group B; "
                        "time_course summarizes adjacent feature-state flows; trajectory_cluster "
                        "joins exactly two strata, clusters identical complete feature trajectories, "
                        "and displays the top_n paths; cyclic repeats the first phase after the last "
                        "and should be used only for a real cycle."
                    ),
                },
                "time_col": {
                    "type": "string",
                    "description": "Time-point or phase column for time_course/cyclic state trajectories.",
                },
                "time_order": {
                    "oneOf": [
                        {"type": "array", "items": {"type": "string"}, "minItems": 2},
                        {"type": "string"},
                    ],
                    "description": "Explicit ordered time points, e.g. [Control, 1w, 2w, 4w, 8w].",
                },
                "stratify_col": {
                    "type": "string",
                    "description": "Optional column used for independent trajectory rows, e.g. sex.",
                },
                "strata": {
                    "oneOf": [
                        {"type": "array", "items": {"type": "string"}},
                        {"type": "string"},
                    ],
                    "description": "Optional ordered stratum values, e.g. [Male, Female].",
                },
                "state_source": {
                    "type": "string",
                    "enum": ["auto", "existing", "derive"],
                    "default": "auto",
                },
                "state_col": {"type": "string"},
                "effect_col": {"type": "string"},
                "gene_col": {
                    "type": "string",
                    "description": (
                        "Gene/protein column for gene_pathway_interaction_network generic mapping "
                        "or Four-Method STRING PPI querying. Common aliases such as gene_name, "
                        "gene_symbol, protein, UniProt, and representative_feature are auto-detected."
                    ),
                },
                "pathway_col": {
                    "type": "string",
                    "description": (
                        "Pathway/term column for gene_pathway_interaction_network generic mapping mode. "
                        "Common aliases such as pathway, pathway_name, and term are auto-detected."
                    ),
                },
                "label_col": {
                    "type": "string",
                    "description": "Entity label column for a clustered bubble matrix.",
                },
                "dataset_col": {
                    "type": "string",
                    "description": "Independent dataset/comparison column for a clustered bubble matrix.",
                },
                "significant_col": {
                    "type": "string",
                    "description": "Optional precomputed boolean significance column.",
                },
                "annotation_col": {
                    "type": "string",
                    "description": "Optional column annotation, for example omics_type.",
                },
                "row_group_col": {
                    "type": "string",
                    "description": "Optional biological class used for the row annotation strip.",
                },
                "dataset_order": {
                    "oneOf": [
                        {"type": "array", "items": {"type": "string"}},
                        {"type": "string"}
                    ],
                    "description": "Fixed left-to-right dataset order for a clustered bubble matrix.",
                },
                "significance_col": {
                    "type": "string",
                    "description": "Explicit padj/FDR or p-value column used when deriving states.",
                },
                "significance_threshold": {
                    "type": "number",
                    "minimum": 0.0,
                    "maximum": 1.0,
                    "default": 0.05,
                },
                "significance_operator": {
                    "type": "string",
                    "enum": ["<", "<="],
                    "default": "<",
                    "description": "Exact significance comparator; preserves p<0.05 versus p<=0.05.",
                },
                "cluster_rows": {"type": "boolean", "default": True},
                "cluster_method": {"type": "string", "default": "average"},
                "cluster_metric": {"type": "string", "default": "euclidean"},
                "show_row_labels": {
                    "type": "boolean",
                    "description": (
                        "Show gene/pathway row labels on heatmaps. Dense heatmaps with more "
                        "than 200 rows hide them automatically when this is omitted."
                    ),
                },
                "show_dendrograms": {
                    "type": "boolean",
                    "default": False,
                    "description": (
                        "Draw row/column dendrogram branches on a clustered heatmap. "
                        "Clustering and clustered row/column order remain active when false."
                    ),
                },
                "cell_linewidth": {
                    "type": "number",
                    "minimum": 0.0,
                    "description": (
                        "Heatmap cell-border width. Dense heatmaps automatically use zero "
                        "so borders cannot obscure thousands of narrow rows."
                    ),
                },
                "color_limit": {"type": "number", "minimum": 0.0},
                "cmap": {"type": "string", "default": "RdBu_r"},
                "min_bubble_size": {"type": "number", "minimum": 0.0, "default": 18.0},
                "max_bubble_size": {"type": "number", "minimum": 0.0, "default": 180.0},
                "max_significance_score": {"type": "number", "minimum": 0.0, "default": 10.0},
                "nonsignificant_alpha": {
                    "type": "number", "minimum": 0.0, "maximum": 1.0, "default": 0.24
                },
                "show_nonsignificant": {"type": "boolean", "default": True},
                "effect_label": {"type": "string"},
                "significance_label": {"type": "string"},
                "abs_log2fc_threshold": {
                    "type": "number",
                    "minimum": 0.0,
                    "default": 0.5,
                },
                "transition_metric": {
                    "type": "string",
                    "enum": ["count", "percentage"],
                    "default": "count",
                },
                "missing_policy": {
                    "type": "string",
                    "enum": ["break", "complete", "unknown"],
                    "default": "break",
                },
                "min_transition_count": {"type": "integer", "minimum": 1, "default": 1},
                "show_counts": {"type": "boolean", "default": True},
                "show_transition_labels": {"type": "boolean", "default": False},
                "close_cycle": {
                    "type": "boolean",
                    "default": False,
                    "description": "Force cyclic closure; requires at least three ordered phases.",
                },
                "random_seed": {"type": "integer", "default": 42},
                "element_colors": {
                    "type": "object",
                    "additionalProperties": {"type": "string"},
                    "description": (
                        "Per-element colors for on-demand Multi-Omics Figures. Keys are exposed by the "
                        "matching Scientific Visualization page, for example omics_transcriptome, "
                        "state_up, group_a, consistency_mixed, network_edge, or diverging_high."
                    ),
                },
                "title_fontsize": {"type": "number", "minimum": 6, "maximum": 40},
                "label_fontsize": {"type": "number", "minimum": 5, "maximum": 30},
                "tick_fontsize": {"type": "number", "minimum": 5, "maximum": 24},
                "legend_fontsize": {"type": "number", "minimum": 5, "maximum": 24},
                "point_scale": {
                    "type": "number",
                    "minimum": 0.2,
                    "maximum": 5.0,
                    "description": "Relative point/node size for supported Multi-Omics Figures.",
                },
                "line_width_scale": {
                    "type": "number",
                    "minimum": 0.2,
                    "maximum": 5.0,
                    "description": "Relative line/edge width for supported Multi-Omics Figures.",
                },
                "opacity": {
                    "type": "number",
                    "minimum": 0.05,
                    "maximum": 1.0,
                    "description": "Point, node, bar, or line opacity for supported Multi-Omics Figures.",
                },
                "show_grid": {"type": "boolean"},
                "figure_width": {
                    "type": "number",
                    "minimum": 0.0,
                    "maximum": 24.0,
                    "description": "Figure width in inches; 0 uses the chart-specific automatic size.",
                },
                "figure_height": {
                    "type": "number",
                    "minimum": 0.0,
                    "maximum": 20.0,
                    "description": "Figure height in inches; 0 uses the chart-specific automatic size.",
                },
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
                        "Ridge, Up-Down Pathway, Chord Diagram, Network Pathway, Chord Chart, and Four-Method Hub Network. "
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
                "gene_filter": {
                    "oneOf": [
                        {"type": "string"},
                        {"type": "array", "items": {"type": "string"}},
                    ],
                    "description": (
                        "Optional exact gene names for Network Pathway and Four-Method Hub Network. "
                        "Matching is case-insensitive; separate multiple genes with commas/semicolons or provide an array."
                    ),
                },
                "target_genes": {
                    "oneOf": [
                        {"type": "string"},
                        {"type": "array", "items": {"type": "string"}},
                    ],
                    "description": "Alias of gene_filter for selecting one or multiple genes.",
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
                "result_files": {
                    "type": "array", "items": FILE_PATH_SCHEMA,
                    "description": (
                        "Differential-result files, in dataset_labels order, for selecting the strict "
                        "FDR-common genes in multi_dataset_sex_annotated_expression_heatmap."
                    ),
                },
                "gsea_files": {
                    "type": "array", "items": FILE_PATH_SCHEMA,
                    "description": (
                        "Ordered KEGG GSEA result files for gene_pathway_interaction_network. "
                        "Each file must contain a pathway term, FDR, NES, and leading-edge genes."
                    ),
                },
                "de_files": {
                    "type": "array", "items": FILE_PATH_SCHEMA,
                    "description": (
                        "Ordered differential-expression result files matching gsea_files. "
                        "Each file must contain gene_name, padj/FDR, and log2fc."
                    ),
                },
                "key_gene_top_n": {
                    "type": "integer",
                    "minimum": 1,
                    "maximum": 50,
                    "default": 10,
                    "description": (
                        "Number of central key genes labeled in gene_pathway_interaction_network. "
                        "Genes are ranked by dataset support first, so genes supported by both "
                        "datasets are placed ahead of genes supported by only one dataset; ties "
                        "are resolved by connected pathway count, then absolute mean log2FC."
                    ),
                },
                "network_color_mode": {
                    "type": "string",
                    "enum": [
                        "dataset_intersection_fixed_rgb",
                        "dataset_intersection_7color_fixed_rgb",
                    ],
                    "default": "dataset_intersection_fixed_rgb",
                    "description": (
                        "Required color encoding for gene_pathway_interaction_network. Gene "
                        "nodes and gene-pathway edges are colored by each exact dataset set or "
                        "intersection, never by support count alone. With three datasets the "
                        "validated seven fixed RGB colors are used. The older 7color name is "
                        "accepted as a compatible alias. A color audit is always exported."
                    ),
                },
                "pathway_fill_color": {
                    "type": "string",
                    "description": (
                        "Pathway-square fill. Exact-intersection network rendering requires "
                        "#D5D9DF (R213 G217 B223)."
                    ),
                },
                "pathway_outline_color": {
                    "type": "string",
                    "description": (
                        "Pathway-square outline. Exact-intersection network rendering requires "
                        "#58616B (R088 G097 B107)."
                    ),
                },
                "vector_dpi": {
                    "type": "integer",
                    "minimum": 72,
                    "description": (
                        "PDF/SVG save DPI for the exact-intersection network; "
                        "the validated historical value is 300."
                    ),
                },
                "expression_files": {
                    "type": "array", "items": FILE_PATH_SCHEMA,
                    "description": (
                        "Gene-by-sample expression matrices, in dataset_labels order, for the merged "
                        "Dataset/Group/Sex annotated expression heatmap."
                    ),
                },
                "metadata_files": {
                    "type": "array", "items": FILE_PATH_SCHEMA,
                    "description": (
                        "Sample metadata tables with sample, group/condition, and sex columns, in "
                        "dataset_labels order."
                    ),
                },
                "dataset_labels": {
                    "type": "array", "items": {"type": "string"},
                    "description": (
                        "Fixed dataset labels/order for merged annotated expression heatmaps or for the "
                        "paired gsea_files/de_files used by gene_pathway_interaction_network."
                    ),
                },
                "column_order_mode": {
                    "type": "string",
                    "enum": ["sex_group_dataset", "dataset_group"],
                    "description": (
                        "Merged annotated heatmap column layout. dataset_group orders each dataset "
                        "as Control/normal then Tumor and uses Sex only as an annotation track."
                    ),
                },
                "deduplicate_shared_controls": {
                    "type": "boolean",
                    "description": (
                        "When false, retain the controls used by each comparison in that dataset's "
                        "own Control block, even if a sample also occurs in another comparison."
                    ),
                },
                "metadata_file": {
                    **FILE_PATH_SCHEMA,
                    "description": (
                        "Sample metadata for sex_grouped_expression_heatmap. GEO series-matrix "
                        "files are parsed directly; generic tables need sample/case ID and sex/gender columns."
                    ),
                },
                "sample_map_file": {
                    **FILE_PATH_SCHEMA,
                    "description": (
                        "Optional explicit expression-sample to original metadata-sample mapping. "
                        "Required when matrix columns are anonymous unless reference_expression_file is supplied."
                    ),
                },
                "reference_expression_file": {
                    **FILE_PATH_SCHEMA,
                    "description": (
                        "Optional gene-by-sample matrix with original sample IDs. Anonymous expression "
                        "columns are matched by validated expression fingerprints, never by row order."
                    ),
                },
                "selected_genes_file": {
                    **FILE_PATH_SCHEMA,
                    "description": "Optional table containing genes to display in the sex-grouped heatmap.",
                },
                "selected_genes_col": {"type": "string"},
                "metadata_sample_col": {"type": "string"},
                "metadata_sex_col": {"type": "string"},
                "reference_gene_col": {"type": "string"},
                "pdc_study_ids": {
                    "oneOf": [
                        {"type": "array", "items": {"type": "string"}},
                        {"type": "string"},
                    ],
                    "description": (
                        "Official PDC study IDs used to retrieve case_submitter_id and gender "
                        "when metadata_file is not supplied."
                    ),
                },
                "sex_order": {
                    "type": "array", "items": {"type": "string"},
                    "default": ["Male", "Female"],
                },
                "sex_colors": JSON_OBJECT_SCHEMA,
                "min_match_correlation": {"type": "number", "default": 0.995},
                "zscore_limit": {"type": "number", "default": 2.5},
                "max_genes": {
                    "type": "integer", "default": 80,
                    "description": (
                        "Maximum displayed genes for a sample-level sex heatmap. If the requested "
                        "gene set is larger, select the highest-variance genes and retain the full "
                        "requested list in the upstream intersection audit."
                    ),
                },
                "show_sample_labels": {"type": "boolean", "default": False},
            },
            "required": ["plot_type"],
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
                "correlation_method": {
                    "type": "string", "enum": ["pearson", "spearman"], "default": "pearson",
                    "description": "Correlation statistic for omics_correlation and pathway_omics_correlation.",
                },
                "color_col": {"type": "string"},
                "pair_col": {"type": "string"},
                "omics_col": {"type": "string"},
                "value_col": {"type": "string"},
                "show_labels": {"type": "boolean"},
                "show_regression": {"type": "boolean"},
                "show_grid": {"type": "boolean"},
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


AGENT_TOOL_SCHEMAS['query_result_table'] = {
    'name': 'query_result_table',
    'description': ('View, filter, sort, rank, count, summarize and extract columns/Top N from saved result tables. '
                    'Use after analysis or directly on existing CSV/TSV/Excel tables. No refitting or implicit significance cutoff. '
                    'Returns full query CSV, readable answer preview and exact audited rules; ordinary table operations are supported.'),
    'inputSchema': {
        'type': 'object',
        'properties': {
            'file_path': FILE_PATH_SCHEMA,
            'file_paths': FILE_PATH_SCHEMA,
            'sheet_name': {'type': 'string'},
            'table_name': {'type': 'string'},
            'table_index': {'type': 'integer', 'minimum': 0},
            'filters': {'description': 'List of AND predicates, or nested {all:[...]} / {any:[...]}. Predicate: column, operator, value, optional type=number/text/auto, absolute, case_sensitive. Operators: == != < <= > >= in not_in between contains starts_with ends_with isna notna. Text matching is literal.',
                        'oneOf': [{'type': 'array', 'items': JSON_OBJECT_SCHEMA}, JSON_OBJECT_SCHEMA]},
            'significance_policy': JSON_OBJECT_SCHEMA,
            'sort_by': {'description': 'Ordered keys: column, ascending (boolean, default true), type=number/text/auto, absolute (boolean). Nulls last; ties retain original row order.',
                        'type': 'array', 'items': {'oneOf': [{'type': 'string'}, JSON_OBJECT_SCHEMA]}},
            'columns': {'type': 'array', 'items': {'type': 'string'}},
            'top_n': {'type': 'integer', 'minimum': 0, 'description': 'Omit to export every matching row; not a preview cap.'},
            'limit': {'type': 'integer', 'minimum': 0},
            'offset': {'type': 'integer', 'minimum': 0, 'default': 0},
            'distinct': {'oneOf': [{'type': 'boolean'}, {'type': 'array', 'items': {'type': 'string'}}]},
            'group_by': {'type': 'array', 'items': {'type': 'string'}},
            'aggregations': {'type': 'array', 'items': {'type': 'object', 'required': ['operator'],
                'properties': {'column': {'type': 'string'}, 'operator': {'type': 'string', 'enum': ['count', 'size', 'min', 'max', 'mean', 'median', 'sum', 'nunique']}, 'name': {'type': 'string'}}}},
            'output_basename': {'type': 'string'},
        },
        'additionalProperties': False,
    },
}

AGENT_TOOL_SCHEMAS['build_detailed_report'] = {
    'name': 'build_detailed_report',
    'description': 'Rebuild an offline detailed report from saved workflow evidence. Never reruns scientific analysis; marks unavailable historical materials as gaps.',
    'inputSchema': {'type': 'object', 'required': ['task_dir'], 'properties': {'task_dir': {'type': 'string', 'description': 'Existing completed task root with workflow_record.json or task_summary.json.'}}},
}
AGENT_TOOL_SCHEMAS['query_pathway_results'] = {
    'name': 'query_pathway_results',
    'description': 'Answer saved-result pathway questions: Top-N gene-to-GMT memberships, or hierarchy-based category counts with details. No refit or network. Use exact analysis outputs via STEP_RESULT:<id>:result_files. Full GSEA/ORA and collection are kept separate; missing inputs fail rather than count as zero.',
    'inputSchema': {'type': 'object', 'required': ['operation'], 'properties': {
        'operation': {'type': 'string', 'enum': ['gene_membership', 'category_counts']},
        'file_path': FILE_PATH_SCHEMA, 'file_paths': FILE_PATH_SCHEMA,
        'top_n': {'type': 'integer', 'minimum': 1},
        'collection': {'type': 'string', 'enum': ['KEGG', 'GO', 'Reactome'], 'default': 'KEGG'},
        'method': {'type': 'string', 'enum': ['gsea', 'ora'], 'default': 'gsea'},
        'categories': {'type': 'array', 'items': {'type': 'string'}},
        'category_roots': JSON_OBJECT_SCHEMA,
        'significance_policy': JSON_OBJECT_SCHEMA,
    }, 'additionalProperties': False},
}

AGENT_TOOL_SCHEMAS['prepare_multiomics_annotations'] = {
    'name': 'prepare_multiomics_annotations',
    'description': 'Prepare source-supported IDs and KEGG sets from adjacent submitted-report annotations, or attach those audited annotations to newly computed complete results without altering statistics. Never invent IDs or combine measured rows.',
    'inputSchema': {'type': 'object', 'required': ['file_paths', 'omics_types'], 'properties': {
        'operation': {'type': 'string', 'enum': ['prepare', 'attach_results'], 'default': 'prepare'},
        'file_paths': FILE_PATH_SCHEMA,
        'omics_types': {'type': 'array', 'items': {'type': 'string'}},
        'annotation_manifest': FILE_PATH_SCHEMA,
    }, 'additionalProperties': False},
}

TOOL_DETAIL_CONTRACTS = {}
for _tool_name, _tool_schema in AGENT_TOOL_SCHEMAS.items():
    _tool_schema["inputSchema"].setdefault("properties", {}).update({
        "force_recompute": {"type": "boolean", "default": False, "description": "Skip all task, mapping, enrichment and model cache reads for this execution; save fresh valid results. Cannot weaken an inherited user bypass."},
        "use_cache": {"type": "boolean", "default": True, "description": "False disables both cache reads and writes for this execution; never deletes existing caches."},
        "detail_mode": {"type": "string", "enum": ["auto", "detailed", "standard"], "default": "auto", "description": "Save factual step records, parameters and intermediate materials; auto follows the user request."},
        "user_request": {"type": "string", "description": "Original request for reporting intent and provenance."},
    })
    TOOL_DETAIL_CONTRACTS[_tool_name] = {"required_fields": ["goal", "tool", "parameters", "inputs", "outputs", "process", "status", "next_step"], "material_policy": "returned_files_and_method_diagnostics"}


TOOL_DETAIL_CONTRACTS['run_pvalue_analysis']['required_roles'] = ['full_statistics', 'model_input', 'sample_groups']
TOOL_DETAIL_CONTRACTS['run_pathway_enrichment']['conditional_roles'] = {'ora': ['foreground', 'background', 'filter_audit'], 'gsea': ['ranked_input']}
TOOL_DETAIL_CONTRACTS['solve_task_collection']['material_policy'] = 'per_question_solver_evidence_contracts_and_child_reports'
TOOL_DETAIL_CONTRACTS['build_detailed_report']['material_policy'] = 'saved_evidence_only; no_recomputation'

def list_tool_schemas() -> List[Dict[str, Any]]:
    """Return schemas in a stable display order."""

    return [deepcopy(tool) for tool in AGENT_TOOL_SCHEMAS.values()]


def get_tool_schema(name: str) -> Dict[str, Any]:
    """Return one schema by tool name."""

    if name not in AGENT_TOOL_SCHEMAS:
        raise KeyError(f"Unknown AMORA agent tool: {name}")
    return deepcopy(AGENT_TOOL_SCHEMAS[name])
