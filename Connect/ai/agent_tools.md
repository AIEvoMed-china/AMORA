# AI Agent Tool Specification

## Question-directed selection

Honor the requested raw P versus adjusted P/FDR, numeric cutoffs and strict/inclusive boundaries. Explicit thresholds never trigger fallback. For an implicit significant population or unspecified ORA foreground, select BH<0.05, then raw P<0.05 if empty, then all candidates if still empty. Preserve all explicit LFC, expression and direction constraints throughout, and record the effective metric and counts. An unrestricted ranking or lookup includes non-significant rows. Upstream foreground selection and final pathway-answer selection are independent. Never label a fallback-to-all result statistically significant. `run_pathway_enrichment` accepts a `significance_policy` object with mode `explicit`, `prefer_bh` or `none` and exact constraints. Explicit structured tool thresholds and GUI choices retain their selected behavior.

The AI Assistant works as a local chat Agent by generating a JSON plan from the conversation. The model does not directly control the GUI. It may request local white-listed tools, and the application executes the plan automatically after the user sends a task with enough required inputs.

## Plan Format

Return only JSON when asked to build an Agent plan from the chat:

```json
{
  "summary": "Short human-readable plan summary.",
  "partial_execution_policy": "best_effort",
  "steps": [
    {
      "id": "inspect_input",
      "goal": "Inspect the supplied data table",
      "tool": "inspect_table_columns",
      "args": {
        "file_path": "ATTACHED_FILE"
      },
      "depends_on": [],
      "expected_outputs": ["table inspection record"],
      "on_error": "continue_independent"
    }
  ],
  "unfulfilled_requirements": []
}
```

Decompose each user request into the smallest meaningful operations and deliverables. If only part of one task is supported, keep every supported operation in `steps` and list every unsupported or input-blocked requested operation in `unfulfilled_requirements`; never reject the useful supported part and never silently drop the unsupported part. Viewing, sorting, ranking, Top-N extraction, selection of columns, conditional filtering and summary counts on saved results are supported by `query_result_table`; plan that tool directly or after the required analysis instead of listing these ordinary table operations as unfulfilled. Give every executable step a stable `id`; use `depends_on` so a failed prerequisite blocks only its dependents while independent steps continue. Use `partial_execution_policy: "best_effort"` unless the user explicitly requires all-or-nothing execution.

Use `ATTACHED_FILE` when the user has dragged one or more input files into the chat input or pasted one or more file paths. When multiple raw expression tables are attached, the Agent uses the same merge behavior as Data Matrix Analysis: first column as gene identifier, filename prefix added to every sample column, horizontal merge by gene, and missing values filled with -1. Use `last_pvalue_result` when a plot should use the p-value result produced by an earlier step. After `run_robust_rank_aggregation`, use `last_rra_result` for the complete standard RRA result, `last_rra_significant_result` for its BH-thresholded subset, or `last_rra_rank_matrix` for normalized input ranks. After `combine_differential_pvalues`, use `last_fisher_result` for successfully combined genes or `last_fisher_significant_result` for the FDR-thresholded subset. After `meta_analyze_differential_results`, use `last_meta_result` for pooled features, `last_meta_evidence_result` for evidence-graded results, `last_meta_significant_result` for the primary-FDR subset, and `last_meta_conflicting_result` for opposing study effects.
Use `last_enrichment_result` when a plot should use the pathway/GSEA plotting table produced by an earlier enrichment step.
After `run_gene_cox_analysis`, use `last_cox_result` for the combined cohort-level
gene/model table or `last_cox_meta_result` for the optional cross-cohort log-HR
meta-analysis. After `run_pathway_crosstalk`, use
`last_pathway_crosstalk_result` for the ranked gene score table or
`last_pathway_crosstalk_evidence` for the retained long gene-pathway-dataset
evidence table.
Use `last_network_result` when a plot should use gene-disease network data produced by Gene Set Annotation.
Use `last_pathway_mapping` or `last_pathway_gmt` when a plot should use pathway mapping produced by Gene Set Annotation.
Use `last_multiomics_candidates`, `last_multiomics_evidence_matrix`, `last_multiomics_intersection_evidence_matrix`, `last_multiomics_intersection_feature_selection`, `last_multiomics_intersection_feature_members`, `last_multiomics_candidate_followup`, `last_multiomics_pathway_ready_features`, `last_multiomics_pathway_ranked_genes`, `last_multiomics_pathway_ranked_genes_rnk`, `last_multiomics_intersection_pathway_matrix`, `last_multiomics_intersection_pathway_selection`, `last_multiomics_intersection_pathway_members`, `last_multiomics_correlation_pairs`, `last_multiomics_venn`, `last_multiomics_upset`, or `last_multiomics_network_edges` after `integrate_multiomics_results` when a follow-up step should use the integrated candidate table, ranked or exact-intersection direction matrix, intersection audits, candidate follow-up table, pathway-ready feature table, ranked gene list/RNK, Omics Correlation pair table, Venn-ready set table, UpSet-style intersection table, or source-target network edge table.

For two or more independent differential-result files requesting significant-set intersections plus an up/down heatmap, keep every file as a distinct dataset even when basenames or omics types repeat. Plan both operations: a direct `generate_visualization_plot` UpSet step with one exact `set_definition` per file, and an `integrate_multiomics_results` direction-heatmap step with explicit `dataset_labels`, `intersection_basis=significant`, and the user's exact significance column/operator/threshold. A bare `p` or `pvalue` means `significance_col=pvalue`; `padj`, FDR, or adjusted p means `significance_col=padj`. Do not substitute adjusted p for raw p. If the user does not specify all-groups versus K-of-N, default the direction matrix to at least two datasets; explicit all-groups wording uses `intersection_mode=all`. UpSet still reports every exact set combination.

If a white-listed tool can perform the requested software operation, plan that tool instead of telling the user to manually open another page. The Agent should ask the user for more information when required inputs are missing or when a choice materially changes the result and cannot be inferred safely, such as expression scale, sample grouping, paired/unpaired design, batch correction design, enrichment gene sets, or downstream filtering.

Execution tools must delegate to the same application functions/workers used by the GUI pages wherever those functions exist. Do not plan a parallel algorithm with different defaults for an existing software feature.

PCA boundaries: PCA Plot can display PC coordinate columns and variance columns from software-generated PCA plot tables such as `pca_plot_data.csv` or `raw_analysis_pca_scores.csv`. The Agent may read `PC1_variance_percent`/`PC2_variance_percent` from those files. When a task explicitly asks for PCA explained variance and no plot table exists, the Agent may use the built-in Gene2DiseaseTools PCA variance utility only; record the transform, denominator, and sample/feature counts. Do not compute PCA variance with any separate ad hoc PCA/SVD path.

Log-transform preflight: for PCA, p-value, fold-change, and other numeric tasks that mention log/log2/log10/transformed/pseudocount, first decide whether the wording describes the current input state or requests a new transform. Then inspect the data scale when files are available. Record value range, q95/q99, integer-like fraction, inferred log state, requested transform, resolved transform, and any wording/data conflict. Do not silently apply a second log transform to data that already looks log-transformed. If the task says the matrix is already log-transformed, use the stored values directly while recording whether the numeric profile agrees or conflicts.

When a tool has adjustable parameters, include concrete values in `args` instead of relying on vague defaults whenever the user request or data profile makes a reasonable choice possible. Important values include `top_n`, `pvalue_threshold`, `fdr_threshold`, `log2fc_threshold`, `export_formats`, `test_group`, `control_group`, statistical method/data scale, downstream filtering rule, `run_downstream`, and Excel export settings. Default figure export is `["pdf"]`; request PNG/SVG or multiple formats only when the user explicitly asks for them. Scientific analysis tools correspond to GUI pages and settings areas; `query_result_table` is a built-in Agent result utility with saved query rules; the executor writes `ai_manual_reproduction_guide.md` so users can rerun the same settings manually. The application will show these values in the visible progress log and write user-readable parameter `.txt` files for reproducibility. Internal JSON may exist for machine audit but should not be presented as the main user-facing record.

## Tools

### understand_user_request

Purpose: understand the user's goal before any data processing. Use this for every ordinary user request, including batch task folders.

This read-only layer extracts:

- primary intent and secondary intents
- a versioned `requirement_spec`: action, target entities, requested metrics, comparison direction, filters, transformations, aggregation, rounding, output type, explicit source hints, `source_selection`, `source_bindings`, `work_unit`, ordered operations, requested deliverables, constraints, ambiguities, and confidence
- structured task intent: requested metric/output, target gene/protein/entity, contrast/context, modality, metric candidates, and interpretation warnings
- a permission-aware `source_resolution`: direct inputs, directory-discovered files, manifest/instruction references, resolved paths, detected formats, missing/remote/out-of-scope status, and excluded answer-key status
- requested outputs such as tables, figures, annotations, reports, or short answers
- missing information that may affect downstream analysis, such as sample grouping, expression scale, contrast direction, enrichment gene sets, or output format
- constraints and assumptions
- which existing Gene2DiseaseTools Agent tools are allowed next

Args:

```json
{
  "user_request": "Original user message",
  "input_files": "ATTACHED_FILE",
  "task_dir": "",
  "task_text": "",
  "requirement_spec": {},
  "resolve_source_references": true,
  "max_source_candidates": 1000,
  "include_content_profiles": true,
  "max_profile_files": 100,
  "max_preview_rows": 5
}
```

This tool reads bounded content previews so requirement understanding is based on the actual files rather than filenames alone. Table profiles include every Excel worksheet and every detected logical delimited-table block, plus useful-column and likely-table-role analysis. Source resolution can follow relative paths declared in JSON/TOML/INI/YAML-like manifests or instruction text, but it stays inside roots derived from user-selected inputs, never downloads remote references, and never reads answer-key contents. At this stage formats such as RDS/RData/HDF5/archives are identified as sources only; they are not deserialized or extracted. The tool must not calculate downstream statistics, generate figures, execute arbitrary code, or read answer keys. Analysis and plotting after this step must stay inside the Gene2DiseaseTools tool space.

`source_selection` preserves cardinality before tool planning. Requests containing all/every/each, a glob such as `*.txt`, several explicit filenames, first N files, a one-based range, or a list of one-based file positions create an enforced source set. Candidate positions use natural filename order (`file2` before `file10`). An exact count without identities selects the first N candidates and records that assumption. `source_resolution.selection_manifest` reports selected, missing, ambiguous, excluded, and out-of-range sources. Use `SELECTED_SOURCES` in subsequent file arguments when the selected set is narrower than the attachments. A run must not claim full completion unless every enforced source was consumed.

`source_bindings` records user-declared file purposes such as `metadata`, `expression_matrix`, `annotation`, `gene_set`, `validation`, `instruction`, or `result_table`. The resolved `binding_manifest` is authoritative: use `SOURCE_ROLE:<role>` or `SOURCE_BINDING:<binding_id>` for a uniquely resolved source. A validation-only source must never become the primary analysis input. Explicit missing or ambiguous bindings remain incomplete items.

### read_text_file

Purpose: read task-instruction text such as `question.txt`, `question.md`, `README.txt`, `README.md`, or `task.json` in read-only mode.

Use this for task questions and task descriptions in any collection layout. Do not use `inspect_table_columns` for question or README text files.

Args:

```json
{
  "file_path": "ATTACHED_FILE",
  "max_chars": 20000,
  "start": 0
}
```

This tool does not run analysis, generate plots, modify files, execute code, or read answer keys.

### read_text_files

Purpose: read a complete file-level set of text instructions or documents. Use it whenever the user asks for all/every/each text file, supplies two or more text filenames, or uses a text-file glob. Do not loop through `read_text_file` while keeping only one scalar result.

Args:

```json
{
  "file_paths": "ATTACHED_FILE",
  "pattern": "*.txt",
  "recursive": false,
  "per_file_max_chars": 20000,
  "total_context_budget": 80000
}
```

The reader fully decodes and hashes every selected local file. Model-facing content remains bounded per file and across the batch. Its result includes `requested_count`, `read_count`, failures, consumed paths, and `coverage_complete`. Missing or ambiguous explicitly named files remain unfinished deliverables rather than being replaced by the first available file.

### inspect_task_bundle

Purpose: inspect a task folder in read-only mode, locate `question.txt`/`question.md`, list supported data files, and note excluded answer-key files without reading them.

Use this first when the user provides a directory containing instructions and local inputs.

Args:

```json
{
  "task_dir": "ATTACHED_FILE",
  "max_files": 300,
  "include_text_preview": true,
  "max_text_chars": 6000,
  "include_table_profiles": true,
  "max_profile_files": 100,
  "max_preview_rows": 5
}
```

### inspect_task_collection

Purpose: inspect a root directory containing one or many task subfolders in read-only mode. It also recognizes flat collections where one directory contains numbered instruction files such as `question1.txt`, `question2.txt`, or `task_1.md`, and creates one stable task unit per instruction file. It previews each task question, lists shared/local data files, and notes excluded answer-key files without reading them.

Use this when the user provides a batch root directory, asks to process every subfolder, or asks why the Agent cannot identify files by itself. If a root path is supplied, do not ask the user to manually list child task folders.

Args:

```json
{
  "task_root": "ATTACHED_FILE",
  "max_tasks": 300,
  "max_files_per_task": 2000,
  "include_text_preview": true,
  "max_text_chars": 2500,
  "include_table_profiles": true,
  "max_profile_files_per_task": 100,
  "max_preview_rows": 5
}
```

This tool does not run calculations, generate figures, modify files, execute code, or read answer keys. After it returns the task inventory, any selected analysis or plotting must use only Gene2DiseaseTools white-listed tools.

### solve_task_collection

Purpose: solve supported tasks in a user-provided task collection after the general task-understanding scan. It is independent of any named collection or required instruction filename; it uses discovered task instruction text, explicit user request text, and local supported data tables. It writes per-task answer/status files and never reads answer-key or solution files.

Use this when the user asks to complete, run, solve, answer, or process every task/subfolder. Do not use it for inventory-only requests such as "just list tasks" or "scan only".

Args:

```json
{
  "task_root": "ATTACHED_FILE",
  "max_tasks": 500,
  "max_files_per_task": 2000
}
```

Only the strict general-solver registry is reachable from this tool. Routing may use request semantics, table columns, worksheet structure, cross-table identifiers, and declared format semantics; it must not use task IDs, known outputs, or fixed dataset filenames. Thresholds, sample exclusions, transforms, group references, model formulas, and comparison directions must be traceable to the request, the input schema/data, or an explicitly declared standard. A material unresolved choice produces `needs_clarification` with no final answer.

Outputs include `task_answers.csv`, `task_answers.xlsx` when Excel export is available, `task_answers.txt`, and `task_answers.json`. Each row contains task id, exact instruction source(s), task layout, question excerpt, solver policy, status (`answered`, `answered_with_assumptions`, `partially_completed`, `needs_clarification`, `unsupported`, or `error`), answer, method, evidence, files used, and limitations. The collection result also reports discovered, consumed, and unconsumed instruction files. `unsupported` is an honest final status for workflows that have not yet been implemented in a fully parameterized, collection-independent form.

When `inspect_task_collection` already ran in the same Agent plan, the GUI executor reuses that inventory during `solve_task_collection` instead of scanning the full directory again. Batch-solving plans disable eager table profiling during inventory and let individual solvers read only the data they need.

### inspect_answer_keys_for_solved_tasks

Purpose: after solving tasks, review the official `answer_key.json` files for tasks that already produced rows in `task_answers`. Use this only when the user explicitly asks to view, check, evaluate, or compare against answer keys. Do not use answer keys during solving.

Args:

```json
{
  "task_root": "ATTACHED_FILE",
  "answers_file": "path/to/task_answers.csv",
  "status_filter": "answered"
}
```

If `answers_file` is omitted, the GUI executor uses the latest `task_answers.csv` from the previous Agent output when available. Outputs include `answer_key_review.csv`, `answer_key_review.xlsx` when Excel export is available, `answer_key_review.txt`, and `answer_key_review.json`.

### assess_task_feasibility

Purpose: match the task question and available data files to existing Gene2DiseaseTools Agent tools. This is an assessment step only.

Args:

```json
{
  "task_dir": "last_task_dir"
}
```

This tool does not run calculations or visualizations. It only recommends possible next tools and lists limitations.

### query_result_table

Purpose: read and query any saved CSV/TSV/Excel result without rerunning its analysis. Supported operations include viewing rows; exact numeric comparisons and strict/inclusive boundaries; absolute-value filters; text equality, literal substring/prefix/suffix matching; membership and missing values; nested AND/OR; multi-column ascending/descending sorting; stable ties; Top N, pagination, column projection, deduplication and grouped/simple summary counts. These are allowed built-in operations, not unsupported tasks or plotting operations.

Use directly on existing results or after differential/enrichment/other analysis. `file_path` accepts `last_pvalue_result`, `last_enrichment_result`, `last_table_query_result`, or `STEP_RESULT:<id>:<state_key>`. `file_paths` queries each selected file separately; unspecified Excel worksheets/logical tables are processed separately. Specify sheet_name/table_name/table_index to select one. Never merge independent result files as raw expression matrices.

```json
{"tool":"query_result_table","args":{"file_path":"last_pvalue_result","sort_by":[{"column":"padj","type":"number","ascending":true}],"top_n":10,"columns":["gene_name","log2fc","pvalue","padj"]}}
```

```json
{"tool":"query_result_table","args":{"file_path":"last_enrichment_result","filters":{"all":[{"column":"FDR","operator":"<","value":0.05},{"any":[{"column":"Term","operator":"contains","value":"immune","case_sensitive":false},{"column":"Term","operator":"contains","value":"cell cycle","case_sensitive":false}]}]},"sort_by":[{"column":"FDR","ascending":true}],"top_n":5}}
```

Predicate fields: column, operator (`== != < <= > >= in not_in between contains starts_with ends_with isna notna`), value, optional type (`auto`, `number`, `text`), absolute and case_sensitive. `between` takes [lower,upper] and inclusive=both/left/right/neither. A filters list means AND. Text operations are literal. Sort keys accept absolute, type and ascending. Missing values sort last; ties retain input order. Omit top_n/limit to save all matching rows; only the displayed preview is limited to 20. `columns` selects output fields after filtering/sorting. `offset` is zero-based. `distinct=true` removes exact duplicate rows; a list selects deduplication keys. `aggregations` lists {column,operator,name} using count/size/min/max/mean/median/sum/nunique; optional group_by lists grouping columns. size counts rows, count counts non-missing values. Never claim a simple mean/count is a new fitted statistical result.

No implicit significance or LFC filtering is added. For explicit thresholds, use exact predicates. For a truly unspecified significant population, pass the shared `significance_policy` (mode prefer_bh) and retain every explicit non-P constraint; report the actual metric and fallback. Most-significant ranking alone uses the full eligible table. Explicit column names win; missing or ambiguous columns are reported rather than substituted with a different statistic. Queries export a full CSV, answer preview and readable/auditable rules including source hash and per-stage row counts. An empty match is a valid zero-row result, not an unavailable operation. No additional confirmation is needed for ordinary queries.

### inspect_table_columns

Purpose: read one CSV, TSV, table-like TXT, XLS, XLSX (including the common `.xlxs` filename typo), or GMT file, or merge multiple raw expression tables with the Data Matrix Analysis method. It inspects every Excel worksheet and every detected logical table region, then reports per-table shape, columns, dtypes, first/tail previews, missingness, inferred table role, useful fields, and a request-aware recommended table.

CSV files do not formally contain worksheets. When a CSV/TSV/TXT file contains separate table blocks divided by blank rows or blank columns, each block is exposed as a logical table and inspected separately. Preview files are written per logical table. Reading all tables does not mean every row is copied into model context; previews are bounded while full shapes and structural summaries are retained.

Do not use this for `question.txt`, `README.txt`, Markdown instructions, or task-description text. Use `read_text_file` for one selected text and `read_text_files` for multiple texts.

Args:

```json
{
  "file_path": "ATTACHED_FILE",
  "sheet_name": "optional worksheet selected for downstream use",
  "table_name": "optional logical table selected for downstream use",
  "table_index": 0,
  "max_preview_rows": 8
}
```

Do not silently use the first worksheet when another sheet is more relevant. Inspect all first; pass `sheet_name`, `table_name`, or zero-based `table_index` to a later analysis step when the intended table is clear from the user request and content profile.

### auto_analyze_dataset

Purpose: inspect user-provided table data and automatically run every supported software analysis or plot that matches the detected columns. Use this for broad requests such as "process this file", "analyze this file", "see what results can be produced", or similar requests where the user expects the software to do the work directly.

Args:

```json
{
  "file_path": "ATTACHED_FILE",
  "top_n": 20,
  "fdr_threshold": 0.25,
  "run_downstream": true,
  "include_go": true
}
```

Behavior:

- Always produces table inspection output first.
- Writes `dataset_profile.txt` describing detected file type(s), key columns, numeric/sample-like columns, and expression data profile.
- If multiple raw expression files are attached, merge them first with the same Data Matrix Analysis method, save `merged_raw_data_input.csv`, infer sample groups from filename prefixes where possible, and run p-value analysis when at least two groups are present.
- If multiple transcriptome/proteome/metabolome result tables are attached and the user asks for multi-omics integration, use `integrate_multiomics_results` instead of merging them as raw expression matrices.
- For pure numeric, transcriptome, proteome, and metabolome matrices, mirror Data Matrix Analysis output behavior: create cache-ready CSV/TXT files for Scientific Visualization rather than treating Data Matrix Analysis as a plotting page. Data Matrix Analysis starts with General Numerical Analysis or Omics Feature Analysis. General Numerical Analysis hides omics controls and uses no omics suffix. Omics Feature Analysis has independent ID Conversion and Omics Type controls; each imported file keeps the omics type selected at import time. Do not describe Data Matrix Analysis as mirroring the Gene Set Annotation species selector. Automatic ID conversion currently applies only to transcriptome-style Human ENSG IDs through GeneInfo/MyGene; protein/metabolite IDs require curated mapping. Saving writes a structured `<input>_raw_results` folder whose `Visualization_Plotting` subfolders match chart names only when those files are actually produced, such as `Volcano_Plot/volcano_plot_data.csv`, `Heatmap/heatmap_matrix.csv`, `PCA_Plot/pca_plot_data.csv`, `Venn_Plot/venn_plot_data.csv`, `UpSet_Plot/upset_plot_data.csv`, and `Omics_Correlation_Plot/omics_correlation_plot_data.csv`. Single-omics runs do not create empty Multi_Omics folders. When Data Matrix Analysis imports at least two files tagged as different omics layers and the files already look like differential/statistical result tables, saving also runs multi-omics integration and writes plot-ready files into the corresponding multi-omics chart folders. Raw matrices should produce an integration note rather than a false integrated conclusion. Explain which chart folder/file supports which downstream plot or review task.
- For broad file tasks and analysis tasks, set `run_downstream: true` by default so the executor prioritizes every relevant built-in workflow the detected data can support: p-value/statistical output, cache-ready Data Matrix Analysis files, downstream significant-gene filtering, pathway enrichment, gene/disease/pathway annotation, supported Scientific Visualization images, result exports, and reproducibility records. Use `run_downstream: false` only for quick inspection, format checking, or when the user explicitly asks to avoid downstream work.
- Before p-value analysis, inspect expression values and choose parameters from the data: raw non-negative integer count matrices default to PyDESeq2 (`pydeseq2`); explicitly requested R/Bioconductor DESeq2 uses `deseq2_r`; normalized/log-scale two-group matrices use the shared feature-wise NaN-aware limma-style linear model with empirical Bayes moderation. It omits non-finite observations independently per feature without imputation, retains full-rank saturated coefficients for prior-only moderation, and records observation counts, residual degrees of freedom, fit status, and missing-value policy. Explicit t-test/non-parametric selections remain available. Multi-group choices use ANOVA/Tukey, Welch ANOVA/Games-Howell, or Kruskal/Dunn according to data and group structure. Save the selected method and reason in `pvalue_parameters.txt`.
- If expression scale or sample grouping is ambiguous, stop after inspection/profile output and ask the user for the missing choice instead of running p-value analysis. The user can reply with inline hints such as `data_scale=raw_count`, `data_scale=log2`, `data_scale=normalized_unlogged`, and `conditions={"Control":["C1","C2"],"Treatment":["T1","T2"]}`. If the user then clearly insists on continuing, include `force_continue: true`, `assume_if_ambiguous: true`, and `allow_inferred_groups: true`; the executor will continue only with a recorded default assumption and will write that assumption to `dataset_profile.txt`, `pvalue_parameters.txt`, and the manual reproduction guide.
- If the table looks like differential expression output with gene, log2fc, and p-value/FDR columns, generate a Volcano Plot and run pathway enrichment with the same GSEA implementation used by Gene Set Enrichment, then generate enrichment plots when possible. When `include_go` is true, automatic downstream analysis also runs a separate GO GSEA in `GO_enrichment_builtin_local_gmt` so GO and KEGG standard filenames do not overwrite each other.
- For differential expression output, also create a downstream significant-gene table before gene-level downstream work. Unless the user requests otherwise, filter by `pvalue <= 0.05` when a pvalue column exists, otherwise by the available adjusted/FDR column. Use this processed downstream file for Gene Set Annotation-style disease/pathway annotation and every supported downstream plot that can be built from those outputs, such as Network Chart, gene-disease Heatmap, Pathway Chart, Network Pathway Chart, Chord Chart, and Up-Down Pathway Chart.
- Users can override downstream filtering with hints such as `downstream_filter=all`, `downstream_filter_col=padj`, `downstream_pvalue_threshold=0.01`, or `downstream_log2fc_threshold=1`.
- If the table looks like a multi-group p-value result, extract contrast-level differential-expression tables, then generate supported Volcano and Ridge plots for those contrasts and expand a representative contrast into downstream enrichment/annotation when possible.
- If the table looks like GSEA/enrichment output with Term and NES/FDR columns, generate Bubble and Ridge plots when possible.
- If the table looks like gene-disease network data with gene, disease, and score columns, generate Network and Heatmap-style outputs when possible.
- If the table looks like pathway mapping or GMT-compatible data, generate pathway-related plots when possible.
- If the table looks like an expression matrix, generate Heatmap, Box, and Violin outputs where enough numeric sample columns are available.
- If the table looks like a simple gene list, run Gene Set Annotation-style annotation and export disease/pathway outputs.

Outputs:

- table_inspection.txt
- table_preview.csv
- dataset_profile.txt
- Data Matrix Analysis cache-ready files when p-value/statistical results are produced. These are generated automatically under chart folders only when the matching files exist, e.g. `Visualization_Plotting/Expression_QC/Volcano_Plot/volcano_plot_data.csv`, `Heatmap/heatmap_matrix.csv`, `Heatmap/heatmap_group_config.csv`, `PCA_Plot/pca_plot_data.csv`, `Set_Enrichment/Venn_Plot/venn_plot_data.csv`, `Set_Enrichment/UpSet_Plot/upset_plot_data.csv`, `Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv`, `Supporting_Files/QC_Review/qc_summary.csv`, and `Raw_Data_Analysis/raw_analysis_parameters.txt`
- downstream significant-gene tables and downstream filter parameter files, when differential results are processed
- any result tables and images produced by the matching tools
- README.txt at the task-folder root, explaining the output folder layout and the role of each generated file
- ai_reproducibility.txt with the model, API Base URL, output folder, input files, user parameters, parsed inline parameters, and per-step effective tool arguments. API keys must be redacted.
- ai_manual_reproduction_guide.md with matching GUI pages, page sections, exact settings, method/parameter reasons, and manual rerun instructions.
- internal task_summary.json for audit
- run_log.txt

### run_pvalue_analysis

Purpose: calculate p-value results from an expression matrix.

Args:

```json
{
  "file_path": "ATTACHED_FILE",
  "gene_col": "first column name, optional",
  "metadata_file": "optional sample metadata table",
  "metadata_sample_col": "optional sample identifier column",
  "metadata_group_col": "optional group/condition column",
  "continuous_covariates": ["RIN", "pct_globin"],
  "categorical_covariates": ["batch"],
  "standardize_covariates": true,
  "metadata_strata_col": "optional stratum such as sex",
  "conditions": {
    "Control": ["C1", "C2", "C3"],
    "Treatment": ["T1", "T2", "T3"]
  },
  "test_group": "Treatment",
  "control_group": "Control",
  "test_method": "pydeseq2",
  "lfc_shrinkage": "pydeseq2_adaptive_map",
  "lfc_shrinkage_adapt": true,
  "combine_method": "fisher",
  "p_adjust_method": "BY",
  "is_log2": false,
  "run_pca": true,
  "pca_required": true,
  "pca_transform": "auto",
  "pca_export_formats": ["png", "pdf", "svg"]
}
```

Allowed `test_method` values:

- ttest_ind
- ttest_paired
- anova
- mannwhitneyu
- wilcoxon
- kruskal
- deseq2
- limma
- deseq2_r
- pydeseq2
- voom

`voom` runs native R limma-voom through Rscript: `edgeR::DGEList` -> optional `filterByExpr` -> `calcNormFactors` -> `limma::voom` -> weighted `lmFit` -> `eBayes`. Honor explicit voom/limma-voom requests rather than selecting DESeq2 or Python limma-style. Use raw counts (`data_scale="raw_count"`, `is_log2=false`); reject normalized/log2/TPM/FPKM/CPM input and missing/negative counts. Non-negative estimated counts are supported. R, limma, and edgeR must be available; errors never trigger a different model.

Use `test_group` and `control_group` for effect direction (test minus control). When `conditions` contains more than two groups, both contrast names are required and all supplied groups enter the fitted design. Add continuous/categorical covariates through metadata parameters, and batches through `batch_info` with `batch_correction_method="design"`. Do not pre-correct counts with ComBat. Fisher stratification is supported, with independent fits and diagnostics per stratum.

Voom parameters and defaults:
- `voom_normalization="TMM"`: count library normalization; alternatives TMMwsp/RLE/upperquartile/none.
- `voom_normalize_method="none"`: optional log-CPM between-sample normalization; alternatives scale/quantile/cyclicloess.
- `voom_span=0.5`, `voom_adaptive_span=true`: adaptive span overrides the supplied span; set false for a fixed span. Older limma without adaptive.span requires false or a package update.
- `voom_filter_by_expr=true`, `voom_min_count=10`, `voom_min_total_count=15`, `voom_large_n=10`, `voom_min_prop=0.7`: native edgeR filtering. All-zero features are always excluded. Library sizes are recomputed after filtering, then normalization factors are calculated. Filtered rows stay in the result with NA effect/P/FDR and are excluded from the adjustment family.
- `voom_robust=false`, `voom_trend=false`: native eBayes options. Robust moderation may require statmod. Voom already models the mean-variance relationship, so trend remains false unless explicitly requested.
- `voom_timeout=1800` seconds; `rscript_path` selects R; `p_adjust_method` is BH or BY.
- `lfc_shrinkage="none"` is the only supported LFC mode here. eBayes moderates variances without shrinking log2FC.

The normal result keeps `pvalue`, `padj`, `log2fc`, IDs, and original/processed expression. `export_model_statistics=true` adds the moderated statistic, SE, fit status and source. Diagnostics under `voom/` include observation weights, log2-CPM, filter flags, design, library sizes, normalization factors, trend points/curve, and actual R/limma/edgeR versions and resolved settings. These are native R results; Python limma-style remains separate. This route fits independent observations; voomWithQualityWeights and block/duplicateCorrelation are not exposed. Each voom model is computed afresh.

Example:
```json
{
  "file_path": "ATTACHED_FILE",
  "test_method": "voom",
  "data_scale": "raw_count",
  "is_log2": false,
  "conditions": {"Control": ["C1", "C2", "C3"], "Treatment": ["T1", "T2", "T3"]},
  "test_group": "Treatment",
  "control_group": "Control",
  "voom_normalization": "TMM",
  "voom_filter_by_expr": true,
  "lfc_shrinkage": "none",
  "export_model_statistics": true
}
```

`deseq2_r` calls the actual R/Bioconductor DESeq2 package through Rscript.
Use this method when the user requests R DESeq2, R包的DESeq2, R版DESeq2, or
Bioconductor DESeq2. The Agent defaults to PyDESeq2 for count-model calculations,
including batch-task adapters and multi-group count normalization, preserving the
existing Python precision workflow. An omitted count-data method or bare
`test_method="deseq2"` uses `pydeseq2` unless the request explicitly selects R.
Use `test_method="deseq2_r"` for R and `test_method="pydeseq2"` for Python.
Explicit natural-language engine choices override planner-generated defaults;
unrequested planner R choices must follow the PyDESeq2 default.
Missing R/packages produce an actionable error for an explicit R request;
never silently switch away from the selected engine.

R DESeq2 requires finite, non-negative integer raw RNA-seq counts. Do not use
TPM/FPKM or log2/normalized matrices. It shares the existing selected-feature
prefilter (default total count >= 10 and enough nonzero samples for the design),
sample alignment, batch and optional covariate preparation. The comparison is
`test_group / control_group`: positive log2FC means higher in the test group.
It calls `DESeq()` and `results(contrast=..., pAdjustMethod="BH" or "BY")`,
preserving native pvalues, padj, and NA from Cook's outliers or independent
filtering. `deseq2_alpha` defaults to 0.05 and controls R independent filtering;
it is distinct from downstream result selection thresholds. Results use the
unshrunk Wald GLM coefficient. Currently only `lfc_shrinkage="none"` is supported
for this p-value tool's R route; PyDESeq2 adaptive MAP options are rejected.
Batch RNA-seq adapters that already require shrinkage use R `apeglm` and require
the R package apeglm; their pvalues/padj remain from the unshrunk Wald fit.

The installer includes R, DESeq2, apeglm and their required dependency packages.
Source-only execution needs an available R runtime with these packages. The
optional `rscript_path` argument chooses an Rscript executable; otherwise the
bridge checks `G2D_RSCRIPT`, `R_HOME`, PATH, then Windows R installation folders.
Use standard `R_LIBS_USER`/`R_LIBS` for custom libraries. Missing R/packages or an
R execution error fail explicitly. Package installation is never automatic.
R package version, R version, executable, alpha and independent-filtering policy
are saved in `pvalue_parameters.json` and its readable companion. Explicit
`deseq2_fit_groups`/`deseq2_joint_model_id` support repeated contrasts from one
fitted multi-level R model. For more than two groups, specify a test/control
contrast and the fit-group list; an R omnibus LRT is not exposed here.

Example Agent arguments:

```json
{
  "file_path": "counts.csv",
  "gene_col": "GeneID",
  "conditions": {"Control": ["C1", "C2", "C3"], "Treatment": ["T1", "T2", "T3"]},
  "control_group": "Control",
  "test_group": "Treatment",
  "test_method": "deseq2_r",
  "data_scale": "raw_count",
  "is_log2": false,
  "lfc_shrinkage": "none",
  "deseq2_alpha": 0.05
}
```

For more than two condition groups, use multi-group settings instead of two-group contrast:

- `omnibus_method`: anova, welch_anova, or kruskal
- `posthoc_method`: tukey, games_howell, dunn, or bonferroni
- `do_posthoc`: true or false

`metadata_strata_col` together with `combine_method=fisher` can combine aligned
gene-level p-values from independent strata such as sex after running the
supported Python analysis in each stratum. `p_adjust_method` accepts BH or BY.
No external R/Bioconductor methods are exposed.

This `run_pvalue_analysis` Fisher mode starts from an expression matrix and
reruns the supported differential model inside each metadata stratum. When the
inputs are separate, already computed differential-result tables, use
`combine_differential_pvalues` instead.

Optional covariates are read from `metadata_file`. Continuous covariates are
Z-standardized inside each fitted model (and independently inside each Fisher
stratum) by default. Categorical covariates are reference coded. Missing values,
zero-variance variables, duplicated samples, and rank-deficient/confounded
designs stop the analysis instead of being imputed or silently ignored.

That strict rule applies to model covariates and sample metadata. In a limma
expression matrix, non-finite measurements are instead omitted independently
for each feature without imputation. The shared GUI/Agent fitting core records
`n_observations`, `residual_df`, `fit_status`, and `missing_value_policy`; a
full-rank saturated fit keeps its coefficient and uses the empirical-Bayes
prior for inferential variance.

Use `pydeseq2` (the Agent default) for raw integer count data and `limma` for normalized/log2 expression matrices. The Agent `limma` route is the same feature-wise NaN-aware implementation used by Data Matrix Analysis, not a separate approximation. No `auto` method is exposed: when `test_method` is omitted, the local Agent resolves the concrete default from the confirmed data scale and records `pydeseq2` for raw counts or `limma` for normalized data; an explicit R request is recorded as `deseq2_r` in `pvalue_parameters.txt`. Bare `deseq2` follows the current engine preference. Explicit t-test, paired, or non-parametric methods remain available.
For PyDESeq2 results, `lfc_shrinkage` accepts `none` (the default) or
`pydeseq2_adaptive_map`. The latter applies PyDESeq2's heavy-tailed adaptive MAP
prior to the safely resolved contrast coefficient. It is not advertised as an
exact R `apeglm` execution. When enabled, canonical `log2fc` is the shrunken
estimate, while `model_log2fc` and `log2fc_raw` retain the unshrunk Wald-GLM
coefficient and `log2fc_shrunk` retains the explicit shrunken value. The Wald
statistic, `pvalue`, and `padj` always remain from the unshrunk fit. Output also
records the coefficient, adaptive-prior setting, and per-feature convergence
status. The normalized-count group-mean ratio is retained only as
`descriptive_log2_mean_ratio` and never replaces the model effect.
If the matrix could be either raw counts or normalized/log-transformed expression, require `data_scale` or `is_log2` before first execution. If the user explicitly instructs the Agent to continue after the warning, pass `force_continue: true` and `assume_if_ambiguous: true` so the executor can proceed with a recorded default assumption.

Outputs:

- pvalue_result.csv
- pvalue_result.xlsx when `write_xlsx` is true or the table is below the configured row limit
- pvalue_parameters.txt
- `pca_plot_data.csv`, `pca_sample_metadata.csv`, `pca_sample_qc.csv`, and `pca_features_used.csv`
- `pca_analysis_audit.txt` recording the full-matrix scope, transform, feature filtering, sample count, and explained variance
- `pca.png`, `pca.pdf`, and `pca.svg` unless other `pca_export_formats` are requested
- cache-ready Data Matrix Analysis CSV/TXT companion files for Scientific Visualization when enough sample/expression columns are available. They are generated automatically under chart-specific folders such as `Volcano_Plot/volcano_plot_data.csv`, `Heatmap/heatmap_matrix.csv`, `Heatmap/heatmap_group_config.csv`, `Box_Plot/box_plot_matrix.csv`, `Violin_Plot/violin_plot_matrix.csv`, `PCA_Plot/pca_plot_data.csv`, `General/group_summary_for_bar_line_plots.csv`, `Venn_Plot/venn_plot_data.csv`, `UpSet_Plot/upset_plot_data.csv`, `Omics_Correlation_Plot/omics_correlation_plot_data.csv`, `QC_Review/qc_summary.csv`, and `Raw_Data_Analysis/raw_analysis_parameters.txt`
- plot-ready multi-omics integration files when Data Matrix Analysis receives at least two result-like input files tagged as different omics layers: `Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv`, `Multi_Omics_Evidence_Heatmap/multiomics_evidence_heatmap_data.csv`, `Omics_Correlation_Plot/omics_correlation_plot_data.csv`, `Venn_Plot/multiomics_venn_plot_data.csv`, `UpSet_Plot/multiomics_upset_plot_data.csv`, `Functional_Evidence_Network/functional_evidence_network_edges.csv`, mapping templates, figure plan, summary, and report companions. If the files are raw matrices, expect an integration note instead.

For large tables, prefer CSV plus `pvalue_parameters.txt` unless the user specifically asks for Excel. Optional parameters: `write_xlsx` and `xlsx_row_limit`.

### run_gene_os_survival

Purpose: calculate gene-wise overall-survival associations from an aligned
gene-by-sample expression matrix and patient metadata.

Args:

```json
{
  "file_path": "expression.csv",
  "gene_col": "GeneID",
  "metadata_file": "clinical.csv",
  "metadata_sample_col": "sample",
  "time_col": "OS_time_days",
  "event_col": "OS_event",
  "p_adjust_method": "BH",
  "min_group_size": 5,
  "curve_top_n": 20
}
```

For every gene, the tool uses all matched patients with finite expression,
non-negative OS time, and a 0/1 event indicator. It splits the cohort at that
gene's median: High is expression strictly greater than the median and Low is
expression less than or equal to the median. It performs the standard
two-sided, one-degree-of-freedom log-rank test and adjusts all estimable gene
P-values with BH or BY. The result table records the cutoff, group sizes,
events, Kaplan-Meier median OS, raw P, adjusted P, and analysis status. A KM
step-point table is exported for the leading `curve_top_n` genes.

### run_gene_cox_analysis

Purpose: fit censoring-aware gene-wise Cox proportional-hazards models from a
normalized gene-by-sample expression matrix and aligned clinical metadata. The
entry point is the AI Assistant page; the executor calls the registered G2D Cox
core and writes both results and a readable parameter/audit record.

Single-cohort example:

```json
{
  "file_path": "normalized_expression.csv",
  "gene_col": "gene_name",
  "metadata_file": "clinical.csv",
  "metadata_sample_col": "sample_id",
  "time_col": "OS_time_days",
  "event_col": "OS_event",
  "models": ["univariable", "multivariable"],
  "continuous_covariates": ["age"],
  "categorical_covariates": ["sex", "stage"],
  "standardize_expression": true,
  "standardize_continuous": true,
  "ties": "efron",
  "p_adjust_method": "BH",
  "min_samples": 20,
  "min_events": 5
}
```

Rules:

- `event_col` must use 0 for censored and 1 for an observed event; survival
  time must be positive.
- Univariable and multivariable models are separate model families. A
  multivariable model is available only when at least one estimable covariate is
  supplied. Continuous and categorical covariates are handled explicitly;
  categorical reference levels are saved in the audit.
- With the default standardization, HR is reported per one within-cohort SD of
  expression. Output includes log-HR (`beta_logHR`), SE, z, raw P, model-wise
  BH/BY-adjusted P, HR, 95% CI, sample/event counts, events per parameter, and
  gene-level fit status.
- For `cohort_definitions`, every cohort is fitted independently. Optional meta
  analysis combines log-HR and SE by inverse variance; it never pools expression
  matrices. PM random effects are the default, with fixed, HKSJ, Q, I2, and tau2
  sensitivity fields retained.
- Spearman correlation with observed survival time is not a Cox model and is
  not substituted for this analysis.

Outputs include per-cohort `*_gene_cox_results.csv`,
`gene_cox_results_all_cohorts.csv`, optional `gene_cox_meta_results.csv`, and
JSON plus readable TXT parameter summaries. Excel export is optional.

### run_joint_pca_analysis

Purpose: compare samples from two or more independent compatible expression
datasets in one PCA coordinate system. This tool does not overlay separately
calculated PCA score tables.

```json
{
  "dataset_definitions": [
    {
      "dataset_label": "GSE31210_count",
      "file_path": "matrix_1.csv",
      "gene_col": "gene_name",
      "conditions": {"normal": ["N1", "N2"], "tumor": ["T1", "T2"]},
      "data_scale": "raw_count",
      "omics_type": "transcriptome"
    },
    {
      "dataset_label": "CPTAC_trans",
      "file_path": "matrix_2.csv",
      "gene_col": "gene_name",
      "metadata_file": "metadata_2.csv",
      "metadata_sample_col": "sample",
      "metadata_group_col": "group",
      "data_scale": "normalized_log2",
      "omics_type": "transcriptome"
    }
  ],
  "show_ellipse": true,
  "show_labels": false,
  "export_formats": ["png", "pdf", "svg"],
  "dpi": 300
}
```

Each dataset is transformed independently, duplicate genes are averaged,
missing/zero-variance genes are audited, common retained genes are aligned,
and every common gene is Z-standardized within its source dataset. All samples
are then concatenated and decomposed once. Output groups use `Dataset | Group`.

Outputs include `joint_pca_plot_data.csv`, `joint_pca_common_features.csv`,
`joint_pca_sample_metadata.csv`, `joint_pca_analysis_audit.txt`, and PCA
PNG/PDF/SVG files. Ordinary joint PCA is rejected when definitions explicitly
declare different omics types unless the expert override is supplied.

### run_robust_rank_aggregation

Purpose: combine at least two evidence rankings with the standard unweighted
Robust Rank Aggregation method used by the R package `RobustRankAggreg`.

RRA is an Agent-only workflow. It is invoked through `run_robust_rank_aggregation`
from the AI Assistant and is not exposed as a standalone GUI page.

Wide-table example:

```json
{
  "file_path": "ATTACHED_FILE",
  "item_col": "gene",
  "rank_columns": ["de_consistency_score", "crosstalk_score", "cox_pvalue"],
  "rank_directions": {
    "de_consistency_score": "descending",
    "crosstalk_score": "descending",
    "cox_pvalue": "ascending"
  },
  "missing_policy": "bottom",
  "tie_method": "min",
  "exact": false,
  "fdr_threshold": 0.05
}
```

Multiple ordered-list example:

```json
{
  "file_paths": "ATTACHED_FILE",
  "item_col": "gene",
  "score_col": "pvalue",
  "ascending": true,
  "universe_size": 20000,
  "missing_policy": "bottom",
  "exact": false,
  "fdr_threshold": 0.05
}
```

Rules and outputs:

- Standard RRA gives every list equal contribution. It has no user-adjustable
  weights; a weighted composite score is a different method.
- `RRA_score` reproduces the reference beta order-statistic score. With the
  default `exact=false`, the correction is
  `min(raw_min_beta * valid_list_count, 1)`.
- `RRA_padj_BH` is a separate multiple-testing correction across result items.
  Do not describe it as the raw package score.
- `universe_size` is the total rankable candidate count N and strongly affects
  partial-list results. If omitted, the observed item union/row count is used and
  that assumption is audited.
- `missing_policy=bottom` means an item was omitted from a partial top list and
  receives normalized rank 1. `structural_na` means the item could not have been
  measured on that platform and that list is ignored for the item.
- `exact=true` mirrors the package's optional exact correction but is advanced
  and numerically unstable; keep `false` unless exact reproduction was requested.
- Outputs are `standard_RRA_ranked_results.csv`,
  `standard_RRA_rank_matrix.csv`, `standard_RRA_significant_BH.csv`, and readable
  plus JSON parameter records. Optional Excel contains the same three tables.

### combine_differential_pvalues

Purpose: align two or more already computed differential-result tables by gene,
combine their raw/nominal p-values with Fisher's method, and adjust the combined
p-values with BH or BY. This tool does not rerun differential expression.

Basic args:

```json
{
  "file_paths": "ATTACHED_FILE",
  "dataset_labels": ["cohort_1", "cohort_2"],
  "gene_col": "geneid",
  "pvalue_col": "pvalue",
  "effect_col": "log2fc",
  "p_adjust_method": "BH",
  "require_all": true,
  "fdr_threshold": 0.05,
  "write_xlsx": false
}
```

Column names are auto-detected when the overrides are omitted. Use
`result_definitions` when files use different worksheets or column names:

```json
{
  "result_definitions": [
    {
      "file_path": "cohort_a.xlsx",
      "sheet_name": "DEG",
      "dataset_label": "cohort_a",
      "gene_col": "symbol",
      "pvalue_col": "P.Value",
      "effect_col": "logFC"
    },
    {
      "file_path": "cohort_b.csv",
      "dataset_label": "cohort_b",
      "gene_col": "gene_id",
      "pvalue_col": "pvalue",
      "effect_col": "log2FoldChange"
    }
  ],
  "p_adjust_method": "BY",
  "require_all": false,
  "min_valid_results": 2,
  "fdr_threshold": 0.05
}
```

Rules:

- Fisher inputs must be raw/nominal p-values in [0, 1]. `padj`, FDR, and
  q-value columns are rejected instead of being silently substituted.
- Gene identifiers are stripped and outer-aligned. Empty or duplicate gene IDs
  stop the run because the row correspondence would be ambiguous.
- `require_all=true` combines a gene only when every input has a valid p-value.
  With `require_all=false`, `min_valid_results` defaults to 2, so a single-study
  p-value is never presented as a Fisher result.
- Fisher calibration assumes independent input tests. Shared samples or strongly
  correlated datasets may make combined p-values anti-conservative.
- When every table has a compatible log2 effect column, `mean_log2fc` and
  `direction_consistency` are descriptive audits only. They are not fixed-effect
  or random-effects meta-analysis estimates.

Outputs:

- `fisher_combined_all.csv`: outer-aligned audit table, including failed/missing statuses
- `fisher_combined_complete.csv`: genes with a valid Fisher result
- `fisher_significant.csv`: complete genes passing the configured BH/BY threshold
- `fisher_significant_direction_concordant.csv`: optional concordant subset when every input has log2FC
- `fisher_input_audit.csv`: file, label, selected columns, row counts, and missingness
- `fisher_parameters.txt`: method, assumptions, thresholds, counts, and limitations
- `fisher_combined_results.xlsx` when requested or below the row limit

### meta_analyze_differential_results

Purpose: pool feature-level differential effects from at least two independent
datasets measuring the same omics layer and biological contrast. This tool
combines result tables; it does not concatenate raw matrices or remove batch
effects.

```json
{
  "file_paths": "SELECTED_SOURCES",
  "dataset_labels": ["cohort_1", "cohort_2", "cohort_3"],
  "omics_type": "transcriptomics",
  "independence_status": "confirmed",
  "effect_metric": "log2fc",
  "target_contrast": "Disease_vs_Control",
  "gene_col": "geneid",
  "effect_col": "log2fc",
  "se_col": "lfcSE",
  "pvalue_col": "pvalue",
  "random_effect_method": "PM",
  "primary_pvalue": "random",
  "p_adjust_method": "BH",
  "min_valid_results": 2
}
```

Rules:

- `omics_type` must be declared once globally or for every input. Explicitly
  different values are rejected; use multi-omics integration instead.
  `independence_status=overlapping` is also rejected.
- Effects must be unshrunk, contrast-aligned, and on one common scale. Use
  `effect_multiplier=-1` in a per-file `result_definition` to reverse a stored
  contrast.
- PM random effects are the default primary estimator. Fixed effects and HKSJ
  are sensitivity results; Q and I-squared never switch the model.
- Primary inference can be `random`, `random_hksj`, or `fixed`. Fisher and
  signed Stouffer remain auxiliary evidence only.
- Two-study significant concordant results are graded `limited`; two-study
  direction disagreements are `conflicting`. Neither can enter the
  high-confidence concordant output.

Outputs additionally include `meta_evidence_graded.csv`,
`meta_conflicting_features.csv`, and `meta_two_study_limited.csv`, alongside
the complete, significant, high-confidence concordant, high-heterogeneity,
input-audit, parameter, and optional Excel results.

### run_rna_protein_spearman

Purpose: calculate and plot the two RNA-protein correlation views used by
Supplementary Figure S3A/B: sample-wise Spearman distributions within two
groups, and gene-wise RNA-protein correlations compared between those groups.
The same call also writes one paired group scatter figure for every selected
Panel B gene.

Two input forms are supported:

- Long mode: one table with gene, sample, group, RNA expression, and protein
  expression columns; an optional pair/patient column enables paired-only
  filtering.
- Wide mode: one gene-by-sample RNA matrix, one gene-by-sample protein matrix,
  and a metadata table containing sample and group columns. Sample identifiers
  must match exactly across all three files.

Example long-mode call:

```json
{
  "input_format": "long",
  "file_path": "ATTACHED_FILE",
  "gene_col": "gene",
  "sample_col": "sample",
  "group_col": "sample_type",
  "pair_col": "patient_id",
  "rna_col": "rna_expression",
  "protein_col": "protein_expression",
  "group_a": "Tumor",
  "group_b": "NAT",
  "paired_only": true,
  "max_missing_fraction": 0.5,
  "min_pairs_sample": 10,
  "min_pairs_gene": 5,
  "fdr_threshold": 0.1,
  "selection_mode": "opposite_direction",
  "significance_scope": "either",
  "max_genes": 24,
  "export_formats": ["png", "pdf", "svg"]
}
```

Use `selected_genes` to preserve an explicit Panel B gene list and order. When
it is omitted, the tool ranks genes by absolute between-group rho difference
after applying `selection_mode` and `significance_scope`. An optional
`annotation_file` with gene/category/color columns controls the category strips
and legend. The built-in Figure S3B categories are used automatically for the
24 published example genes.

Outputs include sample-wise and gene-wise correlation tables, group-specific
BH FDR, a missingness/filter audit, exact selected scatter points, Panel A and
Panel B figures, `individual_gene_scatter_manifest.csv`, and one Tumor/NAT-style
paired scatter figure per selected gene. Dashed fitted lines are visual guides;
the reported coefficient and p-value are always Spearman statistics.

### integrate_multiomics_results

Purpose: integrate two or more transcriptome, proteome, metabolome, or generic differential-result tables into reviewable multi-omics candidate tables and automatically generate the standard multi-omics figures.

Args:

```json
{
  "file_paths": "SELECTED_SOURCES",
  "dataset_labels": ["Dataset 1", "Dataset 2"],
  "significance_col": "pvalue",
  "significance_operator": "<",
  "pvalue_threshold": 0.05,
  "log2fc_threshold": 0.0,
  "intersection_mode": "at_least_k",
  "intersection_min_datasets": 2,
  "intersection_basis": "significant",
  "max_network_features": 300,
  "mapping_file": "optional user-provided ID mapping table",
  "generate_figures": true,
  "multiomics_figure_formats": ["png", "pdf"]
}
```

Behavior:

- Reads each selected CSV/TSV/TXT/XLS/XLSX table separately and keeps repeated basenames as distinct datasets when their full paths differ. Wide CSV/TSV differential tables load only recognized identifier/statistic columns when possible.
- Detects omics layer from `omics_type` columns, file names, or feature columns such as gene/protein/metabolite/compound.
- Standardizes common feature, log2FC, p-value, and FDR/padj column names.
- Assigns candidate status from the explicitly selected raw p-value or adjusted/FDR threshold plus log2FC threshold, or from existing direction/status columns when present. `significance_col=pvalue` and `significance_col=padj` are strict and are never silently interchanged; `auto` retains adjusted-p-preferred legacy behavior. `significance_operator` preserves the exact `<` versus `<=` boundary in the intersection heatmap.
- Integrates candidates by standardized feature key, then scores them by candidate omics support count, significant omics count, direction consistency, p/FDR evidence, and effect size.
- Does not silently invent ID mappings. UniProt, HMDB, KEGG Compound, or metabolite-to-gene mapping still requires a curated mapping table or later annotation step.
- If `mapping_file` is provided, gene/protein source IDs may map into a shared gene-level integration key. Metabolite mappings are annotation-only: each measured metabolite/lipid feature keeps its original integration key even when multiple features share a generic HMDB or KEGG Compound target. Common mapping columns include `source_id`, `input_id`, `feature_id`, `uniprot`, `hmdb`, or `kegg_compound` mapped to `canonical_id`, `mapped_feature`, `target_gene`, or `gene_symbol`.

Outputs:

- `multiomics_standardized_results.csv`: row-level standardized transcriptome/proteome/metabolome records.
- `multiomics_integrated_candidates.csv`: ranked cross-omics candidate table with support counts, direction consistency, priority class, and recommended follow-up plot; preferred input for Multi-Omics Priority Plot.
- `multiomics_report.md`: readable integration report that explains what was standardized, what candidate classes mean, which conclusions are currently supported, which conclusions are not supported yet, and which plots/workflows should be run next.
- `multiomics_candidate_followup_table.csv`: candidate-specific next-step table with recommended plots, required files, interpretation questions, and cautions.
- `multiomics_pathway_ready_features.csv`: pathway-preparation table separating gene-enrichment-ready candidates from protein/metabolite rows that still need curated mapping.
- `multiomics_pathway_ranked_genes.csv` and `multiomics_pathway_ranked_genes.rnk`: ranked gene inputs for GO/KEGG/GSEA follow-up after checking organism and gene symbols.
- `multiomics_evidence_matrix.csv`: wide per-feature evidence matrix with per-omics log2FC, p/FDR, direction, candidate, and significance flags.
- `multiomics_feature_intersection_direction_matrix.csv`: feature-by-dataset log2FC matrix filtered by `intersection_mode`; same-omics datasets remain separate columns.
- `multiomics_feature_intersection_selection.csv` and `multiomics_feature_intersection_members.csv`: complete selection audit and long retained-member evidence for exact feature intersections.
- `multiomics_omics_summary.csv`: omics-layer QC summary with detected rows, candidates, significant features, missing values, and mapping counts.
- `multiomics_correlation_pairs.csv`: pairwise cross-omics log2FC table for Omics Correlation Plot.
- `multiomics_common_mechanism_table.csv`: feature-to-pathway audit table used to build pathway-level plots.
- `multiomics_pathway_evidence_matrix.csv`: one-row-per-pathway matrix with raw per-omics evidence and 0-100 within-omics percentiles for Multi-Omics Evidence Heatmap.
- `multiomics_pathway_intersection_direction_matrix.csv`: pathway-by-dataset direction matrix. It uses signed GSEA NES when `pathway_result_files` are supplied, otherwise mean log2FC of unique mapped member features.
- `multiomics_pathway_intersection_selection.csv` and `multiomics_pathway_intersection_members.csv`: complete pathway selection audit and long retained-member evidence.
- `multiomics_pathway_priority.csv`: unique pathway ranking for Multi-Omics Priority Plot.
- `multiomics_pathway_correlation_pairs.csv`: paired within-omics pathway evidence percentiles for Omics Correlation Plot; this is ranking concordance across pathways, not sample-level pathway activity correlation.
- `multiomics_correlation_summary.csv`: per-omics-pair concordance summary with n, Pearson r, same-direction counts, and opposite-direction counts.
- `multiomics_feature_sets_for_venn.csv`: wide candidate-set table for Venn Plot from cache.
- `multiomics_feature_set_members.csv`: exact membership audit table for Venn/candidate sets.
- `multiomics_upset_intersections.csv`: exact intersection-size summary for UpSet Plot when more than three sets are useful.
- `multiomics_network_edges.csv`: source-target evidence edge table suitable for Functional Evidence Network.
- `multiomics_input_overview.csv`: detected omics type, rows, candidate count, and columns used for each input file.
- `multiomics_figure_plan.csv`: recommended table/figure plan linking each result file to Scientific Visualization modules and interpretation focus.
- `multiomics_report.md`: readable report explaining inputs, candidate priorities, figure plan, limitations, and next analyses.
- `multiomics_mapping_issues.csv`: soft warnings for missing p/FDR/log2FC/omics columns.
- `multiomics_summary.txt`, `multiomics_method_notes.txt`, and `multiomics_integration_parameters.txt`.
- `multiomics_figure_manifest.csv` plus PNG/PDF figures for feature priority, feature evidence heatmap, log2FC concordance, pathway priority, pathway evidence heatmap, and pathway concordance when their source tables contain data.

### query_reactome

Purpose: query the current official Reactome Content Service or Analysis Service without adding a third-party Reactome wrapper dependency.

Modes:

- `version`: return the live Reactome database version.
- `pathway`: retrieve one `R-HSA-*` stable pathway record; set `include_participants=true` to export its physical entities.
- `search`: search current pathway records by keyword and species.
- `analyze`: submit genes or identifiers, or a gene-list file, to the Reactome Analysis Service.
- `token`: retrieve a prior Analysis Service result by token.
- `auto`: infer the mode from `stable_id`, `token`, identifiers/file input, or `query`.

Args:

```json
{
  "mode": "analyze",
  "identifiers": ["TP53", "PTEN", "MYC"],
  "species": "Homo sapiens",
  "project_to_human": true,
  "include_disease": true,
  "include_interactors": false,
  "page_size": 100,
  "pvalue": 1.0,
  "timeout": 30,
  "fallback_local": true
}
```

When `metadata_file` is supplied and `conditions` is omitted, the executor maps metadata sample identifiers to expression-matrix column names and builds groups from the metadata group column. Explicit column names take precedence; otherwise suitable sample and group columns are inferred and recorded. At least two non-empty matched groups are required. A file bound as `validation` must not be used for this purpose.

For a file, use `file_path`, optional `sheet_name`/`table_name`/`table_index`, and optional `gene_col`. The tool writes the raw official response, a flat CSV result, and a readable query summary. The Analysis Service token is retained in the result and summary so a later `mode=token` call can continue the query. If the API is unavailable and `fallback_local=true`, only the bundled Homo sapiens Reactome GMT can be used. The fallback reports stable IDs and exact gene-membership overlaps and deliberately leaves p-value/FDR empty.

Outputs:

- `reactome_<mode>_raw.json`
- `reactome_<mode>_results.csv`
- `reactome_pathway_participants.csv`, when requested and available
- `reactome_query_summary.json/txt`

Use `run_pathway_enrichment`, not `query_reactome`, for local GSEA/ORA from a differential-expression result or for a fixed historical Reactome release.

### query_gene_list

Use this only for an explicit gene annotation, gene-disease association, or gene-to-pathway mapping request. Do not append it automatically after differential expression, GSEA, or ORA.

Purpose: run Gene Set Annotation-style disease association lookup for a list of genes, optionally also exporting KEGG pathway mapping files. Disease querying uses the same Open Targets access path and score threshold used by the Gene Set Annotation worker. Related genes use the same local `gn.txt` lookup.

Args:

```json
{
  "file_path": "ATTACHED_FILE",
  "gene_col": "optional gene column name",
  "genes": ["TP53", "BRCA1"],
  "species": "Human",
  "disease_filter": "",
  "include_pathways": true,
  "include_go": false,
  "include_reactome": false,
  "reactome_page_size": 100
}
```

Use `genes` for a short typed list, or `file_path` for a CSV/TSV/TXT/XLSX gene list. If `gene_col` is omitted, the first column is used. For GO, Gene Ontology, GO annotation, GO enrichment, biological process, molecular function, or cellular component requests, keep `include_go: true`; the executor writes `gene_go_mapping.csv` plus `gene_go_mapping.gmt` from the bundled local GO GMT when available and falls back to the built-in GO query if needed.

Set `include_reactome: true` only for an explicit current Reactome annotation request. This submits the same genes to `query_reactome` in analyze mode and adds the Reactome result files to the gene-query outputs.

Outputs:

- gene_disease_results.csv
- gene_disease_results.xlsx
- network_graph_data.csv
- gene_pathway_mapping.csv, when pathway export is enabled
- gene_pathway_mapping.gmt, when pathway export is enabled
- gene_go_mapping.csv/gmt, when `include_go` is true and GO lookup succeeds
- reactome_analyze_results.csv and the raw/query-summary files, when `include_reactome` is true
- gene_query_summary.txt

### search_single_gene

Purpose: run Single-Gene Association-style lookup for one gene and export the same disease/network/pathway style files as `query_gene_list`.

Args:

```json
{
  "gene": "TP53",
  "species": "Human",
  "disease_filter": "",
  "include_pathways": true
}
```

### generate_visualization_plot

Purpose: generate an image through built-in plotting functions where possible.

Args:

```json
{
  "file_path": "last_pvalue_result",
  "plot_type": "volcano",
  "title": "Volcano Plot",
  "export_formats": ["pdf"],
  "pvalue_threshold": 0.05,
  "log2fc_threshold": 1.0,
  "up_color": "#d73027",
  "down_color": "#4575b4",
  "ns_color": "#bdbdbd",
  "mark_method": "Mark TOPN",
  "top_n": 10,
  "regulation_type": "Both",
  "rank_by": "padj",
  "both_top_mode": "per_direction"
}
```

For Volcano Plot and two-group expression Heatmap Top N modes, `rank_by` can be
`log2fc` or `padj`. With `regulation_type="Both"`, `both_top_mode="overall"`
selects N features total, while `"per_direction"` selects up to N up-regulated
and N down-regulated features.

For `plot_type=upset`, common arguments are `mode`, `set_cols`, `item_col`, `group_col`, `signature_col`, `size_col`, `label_col`, `top_n`, `max_sets`, `sort_by`, `show_counts`, and colors. Prefer `last_multiomics_upset`, Data Matrix Analysis `_analysis_upset_intersections.csv`, or AI `multiomics_upset_intersections.csv` when available.

For `plot_type=omics_correlation`, common arguments are `x_col`, `y_col`, `pair_col`, `label_col`, `color_col`, `omics_col`, `feature_col`, `value_col`, `top_n_labels`, `max_pairs`, `show_regression`, and `show_labels`. Prefer `last_multiomics_correlation_pairs`, Data Matrix Analysis `Visualization_Plotting/Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv`, or AI `multiomics_correlation_pairs.csv` when available.

For `plot_type=multiomics_evidence_heatmap`, common arguments are `feature_col`, `label_col`, `top_n`, `show_values`, `cluster_rows`, `value_suffix`, `title_fontsize`, `label_fontsize`, and `tick_fontsize`. Prefer `last_multiomics_evidence_matrix` or AI `multiomics_evidence_matrix.csv` when available. This plot gives a candidate-by-omics overview: cell color is log2FC, `*` means significant/candidate evidence for that omics layer, and blank cells mean missing or unmapped evidence.

For `plot_type=gene_clustered_bubble_matrix`, `pathway_clustered_bubble_matrix`, or the generic `multi_dataset_clustered_bubble_matrix`, supply a long table with one entity-dataset row. Common arguments are `label_col`, `dataset_col`, `effect_col`, `significance_col`, `significant_col`, `annotation_col`, `dataset_order`, `top_n`, `significance_threshold`, `significance_operator`, `cluster_rows`, `cluster_method`, `cluster_metric`, `color_limit`, and `cmap`. The gene form normally reads `last_multiomics_intersection_feature_members` and maps log2FC to a zero-centered blue-white-red scale; bubble area maps to `-log10(pvalue)`. The pathway form normally reads `last_multiomics_intersection_pathway_members`, maps GSEA NES to color, and maps `-log10(padj/FDR)` to bubble area. Missing cells stay blank and non-significant observations remain small/faint unless disabled. Every run exports normalized long data, displayed rows, dendrogram row order, the displayed effect matrix, and a render manifest. For a four-result-table request asking for gene and pathway figures separately, reuse each validated same-dataset `Pathway_Analysis/kegg_gsea_result_data.csv` when it exists; otherwise run an independent complete-table KEGG GSEA step for that dataset. Do not reuse an ORA result as signed pathway direction.

For `plot_type=gene_pathway_interaction_network`, use one of two explicit modes. Generic mapping mode accepts a long mapping table in `file_path`, auto-detects gene and pathway columns, and optionally accepts `gene_col`, `pathway_col`, `dataset_col`, `effect_col`, and `significance_col`. Multi-dataset KEGG mode accepts equal-length ordered `dataset_labels`, `gsea_files`, and `de_files`; `file_path` can be a selected-pathway/intersection matrix defining the retained pathways. Apply `fdr_threshold` to pathway FDR and same-dataset gene FDR/padj, and use `key_gene_top_n` for the number of readable central key-gene labels. Rank central genes by dataset support count first: genes supported by both datasets precede genes supported by only one dataset; then break ties by pathway degree and absolute mean log2FC. The output is a bipartite gene-to-pathway network, not a gene-disease, pathway-pathway, or physical PPI network. It exports PNG/PDF/SVG plus `gene_pathway_dataset_evidence.csv`, `gene_pathway_edges.csv`, `gene_pathway_nodes.csv`, `pathway_gene_selection_audit.csv`, and `top_key_genes.csv`.

For `plot_type=multiomics_priority_plot`, common arguments are `feature_col`, `score_col`, `candidate_count_col`, `significant_count_col`, `priority_col`, `direction_col`, `top_n`, `sort_by`, `color_by`, `show_counts`, and `show_score_labels`. Prefer `last_multiomics_candidates` or AI `multiomics_integrated_candidates.csv`. This plot ranks candidates for follow-up: bubble size shows candidate omics count, ring width shows significant omics count, color shows priority class or direction consistency, and C/S labels show candidate/significant support counts.

For `plot_type=bubble`, `pathway`, pathway-level `ridge`, `up_down_pathway`, `chord_diagram`, `network_pathway`, or `chord_chart`, pass `pathway_filter: ["cell cycle", "apoptosis"]` to draw one or multiple matching pathways before Top N selection. `pathway_match` can be `contains` (default, case-insensitive related-name matching) or `exact`. Targeted bubble plots retain requested rows above the FDR threshold by default; set `include_nonsignificant_targets=false` to enforce it.

Supported `plot_type` values:

- volcano
- heatmap
- pca
- omics_correlation
- multiomics_evidence_heatmap
- multi_dataset_clustered_bubble_matrix
- gene_clustered_bubble_matrix
- pathway_clustered_bubble_matrix
- multiomics_priority_plot
- venn
- upset
- bubble
- ridge
- pvalue_ridge
- network
- functional_evidence_network
- gene_pathway_interaction_network
- four_method_hub_network
- functional_gene_network
- pathway
- up_down_pathway
- chord_diagram
- network_pathway
- box
- violin
- chord_chart
- pie
- line
- bar
- multiomics_pathway_state_marker_matrix
- multiomics_state_trajectory
- protein_acetylation_logfc_scatter_male
- protein_acetylation_logfc_scatter_female
- protein_acetylation_logfc_scatter_sex_panels
- sirt3_sirt4_timecourse_with_significance
- nad_nadh_ratio_timecourse
- common_direction_metabolome_transcriptome_scatter
- common_direction_proteome_acetylome_scatter
- ptmsea_enrichment_bubble_matrix
- multi_tissue_differential_gene_upset
- assay_tissue_differential_analyte_matrix

For PCA Plot, use Data Matrix Analysis `Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv` when available and include `pc_x`, `pc_y`, `group_col`, and `sample_col` only when the defaults (`PC1`, `PC2`, `group`, `sample`) are not correct. For Omics Correlation Plot, use pair tables with `log2fc_x`, `log2fc_y`, and `omics_pair`, or standardized rows with `feature_key`, `omics_type`, and `log2fc`; it saves `omics_correlation_summary.csv` when generated by the Agent. For line and bar charts, include `x_col`, `y_col`, and optionally `group_col`. For pie charts, use the first two columns unless the user names category and value columns. For expression heatmap, box, and violin plots, include `conditions` when group assignments are needed. Box and violin plots write the selected gene's padj inside the figure: they prefer an existing padj/FDR value, then a sibling ranked-features cache file, and otherwise calculate a grouped test followed by BH correction; `padj_fontsize` controls that annotation. For pathway, up_down_pathway, chord_diagram, network_pathway, and chord_chart, use a GMT file or a `gene_name,pathway` mapping table.

Outputs:

- image files in the requested formats, usually PNG/PDF/SVG. PDF exports from editable single figures should keep a same-stem internal `.mplfig` companion when generated through the GUI save path, so Figure Composer can later import the PDF with recognizable draggable/hideable legends.

#### Deterministic Arial specialized plots

These stable indices describe reusable chart functions and required data semantics. Do not use a paper Figure/Supplement number as `plot_type`, and do not route these types to `create_custom_plot_template`. They validate plot-ready columns, use Arial, preserve table statistics, export requested PNG/PDF/SVG files, and write displayed/audit rows as CSV. Paper panel numbers may be retained only as provenance or an optional display annotation.

- `multiomics_pathway_state_marker_matrix`: primary columns `pathway_name,omics,state`; `secondary_file` must contain `term_name` for the selected pathway order.
- `multiomics_state_trajectory`: columns `ome,path,non_null_path,state_1w,state_2w,state_4w,state_8w`; displays the top five complete non-null trajectories and the fixed assay legend order.
- `protein_acetylation_logfc_scatter_male` and `protein_acetylation_logfc_scatter_female`: columns `protein_class,protein_log2fc,acetyl_log2fc`. `protein_acetylation_logfc_scatter_sex_panels` uses the male table as `file_path` and the female table as `secondary_file`.
- `sirt3_sirt4_timecourse_with_significance`: columns `gene,sex,timepoint,mean_log2_change,se,significance`; stars are read from the table and remain centered on their measured point.
- `nad_nadh_ratio_timecourse`: columns `sex,group,mean,sd`; draws mean ± SD in Control, 1w, 2w, 4w, 8w order.
- `common_direction_metabolome_transcriptome_scatter` and `common_direction_proteome_acetylome_scatter`: columns `NES_x,NES_y,direction_pair`; display only common-up red and common-down blue points on -2..2 axes and export the retained points plus Spearman summary.
- `ptmsea_enrichment_bubble_matrix`: columns `group,label,tissue,contrast,nes,adjusted_p`; clusters rows within the configured groups and draws the PTM-SEA bubble matrix with annotation strips and dendrograms.
- `multi_tissue_differential_gene_upset`: columns `pattern,count`; keeps the top 40 intersections and can force configured biologically important intersections when present.
- `assay_tissue_differential_analyte_matrix`: exactly 81 unique `assay,tissue` rows with `regulated_count,differential_proportion,cell_status`, where `cell_status=independently_recomputed`; unavailable assay/tissue cells remain blank.

### compose_figure_panels

Purpose: run Figure Composer-style panel composition from generated or user-provided image files by calling the application's `compose_image_panels` function.

Args:

```json
{
  "image_files": "last_plot_files",
  "grid": {"rows": 1, "cols": 2},
  "panel_labels": ["A", "B"],
  "panel_titles": ["Volcano", "Bubble"],
  "figure_title": "Combined Figure",
  "export_formats": ["pdf"]
}
```

Outputs:

- figure_composer.pdf

### run_pathway_enrichment

Purpose: run ORA, Gene Set Enrichment GSEA, or GSVA/ssGSEA from a differential expression result table. The execution path delegates to the same implementations used by the Gene Set Enrichment page.

Use this tool when the user asks for GSEA, GSVA/ssGSEA, pathway enrichment, 通路富集, 富集分析, or asks the Agent to calculate enrichment from a differential expression result.

Args:

```json
{
  "file_path": "ATTACHED_FILE",
  "gmt_file": "optional full path to a GMT file",
  "gene_set_source": "KEGG, GO, or Reactome",
  "include_go": false,
  "method": "gsea",
  "input_role": "full_de_result",
  "gene_col": "optional gene column name",
  "rank_col": "log2fc",
  "log2fc_col": "optional log2fc column name",
  "padj_col": "padj",
  "pvalue_col": "pvalue",
  "apply_gene_filter": true,
  "significance_type": "padj",
  "significance_col": "padj",
  "significance_threshold": 0.05,
  "abs_log2fc_threshold": 1.0,
  "direction": "separate",
  "background_file": "optional experiment-wide tested-gene table",
  "permutation_num": 1000,
  "weight": 1.0,
  "min_size": 15,
  "max_size": 500,
  "seed": 42,
  "threads": 1,
  "fdr_threshold": 0.05,
  "threshold_metric": "fdr_le",
  "top_n": 20,
  "target_pathways": ["cell cycle"],
  "pathway_match": "contains",
  "plot_types": ["bubble", "ridge"],
  "include_nonsignificant_targets": true,
  "redundancy_method": "none",
  "redundancy_scope": "significant",
  "redundancy_similarity_cutoff": 0.7,
  "redundancy_gene_basis": "auto",
  "redundancy_jaccard_cutoff": 0.25,
  "redundancy_overlap_cutoff": 0.5,
  "redundancy_min_shared_genes": 3,
  "redundancy_group_by_direction": true,
  "redundancy_use_for_plots": true,
  "title": "GSEA Enrichment Bubble Plot",
  "output_subdir": "optional output subfolder"
}
```

Input rules:

- The differential expression table must contain gene names and a numeric `log2fc` column. If `gene_col` is omitted, the first column is used, matching the Gene Set Enrichment page behavior.
- GSEA always uses every valid gene in the complete unfiltered differential-expression table. Do not pass a significant/DEG/downstream-filtered table. If `file_path` is filtered, also provide `full_de_file`; the executor otherwise looks for the current `last_pvalue_result` or a sibling `pvalue_result.csv`/all-genes table and stops with an error when no complete table is available.
- If `gmt_file` is provided, it is parsed as a GMT pathway set file.
- If `gmt_file` is not provided, the Agent uses the bundled human KEGG gene sets by default and writes the exact GMT used into the output folder so the user can inspect or reuse it. Set `gene_set_source: "Reactome"` to use the bundled human Reactome V97 GMT; Reactome stable IDs (`R-HSA-*`) are retained in result tables. For GO/Gene Ontology requests, set `gene_set_source: "GO"` or `include_go: true`; the executor prefers the bundled local GO GMT and writes the complete GO GMT plus gene-pathway mapping CSV. It does not append an arbitrary 80-gene annotation query. If the local GO GMT is unavailable, it falls back to the built-in GO query.
- Use `output_subdir` when running KEGG and GO enrichment in the same task; otherwise both analyses use the same standard GSEA filenames.
- Run GSEA and ORA as separate `run_pathway_enrichment` steps rather than `method: "both"` when the user requests separate result folders or exact method-specific thresholds. `gsva` runs the page's `run_gsva_analysis` implementation with ssGSEA mode.
- GSEA parameters are explicit: `permutation_num`, `weight`, `min_size`, `max_size`, `seed`, and `threads`. GO-BP, GO-CC, GO-MF, and KEGG each run in a disposable process, while all GSEApy reports, rankings, GMT files, aliases, and the requested running-score figures remain on disk.
- ORA does not require adjusted-P-significant genes. With `apply_gene_filter=true`, choose either raw P or adjusted P/FDR through `significance_type`/`significance_col`, set `significance_threshold`, and optionally set `abs_log2fc_threshold`; all valid genes from the complete table are the default background. With `apply_gene_filter=false`, P/FDR and effect thresholds are ignored and every input row is treated as foreground. For `direction: "all"`, supply a larger experiment-wide `background_file`; foreground and background must not be identical. Use `direction: "separate"` only when signed log2FC values are available and independent up/down ORA is intended.
- `threshold_metric` controls the filtered/significant subset. GSEA supports `fdr_le`, `pval_le`, `fwerp_le`, `abs_nes_ge`, `nes_ge`, `nes_le`, and `hits_ge`; GSVA supports `fdr_le`, `pval_le`, `abs_gsva_score_ge`, `gsva_score_ge`, `gsva_score_le`, and `hits_ge`.
- When the user names a pathway such as `cell cycle`, pass it in `target_pathways` and select `bubble`, `ridge`, or both in `plot_types`. The default `contains` match is case-insensitive and also matches labels such as `KEGG_CELL_CYCLE` and `Mitotic cell cycle`; use `exact` only when requested.
- Targeted plots retain explicitly requested pathway rows by default even when they exceed the FDR display threshold. The original FDR remains in the matched table and figure color scale; set `include_nonsignificant_targets=false` to require the threshold.
- Pathway redundancy reduction is optional and is never inferred for an ordinary enrichment request. Its default is `redundancy_method: "none"`, which preserves the existing result and plotting path. Use `auto` only when the user explicitly asks to simplify/remove redundant pathways; it selects Wang semantic similarity for GO and gene overlap for KEGG, Reactome, or custom collections.
- Explicit `wang` requires GO IDs and uses a strict similarity-greater-than cutoff (default 0.7). Explicit `gene_overlap` defaults to at least three shared genes plus Jaccard >= 0.25 or Overlap coefficient >= 0.5. GSEA uses leading-edge genes and ORA uses foreground hit genes when `redundancy_gene_basis` is `auto`.
- Optional reduction never overwrites raw enrichment statistics. Positive/negative GSEA and up/down ORA results remain in separate groups by default.

Outputs:

- pathway_analysis_input.csv
- gene_sets_used_builtin_human_kegg.gmt, when no GMT is supplied
- gene_sets_used_builtin_reactome_v97.gmt, when `gene_set_source` is `Reactome`
- gsea_analysis_results.csv
- gsea_analysis_results.xlsx
- gsea_significant_pathways.csv
- gsea_plotting_data.csv
- gsea_plotting_data.xlsx
- GSEA_all_results.txt
- GSEA_filtered_results.txt
- gsea_target_pathway_matches.csv or gsva_target_pathway_matches.csv when `target_pathways` is used
- gsea_target_pathways_bubble.png and/or gsea_target_pathways_ridge.png for targeted GSEA figures
- gsea_bubble.png, when plotting succeeds
- ora_all_results.csv and ora_all_results.xlsx for ORA
- ora_background_genes.csv plus separate foreground files for ORA
- per-collection `*_worker_status.json`, stdout, and stderr logs for process diagnostics
- when optional reduction is explicitly enabled: `gsea_simplified_pathways.csv`, `ora_simplified_pathways.csv`, or `gsva_simplified_pathways.csv`, plus `pathway_redundancy_edges.csv`, `pathway_redundancy_clusters.csv`, `pathway_redundancy_parameters.json`, and `pathway_redundancy_summary.txt`

Only software-supported chart outputs, such as the Agent-created PCA/Omics Correlation/Multi-Omics Evidence Heatmap/Venn/UpSet/bubble/ridge/volcano plots, should be returned as image results. Native pathway running-score images written internally by the GSEA engine are not Scientific Visualization chart types and should not be listed or previewed as Agent figure outputs.

### run_pathway_crosstalk

Purpose: calculate an auditable cross-dataset pathway-evidence score from two
or more GSEA result tables, optionally paired with their same-dataset
differential-expression tables. The entry point is the AI Assistant page.

```json
{
  "dataset_definitions": [
    {"label": "GSE31210", "gsea_file": "312_gsea.csv", "de_file": "312_de.csv"},
    {"label": "CPTAC", "gsea_file": "cptac_gsea.csv", "de_file": "cptac_de.csv"},
    {"label": "TCGA", "gsea_file": "tcga_gsea.csv", "de_file": "tcga_de.csv"}
  ],
  "pathway_selection_file": "optional_common_pathways.csv",
  "pathway_fdr_threshold": 0.05,
  "gene_significance_mode": "adjusted",
  "gene_significance_threshold": 0.05,
  "min_dataset_support": 3,
  "min_common_pathways": 2,
  "epsilon": 1e-10
}
```

The tool first retains significant GSEA pathways and their leading-edge genes.
With gene filtering enabled, each gene must also pass the selected raw-P or
adjusted-P threshold in its matching differential table; set
`gene_significance_mode="none"` to use leading-edge membership alone. A
gene-pathway pair must occur in at least `min_dataset_support` independent
datasets, and a reported gene must enter at least `min_common_pathways` such
eligible pathways.

The gene score is
`sum[-log10(pathway_fdr + epsilon)]` across unique
gene-pathway-dataset evidence rows. It is a repeated enrichment-evidence
priority score, not proof of causal crosstalk, regulatory direction, or physical
interaction. Direction-consistency and mean log2FC fields are descriptive.

Outputs are `pathway_crosstalk_gene_scores.csv`,
`pathway_crosstalk_gene_pathway_pairs.csv`,
`pathway_crosstalk_dataset_evidence.csv`,
`pathway_crosstalk_pathway_summary.csv`, and parameter JSON/TXT; optional Excel
contains the same four sheets. A prebuilt evidence table can be supplied instead
when the user intentionally performs intermediate assembly outside G2D.

### run_metabolite_msea

Purpose: run metabolite-set over-representation analysis independently from a complete metabolomics differential table, with all successfully mapped tested metabolites as the experiment background. The tool does not generate figures and also writes a compound-level ranked table plus GMT for a separate metabolite GSEA step.

Core args:

```json
{
  "file_path": "complete metabolomics differential table",
  "feature_col": "feature_id",
  "log2fc_col": "log2fc",
  "padj_col": "padj",
  "mapping_file": "optional feature/RefMet/KEGG Compound annotation CSV",
  "species": "Rat",
  "auto_query_names": true,
  "padj_threshold": 0.05,
  "abs_log2fc_threshold": 1.0,
  "direction": "separate",
  "min_size": 2,
  "max_size": 500,
  "fdr_threshold": 0.05,
  "output_subdir": "metabolome/MSEA"
}
```

Outputs include `metabolite_mapping_audit.csv`, `metabolite_msea_mapped_statistics.csv`, `metabolite_kegg_pathways.gmt`, `msea_all_results.csv`, `msea_significant_results.csv`, and `msea_parameters.json`. The mapping audit quantifies unmatched measured features; unresolved names are retained and are never assigned an ambiguous KEGG Compound ID.

For a separately saved metabolite GSEA, follow MSEA with `run_pathway_enrichment` using `file_path: "last_metabolite_msea_mapped_statistics"`, `gmt_file: "last_metabolite_msea_gmt"`, `gene_col: "compound_id"`, `rank_col: "log2fc"`, `method: "gsea"`, and a distinct `output_subdir`. Do not call `run_pathway_enrichment` with `method: "msea"`.

### On-demand Multi-Omics Figures

These charts use the same implementation as Scientific Visualization > Multi-Omics Figures. They are generated only when the user explicitly requests them; `integrate_multiomics_results` does not add all twelve to every run.

- Stable `plot_type` values: `feature_signal_burden`, `pathway_overlap_upset`, `pathway_omics_enrichment_matrix`, `group_state_comparison`, `group_effect_correlation`, `top_group_divergent_features`, `group_response_composition`, `pathway_significance_map`, `cross_omics_evidence_flow`, `pathway_similarity_network`, `leading_edge_group_heatmap`, and `cross_layer_nes_profiles`.
- For pairwise group charts, pass `group_a` and `group_b`. Preferred long input columns are `layer`/`omics_type`, `group`, `feature_id`, and `effect`/`log2fc` or `state`. Three or more groups are supported by selecting one pair per requested figure. `group_state_comparison` supports `comparison_mode=time_course`, `trajectory_cluster`, and `cyclic`. All longitudinal modes require `feature_id`, `time_col`, ordered `time_order`, and either `state_col` or `state_source=derive` with `effect_col`, an explicit `significance_col`, `significance_threshold`, and `abs_log2fc_threshold`. `trajectory_cluster` additionally requires `stratify_col` and exactly two ordered `strata`; it ranks distinct complete joint-state sequences with `top_n` (default 5) and exports the exact features in each cluster. Use `time_course` for adjacent-flow summaries and reserve `cyclic` for genuine repeating phases.
- `pathway_overlap_upset` requires the intersections table as `file_path` and the set-size table as `secondary_file`.
- `pathway_similarity_network` requires the pathway node table as `file_path` and the pathway edge table as `secondary_file`.
- Earlier male/female wide tables remain compatible, but new plans should use neutral group names and the long schema.
- Supported output formats are PNG, PDF, and SVG. The Agent records primary/secondary inputs, groups, thresholds, top N, seed, style settings, and output files in the plot parameter record.
- The GUI and Agent share per-element styling. `element_colors` accepts the keys exposed by the selected chart, such as `omics_transcriptome`, `state_up`, `group_a`, `consistency_mixed`, `network_edge`, or `diverging_high`. Common controls are `title_fontsize`, `label_fontsize`, `tick_fontsize`, `legend_fontsize`, `point_scale`, `line_width_scale`, `opacity`, `show_grid`, `figure_width`, and `figure_height`. A zero figure dimension keeps that chart's automatic size.

### Venn Plot agent support

- Supported `plot_type` aliases: `venn`, `venn_plot`, and `venn_diagram`.
- Use Venn Plot to compare candidate feature sets such as RNA DEGs, protein DEPs, metabolite candidates, pathway hits, or manually curated lists. The tool auto-detects all non-empty sets.
- For exact file/column/condition requests, pass `set_definitions`; every definition creates one independent named set from one file or worksheet. It supports `element_col`, row-level `filters`, `filter_logic`, `group_col`/`group_value`, `include_elements`, `exclude_elements`, case normalization, and multi-value cells. This path writes `venn_set_input.csv`, `venn_set_members.csv`, `venn_set_filter_audit.csv`, and a readable filter-parameter record before drawing.
- Accepted input formats are wide set columns (`set_cols`), or a long membership table with `item_col` and `group_col`.
- Optional settings include `set_names`, `show_percent`, `show_zero_labels`, `show_legend`, `uppercase`, `colors`, and `max_intersections`.
- When the Agent generates a Venn Plot, it should also return `venn_region_members.csv`, which lists the exact members behind each unique or overlapping region.
- Venn Plot always draws true circles for two-set overlaps, including subset, identical, or disjoint two-set cases. Simple three-set overlaps also use Venn circles; four or more sets, or complex three-set relationships, switch to an exact intersection matrix. Recommend UpSet Plot when the user wants a full dense multi-set intersection analysis.
- Explain that Venn Plot is an overlap summary, not a statistical significance test.
- Prefer Data Matrix Analysis `Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv` as a ready wide-table input when it exists. The GUI auto-detects all non-empty sets and only asks users to edit set display names after loading. Use `Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_members.csv` to explain or audit the exact feature names behind each set.
- Use `Visualization_Plotting/Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv` to prioritize features jointly supported by more than one omics type before drawing Venn, Network, Pathway, Box, or Violin follow-up figures.

Example: three independently filtered files, preserving file identity even when all are transcriptome comparisons:

```json
{
  "plot_type": "venn",
  "set_definitions": [
    {"set_name": "Treatment_A", "file_path": "A.csv", "element_col": "gene_name", "filters": [{"column": "pvalue", "operator": "<", "value": 0.05}]},
    {"set_name": "Treatment_B", "file_path": "B.csv", "element_col": "gene_name", "filters": [{"column": "padj", "operator": "<=", "value": 0.05}]},
    {"set_name": "Treatment_C", "file_path": "C.csv", "element_col": "gene_name", "filters": [{"column": "log2fc", "operator": "abs>=", "value": 1.0}]}
  ],
  "case_mode": "upper",
  "export_formats": ["pdf"]
}
```

### UpSet Plot agent support

- Supported `plot_type` aliases: `upset`, `upset_plot`, and `upset_diagram`.
- Use UpSet Plot for four or more candidate sets, or whenever a Venn diagram would become crowded.
- Use the colored UpSet style for publication-ready outputs: set-size bars and active dots can follow per-set palette colors, while intersection bars can reflect the participating sets.
- The figure separates set-size bars, set labels, and the membership matrix, so long omics/set names stay readable; exported intersection CSV files keep the full original set names and member lists.
- Accepted input formats are precomputed intersections (`set_signature` plus `intersection_size`), wide set columns (`set_cols`), or a long membership table with `item_col` and `group_col`.
- `set_definitions`, `file_paths`, common/per-file filters, and explicit element whitelists use the same auditable set-construction path as Venn. Reuse the identical definitions in a second `plot_type=upset` step when the user requests both figures.
- Optional settings include `mode`, `signature_col`, `size_col`, `label_col`, `top_n`, `max_sets`, `sort_by`, `uppercase`, `show_counts`, `bar_color`, `set_size_color`, and `dot_color`.
- Prefer Data Matrix Analysis `Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv` or AI `multiomics_upset_intersections.csv` when they exist. Raw/AI feature-set files can also be loaded as wide set tables.
- When the Agent generates an UpSet Plot, it should also return `upset_intersections.csv`, which lists the set signature, intersection size, and member names behind each bar.
- Explain that UpSet Plot is an overlap summary, not a statistical significance test.

### Omics Correlation Plot agent support

- Supported `plot_type` aliases: `omics_correlation`, `omics_correlation_plot`, `multiomics_correlation`, `multiomics_corr`, and `correlation_plot`.
- Use this plot after multi-omics integration to compare paired log2FC values for the same feature across omics layers, such as transcriptome vs proteome or proteome vs metabolome targets.
- Preferred inputs are Data Matrix Analysis `Visualization_Plotting/Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv` or AI `multiomics_correlation_pairs.csv`. Standardized long tables with `feature_key`, `omics_type`, and `log2fc` are also accepted.
- Explain that the plot checks direction concordance and effect-size agreement; it is not a replacement for pathway enrichment, ID annotation, or causal interpretation.
- When the Agent generates the plot, it should also return `omics_correlation_summary.csv`, which records n, Pearson r, and p-value for each omics pair.
- For the pathway version, use `plot_type=pathway_omics_correlation` with `multiomics_pathway_correlation_pairs.csv` or state key `last_multiomics_pathway_correlation_pairs`. Explain that Pearson r compares aggregated pathway evidence scores across common pathways, not sample-level pathway activity.

### Multi-Omics Evidence Heatmap agent support

- Supported `plot_type` aliases: `multiomics_evidence_heatmap`, `evidence_heatmap`, `omics_evidence_heatmap`, and `multiomics_heatmap`.
- Use this plot after AI multi-omics integration to show candidate feature evidence across transcriptome, proteome, metabolome, or mapped target layers.
- Preferred input is AI `multiomics_evidence_matrix.csv`; when it exists in state, use `last_multiomics_evidence_matrix`.
- Explain the plot as an evidence overview, not a statistical test: rows are candidates, columns are omics layers, cell color is log2FC, `*` marks significant/candidate layer evidence, and blank cells flag absent mapping or missing log2FC.
- For the pathway version, use `plot_type=pathway_evidence_heatmap` with `multiomics_pathway_evidence_matrix.csv` or state key `last_multiomics_pathway_evidence_matrix`. By default, rows are pathways and color is the mean log2FC of unique mapped candidates within each omics layer: red is positive, blue is negative, and white is zero. Pass `value_suffix=_evidence_score` only when an explicit non-directional evidence-percentile heatmap is requested.
- For an exact dataset intersection, use `intersection_mode=all` (or `at_least_k` with `intersection_min_datasets`), set the membership basis explicitly, and plot `last_multiomics_intersection_evidence_matrix` or `last_multiomics_intersection_pathway_matrix`. Dataset labels, not `omics_type`, define columns. Pathway intersection tables with `*_NES` columns are signed GSEA direction matrices; the plot centers NES at zero with positive red and negative blue. Always return the paired selection/member audits so every included and excluded row is reproducible.

### Multi-Omics Priority Plot agent support

- Supported `plot_type` aliases: `multiomics_priority_plot`, `priority_plot`, `candidate_priority_plot`, and `multiomics_candidate_plot`.
- Use this plot after AI multi-omics integration to prioritize candidate features before detailed network, pathway, box, violin, or single-gene follow-up.
- Preferred input is AI `multiomics_integrated_candidates.csv`; when it exists in state, use `last_multiomics_candidates`.
- Explain the plot as a candidate-selection overview: x-axis is candidate priority score, bubble size is candidate omics count, ring width is significant omics count, color is priority class or direction consistency, and C/S labels show candidate/significant support counts.
- For the pathway version, use `plot_type=pathway_priority_plot` with `multiomics_pathway_priority.csv` or state key `last_multiomics_pathway_priority`. The x-axis uses `candidate_priority_score`, defined as the mean feature-level `combined_rank_score` across unique mapped candidates in that pathway; max, median, top-candidate name, feature count, and the separate mechanism score remain in the table for audit. It keeps the same lollipop/bubble style and uses O/S labels for omics/significant-layer support.

### Network-category chart support

- `plot_type=network` or `network_chart`: gene-disease association network using `gene`, `disease`, and optional `score`. The Agent accepts the same current styling controls as the page, including `gene_color`, `disease_color`, `dg_edge_color`, `gg_edge_color`, `gene_node_size`, `disease_node_size`, `edge_width`, `node_label_fontsize`, `title_fontsize`, `legend_fontsize`, `legend_marker_size`, `side_text_fontsize`, `disease_label_fontsize`, and `legend_spacing`.
- `plot_type=functional_evidence_network`, `evidence_network`, `genemania_network`, or `functional_relation_network`: GeneMANIA-style functional evidence network. Accepted edge columns include `source`/`target`, `gene1`/`gene2`, `node1`/`node2`, or `gene`/`pathway`; optional edge color columns include `evidence_type`, `network_type`, `interaction`, `relation`, `edge_type`, or `function`. The figure colors edges by evidence/function type and can color nodes by `source_function`, `target_function`, `source_category`, or `target_category`. Output tables include `functional_evidence_network_nodes.csv`, `functional_evidence_network_edges.csv`, and `functional_evidence_network_edge_summary.csv`. Optional name leader-line controls are `show_label_connectors` and `label_connector_color`; the default line color is `#8C98A4`, separate from biological edge colors.
- `plot_type=gene_pathway_interaction_network`, `kegg_gene_pathway_interaction_network`, or `shared_pathway_gene_network`: bipartite gene-to-pathway membership/enrichment network. Generic mode reads a gene/pathway mapping table. Multi-dataset KEGG mode reads ordered GSEA and matching differential-expression files, filters pathway and same-dataset gene evidence by FDR, and retains significant leading-edge gene memberships. Genes are circles colored by mean log2FC when present; pathways are square nodes; edge colors summarize dataset support; Top key genes receive a central organic layout and black name connectors. This is functional pathway evidence, not physical PPI.
- `plot_type=four_method_hub_network`, `four_method_network`, `cytohubba_network`, or `hub_method_network`: PPI-based hub gene panel using Degree, EPC, MCC, and MNC. Use `ppi_query="auto"` so valid supplied gene/protein edges are preserved while gene/protein lists, gene-pathway memberships, and feature-to-omics/status tables are mapped and queried through STRING before scoring. PPI controls are `gene_col`, `ppi_species` (Human/Mouse/Rat or taxid), `ppi_required_score` (0-1000, default 400), `ppi_network_type` (`physical` by default or `functional`), `ppi_add_nodes` (default 0), optional `ppi_api_base`, `ppi_large_list_mode` (`auto`, `api`, or `bulk`), `ppi_max_online_identifiers` (default 2000), `ppi_max_network_nodes` (default 30000), `ppi_max_network_edges` (default 500000), `four_method_score_all_nodes` (default true), and `four_method_layout_version` (`expanded_v2`). `ppi_max_identifiers` is retained only as a backward-compatible optional guard and defaults to 0, meaning no gene-count cap. Auto mode uses the versioned API for smaller lists and versioned public STRING protein-info/interaction files for larger lists; bulk mapping and network filtering remain local, so the submitted identifiers are not sent to STRING. Bulk parsing stops immediately with stable `NETWORK_NODE_LIMIT_EXCEEDED` or `NETWORK_EDGE_LIMIT_EXCEEDED` errors if the observed topology exceeds its configured guard; zero explicitly disables a guard. Bulk mode requires `ppi_add_nodes=0` and exposes the combined score only, not API channel-component scores. GUI and Agent share the expanded-v2 canvas, spacing, padding, and dense-panel node sizing. It writes the complete network to `four_method_hub_network_edges.csv`, all connected-protein method scores to `four_method_hub_method_scores.csv`, plus `four_method_hub_gene_classes.csv`, `four_method_ppi_proteins.csv`, `four_method_ppi_unmapped_identifiers.csv`, `four_method_ppi_query_metadata.csv`, and `four_method_hub_layout_profile.csv`; figure Top N does not truncate those complete tables. EPC is a deterministic local approximation and large/dense MCC can use a recorded bounded approximation; this path does not execute Cytoscape/cytoHubba. Optional name leader-line controls are `show_label_connectors` and `label_connector_color`.
- `plot_type=functional_gene_network`, `functional_network`, `hub_network`, or `gene_function_network` remains supported for the older single-panel functional node-category network.
- Large network figures label the highest-priority nodes first and may hide lower-priority labels to keep the figure readable; hidden labels are announced on the figure and the exported node/score tables keep the complete node list.
- Optional Cytoscape API settings are `prefer_cytoscape` and `cytoscape_base_url`. Cytoscape is not a required package; the software only calls the local CyREST API when Cytoscape is already running and reachable. If CyREST is unavailable, the built-in high-resolution NetworkX/matplotlib figure is saved.
- Large raster figures use dynamic publication DPI: small figures can still save at very high DPI, while very large canvases are capped to avoid PNG/TIFF files that are too large to open. Prefer PDF/SVG when the user needs vector publication output.

### create_custom_plot_template

Purpose: create a safe custom plotting template and params file when the built-in Scientific Visualization tools cannot satisfy the request.

Args:

```json
{
  "plot_type": "custom_scatter_with_regression",
  "input_table": "main",
  "x_col": "log2fc",
  "y_col": "padj",
  "group_col": "status",
  "title": "Custom Scatter Plot",
  "fig_width": 8,
  "fig_height": 6,
  "dpi": 300,
  "export_formats": ["pdf"]
}
```

Outputs:

- custom_plot.py
- params.txt

The first Agent implementation drafts the template and parameters but does not execute arbitrary custom code automatically.

## Output Rules

All Agent outputs should be written under:

```text
outputs/ai_tasks/<timestamp>/
```

Each run should include:

- README.txt at the task-folder root
- completion_report.txt, completion_report.csv, and completion_report.json with completed and unfinished requested deliverables
- ai_reproducibility.txt
- ai_manual_reproduction_guide.md
- internal task_summary.json for audit
- run_log.txt
- generated result tables
- generated images
- custom code/params files when relevant

The overall run status is `completed` only when every requested deliverable is complete. If at least one meaningful deliverable was produced and another requested item is unsupported, failed, input-blocked, or dependency-blocked, return `partially_completed` and preserve the completed outputs.

The chat should return output folder, result file paths, and image paths so users can extract result files and images. Generated image files should be previewed inline in the conversation when possible. For plots and result tables, include practical explanations of why the output was produced and what it is useful for. The reproducibility files should include AI model/API Base/output folder settings and per-step effective parameters, but never the API key. Users can ask the chat to open the output folder or copy the output path.


## Detailed workflow records

Cache controls: every registered tool and `run_agent_plan` accepts `force_recompute` (default false) and `use_cache` (default true). The original human request also controls the executor directly: “不要读取缓存 / 强制重算 / bypass cache” skips existing task, mapping, enrichment, parsed table and model cache reads and saves fresh valid results. “禁用缓存 / 不要使用缓存 / disable cache” disables both reads and writes. A child step cannot weaken an inherited bypass. `force_continue` only permits disclosed analysis assumptions; it does not bypass caches. No existing caches are deleted and the default is restored for the next request. Scientific input resources (bundled R, GMT, annotation databases) remain available. The run records the effective policy and bypass counters in `04_parameters/cache_policy.json`, task summaries, step results and logs. Empty online acquisition results are not cached as biological negatives.

The executor records factual operations automatically when detail_mode is detailed or the original request asks for detailed steps, full workflow records, tool/parameter rationale, or intermediate materials. Preserve the user's scientific scope, all dependency steps and explicit parameters; do not add scientific tasks merely to create a longer report. The local executor resolves this reporting policy separately from method/threshold selection. Use plan-level detail_mode: auto/detailed/standard when explicitly specified. Reports and full materials are saved under 08_detailed_record; per-question records are indexed under 07_tasks. New metadata includes detailed_report_path, detail_record_status and detail_record_errors. Saved-evidence reconstruction uses build_detailed_report with the existing task_dir; it never reruns analysis and must mark unavailable historical materials. For requests to explain a previous completed task, prefer this tool; rerun only if the user requests a new analysis. Record limma-style as the actual Python implementation, ORA foreground/background and GSEA full rankings. Full usage: detailed_record_usage.md.

完整的运行记录、完整运行日志、完整的执行记录、complete execution report、full run record 均自动启用详细记录；对应否定表达会关闭本次记录。历史批量任务补充报告会读取已有阶段材料，并保留未保存信息的缺项说明，不重跑分析。


### Saved pathway answers (`query_pathway_results`)

After analysis, finish requested answer extraction instead of stopping at a generic table. Use `file_paths: ["STEP_RESULT:analysis_step:result_files"]` (or explicit saved output paths). `operation: gene_membership` ranks the complete DE result using question-directed thresholds, then joins exact gene tokens to the actual GMT; exports Top-N genes, all memberships, significant memberships, BRITE separately and explicit no-match rows. `operation: category_counts` applies the requested pathway significance policy to one full collection/method and counts unique pathway IDs by the bundled KEGG hierarchy. Immune includes 09151 (immune system) and 09163 (immune disease), with separate subtotals; metabolism is 09100. Custom categories accept explicit `category_roots`. Report the method, collection, threshold/fallback, union count and classification source. Never substitute leading-edge membership for full GMT membership, truncated-name keyword matching for hierarchy classification, missing inputs for zero, or completed calculations for a completed requested answer. GUI, CLI and MCP use the same executor and completion guard.
