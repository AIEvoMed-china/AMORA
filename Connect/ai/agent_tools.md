# AI Agent Tool Specification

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

Decompose each user request into the smallest meaningful operations and deliverables. If only part of one task is supported, keep every supported operation in `steps` and list every unsupported or input-blocked requested operation in `unfulfilled_requirements`; never reject the useful supported part and never silently drop the unsupported part. For example, if differential significance can be calculated but requested significance ranking cannot be executed, run the significance calculation, return its unranked result, and list ranking plus the ranked output as unfulfilled. Give every executable step a stable `id`; use `depends_on` so a failed prerequisite blocks only its dependents while independent steps continue. Use `partial_execution_policy: "best_effort"` unless the user explicitly requires all-or-nothing execution.

Use `ATTACHED_FILE` when the user has dragged one or more input files into the chat input or pasted one or more file paths. When multiple raw expression tables are attached, the Agent uses the same merge behavior as Data Matrix Analysis: first column as gene identifier, filename prefix added to every sample column, horizontal merge by gene, and missing values filled with -1. Use `last_pvalue_result` when a plot should use the p-value result produced by an earlier step.
Use `last_enrichment_result` when a plot should use the pathway/GSEA plotting table produced by an earlier enrichment step.
Use `last_network_result` when a plot should use gene-disease network data produced by Gene Set Annotation.
Use `last_pathway_mapping` or `last_pathway_gmt` when a plot should use pathway mapping produced by Gene Set Annotation.
Use `last_multiomics_candidates`, `last_multiomics_evidence_matrix`, `last_multiomics_candidate_followup`, `last_multiomics_pathway_ready_features`, `last_multiomics_pathway_ranked_genes`, `last_multiomics_pathway_ranked_genes_rnk`, `last_multiomics_correlation_pairs`, `last_multiomics_venn`, `last_multiomics_upset`, or `last_multiomics_network_edges` after `integrate_multiomics_results` when a follow-up step should use the integrated candidate table, Multi-Omics Priority Plot input, Multi-Omics Evidence Heatmap matrix, candidate follow-up table, pathway-ready feature table, ranked gene list/RNK, Omics Correlation pair table, Venn-ready set table, UpSet-style intersection table, or source-target network edge table.

If a white-listed tool can perform the requested software operation, plan that tool instead of telling the user to manually open another page. The Agent should ask the user for more information when required inputs are missing or when a choice materially changes the result and cannot be inferred safely, such as expression scale, sample grouping, paired/unpaired design, batch correction design, enrichment gene sets, or downstream filtering.

Execution tools must delegate to the same application functions/workers used by the GUI pages wherever those functions exist. Do not plan a parallel algorithm with different defaults for an existing software feature.

PCA boundaries: PCA Plot can display PC coordinate columns and variance columns from software-generated PCA plot tables such as `pca_plot_data.csv` or `raw_analysis_pca_scores.csv`. The Agent may read `PC1_variance_percent`/`PC2_variance_percent` from those files. When a task explicitly asks for PCA explained variance and no plot table exists, the Agent may use the built-in Gene2DiseaseTools PCA variance utility only; record the transform, denominator, and sample/feature counts. Do not compute PCA variance with any separate ad hoc PCA/SVD path.

Log-transform preflight: for PCA, p-value, fold-change, and other numeric tasks that mention log/log2/log10/transformed/pseudocount, first decide whether the wording describes the current input state or requests a new transform. Then inspect the data scale when files are available. Record value range, q95/q99, integer-like fraction, inferred log state, requested transform, resolved transform, and any wording/data conflict. Do not silently apply a second log transform to data that already looks log-transformed. If the task says the matrix is already log-transformed, use the stored values directly while recording whether the numeric profile agrees or conflicts.

When a tool has adjustable parameters, include concrete values in `args` instead of relying on vague defaults whenever the user request or data profile makes a reasonable choice possible. Important values include `top_n`, `pvalue_threshold`, `fdr_threshold`, `log2fc_threshold`, `export_formats`, `test_group`, `control_group`, statistical method/data scale, downstream filtering rule, `run_downstream`, and Excel export settings. Default figure export is `["pdf"]`; request PNG/SVG or multiple formats only when the user explicitly asks for them. Every executable tool corresponds to a GUI page and settings area; the executor writes `ai_manual_reproduction_guide.md` so users can rerun the same settings manually. The application will show these values in the visible progress log and write user-readable parameter `.txt` files for reproducibility. Internal JSON may exist for machine audit but should not be presented as the main user-facing record.

## Tools

### understand_user_request

Purpose: understand the user's goal before any data processing. Use this for every ordinary user request, including batch task folders.

This read-only layer extracts:

- primary intent and secondary intents
- a versioned `requirement_spec`: action, target entities, requested metrics, comparison direction, filters, transformations, aggregation, rounding, output type, explicit source hints, constraints, ambiguities, and confidence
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

Purpose: inspect a root directory containing one or many task subfolders in read-only mode. It automatically discovers child folders with `question.txt`, `question.md`, `task.txt`, or `task.md`, previews each task question, lists each task's data files, and notes excluded answer-key files without reading them.

Use this when the user provides a batch root directory, asks to process every subfolder, or asks why the Agent cannot identify files by itself. If a root path is supplied, do not ask the user to manually list child task folders.

Args:

```json
{
  "task_root": "ATTACHED_FILE",
  "max_tasks": 300,
  "max_files_per_task": 300,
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
  "max_files_per_task": 300
}
```

Only the strict general-solver registry is reachable from this tool. Routing may use request semantics, table columns, worksheet structure, cross-table identifiers, and declared format semantics; it must not use task IDs, known outputs, or fixed dataset filenames. Thresholds, sample exclusions, transforms, group references, model formulas, and comparison directions must be traceable to the request, the input schema/data, or an explicitly declared standard. A material unresolved choice produces `needs_clarification` with no final answer.

Outputs include `task_answers.csv`, `task_answers.xlsx` when Excel export is available, `task_answers.txt`, and `task_answers.json`. Each row contains task id, solver policy, status (`answered`, `needs_clarification`, `unsupported`, or `error`), answer, method, evidence, files used, and limitations. `unsupported` is an honest final status for workflows that have not yet been implemented in a fully parameterized, collection-independent form.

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

### inspect_table_columns

Purpose: read one CSV, TSV, table-like TXT, XLS, XLSX (including the common `.xlxs` filename typo), or GMT file, or merge multiple raw expression tables with the Data Matrix Analysis method. It inspects every Excel worksheet and every detected logical table region, then reports per-table shape, columns, dtypes, first/tail previews, missingness, inferred table role, useful fields, and a request-aware recommended table.

CSV files do not formally contain worksheets. When a CSV/TSV/TXT file contains separate table blocks divided by blank rows or blank columns, each block is exposed as a logical table and inspected separately. Preview files are written per logical table. Reading all tables does not mean every row is copied into model context; previews are bounded while full shapes and structural summaries are retained.

Do not use this for `question.txt`, `README.txt`, Markdown instructions, or task-description text. Use `read_text_file` instead.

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
- Before p-value analysis, inspect expression values and choose parameters from the data: raw non-negative integer count matrices default to DESeq2; normalized/log-scale two-group matrices default to the simulated limma-style linear model with empirical Bayes moderation. Explicit t-test/non-parametric selections remain available. Multi-group choices use ANOVA/Tukey, Welch ANOVA/Games-Howell, or Kruskal/Dunn according to data and group structure. Save the selected method and reason in `pvalue_parameters.txt`.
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
  "conditions": {
    "Control": ["C1", "C2", "C3"],
    "Treatment": ["T1", "T2", "T3"]
  },
  "test_group": "Treatment",
  "control_group": "Control",
  "test_method": "limma",
  "is_log2": true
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

For more than two condition groups, use multi-group settings instead of two-group contrast:

- `omnibus_method`: anova, welch_anova, or kruskal
- `posthoc_method`: tukey, games_howell, dunn, or bonferroni
- `do_posthoc`: true or false

Use `deseq2` for raw integer count data and `limma` for normalized/log2 expression matrices. No `auto` method is exposed: when `test_method` is omitted, the local Agent resolves the concrete default from the confirmed data scale and records either `deseq2` or `limma` in `pvalue_parameters.txt`. Explicit t-test, paired, or non-parametric methods remain available.
If the matrix could be either raw counts or normalized/log-transformed expression, require `data_scale` or `is_log2` before first execution. If the user explicitly instructs the Agent to continue after the warning, pass `force_continue: true` and `assume_if_ambiguous: true` so the executor can proceed with a recorded default assumption.

Outputs:

- pvalue_result.csv
- pvalue_result.xlsx when `write_xlsx` is true or the table is below the configured row limit
- pvalue_parameters.txt
- cache-ready Data Matrix Analysis CSV/TXT companion files for Scientific Visualization when enough sample/expression columns are available. They are generated automatically under chart-specific folders such as `Volcano_Plot/volcano_plot_data.csv`, `Heatmap/heatmap_matrix.csv`, `Heatmap/heatmap_group_config.csv`, `Box_Plot/box_plot_matrix.csv`, `Violin_Plot/violin_plot_matrix.csv`, `PCA_Plot/pca_plot_data.csv`, `General/group_summary_for_bar_line_plots.csv`, `Venn_Plot/venn_plot_data.csv`, `UpSet_Plot/upset_plot_data.csv`, `Omics_Correlation_Plot/omics_correlation_plot_data.csv`, `QC_Review/qc_summary.csv`, and `Raw_Data_Analysis/raw_analysis_parameters.txt`
- plot-ready multi-omics integration files when Data Matrix Analysis receives at least two result-like input files tagged as different omics layers: `Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv`, `Multi_Omics_Evidence_Heatmap/multiomics_evidence_heatmap_data.csv`, `Omics_Correlation_Plot/omics_correlation_plot_data.csv`, `Venn_Plot/multiomics_venn_plot_data.csv`, `UpSet_Plot/multiomics_upset_plot_data.csv`, `Functional_Evidence_Network/functional_evidence_network_edges.csv`, mapping templates, figure plan, summary, and report companions. If the files are raw matrices, expect an integration note instead.

For large tables, prefer CSV plus `pvalue_parameters.txt` unless the user specifically asks for Excel. Optional parameters: `write_xlsx` and `xlsx_row_limit`.

### integrate_multiomics_results

Purpose: integrate two or more transcriptome, proteome, metabolome, or generic differential-result tables into reviewable multi-omics candidate tables. This is a table-preparation tool, not a plotting tool.

Args:

```json
{
  "file_path": "ATTACHED_FILE",
  "pvalue_threshold": 0.05,
  "log2fc_threshold": 1.0,
  "max_network_features": 300,
  "mapping_file": "optional user-provided ID mapping table"
}
```

Behavior:

- Reads each selected CSV/TSV/TXT/XLS/XLSX table separately.
- Detects omics layer from `omics_type` columns, file names, or feature columns such as gene/protein/metabolite/compound.
- Standardizes common feature, log2FC, p-value, and FDR/padj column names.
- Assigns candidate status from p/FDR threshold plus log2FC threshold, or from existing direction/status columns when present.
- Integrates candidates by standardized feature key, then scores them by candidate omics support count, significant omics count, direction consistency, p/FDR evidence, and effect size.
- Does not silently invent ID mappings. UniProt, HMDB, KEGG Compound, or metabolite-to-gene mapping still requires a curated mapping table or later annotation step.
- If `mapping_file` is provided, use it to map protein/metabolite/source IDs into a shared canonical feature key before integration. Common mapping columns include `source_id`, `input_id`, `feature_id`, `uniprot`, `hmdb`, or `kegg_compound` mapped to `canonical_id`, `mapped_feature`, `target_gene`, or `gene_symbol`.

Outputs:

- `multiomics_standardized_results.csv`: row-level standardized transcriptome/proteome/metabolome records.
- `multiomics_integrated_candidates.csv`: ranked cross-omics candidate table with support counts, direction consistency, priority class, and recommended follow-up plot; preferred input for Multi-Omics Priority Plot.
- `multiomics_report.md`: readable integration report that explains what was standardized, what candidate classes mean, which conclusions are currently supported, which conclusions are not supported yet, and which plots/workflows should be run next.
- `multiomics_candidate_followup_table.csv`: candidate-specific next-step table with recommended plots, required files, interpretation questions, and cautions.
- `multiomics_pathway_ready_features.csv`: pathway-preparation table separating gene-enrichment-ready candidates from protein/metabolite rows that still need curated mapping.
- `multiomics_pathway_ranked_genes.csv` and `multiomics_pathway_ranked_genes.rnk`: ranked gene inputs for GO/KEGG/GSEA follow-up after checking organism and gene symbols.
- `multiomics_evidence_matrix.csv`: wide per-feature evidence matrix with per-omics log2FC, p/FDR, direction, candidate, and significance flags.
- `multiomics_omics_summary.csv`: omics-layer QC summary with detected rows, candidates, significant features, missing values, and mapping counts.
- `multiomics_correlation_pairs.csv`: pairwise cross-omics log2FC table for Omics Correlation Plot.
- `multiomics_common_mechanism_table.csv`: feature-to-pathway audit table used to build pathway-level plots.
- `multiomics_pathway_evidence_matrix.csv`: one-row-per-pathway matrix with raw per-omics evidence and 0-100 within-omics percentiles for Multi-Omics Evidence Heatmap.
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

For `plot_type=multiomics_priority_plot`, common arguments are `feature_col`, `score_col`, `candidate_count_col`, `significant_count_col`, `priority_col`, `direction_col`, `top_n`, `sort_by`, `color_by`, `show_counts`, and `show_score_labels`. Prefer `last_multiomics_candidates` or AI `multiomics_integrated_candidates.csv`. This plot ranks candidates for follow-up: bubble size shows candidate omics count, ring width shows significant omics count, color shows priority class or direction consistency, and C/S labels show candidate/significant support counts.

For `plot_type=bubble`, `pathway`, pathway-level `ridge`, `up_down_pathway`, `chord_diagram`, `network_pathway`, or `chord_chart`, pass `pathway_filter: ["cell cycle", "apoptosis"]` to draw one or multiple matching pathways before Top N selection. `pathway_match` can be `contains` (default, case-insensitive related-name matching) or `exact`. Targeted bubble plots retain requested rows above the FDR threshold by default; set `include_nonsignificant_targets=false` to enforce it.

Supported `plot_type` values:

- volcano
- heatmap
- pca
- omics_correlation
- multiomics_evidence_heatmap
- multiomics_priority_plot
- venn
- upset
- bubble
- ridge
- pvalue_ridge
- network
- functional_evidence_network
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

For PCA Plot, use Data Matrix Analysis `Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv` when available and include `pc_x`, `pc_y`, `group_col`, and `sample_col` only when the defaults (`PC1`, `PC2`, `group`, `sample`) are not correct. For Omics Correlation Plot, use pair tables with `log2fc_x`, `log2fc_y`, and `omics_pair`, or standardized rows with `feature_key`, `omics_type`, and `log2fc`; it saves `omics_correlation_summary.csv` when generated by the Agent. For line and bar charts, include `x_col`, `y_col`, and optionally `group_col`. For pie charts, use the first two columns unless the user names category and value columns. For expression heatmap, box, and violin plots, include `conditions` when group assignments are needed. Box and violin plots write the selected gene's padj inside the figure: they prefer an existing padj/FDR value, then a sibling ranked-features cache file, and otherwise calculate a grouped test followed by BH correction; `padj_fontsize` controls that annotation. For pathway, up_down_pathway, chord_diagram, network_pathway, and chord_chart, use a GMT file or a `gene_name,pathway` mapping table.

Outputs:

- image files in the requested formats, usually PNG/PDF/SVG. PDF exports from editable single figures should keep a same-stem internal `.mplfig` companion when generated through the GUI save path, so Figure Composer can later import the PDF with recognizable draggable/hideable legends.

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

Purpose: run Gene Set Enrichment GSEA or GSVA/ssGSEA from a differential expression result table. The execution path delegates to the same `run_gsea_analysis` or `run_gsva_analysis` implementation used by the Gene Set Enrichment page.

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
- ORA uses all valid genes from the complete statistical table as its default background. Set `padj_threshold`, `abs_log2fc_threshold`, `direction`, `min_size`, `max_size`, and `fdr_threshold`; use `direction: "separate"` for independent up/down results.
- `threshold_metric` controls the filtered/significant subset. GSEA supports `fdr_le`, `pval_le`, `fwerp_le`, `abs_nes_ge`, `nes_ge`, `nes_le`, and `hits_ge`; GSVA supports `fdr_le`, `pval_le`, `abs_gsva_score_ge`, `gsva_score_ge`, `gsva_score_le`, and `hits_ge`.
- When the user names a pathway such as `cell cycle`, pass it in `target_pathways` and select `bubble`, `ridge`, or both in `plot_types`. The default `contains` match is case-insensitive and also matches labels such as `KEGG_CELL_CYCLE` and `Mitotic cell cycle`; use `exact` only when requested.
- Targeted plots retain explicitly requested pathway rows by default even when they exceed the FDR display threshold. The original FDR remains in the matched table and figure color scale; set `include_nonsignificant_targets=false` to require the threshold.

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

Only software-supported chart outputs, such as the Agent-created PCA/Omics Correlation/Multi-Omics Evidence Heatmap/Venn/UpSet/bubble/ridge/volcano plots, should be returned as image results. Native pathway running-score images written internally by the GSEA engine are not Scientific Visualization chart types and should not be listed or previewed as Agent figure outputs.

### Venn Plot agent support

- Supported `plot_type` aliases: `venn`, `venn_plot`, and `venn_diagram`.
- Use Venn Plot to compare candidate feature sets such as RNA DEGs, protein DEPs, metabolite candidates, pathway hits, or manually curated lists. The tool auto-detects all non-empty sets.
- Accepted input formats are wide set columns (`set_cols`), or a long membership table with `item_col` and `group_col`.
- Optional settings include `set_names`, `show_percent`, `show_zero_labels`, `show_legend`, `uppercase`, `colors`, and `max_intersections`.
- When the Agent generates a Venn Plot, it should also return `venn_region_members.csv`, which lists the exact members behind each unique or overlapping region.
- Venn Plot always draws true circles for two-set overlaps, including subset, identical, or disjoint two-set cases. Simple three-set overlaps also use Venn circles; four or more sets, or complex three-set relationships, switch to an exact intersection matrix. Recommend UpSet Plot when the user wants a full dense multi-set intersection analysis.
- Explain that Venn Plot is an overlap summary, not a statistical significance test.
- Prefer Data Matrix Analysis `Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv` as a ready wide-table input when it exists. The GUI auto-detects all non-empty sets and only asks users to edit set display names after loading. Use `Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_members.csv` to explain or audit the exact feature names behind each set.
- Use `Visualization_Plotting/Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv` to prioritize features jointly supported by more than one omics type before drawing Venn, Network, Pathway, Box, or Violin follow-up figures.

### UpSet Plot agent support

- Supported `plot_type` aliases: `upset`, `upset_plot`, and `upset_diagram`.
- Use UpSet Plot for four or more candidate sets, or whenever a Venn diagram would become crowded.
- Use the colored UpSet style for publication-ready outputs: set-size bars and active dots can follow per-set palette colors, while intersection bars can reflect the participating sets.
- The figure separates set-size bars, set labels, and the membership matrix, so long omics/set names stay readable; exported intersection CSV files keep the full original set names and member lists.
- Accepted input formats are precomputed intersections (`set_signature` plus `intersection_size`), wide set columns (`set_cols`), or a long membership table with `item_col` and `group_col`.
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

### Multi-Omics Priority Plot agent support

- Supported `plot_type` aliases: `multiomics_priority_plot`, `priority_plot`, `candidate_priority_plot`, and `multiomics_candidate_plot`.
- Use this plot after AI multi-omics integration to prioritize candidate features before detailed network, pathway, box, violin, or single-gene follow-up.
- Preferred input is AI `multiomics_integrated_candidates.csv`; when it exists in state, use `last_multiomics_candidates`.
- Explain the plot as a candidate-selection overview: x-axis is candidate priority score, bubble size is candidate omics count, ring width is significant omics count, color is priority class or direction consistency, and C/S labels show candidate/significant support counts.
- For the pathway version, use `plot_type=pathway_priority_plot` with `multiomics_pathway_priority.csv` or state key `last_multiomics_pathway_priority`. The x-axis uses `candidate_priority_score`, defined as the mean feature-level `combined_rank_score` across unique mapped candidates in that pathway; max, median, top-candidate name, feature count, and the separate mechanism score remain in the table for audit. It keeps the same lollipop/bubble style and uses O/S labels for omics/significant-layer support.

### Network-category chart support

- `plot_type=network` or `network_chart`: gene-disease association network using `gene`, `disease`, and optional `score`. The Agent accepts the same current styling controls as the page, including `gene_color`, `disease_color`, `dg_edge_color`, `gg_edge_color`, `gene_node_size`, `disease_node_size`, `edge_width`, `node_label_fontsize`, `title_fontsize`, `legend_fontsize`, `legend_marker_size`, `side_text_fontsize`, `disease_label_fontsize`, and `legend_spacing`.
- `plot_type=functional_evidence_network`, `evidence_network`, `genemania_network`, or `functional_relation_network`: GeneMANIA-style functional evidence network. Accepted edge columns include `source`/`target`, `gene1`/`gene2`, `node1`/`node2`, or `gene`/`pathway`; optional edge color columns include `evidence_type`, `network_type`, `interaction`, `relation`, `edge_type`, or `function`. The figure colors edges by evidence/function type and can color nodes by `source_function`, `target_function`, `source_category`, or `target_category`. Output tables include `functional_evidence_network_nodes.csv`, `functional_evidence_network_edges.csv`, and `functional_evidence_network_edge_summary.csv`. Optional name leader-line controls are `show_label_connectors` and `label_connector_color`; the default line color is `#8C98A4`, separate from biological edge colors.
- `plot_type=four_method_hub_network`, `four_method_network`, `cytohubba_network`, or `hub_method_network`: paper-style hub gene panel based on Degree, EPC, MCC, and MNC. It writes `four_method_hub_method_scores.csv`, `four_method_hub_gene_classes.csv`, and `four_method_hub_network_edges.csv`. EPC is a deterministic local approximation when Cytoscape is not being run. Optional name leader-line controls are `show_label_connectors` and `label_connector_color`; the default line color is `#8C98A4`, separate from network edges.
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

