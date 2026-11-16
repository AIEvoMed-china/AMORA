# Gene2Disease Tools Knowledge Base

Gene2Disease Tools is a PyQt desktop application for gene-disease association analysis, differential expression analysis, gene set enrichment, biological visualization, and software usage assistance through a user-provided AI API.

## Main Pages

### AI Assistant

Purpose: provide a chat-style usage assistant and local Agent from a standalone page in the left page menu. The AI Assistant answers questions about how to use Gene2Disease Tools and can execute supported local tasks through white-listed tools.

Location:
- It appears as a standalone, prominent item in the left page menu.
- The page name shown to users is "AI Assistant".

Interface:
- The top section is Settings.
- The main section is Conversation.
- Conversation uses a two-column layout: a dedicated conversation sidebar on the left and the active chat on the right.
- The conversation sidebar contains compact New Chat and New Project controls plus a saved conversation list. Users switch conversations from this sidebar.
- Projects are independent local folder-like objects above conversations. They can be created, renamed, deleted, and kept even when they contain no conversations.
- Conversations may be assigned to a project or left in No Project. Deleting a project moves its conversations to No Project rather than deleting the conversations.
- Pinned conversations appear in a Pinned section above No Project and project groups. A pinned conversation also shows a small project label, or No Project, so users know where it belongs.
- There is no default General project. Older saved General entries are treated as No Project.
- Project rows are visually separated from conversations and include an expand/collapse control. Collapsed project state is saved locally.
- Conversation actions such as Rename, Delete, Pin/Unpin, and Move to Project are available from the conversation right-click menu. Project actions such as Rename Project and Delete Project are available from the project right-click menu. Each project row also has a small plus button to create a new chat directly inside that project.
- Each conversation keeps its own messages, attached-file references, compacted history summary, and latest output folder.
- Press Enter in the question input to send. Press Shift+Enter to insert a new line.
- Settings can be collapsed or expanded with the small arrow icon in the top-right corner of the Settings panel.
- When saved settings are found locally, Settings is collapsed by default so the Conversation area has more space.
- When no saved settings are found, Settings is expanded by default.

Settings fields:
- API Base URL: an OpenAI-compatible base URL, usually ending in /v1.
- API Key: the user's provider key.
- Model: a dropdown of common model names.
- Custom Model: appears only when the user chooses Custom... from the model dropdown.
- Output Folder: optional folder where AI Agent timestamped task folders are created. If empty, the default project outputs/ai_tasks folder is used.
- Save Settings: saves API Base URL, API Key, selected/custom model, and Output Folder locally.

Default model choices:
- gpt-4o-mini
- gpt-4.1-mini
- gpt-4.1
- deepseek-chat
- deepseek-reasoner
- qwen-plus
- qwen-turbo
- Custom...

Local settings path:
- Windows: %APPDATA%/Gene2DiseaseTools/ai_assistant_config.json
- The config file is outside the project repository, so normal project git uploads do not include the user's API key.
- Conversation history path: %APPDATA%/Gene2DiseaseTools/ai_assistant_conversations.json
- Conversation history is also outside the repository. It may contain chat text and local file paths, but it must not contain API key values.

Current AI Assistant behavior:
- Supports persistent multi-turn chat across multiple local conversations.
- The UI renders only recent messages for responsiveness, while older messages remain in local history and are compacted into a short summary for future model context.
- Automatically includes a built-in system prompt and file-based knowledge context.
- Answers software usage questions in the Conversation area.
- Usage answers can attach local cached UI guide screenshots for relevant pages and workflow sections, such as Raw Data upload/grouping/contrast/method/calculate-save/result areas, Gene Set Annotation, Single-Gene Association, Gene Set Enrichment, Scientific Visualization, Figure Composer, and AI settings/conversation areas.
- UI guide screenshots are cached from the English interface and should show the real page/control area directly, without instructional text embedded inside the image.
- Usage answers can also attach chart-preview images for relevant chart types, such as Volcano, Heatmap, PCA, Omics Correlation, Venn, UpSet, Bubble, Network, Box/Violin, and Figure Composer. Guide screenshots and chart previews are examples, not user analysis results. In Scientific Visualization, example previews are fixed demonstrations; charts generated from loaded user data are editable result figures that support element dragging, legend dragging/hiding, text editing, selected text/legend font-size adjustment in the footer, plot-boundary adjustment, pan, and zoom.
- Manual file-import controls separate path selection from data loading. Browse, From Cache, and Add File only select a path or add a path to a list. The user must click the corresponding row-level Load Data button before the page reads columns, validates the file, refreshes dropdowns, or enables file-dependent plotting/query behavior. In Gene Set Enrichment, the data table line uses Load Data and the GMT line uses Load Gene Sets.
- GUI labels, warnings, and Help content are localized by the application translation table. Usage answers should follow the user's language; for Chinese users, explain the same workflow in Chinese even when filenames, internal tool names, or example screenshots contain English text.
- Provides conversation-driven Agent execution for selected local tasks.
- The user describes a task in the Conversation input and can drag one or more data files into the chat input or paste one or more file paths.
- The assistant builds a model-generated JSON plan and the application automatically runs white-listed local tools when enough inputs are available.
- A single user task may be partially executable. The Agent splits it into atomic operations and deliverables, runs every meaningful supported operation, preserves those outputs, and reports unsupported, failed, dependency-blocked, or input-blocked requirements separately. A run with at least one completed deliverable and at least one unfinished requested item is `partially_completed`, not completed. Every execution writes `completion_report.txt`, `completion_report.csv`, and `completion_report.json`. Ordinary saved-result viewing, ranking, Top-N/column extraction, exact numeric/text filters, AND/OR conditions, deduplication and summaries are available through `query_result_table`; finish those queries rather than stopping at an unranked table. Querying never changes the underlying scientific fit or adds an unrequested significance gate.
- For broad requests like "process this file" or "see what results can be produced", the Agent should use `auto_analyze_dataset` with downstream expansion enabled by default. It should inspect the data, then run every matching built-in analysis, supported plot, export, and reproducibility record that the detected file type can support. Use inspection-only behavior only when the user explicitly asks to check format or avoid analysis.
- The Agent can inspect tables, auto-analyze datasets, calculate differential p-value results, Fisher-combine raw p-values from two or more already computed gene-level differential-result tables, integrate transcriptome/proteome/metabolome result tables, run Gene Set Annotation and Single-Gene Association lookups, run Gene Set Enrichment GSEA/GSVA, generate selected built-in plots, compose figure panels, and create custom plotting templates.
- Agent execution should reuse the same application functions/workers as the corresponding GUI page. For example, GSEA requests use the same `run_gsea_analysis` implementation as Gene Set Enrichment, and GSVA/ssGSEA requests use `run_gsva_analysis`.
- If a white-listed Agent tool can complete a task, the assistant should plan that tool rather than telling the user to manually operate another page.
- The Agent saves results and images to the configured Output Folder. If no custom folder is configured, it uses outputs/ai_tasks/<timestamp>/.
- Each timestamped task folder includes a top-level `README.txt` that explains what the folder contains, how to read the outputs, and what each generated file is for. The same folder is organized into logical subfolders: `01_inputs` for source/prepared inputs, `02_results` for result tables, `03_figures` for images and figure exports, `04_parameters` for parameter/reproducibility records, `05_reports` for user-facing reports and explanations, `06_logs` for run logs, and `99_other` for uncommon files.
- The Agent returns output folder, result file paths, and image paths in the conversation. Generated images are previewed inline when possible.
- The Agent presents completed analyses as a concise scientific report with summary, annotated figures, result file roles, and reproducibility notes.
- The Agent's completed-analysis answer should be more than a short caption list. It should explain the reasoning chain in a professional but readable way: detected data type, important columns or sample groups, method choice and parameter rationale, generated result files, figure-by-figure interpretation, limitations/assumptions, recommended next steps, and reproducibility records.
- For usage guidance, the assistant should explain the full workflow clearly: required input format, page/section to use, settings that affect the analysis, outputs generated by the software, how to judge whether the output is reasonable, and how to export or reproduce the result.
- During Agent execution, visible progress should be written as natural-language operational reasoning, not raw tool names only. Good progress updates say what is being checked, which assumption is currently used, which parameter values are being applied, and where the user can intervene if groups, thresholds, top_n, output format, or downstream analysis choices should change.
- The Thinking/current-progress area should be thick enough for users to steer the run. It should show the work trail across planning, data inspection, parameter selection, execution, output organization, and result interpretation. It should not expose private chain-of-thought, but it should expose practical reasoning summaries and concrete parameter choices.
- While a model request or local Agent task is running, the Conversation area shows a live elapsed-time status card and the latest progress message.
- The Agent adds explanations for generated plots and result files, including why each output was produced and how it can be used for interpretation or follow-up work.
- For broad file tasks, the Agent writes readable records such as `dataset_profile.txt` with detected data type(s), key columns, expression data profile, and sample-like columns before choosing downstream tools.
- The Agent recognizes expression matrices, differential-expression results, multi-group p-value results, GSEA/enrichment results, gene-disease network tables, pathway/GMT mappings, gene lists, and generic summary tables.
- The Agent writes `ai_reproducibility.txt`, `ai_manual_reproduction_guide.md`, and readable parameter `.txt` files into every task output folder. These records include the model, API Base URL, output folder, input files, original user request, user parameters, parsed inline parameters, and each executed tool's effective arguments. API key values are redacted and never written to these files. Internal JSON may exist for machine audit, but visible output should prioritize text/Markdown. Parameter/reproducibility records are placed under `04_parameters`, while the manual guide is placed under `05_reports`.
- The Agent writes the top-level `README.txt` plus `output_index.txt`, `output_guide.txt`, and `output_answer.html` under `05_reports` when structured answer text can be generated.
- Users can ask the chat to open the output folder or copy the output path.
- The Agent does not run arbitrary custom code automatically.
- Does not provide medical diagnosis or treatment advice.

File-based AI knowledge:
- Connect/ai/system_prompt.md controls assistant behavior.
- Connect/ai/knowledge_base.md contains software usage knowledge.
- Connect/ai/chart_formats.json contains chart input format references.
- Connect/ai/agent_tools.md contains local Agent tool schema and execution rules.
- Connect/ai/custom_plot_sandbox.md contains guidance for unsupported plot requests and safe custom plotting code.
- Connect/ai/workflow_faq.md contains common workflow questions and troubleshooting.

### Data Matrix Analysis

Purpose: load gene/feature expression or intensity matrices, calculate p-values/statistical results, and prepare cache-ready CSV/TXT files for downstream Scientific Visualization. Data Matrix Analysis does not generate figures directly.

Input data:
- CSV or Excel files.
- Rows are features or genes.
- Columns are samples.
- The first column is a feature identifier. Human omics ENSG-style IDs are converted automatically when mapping data is available; gene symbols and pure numeric feature IDs are left unchanged.
- Users can load multiple files when sample columns are compatible.
- Data Matrix Analysis starts with a required Analysis mode radio choice. General Numerical Analysis hides ID-conversion and omics controls and treats the first column as a generic feature ID. Omics Feature Analysis enables a clear Perform ID conversion switch plus one Omics Type selector above Add File. Users leave ID conversion off when feature IDs should be kept as provided; when transcriptome gene IDs should be converted, they enable the switch and then choose the ID species, currently Human or Mouse. Users choose Transcriptome, Proteome, or Metabolome before importing each file. The page still infers numeric scale internally, for example RNA-seq raw counts versus normalized/log continuous values.

Key workflow:
1. Add or browse data files.
2. Choose Analysis mode: General Numerical Analysis or Omics Feature Analysis.
3. In Omics Feature Analysis, decide whether to enable Perform ID conversion, choose the ID species only when conversion is enabled, and set Omics Type to Transcriptome, Proteome, or Metabolome before clicking Add File or From Cache. In General Numerical Analysis, ID-conversion and omics controls are hidden and no omics suffix is shown in the upload list.
   - The Gene Set Annotation Species Manage page supports two KEGG species-resource paths: online download and local file import. It loads the online KEGG organism overview via the KEGG REST organism list, saves the overview as CSV, searches by organism code/name/taxonomy, shows installed versus downloadable status, filters downloadable rows, and downloads one or more selected species `code00001.keg` hierarchy files into the local species registry for gene/pathway matching. It also preserves the legacy manual workflow: users can import an existing local `code00001.keg` file through Import KEGG File / Import Local KEGG. Data Matrix Analysis does not mirror that species selector; it records ID resource mode, conversion scope, and annotation/pathway readiness in saved cache files.
4. In Omics Feature Analysis with multiple input files, change Omics Type before adding the next file when files belong to different omics layers. Each file keeps the omics type selected at import time. There is no Auto Detect or Data processing option in this selector. If at least two imported files are assigned different omics layers and already contain result-table evidence columns such as feature, log2FC/status, and p-value/FDR/status, Data Matrix Analysis will also run built-in multi-omics integration during result/cache saving and write `*_raw_multiomics_*` outputs.
5. Review the data profile: feature count, sample count, missing rate, zero rate, integer-like percentage, value range, inferred data scale, selected omics category, and recommended method family.
6. Indicate whether the data is already log2 scale.
7. For continuous matrices such as protein, metabolite, or normalized/log expression, Data Matrix Analysis does not automatically apply extra missing-value filtering, imputation, log transformation, or normalization in the main workflow. If a protein/metabolite project needs platform-specific preprocessing, prepare that matrix upstream and import the processed matrix for statistics and cache-ready plotting outputs.
8. Load data and configure sample groups manually, through quick generation, or with a group config file.
9. Choose comparison mode: two-group or multi-group.
10. Choose statistical test method.
11. Optionally enable batch correction.
12. Run Differential Analysis.
13. Save all results or threshold-filtered results.
14. Export Statistical Results writes the main result table and cache-ready Scientific Visualization files automatically when those files are applicable. The structured folder mirrors chart names only for folders that contain actual files, so users can open a chart folder and load the matching CSV from cache; single-omics runs do not create empty Multi_Omics folders. For result-like multi-omics inputs, it writes priority, evidence heatmap, correlation, Venn, UpSet, network, mapping, summary, and report files under the corresponding visualization subfolders. For raw matrices, it writes a readable integration note instead of pretending the cross-omics integration was completed.

Batch correction:
- Optional batch correction is available when enabled by the user.
- Batch information must be different from biological group information.
- Batch configuration format follows the same style as group configuration, for example: batch1=[sample1,sample2];batch2=[sample3,sample4].
- Available batch handling may include model-design batch factor handling and pyComBat for normalized/log2 matrix workflows.
- RNA-seq raw-count DESeq2 paths should remain count-aware. Raw counts must be passed to DESeq2/PyDESeq2 without a prior log2 transform. The reported log2FC is an effect-size result, not evidence that the input count matrix was log2-transformed before modeling.

Typical output columns:
- gene_name
- log2fc
- pvalue
- padj

Cache-ready output files after saving:
Data Matrix Analysis now creates a short structured folder named from the first input file, such as `<input_name>_raw_results`. It includes `README.txt` and `file_manifest.csv`; use the manifest to explain which file belongs to which page or plot.
- `Raw_Data_Analysis/pvalue_results.csv` or `Raw_Data_Analysis/significant_pvalue_results.csv`: main statistical result saved from the Data Matrix Analysis page.
- `Raw_Data_Analysis/raw_analysis_parameters.txt`: readable method, preprocessing, and file-role notes.
- `Visualization_Plotting/Expression_QC/Volcano_Plot/volcano_plot_data.csv`: standardized statistical result with feature identifiers, method/data-scale fields, log2fc/pvalue/padj, and change status.
- `Visualization_Plotting/Expression_QC/Heatmap/heatmap_matrix.csv` plus `heatmap_group_config.csv`: processed feature-by-sample matrix and sample groups for Heatmap.
- `Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv`: sample-level PC1/PC2/PC3 coordinates and variance percentages for PCA Plot.
- `Visualization_Plotting/Expression_QC/Box_Plot/box_plot_matrix.csv` plus `box_plot_group_config.csv`: Box Plot matrix and group configuration.
- `Visualization_Plotting/Expression_QC/Violin_Plot/violin_plot_matrix.csv` plus `violin_plot_group_config.csv`: Violin Plot matrix and group configuration.
- `Visualization_Plotting/General/group_summary_for_bar_line_plots.csv`: per-feature group means, medians, standard deviations, missing rates, mean difference, and rank score.
- `Visualization_Plotting/Supporting_Files/QC_Review/qc_summary.csv` and `feature_qc.csv`: compact profile plus feature-level detection rate, missingness, zero rate, CV, group-level QC values, and QC flags.
- `Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv` and `venn_members.csv`: wide candidate feature-set table and membership audit table for Venn Plot.
- `Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv`: exact set-intersection summary with set signatures, intersection sizes, and feature names for UpSet-style review.
- `Visualization_Plotting/Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv`: pairwise cross-omics log2FC table for Omics Correlation Plot.
- `Visualization_Plotting/Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv`: integrated candidate ranking table for Multi-Omics Priority Plot when result-like multi-omics inputs are available.
- `Visualization_Plotting/Multi_Omics/Multi_Omics_Evidence_Heatmap/multiomics_evidence_heatmap_data.csv`: candidate-by-omics evidence matrix for Multi-Omics Evidence Heatmap.
- `Visualization_Plotting/Networks/Functional_Evidence_Network/functional_evidence_network_edges.csv`: edge table for Functional Evidence Network.
- `Visualization_Plotting/Multi_Omics/Integration_Report/`: readable multi-omics integration reports, method notes, figure plan, mapping issues, and pathway-ready supporting tables.

### Multi-Omics Integration

Purpose: combine already generated transcriptome, proteome, metabolome, or generic differential-result tables into reviewable candidate and plotting-data files. This can be run from AI Assistant with multiple attached result files, and Data Matrix Analysis also runs it automatically when multiple imported files are tagged as different omics layers and already look like differential/statistical result tables.

Important boundary:
- This is an integration/table-preparation step, not a plotting step.
- It automatically resolves significant/candidate metabolites through nearby annotations and conservative exact-name KEGG Compound/pathway queries, with a mapping table and query audit. It does not silently create ambiguous UniProt or metabolite-to-gene mappings; those still require curated evidence.
- If the user provides `mapping_file`, gene/protein IDs can map to a shared gene-level integration identity. Metabolite mappings remain annotation-only: original measured metabolite/lipid feature keys stay distinct even when they share a generic HMDB/KEGG Compound target.
- Multiple raw expression matrices should still use Data Matrix Analysis. Multiple result tables for different omics layers should use `integrate_multiomics_results`.

Agent support:
- `integrate_multiomics_results` reads each selected table separately, detects omics type, standardizes feature/log2FC/p-value/FDR columns, assigns candidate status, ranks features by cross-omics support, and automatically renders the standard feature- and pathway-level priority, evidence-heatmap, and concordance figures in PNG/PDF format.

Outputs:
- `multiomics_standardized_results.csv`: row-level standardized records from all input tables.
- `multiomics_integrated_candidates.csv`: ranked cross-omics candidates with `candidate_omics`, `direction_consistency`, `priority_class`, and `recommended_followup_plot`.
- `multiomics_evidence_matrix.csv`: wide per-feature evidence matrix with per-omics log2FC, p/FDR, direction, candidate, and significance flags.
- `multiomics_feature_intersection_direction_matrix.csv`, `multiomics_feature_intersection_selection.csv`, and `multiomics_feature_intersection_members.csv`: dataset-level signed feature matrix plus complete selection and retained-member audits for strict all-dataset, K-of-N, union, or ranked modes. Dataset identity is independent from omics type.
- `multiomics_omics_summary.csv`: omics-layer QC summary with detected rows, candidates, significant features, missing values, and mapping counts.
- `multiomics_candidate_followup_table.csv`: candidate-level next-step table with recommended plots, required files, interpretation questions, and cautions.
- `multiomics_pathway_ready_features.csv`: pathway-preparation table that separates gene-enrichment-ready candidates from protein/metabolite rows that still need curated ID mapping.
- `multiomics_pathway_ranked_genes.csv` and `multiomics_pathway_ranked_genes.rnk`: ranked gene inputs for GO/KEGG/GSEA follow-up after checking organism and gene symbols.
- `multiomics_correlation_pairs.csv`: pairwise cross-omics log2FC table for Omics Correlation Plot.
- `multiomics_correlation_summary.csv`: per-omics-pair concordance summary with n, Pearson r, same-direction counts, and opposite-direction counts.
- `multiomics_common_mechanism_table.csv`: auditable feature-to-pathway mechanism table.
- `multiomics_pathway_evidence_matrix.csv`: pathway-by-omics evidence matrix for the pathway form of Multi-Omics Evidence Heatmap.
- `multiomics_pathway_intersection_direction_matrix.csv`, `multiomics_pathway_intersection_selection.csv`, and `multiomics_pathway_intersection_members.csv`: exact pathway intersection outputs. Independent GSEA inputs use NES; mapped-feature fallback uses mean log2FC and records that direction source.
- `multiomics_pathway_priority.csv`: unique pathway ranking for the pathway form of Multi-Omics Priority Plot.
- `multiomics_pathway_correlation_pairs.csv`: paired pathway evidence scores for the pathway form of Omics Correlation Plot; not a sample-level pathway-activity correlation.
- `multiomics_feature_sets_for_venn.csv`: wide set table for Venn Plot.
- `multiomics_feature_set_members.csv`: exact membership audit table.
- `multiomics_upset_intersections.csv`: exact intersection-size summary for UpSet-style review.
- `multiomics_network_edges.csv`: source-target edge table for Functional Evidence Network.
- `multiomics_input_overview.csv`: detected omics type and column choices per input file.
- `multiomics_figure_plan.csv`: recommended table/figure plan linking each result file to Scientific Visualization modules and interpretation focus.
- `multiomics_report.md`, `multiomics_report.txt`, and `multiomics_report.pdf`: readable report explaining inputs, candidate priorities, figure plan, limitations, and next analyses. Prefer pointing ordinary users to the TXT or PDF companion when they do not use Markdown viewers.
- `multiomics_mapping_issues.csv`: warnings about missing p/FDR/log2FC/omics fields.
- `multiomics_summary.txt`, `multiomics_method_notes.txt`, and `multiomics_integration_parameters.txt`.

### Gene Set Annotation

Purpose: load a gene list and query associated diseases and pathways.

Input data:
- CSV, Excel, or TXT.
- The first column should contain gene names.
- The first row can be a header.

Key workflow:
1. Load a gene list file.
2. Optionally enter a disease name filter.
3. Query diseases.
4. Select diseases after query completion.
5. Save gene-disease results.
6. Save network graph data for visualization.
7. Query GO and KEGG pathway annotations.
8. Save pathway results and GMT files.

Network graph data should contain gene, disease, and score information.

Agent support:
- `query_gene_list` can read a gene list, query disease associations through the same Open Targets path used by the Gene Set Annotation worker, export network graph data, and export KEGG pathway mapping/GMT files. It can also call the built-in GO query and export `gene_go_mapping.csv` plus `gene_go_mapping.gmt`, exposed as `last_go_mapping` and `last_go_gmt` for follow-up plotting or enrichment.

### Single-Gene Association

Purpose: search one gene symbol for disease associations and pathway annotations.

Input:
- A standard gene symbol such as TP53, APP, BRCA1, or EGFR.

Output may include:
- Associated diseases and association scores.
- Related genes.
- GO annotations.
- KEGG pathway annotations.

Agent support:
- `search_single_gene` can run the same disease association lookup path for one gene and save result/network/pathway files.

### Gene Set Enrichment

Purpose: run GSEA-style gene set enrichment using differential expression results and a GMT gene set file.

Input files:
- Differential expression file with gene names and log2fc.
- GMT gene set file.
- In the AI Agent flow, if no GMT file is supplied, the Agent can use the bundled human KEGG gene sets and saves the exact GMT file used to the task output folder.

GMT format:
pathway_name<TAB>description<TAB>gene1<TAB>gene2<TAB>...<TAB>geneN

Key workflow:
1. Load differential expression data.
2. Load GMT gene set file.
3. Set the result threshold metric and value. GSEA supports FDR/q-value, nominal p-value, FWER p-value, NES direction/absolute NES, and hit count; GSVA/ssGSEA supports FDR/q-value, p-value, GSVA score direction/absolute score, and hit count.
4. Run analysis.
5. Save analysis results.
6. Save plotting data for downstream visualization.

Agent note:
- `run_pathway_enrichment` may use the same GSEA engine as the Gene Set Enrichment page, but only software-supported chart outputs should be shown as Agent figure results. Internal pathway running-score images from the engine are not Scientific Visualization chart types and should not be presented as built-in software plot functions.
- ORA foreground selection may use either a raw P-value column or an adjusted P/FDR column. Gene filtering can be disabled for an already screened list; in that mode all input rows are foreground and Direction=All requires a larger experiment-wide custom background.
- `run_pathway_crosstalk` is a downstream cross-dataset evidence module. It
  intersects significant GSEA leading-edge genes with matching DE evidence,
  enforces minimum dataset and common-pathway support, and scores unique
  gene-pathway-dataset rows with `sum[-log10(FDR + epsilon)]`. This is a
  prioritization score, not a physical interaction or causal crosstalk test.

### Gene-wise Cox Proportional Hazards

The AI Assistant `run_gene_cox_analysis` tool fits gene-wise univariable and,
when covariates are supplied, multivariable Cox models. It preserves censoring,
requires positive survival time and 0/1 event coding, and reports log-HR, SE,
HR, 95% CI, raw P, model-wise BH/BY, sample/event counts, and fit status. The
default effect is per one within-cohort expression SD. Independent cohorts are
fitted separately; optional meta-analysis combines their log-HR and SE rather
than pooling expression matrices.

Important result concepts:
- ES: enrichment score.
- NES: normalized enrichment score.
- FDR: false discovery rate.

### Scientific Visualization

Purpose: generate and customize biological plots from saved analysis data.

Supported chart types:
- Volcano Plot
- Heatmap
- PCA Plot
- Omics Correlation Plot
- Venn Plot
- UpSet Plot
- Network Chart
- Functional Evidence Network
- Four-Method Hub Network
- Bubble Plot
- Pathway Chart
- Ridge Plot
- Up-Down Pathway Chart
- Chord Diagram
- Network Pathway Chart
- Box Plot
- Violin Plot
- Chord Chart
- Pie Chart
- Line Chart
- Bar Chart
- Figure Composer

Agent plotting support:
- `generate_visualization_plot` can create Volcano Plot, Heatmap, PCA Plot, Omics Correlation Plot, Multi-Omics Evidence Heatmap, Multi-Omics Priority Plot, Venn Plot, UpSet Plot, Network Chart, Functional Evidence Network, Four-Method Hub Network, Functional Gene Network, Bubble Plot, Pathway Chart, Ridge Plot, Up-Down Pathway Chart, Chord Diagram, Network Pathway Chart, Box Plot, Violin Plot, Chord Chart, Pie Chart, Line Chart, and Bar Chart through the application's plotting functions.
- Specialized Arial plots use stable functional `plot_type` indices such as `multiomics_pathway_state_marker_matrix`, `multiomics_state_trajectory`, `protein_acetylation_logfc_scatter_sex_panels`, `ptmsea_enrichment_bubble_matrix`, and `assay_tissue_differential_analyte_matrix`. Agent plans must route by chart function and input-table semantics, never by a source paper's Figure or Supplement number; panel numbers are provenance only.
- Group State Comparison is one shared module with `pairwise`, `time_course`, `trajectory_cluster`, and `cyclic` modes. Time-course summarizes adjacent flows for matching feature IDs. `trajectory_cluster` requires exactly two strata, combines their Up/Down/No-change calls at each time point, clusters identical complete feature paths, ranks distinct paths with Top N, and exports both cluster summaries and exact feature membership. Cyclic is reserved for genuine repeating phases.
- Bubble Plot, Pathway Chart, pathway-level Ridge Plot, Up-Down Pathway Chart, Chord Diagram, Network Pathway Chart, and Chord Chart accept one or multiple target pathway filters. Queries such as `cell cycle; apoptosis` use case-insensitive related-name matching by default and treat spaces/underscores/hyphens equivalently. Explicitly matched targets are all retained rather than being truncated by the overview Top N/minimum-gene controls; Ridge Plot warns when only some entered terms are absent from the input `Term` column.
- Network Chart is for gene-disease associations. Functional Evidence Network accepts source/target evidence tables and colors edges by evidence/function type. Four-Method Hub Network uses `ppi_query=auto` to preserve supplied gene/protein edges or to map a gene/protein list, membership table, or annotated non-PPI feature network through STRING before Degree/EPC/MCC/MNC scoring. For more than 2000 identifiers, auto mode uses versioned public STRING protein-info and interaction downloads and performs mapping/network filtering locally without transmitting the input list; bulk mode requires zero added partners and exposes the combined score rather than channel components. There is no default gene-count cap. Workload is guarded by the observed network topology instead: 30000 connected nodes and 500000 retained edges by default, with stable limit errors and explicit zero-to-disable behavior. It records species, STRING release/API base, physical versus functional network, confidence threshold, added partners, protein annotations, unmapped inputs, full scored PPI edges, method scores for all connected proteins by default, and consensus classes. Shared-pathway and feature-to-omics/status edges are not themselves PPI. Independent Top10/20/50 figures set both `top_n` and `hub_top_n` to the requested value without truncating the exported full-network tables. EPC is a deterministic local approximation and large/dense MCC can use a recorded bounded approximation; Four-Method does not execute Cytoscape/cytoHubba.
- Four-Method plotting in the Scientific Visualization GUI and Agent shares `expanded_v2`: enlarged method panels, reduced canvas/inter-panel whitespace, consistent dense-panel node sizing, and an exported `four_method_hub_layout_profile.csv` audit table.
- Gene-Pathway Interaction Network is a separate bipartite plot (`plot_type=gene_pathway_interaction_network`): genes are circular nodes, pathways are square nodes, and edges mean pathway membership or retained leading-edge enrichment evidence. It accepts either a generic gene/pathway mapping table or ordered KEGG GSEA files plus matching differential-expression files for any number of datasets. Multi-dataset mode applies pathway and same-dataset gene FDR filtering, colors genes by mean log2FC, and colors edges by dataset support. It ranks central Top N genes by dataset support first, so genes supported by both datasets precede single-dataset genes; pathway degree and absolute mean log2FC are tie-breakers. The selected genes use a readable central organic layout, and the Agent exports complete evidence/edge/node/audit tables with PNG/PDF/SVG. It is not a physical PPI network.
- `compose_figure_panels` can create Figure Composer-style combined image/PDF outputs from generated plot files.

General workflow:
1. Use the Plot Modules navigation ribbon to choose the module, then select the specific chart type from the text navigation below it.
2. Load required data file or choose from cache.
3. Adjust chart-specific parameters.
4. Draw the chart.
5. Preview and save the image.

Data Matrix Analysis cache guide:
- Use files in `<input_name>_raw_results`; `README.txt` and `file_manifest.csv` explain the role of each output.
- Use `Visualization_Plotting/Expression_QC/Volcano_Plot/volcano_plot_data.csv` for Volcano Plot.
- Use `Visualization_Plotting/Expression_QC/Heatmap/heatmap_matrix.csv` plus `Visualization_Plotting/Expression_QC/Heatmap/heatmap_group_config.csv` for Heatmap.
- Use `Visualization_Plotting/Expression_QC/Box_Plot/box_plot_matrix.csv` plus `box_plot_group_config.csv` for Box Plot.
- Use `Visualization_Plotting/Expression_QC/Violin_Plot/violin_plot_matrix.csv` plus `violin_plot_group_config.csv` for Violin Plot.
- Use `Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv` for the built-in PCA Plot. It contains `sample`, `group`, `PC1`/`PC2`/`PC3`, and variance-percentage columns for sample separation, outlier, and batch-structure review.
- Use `Visualization_Plotting/Supporting_Files/QC_Review/qc_summary.csv`, `Visualization_Plotting/Expression_QC/PCA_Plot/pca_sample_qc.csv`, and `Visualization_Plotting/Supporting_Files/QC_Review/feature_qc.csv` to review sample/feature QC before interpreting differential candidates.
- Use AI `multiomics_evidence_matrix.csv` for Multi-Omics Evidence Heatmap. It shows candidate rows against transcriptome/proteome/metabolome columns; cell color is log2FC, `*` marks significant/candidate evidence, and blank cells mean missing or unmapped evidence. This is the clearest first figure for reviewing which candidates have multi-layer support before network or pathway follow-up.
- Use AI `multiomics_integrated_candidates.csv` for Multi-Omics Priority Plot. It ranks candidates by cross-omics support, significant support, combined score, priority class, and direction consistency; use it before choosing hub genes, pathway follow-up, or single-feature box/violin plots.
- Use AI `multiomics_candidate_followup_table.csv` to decide each candidate's next figure and analysis, especially when separating consistent cross-omics hits from mixed-direction or single-layer hits.
- Use AI `multiomics_pathway_ready_features.csv` and `multiomics_pathway_ranked_genes.rnk` as the bridge to GO/KEGG/GSEA follow-up; do not claim pathway mechanisms until gene symbols, organism, and metabolite mapping have been checked.
- Use `Visualization_Plotting/Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv` or AI `multiomics_correlation_pairs.csv` for Omics Correlation Plot. It compares paired log2FC values across omics layers to check direction concordance and effect-size agreement; Agent output also saves `omics_correlation_summary.csv`.
- Use AI `multiomics_pathway_evidence_matrix.csv`, `multiomics_pathway_priority.csv`, and `multiomics_pathway_correlation_pairs.csv` for the three pathway-level counterparts. They reuse the existing chart styles but operate on unique mapped mechanisms. The pathway heatmap defaults to per-omics mean log2FC across unique mapped candidates, so red means positive, blue negative, and white zero; evidence percentiles remain available only as an explicit alternate mode. The pathway priority plot uses the mean feature-level candidate priority score across unique mapped candidates on the x-axis and retains max, median, feature count, top-candidate name, and mechanism score for audit. Pathway score correlation is an across-pathway ranking concordance analysis, not sample-level pathway activity correlation.
- Use Venn Plot for candidate feature-set overlap review. It supports wide set columns, long `item` + `set/group` membership tables, and manual pasted lists, and it auto-detects all non-empty sets. It always draws true Venn circles for two-set overlaps, including subset, identical, or disjoint two-set cases. Simple three-set overlaps also use Venn circles; four or more sets, or complex three-set relationships, are shown as an exact intersection matrix. Recommend UpSet Plot when the user wants a full dense multi-set intersection analysis. When generated by the Agent, Venn also writes `venn_region_members.csv` so each number or intersection column can be traced to exact feature names. Venn Plot summarizes overlap; it is not a statistical significance test.
- Prefer `Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv` for Venn Plot when Data Matrix Analysis has produced it, because it already contains significant/up/down/candidate/high_confidence/top_ranked feature sets. The page auto-detects all usable sets; users edit set display names after loading rather than choosing Set A/B/C columns. Use `Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_members.csv` to audit the feature names behind those sets.
- Use UpSet Plot for four or more candidate feature sets, or whenever a Venn diagram would become crowded. It supports precomputed `set_signature` + `intersection_size` tables, wide set columns, and long `item` + `set/group` membership tables. The figure separates set-size bars, set labels, and the membership matrix so long omics names do not crowd the dots; intersection bars, set-size bars, active/inactive dots, connector lines, and per-set palette colors can be adjusted for publication styling. Exported CSV files keep the full original names. When generated by the Agent, it writes `upset_intersections.csv` so each bar can be traced to feature names.
- Prefer `Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv`, `Visualization_Plotting/Set_Enrichment/UpSet_Plot/multiomics_upset_plot_data.csv`, or AI `multiomics_upset_intersections.csv` for UpSet Plot when they exist. `venn_plot_data.csv` and `multiomics_feature_sets_for_venn.csv` can also be loaded as wide set tables.
- Use `Visualization_Plotting/Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv` to prioritize features supported by multiple omics layers before recommending follow-up Venn, Network, Pathway, Box, or Violin plots.
- Use `Visualization_Plotting/General/group_summary_for_bar_line_plots.csv` and `Visualization_Plotting/Expression_QC/Heatmap/heatmap_ranked_features.csv` to choose candidate features or prepare bar/line/custom summaries.

Multi-group visualization:
- Some chart types support multi-group comparison.
- The Data Mode selector is shown only for chart types with implemented multi-group workflows; unsupported or single-purpose chart types hide it and use their own input controls.
- Multi-group mode uses per-group files, names, and colors.
- Users should add at least two complete groups before drawing a multi-group plot.

Figure Composer:
- Combines saved figures into a multi-panel layout.
- Supports rows, columns, panel labels, panel titles, figure title, footer note, spacing, grid helpers, borders, snap-to-grid, and fitting panels to canvas.
- PDF files saved from editable single figures are paired with a same-stem internal `.mplfig` companion. When users import that PDF into Figure Composer, the software prefers the companion so Matplotlib legends remain recognizable, draggable, and hideable instead of becoming unstructured PDF components.

## AI Assistant Scope

The AI Assistant can explain:
- Which page to use.
- Required input file format.
- Required columns for plots.
- Why an analysis or plot might fail.
- How to choose common settings.
- How to prepare data for visualization.
- How to handle unsupported plot requests by first checking Scientific Visualization and then drafting a safe Custom Plot Sandbox plan if needed.
- How to configure API Base URL, API Key, and Model.
- How to use the model dropdown and Custom model field.
- How local settings are saved and loaded.
- How to maintain the file-based AI knowledge base.

The AI Assistant must not claim that it can freely control the GUI, run arbitrary code, access unrelated files, or make clinical decisions. It can only run local tasks through white-listed conversation Agent tools.

When the user asks the AI Assistant to perform a supported local task, it should use the Agent tool flow and return downloadable/extractable output paths. It should not stop at usage advice when an executable tool is available.

For Agent data tasks, users may attach one file or multiple raw expression files. Multiple raw expression files are merged exactly like Data Matrix Analysis: the first column is treated as the gene identifier, every sample column gets the source filename prefix, files are merged horizontally by gene, and missing gene/sample values are filled with -1. The Agent should save the merged table as `merged_raw_data_input.csv` in the task output folder before running downstream p-value analysis or plots.

For expression matrices, the Agent checks whether values are raw counts or normalized/log-scale data. Raw non-negative integer count matrices default to PyDESeq2 (`pydeseq2`); an explicit R/Bioconductor DESeq2 request selects `deseq2_r`, while normalized/log-scale two-group matrices use the shared feature-wise NaN-aware limma-style linear model with empirical Bayes moderation. Missing observations are omitted independently per feature without imputation; full-rank saturated fits retain their coefficients and use the empirical-Bayes prior for inferential variance. The result records `n_observations`, `residual_df`, `fit_status`, and `missing_value_policy`. The software does not expose an `auto` method; it records the resolved concrete method as `pydeseq2`, explicitly requested `deseq2_r`, or `limma`. Explicit t-test, paired, non-parametric, and multi-group methods remain available. Each p-value run writes `pvalue_parameters.txt` so users can review the groups, contrast, data type, selected method, missing-value handling, and reason without opening JSON.

Each Agent task should also write a top-level `README.txt` explaining the result-folder layout and the role of each generated file. AI-level reproducibility records are still written separately. `ai_manual_reproduction_guide.md` is the user-facing page-by-page guide: it maps Agent tools to GUI pages, names the relevant page sections, lists exact settings, and explains method/parameter reasons so the user can rerun the result manually. The software should also generate `ai_manual_reproduction_guide.txt` and `ai_manual_reproduction_guide.pdf` companions when possible, because many users cannot comfortably view Markdown. `ai_reproducibility.txt` is a readable audit record. User-facing parameter records should be text files such as `dataset_profile.txt`, `pvalue_parameters.txt`, plot parameter `.txt` files, `pathway_enrichment_parameters.txt`, and `downstream_filter_parameters.txt`. Internal JSON may exist for exact machine audit, but the answer and visible file list should prioritize readable TXT/PDF/Markdown files. The records should indicate whether an API key was configured but must not include the key value.

If the expression scale, sample groups, paired/unpaired design, batch correction design, or gene-set choice is ambiguous, the Agent should stop before the affected analysis and ask for the missing choice. Users can provide `data_scale=raw_count`, `data_scale=log2`, or `data_scale=normalized_unlogged`. For sample groups, users should provide `conditions={"Control":["C1","C2"],"Treatment":["T1","T2"]}` or reply `allow_inferred_groups=true` only when the inferred grouping is correct. If the user has already seen the warning and explicitly asks the Agent to continue or run differential/p-value analysis, the Agent can set `force_continue=true`, `assume_if_ambiguous=true`, and `allow_inferred_groups=true`. In that case it must clearly state the recorded assumption, write it to readable parameter files, and tell users how to rerun with a different `data_scale` if needed.

For downstream gene-level analysis from a differential-expression result, the Agent should treat the imported full p-value table as the source, then create a processed downstream significant-gene file. The default rule is `pvalue <= 0.05` when a pvalue column exists; otherwise use the available adjusted/FDR column. Gene Set Annotation, disease/pathway expansion, network plots, pathway plots, chord plots, and Up-Down Pathway plots should use this processed downstream file by default. Users can override with `downstream_filter=all`, `downstream_filter_col=padj`, `downstream_pvalue_threshold=0.01`, or `downstream_log2fc_threshold=1`.

For multi-group p-value output, the Agent can extract contrast-level tables from columns such as `groupA_vs_groupB_log2fc`, `groupA_vs_groupB_pvalue`, and `groupA_vs_groupB_padj`. Those contrast tables can then be plotted with Volcano/Ridge and used for downstream enrichment when the required columns are available.

## Custom Plot Sandbox

For plot requests that are not covered by Scientific Visualization, the AI Assistant can draft a safe custom plotting plan. It should:
- Explain why the built-in chart types are insufficient.
- Use packages already used by the application, such as pandas, numpy, scipy, statsmodels, matplotlib, seaborn, networkx, adjustText, gseapy, PyMuPDF, openpyxl, and scikit-posthocs.
- Provide detailed parameters including input table, columns, figure size, DPI, colors, labels, title, and export formats.
- Use a controlled function shape such as custom_plot(inputs, params, output).
- Require user review before any code execution.
- Save future Agent execution outputs to a clear task folder with image files, processed tables, user-readable params.txt, custom_plot.py, run_log.txt, and internal audit summaries when needed.


The Agent supports explicit test_method="voom" for raw counts through native R limma/edgeR. Its observation weights enter lmFit and eBayes; Python limma-style remains separate. It supports design covariates, batches, specified multi-group contrasts, and Fisher stratification, and exports weights/log2-CPM/filter/design/library/normalization/runtime diagnostics. Normalized/log2/TPM/FPKM/CPM inputs, LFC shrinkage, quality weights and block correlations are not supported by this route. See agent_tools.md for all voom_* parameters and defaults.
