# Workflow FAQ

## Which page should I use first?

Use AI Assistant when you want the software to inspect files, run supported analyses, and return result files from a chat task. Use Data Matrix Analysis if you start with an expression matrix and want to configure differential expression manually. Use Gene Set Annotation if you already have a list of genes and want disease or pathway annotations. Use Gene Set Enrichment if you have differential expression results and a GMT pathway file. Use Scientific Visualization when you already have data files suitable for drawing.

In the manual UI, Browse, From Cache, and Add File select or list file paths only. Users should click the row-level Load Data button before querying, drawing, or applying file-dependent column settings. In Gene Set Enrichment, the p-value/differential-result table line uses Load Data and the GMT line uses Load Gene Sets. This is especially important for Gene Set Annotation, Scientific Visualization column selection, p-value/GSEA annotation files, and group-config files for heatmap/box/violin plots.

The GUI translation table drives page labels, warning dialogs, Help content, and chart-loading messages. When answering a Chinese user, explain the workflow in Chinese and avoid mixing English UI prose unless it is a fixed filename, file column, method name, or software term that appears literally in the program.

## Where is the AI Assistant?

AI Assistant is a standalone, prominent item in the left page menu. It is no longer inside Help. The upper Settings section can be collapsed with the small top-right arrow to give more space to Conversation.

## How do I use the AI Assistant settings?

Fill in API Base URL, API Key, Model, and optionally Output Folder. Choose a common model from the dropdown when possible. If the model is not listed, choose Custom... and enter the exact provider-specific model name. Output Folder controls where AI Agent timestamped task folders are saved; leave it empty to use the default outputs/ai_tasks folder. Click Save Settings to store the settings locally.

## How does the chat Agent work?

Describe the task in the Conversation input box and drag one or more files into the chat input, or paste one or more file paths, if the task needs data. Press Enter to send, or Shift+Enter for a new line. Put important parameters in the same message, for example sample groups, thresholds, plot type, output format, and selected genes. The model returns a JSON plan using white-listed local tools, and the application runs it automatically when enough inputs are available.

The Conversation area has a dedicated local chat-history sidebar. Use the small New Chat button to start an independent conversation, or the New Project control to create a project folder. Projects are independent objects: they can exist with no conversations, and deleting a project moves its conversations to No Project instead of deleting the chats. There is no default General project; older saved General entries are treated as No Project. Conversations can also stay in No Project. Click a saved conversation to switch, use the small plus button on a project row to create a chat directly inside that project, and use the project row expand/collapse control to hide or show conversations inside that project. Project sections are visually separated from conversation rows, and collapsed project state is saved locally. Right-click a conversation for Rename, Delete, Pin/Unpin, or Move to Project, and right-click a project for Rename Project or Delete Project. Pinned conversations appear at the top with a small project label, or No Project if they are not assigned. Each conversation keeps its own messages, attached data-file references, compacted history summary, latest output folder, project assignment, and pinned state. The app renders only the most recent messages for speed, but earlier messages stay in the local history and are summarized when needed for model context.

The chat Agent can inspect table columns, merge multiple raw expression files with the same method as Data Matrix Analysis, auto-analyze a dataset, calculate two-group or multi-group p-value results, integrate transcriptome/proteome/metabolome result tables, run Gene Set Annotation and Single-Gene Association lookups, run Gene Set Enrichment GSEA/GSVA, generate selected built-in plots, compose figure panels, and create custom plotting templates. For broad file tasks, it writes readable records such as `dataset_profile.txt` to record detected data types and key columns before choosing downstream tools. While the model or local Agent is working, the Conversation area shows a live elapsed-time status card and the latest progress message. It saves outputs to the configured Output Folder, or to outputs/ai_tasks/<timestamp>/ by default. Each task folder includes a top-level `README.txt` and is organized into `01_inputs`, `02_results`, `03_figures`, `04_parameters`, `05_reports`, `06_logs`, and `99_other`, so users can inspect inputs, tables, figures, reproducibility records, reports, and logs separately. It returns the output folder, result files, and image paths in the conversation. Generated images are shown in a structured scientific-answer style with figure captions, reading guidance, result file roles, and reproducibility notes. Usage Q&A can also attach local cached UI guide screenshots for relevant page sections, plus chart example images for relevant chart types, so workflow explanations can show both where to operate and what results may look like without treating examples as user results. Each Agent run also writes `ai_manual_reproduction_guide.md`, `ai_reproducibility.txt`, `output_index.txt`, and readable parameter `.txt` files with the model, API Base URL, output folder, input files, user parameters, parsed inline parameters, and per-step effective tool arguments. API keys are redacted and are not written to these output files. Users can ask the chat to open the output folder or copy the output path.

The answer style should be professional and explicit. A strong answer explains what the input appears to be, why the chosen method or chart is appropriate, which parameters were used, what each important file contains, how to read each figure, what assumptions still matter, and what the user can do next. Avoid one-line captions when a user is trying to understand an analysis result.

For broad file tasks, the Agent now treats "process this file" as a complete software-analysis request unless the user explicitly says inspection or format checking only. It still starts by inspecting the table and selecting safe methods, but it enables downstream expansion by default so supported p-value/statistical output, cache-ready Data Matrix Analysis files, pathway enrichment, gene/pathway/disease expansion, built-in plots, exports, and reproducibility records are attempted whenever the detected data can support them. Large p-value tables are written as CSV by default; Excel export can be requested with `write_xlsx=true`.

File understanding is content-aware. When a file or directory is supplied, the Agent profiles actual text/table contents and identifies fields that may be useful for the request. XLS/XLSX workbooks (including the common `.xlxs` filename typo) are inspected worksheet by worksheet, including separate table regions within a worksheet. CSV/TSV/TXT files have no true worksheets, but separate logical table blocks divided by blank rows or blank columns are inspected individually. Each table profile records shape, columns, data types, bounded first/tail previews, missingness, likely identifiers/statistical fields, inferred table role, and a request-aware recommended table. Downstream tools can select a specific `sheet_name`, `table_name`, or zero-based `table_index`; the Agent should not silently assume the first sheet when multiple useful choices exist.

When a white-listed Agent tool can complete the user's requested software operation, the assistant should build an executable plan instead of telling the user to manually use another page. Each executable tool should call the same application function or worker used by the matching GUI feature whenever that function exists.

The chat Agent does not freely control the GUI and does not run arbitrary custom code automatically.

## What does Data Matrix Analysis save for multi-omics workflows?

Data Matrix Analysis is an analysis and table-preparation page. It should not be described as drawing figures directly. Users first choose General Numerical Analysis or Omics Feature Analysis. Omics Feature Analysis uses independent ID Conversion and Omics Type controls; each imported file keeps the omics type selected at import time. The ID Conversion selector is independent from the Gene Set Annotation species selector: automatic ID conversion currently applies only to transcriptome-style Human ENSG IDs through built-in GeneInfo/MyGene support; protein and metabolite IDs are kept as provided unless the user supplies a curated mapping table. After saving p-value/statistical results, it creates a structured `<input_name>_raw_results` folder, adds the generated files to Temp Cache, and mirrors the Scientific Visualization chart layout only for chart folders that contain actual files:

The KEGG Species Manage page belongs to gene/pathway annotation resources. It can load the online KEGG organism overview, save it as CSV, search organism code/name/taxonomy, show installed versus downloadable status, filter downloadable rows, and download one or more selected species KEGG hierarchy files into the local species registry for downstream gene-level KEGG pathway matching. Data Matrix Analysis does not mirror that species dropdown; it records `id_resource_*` and `annotation_resource_*` fields so users can see whether feature IDs were converted, kept as-is, or need curated protein/metabolite mapping before biological integration.

- `Raw_Data_Analysis/pvalue_results.csv` or `significant_pvalue_results.csv`: main statistical result.
- `Expression_QC/Volcano_Plot/volcano_plot_data.csv`: Volcano Plot input.
- `Expression_QC/Heatmap/heatmap_matrix.csv` and `heatmap_group_config.csv`: Heatmap input.
- `Expression_QC/PCA_Plot/pca_plot_data.csv`: PCA Plot input.
- `Expression_QC/Box_Plot/box_plot_matrix.csv` and `box_plot_group_config.csv`: Box Plot input.
- `Expression_QC/Violin_Plot/violin_plot_matrix.csv` and `violin_plot_group_config.csv`: Violin Plot input.
- `Set_Enrichment/Venn_Plot/venn_plot_data.csv` and `venn_members.csv`: Venn Plot input and member audit.
- `Set_Enrichment/UpSet_Plot/upset_plot_data.csv`: UpSet Plot input.
- `Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv`: Omics Correlation Plot input.
- `Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv`: candidate ranking table for Multi-Omics Priority Plot when multi-omics result-like inputs are available.
- `Multi_Omics/Multi_Omics_Evidence_Heatmap/multiomics_evidence_heatmap_data.csv`: candidate-by-omics table for Multi-Omics Evidence Heatmap.
- `Networks/Functional_Evidence_Network/functional_evidence_network_edges.csv`: edge table for Functional Evidence Network.
- `Supporting_Files/QC_Review/qc_summary.csv` and `feature_qc.csv`: readable data profile and feature-level QC records.
- `Multi_Omics/Integration_Report/`: readable interpretation report, method notes, figure plan, mapping issues, pathway-ready files, and integration notes.

Normal Export Statistical Results is the only Data Matrix Analysis save action needed for these files. It writes the structured result folder, places multi-omics plot-ready files under the corresponding Scientific Visualization subfolders only when valid multi-omics files exist, and adds generated files to Temp Cache for From Cache loading. Single-omics runs do not create empty Multi_Omics folders.

When answering about these files, explain what each file is for, which file-level omics tags were used when available, and which Scientific Visualization chart can use it. Prefer these readable CSV/TXT files over pointing the user to internal JSON.

## How do I integrate transcriptome, proteome, and metabolome results?

Attach two or more result tables in AI Assistant and ask for multi-omics integration. The Agent should use `integrate_multiomics_results` when the inputs are result tables from transcriptome/proteome/metabolome analyses, instead of merging them as raw expression matrices.

The tool standardizes feature, log2FC, p-value, and FDR/padj columns, detects the omics layer, ranks cross-omics candidates, and writes:

- `multiomics_integrated_candidates.csv`: main ranked candidate table; load it into Multi-Omics Priority Plot for candidate-selection figures.
- `multiomics_evidence_matrix.csv`: wide per-feature evidence matrix with per-omics log2FC, p/FDR, direction, candidate, and significance flags.
- `multiomics_omics_summary.csv`: omics-layer QC summary for detected rows, candidates, missing values, and mapping counts.
- `multiomics_candidate_followup_table.csv`: candidate-specific next-step table with recommended plots, required files, interpretation questions, and cautions.
- `multiomics_pathway_ready_features.csv`: pathway-preparation table marking which candidates can enter gene enrichment and which need protein/metabolite ID curation first.
- `multiomics_pathway_ranked_genes.csv` and `multiomics_pathway_ranked_genes.rnk`: ranked gene inputs for GO/KEGG/GSEA follow-up after checking organism and gene symbols.
- `multiomics_feature_sets_for_venn.csv`: select this from cache in Scientific Visualization > Venn Plot, then click the row-level Load Data button.
- `multiomics_feature_set_members.csv`: audit which feature belongs to each set.
- `multiomics_correlation_pairs.csv`: pairwise cross-omics log2FC table for Omics Correlation Plot.
- `multiomics_correlation_summary.csv`: per-omics-pair concordance summary with n, Pearson r, same-direction counts, and opposite-direction counts.
- `multiomics_common_mechanism_table.csv`: feature-to-pathway audit table for shared mechanism review.
- `multiomics_pathway_evidence_matrix.csv`: one-row-per-pathway input for the pathway form of Multi-Omics Evidence Heatmap.
- `multiomics_pathway_priority.csv`: unique pathway ranking for the pathway form of Multi-Omics Priority Plot.
- `multiomics_pathway_correlation_pairs.csv`: paired pathway evidence-score input for the pathway form of Omics Correlation Plot.
- `multiomics_upset_intersections.csv`: exact intersection-size summary for UpSet-style review when a Venn diagram would be too crowded.
- `multiomics_network_edges.csv`: select this from cache in Scientific Visualization > Networks > Functional Evidence Network, then click the row-level Load Data button.
- `multiomics_figure_plan.csv`: recommended figure/table plan that tells which result file supports each next plot.
- `multiomics_report.md`, `multiomics_report.txt`, and `multiomics_report.pdf`: readable report explaining inputs, candidate priorities, figure plan, limitations, and next analyses. The TXT/PDF companions are generated for users who cannot comfortably view Markdown.
- `multiomics_mapping_issues.csv`: check missing p/FDR/log2FC/omics fields and ID-mapping limitations.
- `multiomics_summary.txt` and `multiomics_method_notes.txt`: read these before interpreting the result.

For a first visual review, use Scientific Visualization > Expression & QC > Multi-Omics Evidence Heatmap with `multiomics_evidence_matrix.csv`. It shows candidates by omics layer, uses color for log2FC, adds `*` for significant/candidate evidence, and leaves missing/unmapped layers blank.

For candidate selection, use Scientific Visualization > Expression & QC > Multi-Omics Priority Plot with `multiomics_integrated_candidates.csv`. It ranks candidates by cross-omics support, significant support, combined score, priority class, and direction consistency before choosing hub-network, pathway, box, violin, or validation follow-up targets.

Read `multiomics_report.pdf` or `multiomics_report.txt` before final interpretation; `multiomics_report.md` remains available for Markdown-capable editors. The report separates what the current run supports from what it cannot conclude yet, gives a recommended plot reading order, and lists remaining steps such as curated ID mapping, pathway enrichment, sample-level QC, and external interaction-network input.

The integration does not silently convert ambiguous IDs. Significant/candidate metabolites are automatically checked against nearby metabolite annotations and then exact-name KEGG Compound/pathway REST queries; resolved rows and unresolved reasons are written separately. Protein UniProt conversion and exact metabolite-to-gene relationships still require curated evidence.

If you already have a mapping table, pass it as `mapping_file=...`. Useful mapping columns include `source_id`, `input_id`, `feature_id`, `uniprot`, `hmdb`, or `kegg_compound` mapped to `canonical_id`, `mapped_feature`, `target_gene`, or `gene_symbol`. Metabolite/HMDB/KEGG mappings are used as annotations and do not replace the original measured metabolite feature key.

## How does the Agent choose analysis methods?

For expression matrices, the Agent first decides whether the numeric sample columns look like raw RNA-seq counts or normalized/log-scale values. Raw non-negative integer-like counts default to PyDESeq2 (`pydeseq2`). Bare `deseq2` follows the request engine preference and otherwise means PyDESeq2; explicitly request R/Bioconductor DESeq2 or `deseq2_r` for the retained R implementation. An explicitly chosen engine reports missing dependencies without silently changing the engine. Normalized/log-scale two-group data use the same feature-wise NaN-aware limma-style core as Data Matrix Analysis: non-finite observations are omitted independently per feature without imputation, and full-rank saturated coefficients are retained for empirical-Bayes prior-only moderation. The result and `pvalue_parameters.txt` record observation counts, residual degrees of freedom, fit status, and the missing-value policy. There is no `auto` method in the method list: the resolved concrete method is recorded as `pydeseq2`, explicitly requested `deseq2_r`, or `limma`. Explicit t-test, paired, and non-parametric selections remain available, while multi-group data can use ANOVA/Tukey, Welch ANOVA/Games-Howell, or Kruskal/Dunn.

For multi-group p-value output, the Agent can extract contrast tables from columns such as `groupA_vs_groupB_log2fc`, `groupA_vs_groupB_pvalue`, and `groupA_vs_groupB_padj`, then plot or enrich those contrast-level results when the required columns are available.

If the data scale, groups, paired/unpaired design, batch design, or gene-set choice cannot be inferred safely, the Agent should stop after inspection and ask for the missing choice. The user can reply with inline hints such as `data_scale=raw_count`, `data_scale=log2`, `data_scale=normalized_unlogged`, `conditions={"Control":["C1","C2"],"Treatment":["T1","T2"]}`, or `allow_inferred_groups=true` after checking the proposed groups. If the user explicitly tells the Agent to continue after this warning, the run can proceed with a recorded default assumption (`force_continue=true`, `assume_if_ambiguous=true`) and the final answer must state that assumption plus the files where it is recorded.

## Which genes are used for downstream analysis?

When the input is a differential-expression or p-value result table, the Agent keeps the full table as the source record but creates a processed downstream significant-gene file before gene-level follow-up. By default, it uses `pvalue <= 0.05` if a pvalue column exists; if not, it uses the available adjusted/FDR column. Gene disease queries, pathway mapping, network plots, pathway plots, chord plots, and Up-Down Pathway plots use that filtered file by default.

Users can override this in the chat:
- `downstream_filter=all` uses the full table.
- `downstream_filter_col=padj` uses adjusted p values.
- `downstream_pvalue_threshold=0.01` changes the threshold.
- `downstream_log2fc_threshold=1` additionally requires a log2FC cutoff.

## Where are AI settings saved?

The settings are saved outside the project repository:

Windows path:
%APPDATA%/Gene2DiseaseTools/ai_assistant_config.json

The saved file contains API Base URL, API Key, model name, and optional Output Folder. It is not part of normal project git uploads.

AI conversation history is also saved outside the repository:

Windows path:
%APPDATA%/Gene2DiseaseTools/ai_assistant_conversations.json

This file stores chat messages and local file paths, but not API key values.

## How do I reproduce an AI Agent result?

Open the task output folder and start with the top-level `README.txt`. It explains the folder layout and the role of each generated file. Then read `05_reports/ai_manual_reproduction_guide.txt` or `.pdf` for page-by-page reproduction and `05_reports/output_index.txt` for a compact folder-grouped file index. The manual guide tells you which GUI page corresponds to each Agent tool, which page sections to use, what exact settings were applied, and why the method/parameter choices were made. Then check `04_parameters/ai_reproducibility.txt` and readable parameter files such as `dataset_profile.txt`, `pvalue_parameters.txt`, plot parameter `.txt` files, `pathway_enrichment_parameters.txt`, and `downstream_filter_parameters.txt`. Tables are under `02_results`, figures under `03_figures`, prepared inputs under `01_inputs`, and logs under `06_logs`. Internal JSON may exist for machine audit, but users should normally read the text/Markdown records.

API keys are never written to the reproducibility files. The record only says whether an API key was configured.

## Why does Settings sometimes start hidden?

If saved settings are found locally, Settings starts collapsed to give the Conversation area more space. Click the small arrow in the top-right corner of Settings to edit the API Base URL, API Key, Model, or Output Folder. If no saved settings exist, Settings starts expanded.

## Which models are available by default?

The model dropdown includes:
- gpt-4o-mini
- gpt-4.1-mini
- gpt-4.1
- deepseek-chat
- deepseek-reasoner
- qwen-plus
- qwen-turbo
- Custom...

Choose Custom... when the user's provider requires a different exact model name.

## What happens if the model name is wrong?

The API request will usually fail with a provider error such as model not found, invalid model, or access denied. Choose a listed model when possible, or verify the exact model name in the provider account.

## Does the AI Assistant change my data or plots?

The AI Assistant does not modify the user's original input files. For supported Agent tasks, it can run white-listed local tools and write new result tables, images, readable parameter records, summaries, and logs under outputs/ai_tasks/<timestamp>/, organized by logical subfolder.

## How do I maintain the AI knowledge base?

Update files in Connect/ai:
- system_prompt.md for assistant behavior rules.
- knowledge_base.md for software workflow knowledge.
- chart_formats.json for chart input format and settings references.
- workflow_faq.md for common questions and troubleshooting.

After editing chart_formats.json, validate JSON syntax before packaging.

## How do I prepare data for a volcano plot?

Export p-value results from Data Matrix Analysis, then use `Visualization_Plotting/Expression_QC/Volcano_Plot/volcano_plot_data.csv` when available. The file should contain gene_name or feature_name, padj or pvalue, and log2fc columns. Then open Scientific Visualization, choose Volcano Plot, select the file path with Browse or From Cache, click Load Data, adjust thresholds and colors, and draw.

## How do I prepare data for a heatmap?

Use an expression matrix where the first column is the gene identifier and the remaining sample columns are numeric values. If the file comes from Data Matrix Analysis, use `Visualization_Plotting/Expression_QC/Heatmap/heatmap_matrix.csv`. Load `Visualization_Plotting/Expression_QC/Heatmap/heatmap_group_config.csv` when grouped heatmap annotation or group-aware ordering is needed.

## How do I prepare data for a PCA plot?

Use Data Matrix Analysis `Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv` from From Cache when available, then click Load Data on the PCA Plot file row. The table should contain `sample`, `group`, `PC1`, and `PC2`, with optional `PC3` and PC variance-percentage columns. PCA Plot is used to explain sample-level structure: group separation, within-group clustering, outlier samples, and possible batch effects. It is not a differential-feature result by itself.

## How do I prepare data for an Omics Correlation Plot?

Use Scientific Visualization > Expression & QC > Omics Correlation Plot. From Cache, prefer Data Matrix Analysis `Visualization_Plotting/Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv` or AI `multiomics_correlation_pairs.csv`, then click Load Data on the file row. These pair tables contain `log2fc_x`, `log2fc_y`, `omics_pair`, and usually `feature_name` plus `direction_pair`.

The plot compares the same feature across two omics layers to see whether the direction and effect size agree. It is useful for transcriptome-proteome concordance, proteome-metabolome-target follow-up, and identifying candidates with opposite cross-omics behavior. When generated by the Agent, `omics_correlation_summary.csv` records the feature count, Pearson r, and p-value for each omics pair.

For common pathways, load `multiomics_pathway_correlation_pairs.csv`. The same scatter/Pearson style compares 0-100 within-omics percentile ranks of aggregated pathway evidence across shared pathways. This result describes evidence-ranking concordance and must not be reported as sample-level pathway activity correlation.

## How do I prepare data for a network chart?

Use network graph data exported from Gene Set Annotation. The table should contain gene, disease, and score columns. Then open Scientific Visualization, choose Network Chart, select the data with Browse or From Cache, click Load Data, and adjust thresholds, colors, node sizes, edge widths, label fonts, and legend spacing.

In the AI Agent flow, `query_gene_list` can create `network_graph_data.csv`, and a following `generate_visualization_plot` step can use `last_network_result` to draw the Network Chart. The Agent can pass the same styling arguments as the page, such as `gene_color`, `disease_color`, `dg_edge_color`, `gg_edge_color`, `gene_node_size`, `disease_node_size`, `edge_width`, `node_label_fontsize`, and `legend_spacing`.

## How do I prepare data for GSEA?

Use the complete, unfiltered differential expression result with gene names and a continuous ranking statistic such as log2fc; do not use a significant-gene/DEG-only table for GSEA. If a filtered file is selected, the Agent looks for `full_de_file`, the current `last_pvalue_result`, or a sibling `pvalue_result.csv`/all-genes table and stops rather than running GSEA when no complete table is available. Add a GMT pathway file when you want a specific gene set library. The GMT file format is pathway_name, description or stable ID, and then one or more genes separated by tabs. In the AI Agent flow, if no GMT file is supplied, `run_pathway_enrichment` uses the bundled human KEGG gene sets by default and writes the exact GMT file used into the output folder. Set `gene_set_source=Reactome` to use the bundled human Reactome V97 GMT while retaining `R-HSA-*` stable pathway IDs. For GO/Gene Ontology enrichment, set `gene_set_source=GO` or `include_go=true`; the Agent uses the bundled local GO GMT when available, writes `gene_go_mapping.gmt`, and then runs the same Gene Set Enrichment engine on that GMT. If the local GO GMT is unavailable, it falls back to the built-in GO query.

ORA foreground genes do not have to be selected by adjusted P/FDR. On the Gene Set Enrichment page, keep gene filtering enabled and choose either a raw P-value column or an adjusted P/FDR column, then set its threshold and an optional |log2FC| threshold. To analyze an already screened gene list without applying another statistical threshold, disable gene filtering; every input row becomes foreground. If Direction is All, supply a larger experiment-wide custom background because using identical foreground and background genes is not a meaningful over-representation test. The Agent exposes the same behavior through `apply_gene_filter`, `significance_type`/`significance_col`, `significance_threshold`, and `background_file`.

To draw figures for selected pathways, enter one or more names in the `Target Pathways` field of Bubble Plot, Pathway Chart, Ridge Plot, Up-Down Pathway Chart, Chord Diagram, Network Pathway Chart, or Chord Chart. Separate multiple names with commas or semicolons, for example `cell cycle; apoptosis`. The Agent accepts the same selection through `pathway_filter` or `target_pathways` for `generate_visualization_plot`; enrichment runs can generate targeted Bubble/Ridge figures with `target_pathways` and `plot_types`. Matching is case-insensitive and treats underscores, hyphens, and spaces equivalently. All explicitly matched terms are retained even when the overview Top N is smaller; if a Ridge keyword has no `Term`-column match, the page identifies that keyword in a warning.

The Agent should list and preview only software-supported figure outputs, such as PCA, Omics Correlation, Venn, UpSet, functional gene network, bubble, ridge, volcano, heatmap, network, pathway, box, violin, line, bar, pie, chord, and Figure Composer outputs. Internal GSEA engine running-score images are not treated as Scientific Visualization chart types.

## How do I run gene-wise Cox analysis?

In the AI Assistant, provide a normalized gene-by-sample expression table and a
clinical table whose sample IDs align. Specify the sample, positive survival
time, and 0/1 event columns. `run_gene_cox_analysis` runs an expression-only
univariable model by default. Add continuous covariates such as age and
categorical covariates such as sex or stage, and request `multivariable`, for an
adjusted model. Results include log-HR/SE, HR and 95% CI, raw P, model-wise
BH/BY, event/sample counts, and explicit fit failures. For several independent
cohorts, use cohort definitions; G2D fits each cohort separately and can
meta-analyze log-HR plus SE without pooling matrices.

## How do I calculate pathway crosstalk evidence?

In the AI Assistant, give `run_pathway_crosstalk` two or more labeled GSEA
tables and, when gene filtering is enabled, each table's matching differential
result. Choose the pathway FDR, raw-P/adjusted-P/none gene filter, minimum
dataset support, and minimum number of eligible common pathways per gene. The
ranked score is `sum[-log10(pathway FDR + epsilon)]` across unique
gene-pathway-dataset leading-edge rows. It measures repeated enrichment
evidence only. Intermediate intersection/master-table assembly may be done
outside G2D and then supplied as a prebuilt long evidence table.

## How do I query the current Reactome database?

Ask the Agent to use `query_reactome`. It can return the live database version, retrieve an `R-HSA-*` stable pathway record, search pathways by keyword/species, submit a gene or identifier list to the official Analysis Service, or retrieve a prior result by token. An analysis query writes both the raw JSON and a flat CSV containing pathway IDs, names, entity/reaction counts, p-values, FDR, and the reusable analysis token when supplied by Reactome.

This live query is different from `run_pathway_enrichment` with `gene_set_source=Reactome`, which uses the bundled human Reactome V97 GMT for reproducible local GSEA/ORA. If the live API is unavailable, `query_reactome` can fall back to that GMT for exact membership overlap only; fallback rows intentionally have no API-derived p-value or FDR.

## How do I prepare data for a Venn Plot?

Use Scientific Visualization > Venn Plot. From Cache, prefer Data Matrix Analysis `Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv` when it exists because it is already a wide table of candidate feature sets; after selecting it, click Load Data on the Venn file row. Use `Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_members.csv` to audit why each feature entered a set, and use `Visualization_Plotting/Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv` to decide which cross-omics-supported candidates deserve follow-up plots or pathway/network analysis.

The input can also be a wide table where each non-empty feature-list column is one set, a long table with an item column and a set/group column, or manual pasted lists. Venn Plot auto-detects the available sets. Before loading a file, the UI only states that sets will be detected automatically; after loading, users can edit the detected set display names but do not choose Set A/B/C columns. It always draws true Venn circles for two-set overlaps, including subset, identical, or disjoint two-set cases. Simple three-set overlaps also use Venn circles; four or more sets, or complex three-set relationships, are shown as an exact intersection matrix. Use UpSet Plot for dense multi-set intersection summaries. The exported `venn_region_members.csv` keeps the exact members behind each visible region or matrix intersection. Do not interpret the overlap itself as a statistical significance test.

## How do I prepare data for an UpSet Plot?

Use Scientific Visualization > Set & Enrichment > UpSet Plot. From Cache, prefer Data Matrix Analysis `Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv` or AI `multiomics_upset_intersections.csv` when they exist; after selecting the file, click Load Data on the UpSet file row. These files already contain `set_signature`, `intersection_size`, and feature/member names.

For the twelve Scientific Visualization > Multi-Omics Figures, the Style customization section lists only color elements used by the selected chart. Choose an element such as RNA, Protein, Up state, Group A, mixed direction, network edge, or heatmap positive effect, then click the color button. The same section controls title/axis/tick/legend fonts, point or node scale, line-width scale, opacity, grid visibility, and optional figure width/height. Reset Style restores that chart's defaults without changing its selected input files or analysis thresholds. The Agent exposes the same settings through `element_colors` and the common style parameters.

Group State Comparison has four modes in the same module. Pairwise Groups keeps the original Group A→Group B plot. Time-Course Trajectory summarizes adjacent state flows for matching feature IDs. Graphical Trajectory Clustering (`comparison_mode=trajectory_cluster`) requires exactly two ordered strata, converts each feature into one complete joint-state sequence across the selected times, groups identical sequences, and displays Top N distinct paths; the Agent exports cluster summaries, per-omics counts, and exact feature membership. Cyclic / Phase Trajectory repeats the first phase after the last and should only be used for a real repeating-cycle design. For an all-no-change baseline, omit that baseline from `time_order` when the purpose is to compare post-baseline response patterns.

UpSet Plot can also read wide set tables such as `Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv` or `multiomics_feature_sets_for_venn.csv`, and long membership tables with `item_col` plus `group_col`. Use it for four or more sets, or any situation where a Venn diagram would be crowded. The figure uses separate columns for set-size bars, set labels, and the membership matrix, so long omics names stay readable while exported CSV files keep the full original names. Colors can be adjusted for intersection bars, set-size bars, active/inactive dots, connector lines, and each set in the palette. When generated by the Agent, `upset_intersections.csv` records the members behind each intersection bar. Do not interpret the overlap itself as a statistical significance test.

## How do I reproduce the paper-style four-method hub gene workflow?

Run Scientific Visualization > Network > Four-Method Hub Network, or ask the Agent for `plot_type=four_method_hub_network` with `ppi_query=auto`. Input can be an existing PPI `source`/`target` table, a gene/protein list, or a gene-pathway membership table. Auto mode preserves an existing gene/protein edge table; otherwise it maps the identifiers through STRING and retrieves a scored PPI network before hub analysis. Select the correct species, a STRING score threshold (default 400), `physical` or `functional` network type, and whether additional interaction partners should be added. Up to 2000 identifiers use the versioned API by default. Larger lists automatically use versioned public STRING protein-info and interaction downloads, map and filter them locally without sending the submitted identifiers, and require `ppi_add_nodes=0`. Gene count is not capped by default. Instead, the observed network is limited to 30000 connected nodes and 500000 retained edges by default; both guards are configurable and zero explicitly disables one.

The software exports `four_method_ppi_proteins.csv` with STRING IDs and protein annotations, `four_method_ppi_unmapped_identifiers.csv`, `four_method_ppi_query_metadata.csv`, the full scored PPI edge table, per-method ranks for every connected protein by default, and consensus classes such as `consensus_4_methods`. Shared-pathway and feature-to-omics/status edges are not accepted as physical PPI; their gene/protein identifiers are used to seed the STRING query instead. Large panels may hide lower-priority labels, but `top_n`/`hub_top_n` only control the displayed Top N and the exported tables retain the complete network and rankings. Bulk STRING files provide the combined score but not the channel-specific API score components.

Four-Method scoring is local and does not execute Cytoscape/cytoHubba. Degree and MNC are topology calculations; EPC is a deterministic edge-percolated-component approximation. MCC uses clique scoring for bounded networks and records when a large/dense network requires the bounded approximation.

The Scientific Visualization GUI and Agent use the same `expanded_v2` Four-Method layout. It enlarges the Degree/EPC/MCC/MNC panels, reduces outer and inter-panel whitespace, and writes `four_method_hub_layout_profile.csv` with the exact layout settings.

For large raster exports, the software uses dynamic publication DPI: large canvases are capped to avoid PNG files that are too large to open, while vector formats such as PDF/SVG remain the safest option for final manuscript assembly.

## How do I draw a network with different colored edge functions?

Use Scientific Visualization > Network > Functional Evidence Network, or ask the Agent for `plot_type=functional_evidence_network`. The input is a source-target edge table. Add a column such as `evidence_type`, `network_type`, `interaction`, `relation`, or `edge_type` to color lines by function/evidence, for example physical interaction, co-expression, predicted, co-localization, genetic interaction, pathway, or shared protein domains. Optional `source_function`, `target_function`, `source_category`, and `target_category` columns color or annotate nodes. If the network is large, the figure labels priority nodes first and reports how many lower-degree labels were hidden; use the exported node table to audit the full node list. The page and Agent both support `show_label_connectors` and `label_connector_color` for optional name leader lines that use a separate color from the evidence edges.

## Why does a plot fail?

Common causes:
- The selected file does not contain required columns.
- Column names are misspelled or use unexpected capitalization.
- Numeric columns contain text values.
- The wrong file type was loaded for the selected chart.
- Required paired files are missing, for example GMT plus p-value results for some pathway plots.
- Multi-group mode has fewer than two complete groups.

## Can AI help with an unsupported plot type?

Yes, but it should first check whether the request can be handled by the existing Scientific Visualization page. If built-in charts are not enough, the AI Assistant can draft a Custom Plot Sandbox plan with detailed parameters and safe Python code using the application's existing packages.

Custom plotting examples should use packages such as pandas, numpy, scipy, statsmodels, matplotlib, seaborn, networkx, adjustText, gseapy, PyMuPDF, openpyxl, and scikit-posthocs. The current Agent can create a custom plotting template and parameters for review, but it does not run arbitrary custom code automatically.

Any future custom-code execution should require user review, save outputs to a clear task folder, and return image/result paths in the conversation so users can extract them.

## Why are my API settings not in git?

The application saves API settings in the user's local application data folder, not in the repository. The repository contains the AI Assistant code and knowledge files, but not the user's API key.

## How do I Fisher-combine p-values after calculating differential results separately?

Attach or select at least two complete gene-level differential-result tables and ask the Agent to use `combine_differential_pvalues`. Each table needs a gene identifier and a raw/nominal p-value column; a log2FC column is optional. The Agent aligns genes, applies Fisher's method, performs BH or BY correction on the combined p-values, and writes complete, significant, and input-audit tables. Do not supply only padj/FDR/q-values: Fisher's method must use the raw p-value from each separate analysis. Use `require_all=true` when every dataset must contribute; with `require_all=false`, keep `min_valid_results` at 2 or higher. If cohorts share samples or tests are strongly correlated, interpret the combined significance cautiously because ordinary Fisher calibration assumes independent inputs.

## How do I meta-analyze multiple datasets from the same omics layer?

Attach at least two independent differential-result tables from the same omics layer and contrast, then ask the Agent to use `meta_analyze_differential_results`. Every contributing table needs a feature ID, an unshrunk common-scale effect, and its standard error. `omics_type` must be declared; record `independence_status` as confirmed, assumed, or unknown, while overlapping samples are rejected. PM random effects are primary by default; fixed effects, HKSJ, Q/I-squared/tau-squared, Fisher, and signed Stouffer are reported as sensitivity or heterogeneity evidence. Two-study results are retained but cannot enter the high-confidence output, and explicitly mixed omics are rejected.
