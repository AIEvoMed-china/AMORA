# translations.py - 中英文翻译字典
# Contains all UI text and Help page HTML content for Gene2Disease Tools

TRANSLATIONS = {
    'en': {
        # ===== 窗口标题 =====
        'window_title': 'Gene2Disease',
        'app_title': 'Gene2Disease',

        # ===== 侧边栏分区标题 =====
        'sidebar_page_selection': 'PAGE SELECTION',
        'sidebar_cache_files': 'CACHE FILES',
        'sidebar_ai_assistant': 'AI ASSISTANT',
        'sidebar_help': 'HELP',

        # ===== 侧边栏设置 =====
        'sidebar_font_size': 'Font Size',
        'sidebar_language': 'Language',
        'sidebar_font_small': 'Small',
        'sidebar_font_medium': 'Medium',
        'sidebar_font_large': 'Large',
        'sidebar_lang_english': 'English',
        'sidebar_lang_chinese': '中文',

        # ===== 缓存文件子栏 =====
        'sidebar_temp_files': 'Temp Files',
        'sidebar_files': 'Files',
        'sidebar_no_temp_files': 'No temp files',
        'sidebar_no_files': 'No files',
        'storage_import_folder': 'Default Import Folder:',
        'storage_output_folder': 'Output Folder:',

        # ===== 6个页面名称 =====
        'page_raw_data': 'Data Matrix Analysis',
        'page_gene_list': 'Gene Set Annotation',
        'page_single_gene': 'Single-Gene Association',
        'page_pathway': 'Gene Set Enrichment Analysis',
        'page_vis': 'Scientific Visualization',
        'rra_title': 'Standard Robust Rank Aggregation (RRA)',
        'rra_instruction': 'Use one table with an item identifier plus at least two numeric evidence columns, or load multiple already ordered ranking files. Verify every ranking direction and candidate universe N; standard RRA gives every list equal contribution.',
        'rra_input_group': 'Ranked Evidence Table',
        'rra_input_mode': 'Input mode:',
        'rra_mode_wide': 'One table with multiple score columns',
        'rra_mode_lists': 'Multiple ordered ranking files',
        'rra_file_label': 'Input table:',
        'rra_load_table': 'Load Table',
        'rra_ranked_files': 'Ranked-list files:',
        'rra_add_ranked_files': 'Add Ranked Files',
        'rra_load_ranked_files': 'Load Ranked Lists',
        'rra_config_group': 'RRA Settings',
        'rra_item_column': 'Item identifier:',
        'rra_columns_label': 'Ranking columns and direction (select at least two):',
        'rra_select_numeric': 'Select Numeric',
        'rra_clear_selection': 'Clear Selection',
        'rra_universe_size': 'Candidate universe N (0 = observed rows):',
        'rra_missing_policy': 'Missing items:',
        'rra_tie_method': 'Ties:',
        'rra_exact': 'Use exact correction (advanced; numerically unstable)',
        'rra_fdr': 'BH threshold:',
        'rra_run': 'Run Standard RRA',
        'rra_save': 'Save Results',
        'rra_results_group': 'RRA Results',

        # ===== 5个Help名称 =====
        'help_workflow': 'Complete Workflow',
        'help_raw_data': 'Data Matrix Analysis',
        'help_gene_list': 'Gene Set Annotation',
        'help_single_gene': 'Single-Gene Association',
        'help_pathway': 'Gene Set Enrichment Analysis',
        'help_vis': 'Scientific Visualization',
        'help_ai_assistant': 'AI Assistant',
        'help_title_prefix': 'Help',
        'help_window_title': 'How to use {page}',
        'help_content_missing': 'Help content is not available for this page.',

        # ===== 通用按钮 =====
        'btn_browse': 'From local',
        'btn_browse_ellipsis': 'From local',
        'btn_search': 'Search',
        'btn_save': 'Save',
        'btn_draw': 'Generate',
        'btn_clear': 'Clear',
        'btn_send': 'Send',
        'btn_stop': 'Stop',
        'btn_pause': 'Pause',
        'btn_resume': 'Resume',
        'btn_cancel': 'Cancel',
        'btn_clear_chat': 'Clear Chat',
        'btn_load': 'Load',
        'btn_from_cache': 'From Cache',
        'btn_hide_legend': 'Hide Legend',
        'btn_show_legend': 'Show Legend',
        'btn_reset_view': 'Reset View',
        'btn_save_image': 'Save Image',
        'btn_close_window': 'Close Window',
        'btn_close': 'Close',
        'btn_add_file': 'Add File',
        'btn_remove_selected': 'Remove Selected',
        'btn_clear_all': 'Clear All',
        'btn_load_data': 'Load Data',
        'btn_refresh_gene_list': 'Refresh Gene List',

        # ===== 通用标签 =====
        'label_data_file': 'Data File:',
        'label_title': 'Title:',
        'label_chart_type': 'Figure Type:',
        'label_selected_font': 'Selected Font:',
        'label_chart_preview': 'Figure Preview',
        'vis_preview_example_note': 'Example preview only. Load your data and generate the figure to enable editing, boundary adjustment, pan, and zoom.',
        'vis_preview_editable_note': 'Editable figure. Drag labels, legends, plot elements, and plot boundaries; click text/legend to adjust font size; double-click text to edit; Shift-drag inside axes to pan; use the mouse wheel to zoom.',

        # ===== 通用占位符 =====
        'placeholder_leave_empty_default_title': 'Leave empty to use default title',
        'ai_input_placeholder': 'Ask a question or describe a task. Drag data file(s) here, or paste file path(s), when you want analysis or plots.',

        # ===== 通用复选框 =====
        'checkbox_show_grid_lines': 'Show Grid Lines',
        'checkbox_row_clustering': 'Row Clustering',
        'checkbox_col_clustering': 'Column Clustering',

        # ===== 通用对话框标题 =====
        'dialog_error': 'Error',
        'dialog_success': 'Success',
        'dialog_warning': 'Warning',
        'msg_ai_clear_chat_title': 'Clear Chat',
        'msg_ai_clear_chat_text': 'Clear the current conversation?\n\nThis removes messages, run logs, and temporary task state from this chat. It will not delete generated result files or locally saved API settings.',
        'msg_ai_clear_chat_busy_suffix': '\n\nAn AI task is currently running; confirming will interrupt it first.',
        'dialog_save_successful': 'Save Successful',
        'dialog_save_failed': 'Save Failed',
        'dialog_searching': 'Searching',
        'dialog_loading': 'Loading',
        'dialog_saving_results': 'Saving Results',
        'dialog_select_color': 'Select Color',
        'dialog_file_format': 'File Format',

        # ===== Page 1: Single-Gene Association =====
        'page1_title': 'Single-Gene Disease Association Search',
        'page1_instruction': 'Enter one gene symbol, then search disease associations and related genes.',
        'page1_group_gene_input': 'Gene Query',
        'page1_label_gene_name': 'Gene Name:',
        'page1_placeholder_gene': 'e.g.: TP53, APP',
        'page1_btn_search': 'Search Disease Associations',
        'page1_group_results': 'Association Results',
        'page1_placeholder_results': 'Association results will appear here after the search.',
        'page1_btn_save_results': 'Export Results',
        'page1_msg_input_error': 'Input Error',
        'page1_msg_enter_gene': 'Enter a gene symbol first.',
        'page1_msg_invalid_gene': 'Invalid gene symbol. Use a valid gene name such as TP53.',
        'page1_msg_searching_gene': 'Searching gene associations...',
        'page1_msg_no_diseases_found': 'No related diseases found for this gene',
        'page1_msg_no_results': 'No results available to save',
        'page1_save_dialog_title': 'Export Single-Gene Association Results',

        # ===== Page 2: Data Matrix Analysis =====
        'page2_title': 'Data Matrix Analysis',
        'page2_instruction': 'Load a feature-by-sample matrix or differential expression/abundance result table. Rows are features; columns are samples or result fields. The first column must contain feature IDs.',
        'page2_group_upload': 'Input Data Files',
        'page2_note_format': 'Supported formats: CSV and Excel. Use the first column for feature IDs. Multiple compatible matrices are merged by feature ID.',
        'page2_label_analysis_mode': 'Analysis Mode:',
        'page2_mode_numeric': 'General Numerical Analysis',
        'page2_mode_omics': 'Omics Feature Analysis',
        'page2_label_species': 'Species:',
        'page2_label_id_conversion': 'ENSG ID -> Gene Symbol:',
        'page2_checkbox_id_conversion': 'Convert ENSG IDs to gene names',
        'page2_label_id_species': 'ID Species:',
        'page2_status_id_conversion_off': 'ENSG IDs will be kept as provided unless conversion is enabled.',
        'page2_status_human_id_supported': 'Supported: Human ENSG IDs -> gene names',
        'page2_status_mouse_id_supported': 'Supported: Mouse ENSMUSG IDs -> gene names',
        'page2_status_no_protein_metabolite_conversion': 'Only transcriptome ENSG/ENSMUSG IDs are converted here; protein and metabolite IDs stay unchanged.',
        'page2_label_omics_type': 'Omics Layer:',
        'page2_label_data_type': 'Measurement Scale:',
        'page2_checkbox_log2_scale': 'Input matrix is already log2-transformed',
        'page2_tooltip_log2': 'Check this only when the uploaded expression/intensity matrix is already on log2 scale.\nThis is separate from the |log2 fold change (log2FC)| result filter used when saving significant genes.',
        'page2_label_extra_log_transform': 'Extra log transform:',
        'page2_tooltip_extra_log_transform': 'Optional preprocessing for non-log continuous matrices. Disabled when the input matrix is marked as already log2-transformed.',
        'page2_label_normalization': 'Normalization:',
        'page2_label_missing_filter': 'Missing rate >',
        'page2_label_imputation': 'Imputation:',
        'page2_preprocess_note': 'Data Matrix Analysis does not apply extra preprocessing automatically; import an already prepared continuous matrix when specialized protein/metabolite preprocessing is required. RNA raw-count PyDESeq2 runs are left unchanged.',
        'page2_group_col_info': 'Detected Columns',
        'page2_placeholder_col_info': 'Load data to inspect feature, sample, and result columns.',
        'page2_group_col_settings': 'Sample Grouping',
        'page2_radio_custom_input': 'Manual group definition',
        'page2_radio_quick_generate': 'Auto-detect groups from column names',
        'page2_radio_group_file': 'Import group design file',
        'page2_group_custom_input': 'Manual Group Definition',
        'page2_custom_format_example': 'Format example: control=[file1_sample1,file1_sample2];test=[file2_sample1,file2_sample2]',
        'page2_custom_placeholder': 'Input format: condition_name=[column1,column2,...];...\nExample: control=[file1_Sample1,file1_Sample2];test=[file2_Sample1,file2_Sample2]',
        'page2_btn_submit_custom': 'Apply Group Design',
        'page2_group_quick_generate': 'Group Auto-Detection',
        'page2_quick_desc': 'Detect sample groups from loaded column names, or open the full editor for manual adjustment.',
        'page2_btn_open_quick_config': 'Open Group Editor',
        'page2_quick_status_none': 'No group design applied',
        'page2_btn_submit_quick': 'Apply Detected Groups',
        'page2_group_group_file': 'Group Design File',
        'page2_group_file_note': 'Import a group file (CSV/Excel with 2 columns: Column Name, Group Name)',
        'page2_placeholder_group_file': 'Select a group configuration file...',
        'page2_btn_submit_group_file': 'Apply Group File',
        'page2_placeholder_group_preview': 'Load a group design file to preview sample-to-group assignments.',
        'page2_label_contrast': 'Contrast Design:',
        'page2_group_contrast': 'Contrast Design',
        'page2_label_comparison_mode': 'Comparison Design:',
        'page2_mode_two_group': 'Two-group',
        'page2_mode_multi_group': 'Multi-group',
        'page2_label_test_group': 'Case / Treatment Group:',
        'page2_label_control_group': 'Control Group:',
        'page2_label_test_groups_multi': 'Case groups compared with the selected control:',
        'page2_group_test_method': 'Differential Expression/Abundance Test',
        'page2_label_select_method': 'Statistical Method:',
        'page2_label_select_test_method': 'Statistical Method:',
        'page2_label_omnibus_test': 'Omnibus Test:',
        'page2_checkbox_posthoc': 'Perform Post-hoc Test',
        'page2_label_posthoc_test': 'Post-hoc Test:',
        'page2_separator_parametric': '── Parametric ──',
        'page2_separator_nonparametric': '── Non-parametric ──',
        'page2_method_deseq2': 'PyDESeq2 (Recommended for raw counts)',
        'page2_method_deseq2_r': 'R DESeq2 (Bioconductor; raw counts)',
        'page2_separator_r_bioconductor': '── R / Bioconductor ──',
        'page2_checkbox_deseq2_lfc_shrinkage': 'Apply adaptive MAP LFC shrinkage',
        'page2_note_deseq2_lfc_shrinkage': 'Uses the PyDESeq2 heavy-tailed adaptive MAP prior; this is not an external R apeglm run. The saved log2fc becomes the shrunken estimate; Wald p-values and padj remain from the unshrunk fit.',
        'page2_method_limma': 'Limma-style (Recommended for normalized data)',
        'page2_checkbox_limma_lfc_shrinkage': 'Apply predFCm-style predictive EB LFC shrinkage',
        'page2_note_limma_lfc_shrinkage': 'Applies Gaussian predictive empirical-Bayes shrinkage after eBayes. The saved log2fc becomes the shrunken estimate; moderated t, pvalue, and padj remain from the unshrunk OLS coefficient.',
        'page2_method_ttest_ind': 'Independent samples T-test',
        'page2_method_ttest_paired': 'Paired samples T-test',
        'page2_method_anova': 'One-way ANOVA',
        'page2_method_welch_anova': "Welch's ANOVA",
        'page2_method_kruskal_wallis': 'Kruskal-Wallis',
        'page2_label_p_adjust_method': 'Omnibus p-value adjustment:',
        'page2_label_two_group_p_adjust_method': 'P-value adjustment:',
        'page2_adjust_bh': 'Benjamini-Hochberg (BH)',
        'page2_adjust_by': 'Benjamini-Yekutieli (BY)',
        'page2_group_fisher': 'Stratified Fisher Combination (Optional)',
        'page2_checkbox_fisher': "Run each stratum separately and combine p-values with Fisher's method",
        'page2_label_fisher_method': 'P-value combination method:',
        'page2_fisher_method_none': 'Do not combine strata',
        'page2_fisher_method_fisher': "Fisher's method",
        'page2_label_fisher_strata': 'Stratum column:',
        'page2_note_fisher': 'Load a group design file with Sample, Group, and Stratum columns. At least 2 strata and 2 samples per selected group within each stratum are required.',
        'page2_method_tukey': 'Tukey HSD',
        'page2_method_games_howell': 'Games-Howell',
        'page2_method_dunn': "Dunn's Test",
        'page2_method_bonferroni': 'Bonferroni',
        'page2_method_mannwhitney': 'Mann-Whitney U test',
        'page2_method_wilcoxon': 'Paired samples Wilcoxon test',
        'page2_method_kruskal': 'Kruskal-Wallis test',
        'page2_group_batch': 'Batch Effect Adjustment (Optional)',
        'page2_checkbox_enable_batch': 'Adjust for batch effects',
        'page2_label_batch_method': 'Batch method:',
        'page2_batch_method_design': 'Model design (DESeq2 batch factor)',
        'page2_batch_method_pycombat': 'pyComBat (normalized/log2 matrix)',
        'page2_batch_import_note': 'Import a Sample/Batch metadata table, or select multiple data matrices (one file per batch). Imported assignments remain editable below.',
        'page2_batch_file_placeholder': 'Select a batch metadata file or multiple batch data files...',
        'page2_btn_browse_batch_files': 'Browse File(s)...',
        'page2_batch_preview_placeholder': 'Imported batch assignments will be previewed here...',
        'page2_batch_note': 'Or enter batch info manually (different from conditions above):\nFormat: batch1=[file1_col1,file1_col2];batch2=[file2_col1,file2_col2]',
        'page2_batch_placeholder': 'Example: batch1=[file1_Sample1,file1_Sample2];batch2=[file2_Sample1,file2_Sample2]\nEach batch should contain samples from different conditions (use new column names with filename prefix)',
        'page2_btn_calculate': 'Run Differential Expression/Abundance Analysis',
        'page2_save_option_all': 'Export all results',
        'page2_save_option_filter': 'Export threshold-filtered results',
        'page2_checkbox_significance_filter': 'P value',
        'page2_significance_metric_adjusted': 'Adjusted P-value (padj/FDR)',
        'page2_significance_metric_nominal': 'Raw P-value (pvalue)',
        'page2_label_significance_threshold': 'Threshold:',
        'page2_checkbox_log2fc_filter': '|log2FC|',
        'page2_checkbox_base_mean_filter': 'baseMean',
        'page2_base_mean_filter_tooltip': 'Export rows with baseMean at or above this threshold. DESeq2 baseMean is the mean normalized count over all samples in the fitted model. This final filter does not refit the model or recalculate P/FDR.',
        'page2_label_filter_operator': '>',
        'page2_label_padj_threshold': 'Adjusted P-value (padj) Threshold:',
        'page2_placeholder_padj': 'adjusted P-value threshold',
        'page2_label_log2fc_threshold': '|log2 fold change (log2FC)| >',
        'page2_placeholder_log2fc': 'log2 fold-change threshold',
        'page2_btn_save_pvalue': 'Export Differential Expression/Abundance Results',
        'page2_group_results': 'Differential Expression/Abundance Results',
        'page2_placeholder_results': 'Run the analysis to view statistical results. Filtering can be applied during export.',
        'page2_msg_select_file': 'Select and load a data file first.',
        'page2_dialog_select_group_file': 'Select Group Configuration File',
        'page2_msg_load_group_first': 'Load a group design file first.',

        # ===== Page 3: Gene Set Annotation =====
        'page3_title': 'Gene Set Annotation',
        'page3_instruction': 'Load a one-column gene list, then query disease associations or pathway annotations.',
        'page3_group_upload': 'Gene List Input',
        'page3_label_species': 'Species:',
        'page3_label_gene_file': 'Gene List File:',
        'page3_label_disease_filter': 'Disease Filter:',
        'page3_placeholder_disease_filter': 'Optional: enter a disease keyword to restrict returned associations',
        'page3_note_format': 'Required format: one gene column with a header row. CSV and Excel are supported.',
        'page3_example_format': 'File Format Example:\nGene_Name\nTP53\nAPP\nBRCA1\n...',
        'page3_group_disease_query': 'Disease Association Query',
        'page3_btn_query_diseases': 'Query Disease Associations',
        'page3_group_disease_selection': 'Disease Selection (after query)',
        'page3_checkbox_select_all': 'Select All/Deselect All',
        'page3_group_results': 'Query Results',
        'page3_placeholder_results': 'Disease association results will appear here after querying.',
        'page3_group_pathway_query': 'Pathway Annotation Query',
        'page3_label_pathway_analysis': 'Pathway Resource:',
        'page3_kegg_resource': 'KEGG',
        'page3_go_resource': 'GO',
        'page3_reactome_resource': 'Reactome',
        'page3_reactome_mode_bundled': 'Bundled annotation (V97)',
        'page3_reactome_mode_online': 'Official online enrichment',
        'page3_reactome_mode_online_native': 'Official online enrichment (native species)',
        'page3_reactome_mode_batch_native': 'Official batch annotation (native species; no global P/FDR)',
        'page3_reactome_mode_online_human': 'Official online enrichment (project to Human)',
        'page3_label_pathway_input_filter': 'Input Rows:',
        'page3_checkbox_pathway_input_filter': 'Apply filter',
        'page3_pathway_input_mode_adjusted': 'Adjusted P/FDR threshold',
        'page3_pathway_input_mode_nominal': 'Raw P-value threshold',
        'page3_pathway_input_mode_any_stratum': 'Any stratum raw P-value',
        'page3_pathway_input_mode_top_n': 'Top N by selected column',
        'page3_pathway_input_column_auto': 'Auto column',
        'page3_pathway_input_threshold': 'Threshold:',
        'page3_pathway_input_top_n': 'Top N:',
        'page3_label_pathway_filter': 'Pathway Filter:',
        'page3_placeholder_pathway_filter': 'Optional: pathway ID, pathway name, GO term, BP, CC, or MF',
        'page3_btn_query_pathways': 'Query Pathway Annotations',
        'page3_label_metabolite_mapping': 'Metabolite Mapping CSV/GMT:',
        'page3_placeholder_metabolite_mapping': 'Optional: feature-to-KEGG-Compound mapping CSV, or metabolite-to-pathway CSV/GMT',
        'page3_pathway_tip': 'Load a feature list first. KEGG, GO, and Reactome are independently selectable and are all enabled by default.',
        'page3_group_pathway_gene_mapping': 'Pathway-Gene Mapping',
        'page3_placeholder_pathway_mapping': 'Pathway-gene mappings will appear here after querying.',
        'page3_group_go_annotation': 'GO Annotation',
        'page3_placeholder_go_annotation': 'GO annotations will appear here after querying.',
        'page3_group_reactome_annotation': 'Reactome Annotation',
        'page3_placeholder_reactome_annotation': 'Reactome pathway annotations will appear here after querying.',
        'page3_btn_save_pathway_results': 'Export Pathway Mapping',
        'page3_btn_save_results': 'Export Results',
        'page3_btn_save_network_data': 'Export Network Table',
        'page3_dialog_select_gene_file': 'Select gene list file',
        'page3_msg_select_file': 'Select and load a gene list file first.',

        # ===== Page 4: Gene Set Enrichment Analysis =====
        'page4_title': 'Gene Set Enrichment Analysis',
        'page4_instruction': 'Load a complete statistical/ranked feature table and a CSV/GMT pathway-set file. GSEA uses all valid ranked genes. ORA may select foreground genes with either raw P or adjusted P/FDR plus an optional |log2FC| threshold. Filtering can be disabled for an already screened list, but Direction=All then requires a larger custom experiment-wide background.',
        'page4_group_upload': 'Input Files',
        'page4_label_data_file': 'Ranked Feature Table:',
        'page4_label_gmt_file': 'Pathway/Gene Set CSV/GMT File:',
        'page4_btn_load_data': 'Load Data',
        'page4_btn_load_gene_sets': 'Load Gene Sets',
        'page4_group_method': 'Gene Set Enrichment Method',
        'page4_radio_gsea': 'GSEA',
        'page4_radio_gsva': 'GSVA / ssGSEA (single-sample GSEA)',
        'page4_group_fdr': 'Significance Threshold',
        'page4_group_ora_options': 'ORA Foreground and Background',
        'page4_ora_significance_col': 'ORA P / Adjusted P / FDR Column:',
        'page4_ora_apply_filter': 'Apply P/FDR and optional |log2FC| gene filtering',
        'page4_ora_threshold': 'Selected P/FDR <=:',
        'page4_ora_abs_log2fc': '|log2FC| >=:',
        'page4_ora_filter_note': 'When filtering is off, P/FDR and |log2FC| thresholds are ignored. Using all rows as foreground requires a larger custom background.',
        'page4_group_redundancy': 'Optional Pathway Redundancy Reduction',
        'page4_label_threshold_metric': 'Threshold Metric:',
        'page4_label_fdr': 'Threshold Value:',
        'page4_placeholder_fdr': 'Enter threshold value',
        'page4_fdr_default': '(Default: {value})',
        'page4_metric_fdr_le': 'FDR q-value <=',
        'page4_metric_pval_le': 'p-value <=',
        'page4_metric_fwerp_le': 'FWER p-value <=',
        'page4_metric_abs_nes_ge': 'abs(NES) >=',
        'page4_metric_nes_ge': 'NES >=',
        'page4_metric_nes_le': 'NES <=',
        'page4_metric_abs_gsva_ge': 'abs(GSVA score) >=',
        'page4_metric_gsva_ge': 'GSVA score >=',
        'page4_metric_gsva_le': 'GSVA score <=',
        'page4_metric_hits_ge': 'Hit genes >=',
        'page4_group_control': 'Run Gene Set Enrichment',
        'page4_btn_run_analysis': 'Run Gene Set Enrichment Analysis',
        'page4_group_results': 'Gene Set Enrichment Results',
        'page4_placeholder_results': 'Run gene set enrichment analysis to view pathway-level gene set enrichment results.',
        'page4_btn_save_results': 'Export Gene Set Enrichment Results',
        'page4_btn_save_plotting_data': 'Export Plot-Ready Table',
        'page4_dialog_select_data': 'Select data file',
        'page4_dialog_select_gmt': 'Select pathway CSV/GMT file',
        'page4_msg_select_data': 'Select and load a ranked gene table first.',
        'page4_msg_no_log2fc': 'No log2fc column found. The ranked gene table must contain a log2fc column.',

        # ===== Page 5: Scientific Visualization =====
        'page5_title': 'Scientific Visualization',
        'page5_group_param': 'Parameter Settings',

        # Chart types
        'vis_volcano_plot': 'Volcano Plot',
        'vis_heatmap': 'Heatmap',
        'vis_pca_plot': 'Principal Component Analysis (PCA) Plot',
        'vis_omics_correlation_plot': 'Omics Correlation Plot',
        'vis_multiomics_evidence_heatmap': 'Multi-omics Evidence Heatmap',
        'vis_multiomics_priority_plot': 'Multi-omics Priority Plot',
        'vis_venn_plot': 'Venn Plot',
        'vis_upset_plot': 'UpSet Plot',
        'vis_network_chart': 'Network Chart',
        'vis_bubble_plot': 'Bubble Plot',
        'vis_pathway_chart': 'Pathway Chart',
        'vis_ridge_plot': 'Ridge Plot',
        'vis_up_down_pathway': 'Up-Down Pathway Chart',
        'vis_chord_diagram': 'Chord Diagram',
        'vis_network_pathway': 'Network Pathway Chart',
        'vis_box_plot': 'Box Plot',
        'vis_violin_plot': 'Violin Plot',
        'vis_chord_chart': 'Chord Chart',
        'vis_pie_chart': 'Pie Chart',
        'vis_line_chart': 'Line Chart',
        'vis_bar_chart': 'Bar Chart',
        'vis_figure_composer': 'Figure Composer',

        # 火山图
        'vis_volcano_info': 'Input: differential expression/abundance result table from Data Matrix Analysis.\nRequired columns: gene_name, log2fc, and P value / adjusted P value (padj) / FDR.',
        'vis_volcano_placeholder': 'Statistical result table with gene_name, log2fc, and P value / adjusted P value (padj) / FDR...',
        'vis_volcano_label_pvalue': 'P-value Threshold:',
        'vis_volcano_label_log2fc': 'Log2FC Threshold:',
        'vis_volcano_label_method': 'Labeling Mode:',
        'vis_volcano_method_default': 'Default',
        'vis_volcano_method_specific': 'Selected Genes',
        'vis_volcano_method_topn': 'Top Ranked Genes',
        'vis_volcano_label_n': 'N Value:',
        'vis_volcano_label_regulation': 'Regulation Type:',
        'vis_volcano_up': 'Up-regulated',
        'vis_volcano_down': 'Down-regulated',
        'vis_volcano_both': 'Both',
        'vis_volcano_label_up_color': 'Up-regulated Color:',
        'vis_volcano_label_down_color': 'Down-regulated Color:',
        'vis_volcano_label_ns_color': 'Not Significant Color:',
        'vis_volcano_checkbox_padj_zero': 'Include padj=0 Genes',
        'vis_volcano_label_specific_genes': 'Specific Genes (comma separated):',
        'vis_volcano_placeholder_genes': 'Gene symbols separated by commas',
        'vis_volcano_btn_draw': 'Generate Volcano Plot',

        # 热图
        'vis_heatmap_info': 'Input: expression or intensity matrix.\nRequired format: first column = feature ID; remaining columns = samples. Values are Z-score scaled for display.',
        'vis_heatmap_placeholder': 'Feature-by-sample matrix; first column = feature ID...',
        'vis_heatmap_label_display': 'Display Method:',
        'vis_heatmap_display_all': 'Default (All Genes)',
        'vis_heatmap_display_specific': 'Specific Genes',
        'vis_heatmap_display_topn': 'Top Differentially Expressed/Abundant Features',
        'vis_heatmap_label_zscore': 'Z-score Range:',
        'vis_heatmap_label_specific_genes': 'Specific Genes (comma separated):',
        'vis_heatmap_placeholder_genes': 'Feature IDs separated by commas',
        'vis_heatmap_label_import_config': 'Import Group Config:',
        'vis_heatmap_placeholder_config': 'CSV/Excel: col1=sample name, col2=group name',
        'vis_heatmap_label_group1': 'Group 1 (Control):',
        'vis_heatmap_label_group2': 'Group 2 (Experimental):',
        'vis_heatmap_label_colorbar': 'Colorbar:',
        'vis_heatmap_btn_draw': 'Generate Heatmap',

        # Principal Component Analysis (PCA) Plot
        'vis_pca_info': 'Input: principal component analysis (PCA) score table from Data Matrix Analysis cache.\nRequired columns: sample, group, PC1, PC2. Optional: PC3 and variance-percent columns.',

        # Omics Correlation Plot
        'vis_omics_correlation_info': 'Input: multi-omics correlation-pair table from AI or Data Matrix Analysis cache.\nRequired columns: log2fc_x, log2fc_y, omics_pair. Optional: feature_name and direction_pair.',
        'vis_multiomics_evidence_heatmap_info': 'Input: multi-omics evidence matrix from AI or Data Matrix Analysis cache.\nRequired columns: representative_feature or feature_key, plus per-layer *_log2fc columns. Optional *_significant columns add evidence markers.',
        'vis_multiomics_priority_plot_info': 'Input: integrated multi-omics candidate table from AI or Data Matrix Analysis cache.\nRecommended columns: representative_feature, candidate_omics_count, significant_omics_count, combined_rank_score, priority_class, direction_consistency.',

        # Venn Plot
        'vis_venn_info': 'Input: feature-set table from cache, CSV/TXT/XLSX, or manual lists.\nSupported formats: wide set columns, long item/set tables, or pasted lists. Two or three simple sets use Venn circles; complex or larger set systems use an exact intersection matrix.',

        # 网络图
        'vis_network_info': 'Input: gene-disease association table from Gene Set Annotation.\nRequired columns: gene, disease, and score. Higher-connectivity genes are placed closer to the network center.',
        'vis_network_label_gene_disease': 'Gene-Disease Data:',
        'vis_network_placeholder': 'Gene list query export file (Gene name, Disease, score)...',
        'vis_network_label_topn': 'Genes to Display:',
        'vis_network_label_score': 'Score Threshold:',
        'vis_network_label_min_degree': 'Minimum Degree:',
        'vis_network_label_gene_node': 'Gene Node:',
        'vis_network_label_disease_node': 'Disease Node:',
        'vis_network_label_dg_edge': 'Disease-Gene Edge:',
        'vis_network_label_gg_edge': 'Gene-Gene Edge:',
        'vis_network_cytoscape_group': 'Cytoscape API Export (optional)',
        'vis_network_use_cytoscape': 'Use Cytoscape/CyREST API if available',
        'vis_network_cytoscape_url_label': 'CyREST URL:',
        'vis_network_cytoscape_status': 'For functional edge tables only. If Cytoscape/CyREST is not reachable, a high-resolution local figure and XGMML file are saved.',
        'vis_network_btn_draw': 'Generate Association Network',

        # 气泡图
        'vis_bubble_info': 'Input: gene set enrichment result table from Gene Set Enrichment Analysis.\nRequired columns: Term, NES or enrichment score, and FDR q-value. Optional: Genes.',
        'vis_bubble_placeholder': 'Enrichment result table with Term, NES, and FDR q-value...',
        'vis_bubble_label_topn': 'Pathways to Display:',
        'vis_bubble_label_fdr': 'FDR q-value Threshold:',
        'vis_bubble_label_nes': 'NES Threshold:',
        'vis_bubble_btn_draw': 'Generate Bubble Plot',

        # 通路图
        'vis_pathway_info': 'Input: pathway-gene mapping from Gene Set Annotation.\nRequired format: GMT file or CSV/Excel table with gene_name and pathway columns.',
        'vis_pathway_placeholder': 'GMT file or table with gene_name and pathway columns...',
        'vis_pathway_label_topn': 'Pathways to Display:',
        'vis_pathway_label_mingenes': 'Minimum Genes per Pathway:',
        'vis_pathway_checkbox_go_split': 'Display GO by BP/CC/MF Categories',
        'vis_pathway_btn_draw': 'Generate Pathway Chart',

        # 峰峦图
        'vis_ridge_info': 'Input: gene set enrichment result table plus differential expression/abundance result table.\nRequired enrichment columns: Term and NES. Required statistical columns: gene_name, log2fc, and P value / adjusted P value (padj) / FDR.',
        'vis_ridge_label_gsea_file': 'Gene Set Enrichment Result File:',
        'vis_ridge_placeholder_gsea': 'GSEA result file (Term, NES)...',
        'vis_ridge_label_pvalue_file': 'Differential Result File:',
        'vis_ridge_placeholder_pvalue': 'Statistical result table with gene_name, log2fc, and P value / adjusted P value (padj) / FDR...',
        'vis_ridge_label_topn': 'Pathways to Display:',
        'vis_ridge_label_pvalue_threshold': 'P-value Threshold:',
        'vis_ridge_label_log2fc_threshold': 'Log2FC Threshold:',
        'vis_ridge_btn_draw': 'Generate Ridge Plot',

        # 上调下调通路图
        'vis_updown_info': 'Input: pathway-gene mapping plus differential expression/abundance result table.\nRequired mapping: GMT or table with gene_name and pathway. Required statistics: gene_name and log2fc.',
        'vis_updown_label_gmt': 'GMT File:',
        'vis_updown_placeholder_gmt': 'Pathway query GMT file or gene_name, pathway column file...',
        'vis_updown_label_pvalue': 'Differential Result File:',
        'vis_updown_placeholder_pvalue': 'Statistical result table with gene_name and log2fc...',
        'vis_updown_label_topn': 'Pathways to Display:',
        'vis_updown_label_mingenes': 'Minimum Genes per Pathway:',
        'vis_updown_btn_draw': 'Generate Up/Down Pathway Chart',

        # 弦表图 (Chord Diagram)
        'vis_chord_info': 'Input: pathway-gene mapping, optional enrichment table, and optional expression/statistical table.\nRequired mapping: CSV table with gene_name/pathway columns, or GMT.',
        'vis_chord_label_gp_file': 'Gene-Pathway File:',
        'vis_chord_placeholder_gp': 'CSV gene-pathway table (gene_name, pathway), or GMT...',
        'vis_chord_label_gsea_file': 'Gene Set Enrichment Result File:',
        'vis_chord_placeholder_gsea': 'GSEA result file (Term, NES, pvalue)...',
        'vis_chord_label_expr_file': 'Expression / Statistic Table:',
        'vis_chord_placeholder_expr': 'Table with gene_name and log2fc...',
        'vis_chord_label_topn': 'Pathways to Display:',
        'vis_chord_label_up_color': 'Up-regulated Color:',
        'vis_chord_label_down_color': 'Down-regulated Color:',
        'vis_chord_label_pathway_up': 'Pathway Up Color:',
        'vis_chord_label_pathway_down': 'Pathway Down Color:',
        'vis_chord_btn_draw': 'Generate Chord Diagram',

        # 网络通路图
        'vis_np_info': 'Input: pathway-gene mapping from enrichment or annotation output.\nRequired format: GMT file or table with gene_name and pathway columns. Pathway nodes are linked by shared genes.',
        'vis_np_placeholder': 'Pathway query export GMT file or gene_name, pathway column file...',
        'vis_np_label_topn': 'Pathways to Display:',
        'vis_np_label_mingenes': 'Minimum Genes per Pathway:',
        'vis_np_label_min_common': 'Minimum Common Genes:',
        'vis_np_label_node_color': 'Node Color:',
        'vis_np_label_edge_color': 'Edge Color:',
        'vis_np_btn_draw': 'Generate Pathway Network',

        # Box Plot
        'vis_box_info': 'Input: expression or intensity matrix plus group design.\nRequired format: first column = feature ID; remaining columns = sample values. The selected gene padj is read or calculated and written in the plot.',
        'vis_box_placeholder': 'Feature-by-sample matrix...',
        'vis_box_label_groups': 'Number of Groups:',
        'vis_box_label_import_config': 'Import Group Config:',
        'vis_box_placeholder_config': 'CSV/Excel: col1=sample name, col2=group name',
        'vis_box_label_select_gene': 'Select Gene:',
        'vis_box_label_colors': 'Group Colors:',
        'vis_box_btn_draw': 'Generate Box Plot',

        # Violin Plot
        'vis_violin_info': 'Input: expression or intensity matrix plus group design.\nRequired format: first column = feature ID; remaining columns = sample values. The selected gene padj is read or calculated and written in the plot.',
        'vis_violin_placeholder': 'Feature-by-sample matrix...',
        'vis_violin_label_groups': 'Number of Groups:',
        'vis_violin_label_import_config': 'Import Group Config:',
        'vis_violin_placeholder_config': 'CSV/Excel: col1=sample name, col2=group name',
        'vis_violin_label_select_gene': 'Select Gene:',
        'vis_violin_label_colors': 'Group Colors:',
        'vis_violin_btn_draw': 'Generate Violin Plot',

        # Chord Chart
        'vis_cc_info': 'Input: GMT pathway-gene file or gene-pathway association table.\nRequired format: pathway_name, description, and gene members. Links represent shared genes between pathways.',
        'vis_cc_placeholder': 'GMT file with pathway-gene associations...',
        'vis_cc_label_pathway_count': 'Number of Pathways:',
        'vis_cc_label_max_genes': 'Max Genes/Pathway:',
        'vis_cc_label_transparency': 'Transparency:',
        'vis_cc_label_colors': 'Category Colors:',
        'vis_cc_btn_draw': 'Generate Chord Chart',

        # Pie Chart
        'vis_pie_info': 'Input: summary table.\nRequired format: first column = category, second column = value.',
        'vis_pie_placeholder': 'CSV/Excel with name and value columns...',
        'vis_pie_label_colors': 'Category Colors:',
        'vis_pie_color_hint': 'Load data to auto-detect categories',
        'vis_pie_btn_draw': 'Generate Pie Chart',

        # Line Chart
        'vis_line_info': 'Input: ordered summary table.\nRequired format: first column = x-axis label, second column = value.',
        'vis_line_placeholder': 'CSV/Excel with name and value columns...',
        'vis_line_checkbox_show_points': 'Show Data Points',
        'vis_line_label_colors': 'Line Colors:',
        'vis_line_btn_draw': 'Generate Line Chart',

        # Bar Chart
        'vis_bar_info': 'Input: summary table.\nRequired format: first column = category, second column = value.',
        'vis_bar_placeholder': 'CSV/Excel with name and value columns...',
        'vis_bar_checkbox_show_values': 'Show Value Labels',
        'vis_bar_label_orientation': 'Orientation:',
        'vis_bar_vertical': 'Vertical',
        'vis_bar_horizontal': 'Horizontal',
        'vis_bar_label_colors': 'Bar Colors:',
        'vis_bar_btn_draw': 'Generate Bar Chart',

        # ===== 通用颜色标签 =====
        'color_up_regulated': 'Up-regulated Color:',
        'color_down_regulated': 'Down-regulated Color:',

        # ===== 右键菜单 =====
        'menu_open': '\U0001f4c2 Open',
        'menu_view_info': '\U0001f50d View Info',
        'menu_move_to_files': '\U0001f4c1 Move to Files',
        'menu_rename': '\u270f\ufe0f Rename',
        'menu_delete': '\U0001f5d1\ufe0f Delete',

        # ===== ImageDisplayWindow =====
        'img_window_title': 'Image Display',
        'img_save_filter': 'PDF Files (*.pdf);;PNG Files (*.png);;JPEG Files (*.jpg *.jpeg);;SVG Files (*.svg);;All Files (*)',

        # ===== Format hint =====
        'format_hint_tooltip': 'Click to view file format',

        # ===== Font Size ComboBox =====
        'font_size_small': 'Small',
        'font_size_medium': 'Medium',
        'font_size_large': 'Large',

        # ===== Language ComboBox =====
        'lang_english': 'English',
        'lang_chinese': 'Chinese',

        # ===== 颜色工具提示 =====
        'tooltip_click_select_color': 'Click to select color',

        # ===== QMessageBox 动态文本 =====
        'msg_image_saved_to': 'Image saved to: {path}',
        'msg_error_saving_image': 'Error saving image:\n{error}',
        'msg_enter_gene_name': 'Enter a gene symbol first.',
        'msg_invalid_gene_name': 'Invalid gene symbol. Use a valid approved gene name.',
        'msg_no_results_to_save': 'No results available to save',
        'msg_excel_requires_pandas': 'Saving Excel files requires pandas library',
        'msg_results_saved_to': 'Results saved to: {path}',
        'msg_error_saving_file': 'Error saving file:\n{error}',
        'msg_no_cache_rows_match_filter': 'No rows match the current save/filter settings.',
        'msg_no_cache_table_built': 'No cache-ready result table could be built from the current results.',
        'msg_generated_files_list': 'Generated files:',
        'msg_additional_saved_analysis_files': 'Additional analysis and multi-omics result files organized in the result folder:',
        'msg_load_group_first': 'Load a group design file first.',
        'msg_group_config_applied': 'Group design applied.\nGroups: {groups}',
        'msg_failed_apply_group': 'Failed to apply group design:\n{error}',
        'msg_select_data_file': 'Select and load a data file first.',
        'msg_unsupported_format': 'Unsupported file format: {path}',
        'msg_data_loaded_success': 'Loaded {genes} features and {cols} data columns.',
        'msg_file_not_found': 'File not found: {path}',
        'msg_cannot_open_file': 'Cannot open file: {error}',
        'msg_file_already_exists': 'A file with name "{name}" already exists.',
        'msg_failed_rename': 'Failed to rename file:\n{error}',
        'msg_confirm_delete': 'Confirm Delete',
        'msg_confirm_delete_text': 'Are you sure you want to remove "{name}" from the cache?',
        'msg_failed_delete': 'Failed to delete file:\n{error}',
        'msg_no_cache_files': 'No cached files available. Load or save a file first.',
        'msg_unsupported_file_format': 'Unsupported file format. Use CSV, TXT, XLS, or XLSX.',
        'msg_data_min_2_cols': 'The data table must contain at least two columns: gene ID and log2fc.',
        'msg_no_log2fc_column': 'No ranking column found. Add log2fc, rank_score, signed_rank_score, or a similar signed ranking column to the ranked feature table.',
        'msg_data_file_not_exist': 'Selected data file does not exist',
        'msg_error_loading_data': 'Error loading data file:\n{error}',
        'msg_select_gmt_file': 'Select and load a pathway CSV/GMT file first.',
        'msg_gmt_file_not_exist': 'Selected pathway CSV/GMT file does not exist',
        'msg_cannot_read_encoding': 'Cannot read this file. Check the file encoding.',
        'msg_load_data_first': 'Load the data file first.',
        'msg_load_gmt_first': 'Load the pathway CSV/GMT file first.',
        'msg_load_process_data_first': 'Load and process the data file first.',
        'msg_invalid_fdr': 'Invalid FDR threshold input: {error}\nDefault value 0.25 will be used',
        'msg_invalid_threshold': 'Invalid threshold input: {error}',
        'msg_threshold_probability_range': 'Probability thresholds must be between 0 and 1.',
        'msg_threshold_count_range': 'Count thresholds must be 0 or greater.',
        'msg_analysis_failed': 'Error running {method} analysis:\n{error}',
        'msg_no_gsea_results': 'No enrichment results are available to export.',
        'msg_analysis_saved_to': 'Enrichment results saved to: {path}',
        'msg_error_reading_gene_file': 'Error reading gene file:\n{error}',
        'msg_gene_list_loaded_file': 'Loaded gene list: {file}',
        'msg_gene_list_loaded_count': 'Loaded {count} unique genes.',
        'msg_gene_list_loaded_status': 'Loaded {count} genes from {file}.',
        'msg_click_load_data_gene_list': 'Select a gene list, then click Load Data.',
        'msg_select_file_first': 'Select a file first.',
        'msg_no_load_data_handler': 'No Load Data handler is defined for {plot_type}.',
        'msg_visualization_input_loaded': 'Loaded visualization input: {summary}',
        'msg_add_files_first': 'Add {description} first.',
        'msg_files_loaded_failed': 'Loaded {loaded} file(s), failed {failed}:\n{files}',
        'msg_files_loaded_status': 'Loaded {loaded} {description}.',
        'msg_multi_group_input_loaded': 'Loaded {group} {field}: {file}{shape}',
        'msg_add_two_complete_groups': 'Add at least two complete groups for comparison.',
        'msg_select_group_config_file_first': 'Select a group design file first.',
        'msg_add_data_files_first': 'Add data files first.',
        'dialog_assign_group_config': 'Assign Group Design',
        'prompt_select_config_data_file': 'Choose the data file matched by this group design:',
        'label_group': 'Group',
        'vis_field_data_file': 'input file',
        'vis_field_gene_set_file': 'gene set file',
        'vis_field_gsea_file': 'enrichment result file',
        'vis_field_pvalue_file': 'statistical result file',
        'vis_desc_selected_files': 'selected files',
        'vis_desc_volcano_files': 'volcano files',
        'vis_desc_heatmap_files': 'heatmap files',
        'vis_desc_network_files': 'network files',
        'vis_desc_bubble_files': 'bubble files',
        'vis_desc_ridge_gsea_files': 'ridge GSEA files',
        'vis_desc_ridge_pvalue_files': 'ridge p-value files',
        'vis_desc_comparison_files': 'comparison files',
        'btn_cache_short': 'Cache',
        'dialog_info': 'Info',
        'msg_select_cached_file': 'Select a cached file:',
        'msg_no_groups_yet': 'No groups yet. Add at least two groups for comparison.',
        'tooltip_group_color': 'Group color',
        'tooltip_gene_color': 'Gene color',
        'tooltip_disease_color': 'Disease color',
        'placeholder_group_name': 'Group name',
        'placeholder_click_select': 'Select a file...',
        'msg_not_selected': 'Not selected',
        'dlg_select_multi_group_field_file': 'Select {field}',
        'dlg_select_dataset_file': 'Select Dataset File',
        'dlg_select_gsea_result_file': 'Select GSEA Result File',
        'dlg_select_pvalue_result_file': 'Select Differential Result File',
        'dlg_select_gsea_file': 'Select Gene Set Enrichment Result File',
        'dlg_select_pvalue_file': 'Select Differential Result File',
        'dlg_select_gsea_from_cache': 'Select GSEA from Cache',
        'dlg_select_pvalue_from_cache': 'Select Statistical Result from Cache',
        'dlg_select_group_config_file': 'Select Group Design File',
        'vis_field_group_config_file': 'group design file',
        'label_shared_overlap': 'Shared/Overlap:',
        'label_expression_file': 'expression file',
        'tooltip_heatmap_data_config_pending': 'Data: {data}\nGroup Config: Not assigned',
        'tooltip_heatmap_data_config_assigned': 'Data: {data}\nGroup Config: {config}',
        'msg_no_cache_directory': 'No cache directory found.',
        'msg_failed_load_file': 'Failed to load: {file}',
        'msg_failed_load_file_detail': 'Failed to load {file}: {error}',
        'msg_add_one_figure_file': 'Add at least one figure file.',
        'msg_figure_load_failed': 'Figure Load Failed',
        'msg_multi_group_network_requires': 'Multi-Group Network Chart requires at least 2 datasets.\nPlease add more files.',
        'msg_multi_group_heatmap_requires': 'Multi-Group Heatmap requires at least 2 datasets.\nPlease add more files.',
        'msg_file_missing_required_columns': "File '{file}' is missing required columns: {columns}.",
        'msg_group_missing_required_columns': "{group} data must contain columns: {columns}.",
        'msg_group_file_missing_required_columns': "{group} {file_type} must contain columns: {columns}.",
        'msg_need_two_valid_datasets': 'Need at least 2 valid datasets.',
        'msg_need_two_valid_pathway_groups': 'Need at least two valid pathway groups.',
        'msg_need_two_valid_updown_groups': 'Need at least two valid up-down pathway groups.',
        'msg_need_two_valid_chord_groups': 'Need at least two valid chord groups.',
        'msg_need_two_valid_network_pathway_groups': 'Need at least two valid network-pathway groups.',
        'msg_need_two_valid_chord_chart_groups': 'Need at least two valid chord-chart groups.',
        'msg_need_two_valid_pie_groups': 'Need at least two valid pie groups.',
        'msg_need_two_valid_line_groups': 'Need at least two valid line groups.',
        'msg_need_two_valid_bar_groups': 'Need at least two valid bar groups.',
        'msg_no_valid_datasets_loaded': 'No valid datasets loaded.',
        'msg_multi_group_network_failed': 'Failed to generate Multi-Group Network Chart.',
        'msg_multi_group_network_error': 'Multi-Group Network Chart error:\n{error}',
        'msg_multi_group_bubble_failed': 'Multi-group bubble plot generation failed.',
        'msg_multi_group_bubble_error': 'Multi-group bubble plot failed:\n{error}',
        'msg_multi_group_heatmap_error': 'Failed to generate multi-group heatmap:\n{error}',
        'msg_multi_group_ridge_error': 'Multi-group ridge plot failed:\n{error}',
        'msg_ridge_plot_failed_detail': 'Ridge plot failed:\n{error}',
        'title_multi_group_heatmap': 'Multi-Group Heatmap',
        'msg_multi_group_not_supported': "Multi-group comparison is not yet supported for '{chart}'.\nCurrently supported: Volcano Plot, Heatmap, Network Chart, Bubble Plot, Ridge Plot, Pathway Chart, Up-Down Pathway Chart, Chord Diagram, Network Pathway Chart, Chord Chart, Pie Chart, Line Chart, Bar Chart.",
        'msg_add_two_datasets_comparison': 'Add at least two datasets for comparison.',
        'msg_add_two_valid_datasets_comparison': 'Add at least two valid datasets for comparison.',
        'msg_failed_generate_plot_check_format': 'Figure generation failed. Check the required input format.',
        'msg_plot_error': 'Plot Error',
        'msg_failed_create_comparison_plot': 'Failed to create comparison plot:\n{error}',
        'msg_config_assigned_summary': 'Config assigned to: {selected}\nGroups found: {groups}\nTotal samples: {count}',
        'msg_config_need_2_cols_short': 'Config file needs at least 2 columns (sample, group).',
        'msg_could_not_parse_config': 'Could not parse config: {error}',
        'msg_select_venn_file_or_manual': 'Select a feature-set file or switch to Manual Text mode.',
        'msg_venn_file_empty': 'The selected Venn data file is empty or could not be loaded.',
        'msg_venn_requires_two_auto_sets': 'Venn Plot requires at least two auto-detected non-empty sets. Use a wide set table or a long item/set membership table.',
        'msg_venn_requires_two_sets': 'Venn Plot requires at least two non-empty sets.',
        'msg_pca_generation_failed': 'PCA plot generation failed.',
        'msg_multiomics_evidence_heatmap_failed': 'Multi-omics Evidence Heatmap generation failed.',
        'msg_multiomics_priority_plot_failed': 'Multi-omics Priority Plot generation failed.',
        'msg_omics_correlation_plot_failed': 'Omics Correlation Plot generation failed.',
        'msg_venn_generation_failed': 'Venn plot generation failed.',
        'msg_upset_generation_failed': 'UpSet plot generation failed.',
        'msg_categories_detected': '{count} categories detected',
        'tooltip_line_color': 'Line {index} color',
        'tooltip_bar_color': 'Bar {index} color',
        'msg_error_during_query': 'Query failed:\n{error}',
        'msg_no_results_save': 'No results to save',
        'msg_select_disease_or_gene': 'Select at least one disease or associated gene.',
        'msg_no_chart_to_save': 'No figure to save.',
        'msg_chart_saved_to': 'Figure saved to:\n{path}',
        'msg_failed_save_chart': 'Failed to save figure:\n{error}',
        'msg_data_must_contain_padj_log2fc': 'The table must contain log2fc and P value / adjusted P value (padj) / FDR columns.',
        'msg_data_must_contain_significance_log2fc': 'The table must contain {significance_col} and log2fc columns for the selected significance metric.',
        'msg_enter_gene_names': 'Enter one or more gene symbols.',
        'msg_volcano_generation_failed': 'Volcano plot generation failed.',
        'msg_draw_failed': 'Figure Generation Failed',
        'msg_failed_draw_volcano': 'Failed to generate volcano plot: {error}',
        'msg_select_gene_disease_file': 'Select and load a gene-disease association table first.',
        'msg_data_must_contain_gene_disease': 'Data must contain Gene name/gene_name and Disease/disease columns',
        'msg_network_generation_failed': 'Network diagram generation failed',
        'msg_failed_draw_network': 'Failed to generate network figure: {error}',
        'msg_data_min_2_cols_heatmap': 'The matrix must contain a feature ID column and at least one sample column.',
        'msg_select_group1_cols': 'Select sample columns for Group 1 (Control).',
        'msg_select_group2_cols': 'Select sample columns for Group 2 (Experimental).',
        'msg_cols_not_exist': 'The following columns do not exist in data: {cols}',
        'msg_no_numeric_data': 'No numeric data found in selected columns',
        'msg_genes_not_found': 'None of the specified feature IDs were found in the data.',
        'msg_heatmap_generation_failed': 'Heatmap generation failed.',
        'msg_failed_draw_heatmap': 'Failed to generate heatmap: {error}',
        'msg_data_must_contain_nes': 'Data must contain NES column',
        'msg_data_must_contain_term': 'Data must contain Term column',
        'msg_data_must_contain_fdr': 'Data must contain FDR-related column (FDR q-val, FDR, fdr)',
        'msg_bubble_generation_failed': 'Bubble plot generation failed. No pathways may meet the current filters.',
        'msg_failed_draw_bubble': 'Failed to generate bubble plot: {error}',
        'msg_query_failed': 'Query Failed',
        'msg_plot_failed': 'Figure Generation Failed',
        'msg_drawing_failed': 'Figure Generation Failed',
        'msg_input_error': 'Input Error',
        'msg_data_format_error': 'Data Format Error',
        'msg_source_file_not_found': 'Source file not found:\n{path}',
        'msg_failed_copy_file': 'Failed to copy file:\n{error}',

        # ===== Quick Config / Data Loading 消息 =====
        'msg_data_loaded_single': 'Loaded {genes} features and {cols} data columns.',
        'msg_data_loaded_merged': 'Merged {count} files by feature ID.\nTotal: {genes} features and {cols} data columns.',
        'msg_loading_failed': 'Loading Failed',
        'msg_error_loading_file': 'Error loading file:\n{error}',
        'msg_enter_prefix': 'Enter at least one column prefix.',
        'msg_invalid_range_format': "Invalid range format '{range}' for prefix '{prefix}'.\nUse format like 1-3",
        'msg_invalid_column_numbers': "Invalid column numbers '{range}' for prefix '{prefix}'.\nUse comma-separated numbers",
        'msg_column_not_exist': "Column '{col}' does not exist in data.\nAvailable: {available}",
        'msg_configure_2_groups': 'Configure at least two sample groups.',
        'msg_config_applied': 'Group design applied.\n\n{count} groups configured:\n{info}\n\nSelect case/treatment and control groups before running differential expression/abundance analysis.',
        'msg_failed_apply_config': 'Failed to apply configuration:\n{error}',
        'msg_enter_condition_config': 'Enter a condition/group design.',
        'msg_column_not_exist_title': 'Column Does Not Exist',
        'msg_columns_not_exist_detail': 'The following columns do not exist in data:\n{detail}',
        'msg_condition_config_success': 'Group design applied. Select case/treatment and control groups before running differential expression/abundance analysis.',
        'msg_condition_format_error': 'Condition configuration format error:\n{error}',
        'msg_config_applied_status': 'Configuration applied: {info}',

        # ===== Save Success 消息 =====
        'msg_save_successful': 'Save Successful',
        'msg_pvalue_saved': '{message}',
        'msg_network_saved': 'Network table saved to: {path}\nRecords exported: {count}',
        'msg_bubble_saved': 'Bubble plot table saved to: {path}\nPathway records exported: {count}\nRequired columns: Term, NES, FDR q-val, Genes',

        # ===== 其他动态文本 =====
        'msg_unsupported_file_format_group': 'Unsupported file format',
        'msg_file_min_2_cols': 'Error: File must have at least 2 columns (Column Name, Group)',
        'msg_image_preview': 'Image Preview',
        'msg_edit_text_title': 'Edit Text',
        'msg_edit_text_prompt': 'Modify text:',

        # ===== 额外工具提示 =====
        'tooltip_node_color': 'Click to select node color',
        'tooltip_edge_color': 'Click to select edge color',
        'tooltip_pathway_count': 'Number of pathways to display (sorted by gene count descending)',
        'tooltip_max_genes': 'Maximum number of genes to keep per pathway',
        'tooltip_line_color': 'Line Color',
        'tooltip_file_format': 'Click to view file format',

        # ===== p值计算相关消息 =====
        'msg_configure_2_groups_diff': 'Configure at least two groups for differential expression/abundance analysis.',
        'msg_condition_config_n_groups': 'Group design applied with {count} groups. Select case/treatment and control groups before analysis.',
        'msg_failed_generate_config': 'Failed to generate condition configuration:\n{error}',
        'msg_load_data_first_calc': 'Load data first.',
        'msg_configure_conditions_first': 'Configure sample groups and select case/control groups first.',
        'msg_test_control_same': 'Test group and control group cannot be the same',
        'msg_batch_no_config': 'Batch correction is enabled, but no batch design was provided.\n\nEnter batch assignments, e.g. batch1=[file1_col1,file1_col2];batch2=[file2_col1,file2_col2].',
        'msg_batch_missing_samples': 'The following samples are not in batch configuration:\n{samples}',
        'msg_batch_need_2_batches': 'Batch correction requires at least 2 different batches.\nCurrent config only has 1 batch.',
        'msg_batch_confounded': 'Each batch must contain samples from at least two biological groups. Confounded batches: {batches}',
        'msg_batch_parse_error': 'Failed to parse batch configuration:\n{error}',
        'dlg_select_batch_files': 'Select Batch Metadata or Per-Batch Data Files',
        'msg_select_batch_file_first': 'Select a batch metadata file or per-batch data files first.',
        'msg_batch_files_loaded': 'Loaded {batches} batches covering {samples} samples.',
        'msg_batch_file_load_failed': 'Failed to load batch file(s):\n{error}',
        'msg_display_error': 'Display Error',
        'msg_display_error_detail': 'Results received but display failed:\n{error}\n{trace}',
        'msg_calculation_failed': 'Differential Expression/Abundance Analysis Failed',
        'msg_calculation_error': 'Differential analysis failed:\n{error}',
        'msg_lfc_shrinkage_failed_title': 'LFC Shrinkage Incomplete',
        'msg_lfc_shrinkage_failed_detail': 'LFC shrinkage was requested, but failed for {failure_count} estimable feature(s) (succeeded for {success_count}).\n\nThe affected log2fc values were saved using the original unshrunk estimates. pvalue and padj still come from the unshrunk model and are unaffected.\n\nFeatures not estimable: {not_estimable_count} (not counted as shrinkage failures).',
        'msg_select_2_test_groups': 'Select at least two case/treatment groups.',
        'msg_select_control_group': 'Select a control group.',
        'msg_select_2_diff_groups': 'Select at least two different groups.',

        # ===== 更多动态消息 =====
        'msg_multi_group_saved': 'Multi-group results saved to:\n{path}',
        'msg_invalid_padj_threshold': 'Enter a valid adjusted P-value threshold: {error}',
        'msg_invalid_log2fc_threshold': 'Enter a valid |log2 fold change (log2FC)| threshold: {error}',
        'msg_duplicate_file': 'Duplicate File',
        'msg_file_already_in_list': 'This file is already in the list.',
        'msg_no_selection': 'No Selection',
        'msg_select_file_to_remove': 'Select a file to remove.',
        'msg_select_gene_list_file': 'Select and load a gene list file first.',
        'msg_unsupported_format_csv_excel': 'Unsupported file format. Use CSV or Excel.',
        'msg_no_query_results': 'No query results available to save',
        'msg_select_gene_file_first': 'Select and load a gene list in the Gene Set Annotation page first.',
        'msg_file_not_exist': 'Selected file does not exist!',
        'msg_excel_requires_pandas': 'Reading Excel files requires installing pandas library!',
        'msg_unsupported_format_short': 'Unsupported file format!',
        'msg_failed_read_genes': 'Failed to read valid gene names from file!',
        'msg_pathway_analysis_saved': 'Pathway analysis results saved to:\n{path}\n\nFiles include:\n{files}',
        'msg_initializing_pvalue': 'Initializing differential expression/abundance analysis...',
        'msg_calculating_pvalues': 'Running differential expression/abundance analysis',
        'msg_data_loaded_log2fc': 'Ranked feature table loaded.\nFeature column: {gene_col}\nRanking column: {log2fc_col}\nFeatures: {count}',
        'msg_error_loading_data_file': 'Error loading data file:\n{error}',
        'msg_gmt_loaded': '{message}',
        'msg_error_loading_gmt': 'Error loading pathway CSV/GMT file:\n{error}',
        'msg_not_go_data': 'The loaded data does not appear to be GO pathway data. Displaying as regular pathway chart.',
        'msg_pathway_chart_failed': 'Pathway chart generation failed',
        'msg_ridge_failed': 'Ridge plot generation failed',
        'msg_no_valid_data_files': 'No valid data files',
        'msg_updown_failed': 'Up-down pathway chart generation failed',
        'msg_chord_failed': 'Chord diagram generation failed',
        'msg_display_failed': 'Display Failed',
        'msg_violin_display_error': 'Error displaying violin plot:\n{error}',
        'msg_select_data_first': 'Select and load a data file first.',
        'msg_select_or_enter_gene': 'Select or enter a feature ID.',
        'msg_gene_not_found': 'Gene not found: {gene}',
        'msg_violin_no_data': 'Violin plot failed. Feature {gene} may have no valid values.',
        'msg_violin_draw_error': 'Error displaying Violin Plot:\n{error}',
        'msg_select_gmt_data_file': 'Select and load a GMT file first.',
        'msg_no_pathway_gene_data': 'No valid pathway-gene data found.',
        'msg_need_gene_pathway_cols': 'Data must have gene_name and pathway columns, or use GMT format.',
        'msg_chord_chart_failed': 'Chord chart generation failed',
        'msg_pie_chart_failed': 'Pie chart generation failed',
        'msg_line_chart_failed': 'Line chart generation failed',
        'msg_bar_chart_failed': 'Bar chart generation failed',
        'msg_generic_draw_error': 'Error: {error}',
        'msg_load_data_before_config': 'Load the data file before importing a group design.',
        'msg_config_need_2_cols': 'The group design file must contain two columns:\nColumn 1: sample name\nColumn 2: group name',
        'msg_heatmap_2_groups_warning': 'Heatmap requires exactly 2 groups (Control & Experimental).\nFound {count} groups: {groups}.\nUsing first as Control, second as Experimental.',
        'msg_config_imported': 'Config Imported',
        'msg_import_failed': 'Import Failed',
        'msg_error_reading_config': 'Error reading config file:\n{error}',

        # ===== QProgressDialog 文本 =====
        'progress_searching_gene': 'Searching gene...',
        'progress_preparing_save': 'Preparing save...',
        'progress_loading_data': 'Loading data file...',
        'progress_initializing_pvalue': 'Initializing differential expression/abundance analysis...',
        'progress_initializing_multi': 'Initializing multi-group analysis...',
        'progress_querying_diseases': 'Querying gene-disease associations...',
        'progress_querying_pathways': 'Querying gene pathways...',
        'progress_cancel': 'Cancel',
        'progress_percent_status': 'Progress: {percent}%',
        'progress_elapsed_status': 'Elapsed: {seconds}s',
        'progress_calculating_pvalues': 'Running differential expression/abundance analysis',
        'progress_multi_group_calc': 'Multi-group Differential Expression/Abundance Analysis',
        'progress_querying_title': 'Querying Pathways',
        'progress_reading_gene_file': 'Reading gene file...',
        'progress_running_analysis': 'Running {method} gene set enrichment analysis...',
        'progress_loading': 'Loading data...',
        'progress_saving_results': 'Exporting results',
        'progress_search_title': 'Searching',
        'progress_loading_title': 'Loading',
        'progress_query_title': 'Query Progress',
        'progress_saving_network': 'Saving Network Data',
        'progress_select_cache': 'Select from Cache',
        'progress_drawing_volcano': 'Generating volcano plot',
        'progress_drawing_heatmap': 'Generating heatmap',
        'progress_drawing_bubble': 'Generating bubble plot',
        'progress_analyzing': 'Analyzing',

        # ===== 重命名对话框 =====
        'dialog_rename': 'Rename',
        'dialog_rename_prompt': 'Enter new name:',

        # ===== 保存对话框标题 =====
        'dialog_save_chart_image': 'Export Figure',
        'dialog_save_failed': 'Save Failed',
        'dialog_no_cache_files': 'No Cache Files',
        'dialog_confirm_delete': 'Confirm Delete',
        'dialog_analysis_failed': 'Analysis Failed',

        # ===== QFileDialog 标题 =====
        'dlg_save_image': 'Export Figure',
        'dlg_save_single_gene_results': 'Export Single-Gene Association Results',
        'dlg_select_group_config_file': 'Select Group Design File',
        'dlg_save_multi_group_pvalue': 'Select folder for multi-group statistical results',
        'dlg_save_pvalue_results': 'Select folder for statistical results',
        'dlg_select_data_file': 'Select Data File',
        'dlg_select_gene_list_file': 'Select Gene List File',
        'dlg_save_pathway_results': 'Export Pathway Annotation Results',
        'dlg_save_gene_list_results': 'Export Gene Set Annotation Results',
        'dlg_save_network_data': 'Export Network Table',
        'dlg_select_data_file_log2fc': 'Select Ranked Gene Table',
        'dlg_select_gmt_file': 'Select pathway CSV/GMT file',
        'dlg_save_analysis_results': 'Export Gene Set Enrichment Results',
        'dlg_save_bubble_data': 'Export Bubble Plot Table',

        # ===== setLabelText 进度文本 =====
        'progress_reading_file': 'Reading file {idx}/{total}: {name}...',
        'progress_merging_data': 'Merging data files by gene name...',
        'progress_loading_gene_info': 'Loading gene information...',
        'progress_reading_gene_file': 'Reading gene file...',
        'progress_querying_go': 'Querying GO annotations...',
        'progress_querying_kegg': 'Querying KEGG pathways...',

        # ===== 未注册的控件文本 =====
        'page2_note_custom_format': 'Format example: control=[file1_sample1,file1_sample2];test=[file2_sample1,file2_sample2]',
        'page2_note_group_file': 'Import CSV/Excel: Sample, Group; additional columns can be selected as optional covariates or a Fisher stratum',
        'page2_group_covariates': 'Covariates (Optional)',
        'page2_checkbox_enable_covariates': 'Adjust the statistical model for selected covariates',
        'page2_checkbox_standardize_covariates': 'Z-standardize continuous covariates within each fitted model/stratum',
        'btn_browse': 'From local',
        'btn_from_cache_group': 'From Cache',
        'page2_label_select_test_method': 'Statistical Method:',
        'quick_config_step1': 'Step 1: Detect Sample Prefixes',
        'quick_config_step2': 'Step 2: Configure Groups',
        'quick_config_column_source': 'Column source:',
        'quick_config_auto_columns': 'Auto-read loaded columns',
        'quick_config_custom_columns': 'Custom',
        'quick_config_source_hint': 'Auto mode reads sample column names and counts from the loaded data; detected fields are locked. Choose Custom to edit them manually.',
        'quick_config_prefix_count': 'Detected Prefixes:',

        # ===== Visualization QCheckBox =====
        'vis_checkbox_show_grid': 'Show Grid Lines',
        'vis_checkbox_include_padj_zero': 'Include selected significance value = 0',
        'vis_checkbox_row_cluster': 'Row Clustering',
        'vis_checkbox_col_cluster': 'Column Clustering',
        'vis_label_col_cluster_mode': 'Column Mode:',
        'vis_checkbox_go_split': 'Display GO by BP/CC/MF Categories',
        'vis_label_pvalue_file': 'Differential Result File:',

        # ===== Visualization ComboBox =====
        'vis_volcano_method_default': 'Default',
        'vis_volcano_method_specific': 'Selected Genes',
        'vis_volcano_method_topn': 'Top Ranked Genes',
        'vis_volcano_regulation_up': 'Up-regulated',
        'vis_volcano_regulation_down': 'Down-regulated',
        'vis_volcano_regulation_both': 'Both',
        'vis_heatmap_method_default': 'Default (All Genes)',
        'vis_heatmap_method_specific': 'Specific Genes',
        'vis_heatmap_method_topn': 'Top Differentially Expressed/Abundant Features',
        'vis_heatmap_regulation_up': 'Up-regulated',
        'vis_heatmap_regulation_down': 'Down-regulated',
        'vis_heatmap_regulation_both': 'Both',
        'vis_top_rank_label_metric': 'Rank Top N By:',
        'vis_top_rank_metric_log2fc': 'Log2FC',
        'vis_top_rank_metric_padj': 'Adjusted P-value (padj)',
        'vis_top_rank_metric_pvalue': 'Raw P-value (pvalue)',
        'vis_significance_metric_label': 'Significance Metric:',
        'vis_significance_metric_adjusted': 'Adjusted P-value (padj)',
        'vis_significance_metric_raw': 'Raw P-value (pvalue)',
        'vis_significance_threshold_label': 'Significance Threshold:',
        'vis_top_rank_label_both_mode': 'Both Selection:',
        'vis_top_rank_both_overall': 'Overall Top N',
        'vis_top_rank_both_each_direction': 'Top N per Direction',
        'vis_heatmap_col_mode_within_group': 'Within Group',
        'vis_heatmap_col_mode_none': 'None',
        'vis_heatmap_col_mode_all': 'All Samples',
        'vis_bar_vertical': 'Vertical',
        'vis_bar_horizontal': 'Horizontal',

        # ===== 状态栏消息 =====
        'status_query_cancelled': 'Query cancelled',
        'status_query_completed': 'Query completed',
        'status_query_failed': 'Query failed',
        'status_differential_cancelled': 'Differential analysis cancelled',

        # ===== 数据列信息 =====
        'msg_columns_info': 'Data contains the following columns (from {count} file(s)):',

        # ===== info_label 文本 =====
        'info_pdf_preview': 'PDF Preview',
        'info_page_indicator': 'Page {current} / {total}  (Lines {start}-{end} of {all})',

        # ===== ImageDisplayWindow =====
        'img_btn_save': 'Save Image',
        'img_btn_close': 'Close Window',

        # ===== pvalue_display 动态文本 =====
        'display_comparison': 'Contrast: {test} vs {ref}',
        'display_total_gene_results': 'Total statistical results: {count} genes/features',
        'display_first_10': 'First 10 results:',
        'display_querying_mygene': 'Querying mygene for {count} unmapped ENSG IDs...',
        'display_multi_group_completed': 'Multi-group comparison completed.',
        'display_total_gene_results_multi': 'Total {count} gene results',
        'display_sig_genes_anova': 'Significant genes (ANOVA padj < 0.05): {count}',
        'display_sig_genes_omnibus': 'Significant genes (omnibus padj < 0.05): {count}',
        'display_result_columns': 'Result columns: {cols}',

        # ===== gene_list_result_display 动态文本 =====
        'display_gene_list_reduced': 'Gene list reduced from {orig} to {new} (deduplication and removal of invalid genes)',
        'display_starting_query': 'Starting query for {count} genes\' associated diseases...',
        'display_disease_filter': 'Disease filter criteria: Diseases containing \'{filter}\'',
        'display_no_disease_filter': 'No disease filter criteria set, will display all found diseases',
        'display_query_cancelled': 'Query cancelled',
        'display_differential_cancelled': 'Differential analysis cancelled by user. No result table was created.',
        'display_query_gene': '{num}. Querying gene: {gene}',
        'display_found_diseases': '   Associated diseases found: {count}',
        'display_disease_item': '     {idx}. {disease} (Source: {source}, Association Score: {score})',
        'display_possible_genes': '   Possible associated genes (top 10):',
        'display_query_completed': 'Query completed. Genes with disease associations: {count}',
        'display_total_diseases': 'Total disease types searched: {count}',
        'display_score_note': '(Only associations with score > 0.4 are shown.)',
        'display_related_gene_item': '     [{idx}] Related gene {related} for disease {disease} corresponding to gene {gene}, database source is STRING',

        # ===== GO/KEGG 结果显示 =====
        'display_go_title': 'Gene GO pathway information:',
        'display_go_pathway': 'Pathway: {id}',
        'display_go_error': 'Error occurred during GO query: {error}',
        'display_go_no_pathway_gt1': '  No pathway information found with more than 1 gene',
        'display_go_no_pathway': '  No pathway information found',
        'display_kegg_title': 'Gene KEGG pathway information:',
        'display_kegg_processing': 'Processing pathway information...',
        'display_kegg_pathway': 'Pathway: {name}',
        'display_kegg_contains_genes': '  Contains genes: {genes}',
        'display_kegg_no_pathway_gt1': '  No pathway information found with more than 1 gene',
        'display_kegg_no_pathway': '  No pathway information found',
        'display_kegg_not_found': 'No KEGG pathway information found for any genes',
        'display_kegg_unable_load': 'Unable to load KEGG pathway data',
        'display_kegg_error': 'Error occurred during KEGG query: {error}',

        # ===== GSEA/GSVA 分析结果显示 =====
        'display_starting_analysis': 'Starting {method} gene set enrichment analysis...',
        'display_data_file': 'Data file: {path}',
        'display_gmt_file': 'Pathway CSV/GMT file: {path}',
        'display_analysis_progress': 'Analysis in progress...',
        'display_analysis_complete': 'Analysis complete.',
        'display_analysis_results': 'Enrichment results:',
        'display_total_pathways': 'Total pathways: {count}',
        'display_sig_pathways_fdr': 'Significant pathways (FDR < {threshold}): {count}',
        'display_sig_pathways_pval': 'Significant pathways (p-value < 0.05): {count}',
        'display_sig_pathways_threshold': 'Matched pathways ({threshold}): {count}',
        'display_sig_list_fdr': 'Significant pathways (sorted by FDR):',
        'display_sig_list_pval': 'Significant pathways (sorted by p-value):',
        'display_sig_list_threshold': 'Matched pathways list:',
        'display_header_gsea': 'Pathway Name\t\tES\t\tNES\t\tp-value\tFDR',
        'display_header_gsva': 'Pathway Name\t\tGSVA Score',
        'display_showing_top20': '... Total {count} significant pathways, showing top 20 only',
        'display_no_sig_fdr': 'No significantly enriched pathways found (FDR < {threshold})',
        'display_no_sig_pval': 'No significantly enriched pathways found (p-value < 0.05)',
        'display_no_sig_threshold': 'No pathways matched the selected threshold ({threshold})',

        # ===== result_display 文本 =====
        'display_error_querying': 'Query failed: {error}',
        'display_database_source': 'Database Source: {db}',
        'display_searching_gene': 'Searching gene: {gene}',
        'display_associated_diseases': 'Associated diseases for this gene are:',
        'display_disease_single': '{disease} (Association Score: {score})',
        'display_disease_numbered': '{idx}st/th Associated Disease: {disease} (Association Score: {score})',
        'display_associated_genes_top10': 'Associated genes (top 10):',
        'display_analysis_failed': 'Analysis failed!',
        'display_error_message': 'Error message: {error}',
        'page2_padj_label': 'Adjusted P-value (padj) Threshold:',

        # ===== 物种管理 =====
        'species_mgr_title': 'Species Management',
        'species_mgr_add': 'Import KEGG File',
        'species_mgr_import_local_kegg': 'Import Local KEGG',
        'species_mgr_remove': 'Delete',
        'species_mgr_rename': 'Rename',
        'species_mgr_back': 'Back',
        'species_mgr_name_label': 'Species Name:',
        'species_mgr_file_label': 'KEGG File:',
        'species_mgr_name_placeholder': 'e.g., Rattus norvegicus',
        'species_mgr_file_placeholder': 'Select a local .keg file...',
        'species_mgr_kegg_file_filter': 'KEGG Files (*.keg);;All Files (*)',
        'species_mgr_local_import_note': 'Local import supports KEGG hierarchy files named like code00001.keg, for example rno00001.keg or dre00001.keg. The prefix is used as the KEGG organism code.',
        'species_mgr_builtin': '(Built-in)',
        'species_mgr_btn_manage': 'Manage',
        'species_mgr_confirm_delete': "Are you sure you want to delete species '{name}'? The associated KEGG file will also be removed.",
        'species_mgr_add_success': "Species '{name}' added successfully.",
        'species_mgr_delete_success': "Species '{name}' has been deleted.",
        'species_mgr_rename_success': "Species renamed to '{name}'.",
        'species_mgr_name_exists': 'Species name already exists.',
        'species_mgr_invalid_file': 'Invalid .keg file. Select a valid KEGG hierarchy file.',
        'species_mgr_cannot_delete_builtin': 'Cannot delete built-in species.',
        'species_mgr_cannot_rename_builtin': 'Cannot rename built-in species.',
        'species_mgr_enter_name': 'Enter a species name.',
        'species_mgr_select_file': 'Select a .keg file.',
        'species_mgr_new_name': 'New Name:',
        'species_mgr_rename_title': 'Rename Species',
        'species_mgr_add_title': 'Import Local KEGG Species File',
        'species_mgr_confirm_delete_title': 'Confirm Delete',
        'species_mgr_browse': 'From local',
        'species_mgr_kegg_pathways': 'KEGG Pathways',
        'species_mgr_no_species': 'No species configured.',
        'species_mgr_online_title': 'Online KEGG Species Overview',
        'species_mgr_online_hint': 'Load KEGG organism codes, review install status, then download species KEGG hierarchies or import an existing local .keg file.',
        'species_mgr_fetch_overview': 'Load Online Overview',
        'species_mgr_download_selected': 'Download Selected',
        'species_mgr_download_selected_count': 'Download Selected ({count})',
        'species_mgr_save_overview': 'Save Overview CSV',
        'species_mgr_downloadable_only': 'Show downloadable only',
        'species_mgr_select_visible_downloadable': 'Select visible downloadable',
        'species_mgr_clear_selection': 'Clear selection',
        'species_mgr_online_count': 'Showing {shown}/{total} species; downloadable {downloadable}',
        'species_mgr_search_placeholder': 'Search code, species, taxonomy...',
        'species_mgr_col_select': 'Select',
        'species_mgr_col_t_number': 'T number',
        'species_mgr_col_code': 'Code',
        'species_mgr_col_name': 'Species',
        'species_mgr_col_taxonomy': 'Taxonomy',
        'species_mgr_col_status': 'Status',
        'species_mgr_status_installed': 'Installed',
        'species_mgr_status_available': 'Downloadable',
        'species_mgr_fetching': 'Loading KEGG organism overview...',
        'species_mgr_no_online_rows': 'No organism rows were returned by KEGG.',
        'species_mgr_fetch_success': 'Loaded {count} KEGG organisms.',
        'species_mgr_fetch_failed': 'Failed to load KEGG organism overview: {error}',
        'species_mgr_fetch_first': 'Load the online KEGG species overview first.',
        'species_mgr_overview_saved': 'KEGG species overview saved to:\n{path}',
        'species_mgr_select_online_species': 'Select one or more online species rows first.',
        'species_mgr_already_installed': "{name} ({code}) is already installed.",
        'species_mgr_downloading': 'Downloading KEGG hierarchy for {code}...',
        'species_mgr_downloading_batch': 'Downloading {current}/{total}: {code}',
        'species_mgr_refreshing_installed': 'Updating installed species list...',
        'species_mgr_refreshing_controls': 'Updating resource selectors...',
        'species_mgr_refreshing_online': 'Refreshing KEGG overview status...',
        'species_mgr_finalizing': 'Finalizing species download...',
        'species_mgr_invalid_download': 'The downloaded KEGG hierarchy for {code} is empty or invalid.',
        'species_mgr_download_success': "Downloaded and installed {name} ({code}).",
        'species_mgr_download_failed': 'Failed to download/install species: {error}',
        'species_mgr_selected_already_installed': 'The selected species are already installed.',
        'species_mgr_download_batch_success': 'Downloaded and installed {count} species.',
        'species_mgr_download_batch_partial': 'Downloaded {success} species; {failed} failed:\n{errors}',
        'species_mgr_download_batch_failed': 'No species were installed. Failed:\n{errors}',

        # ===== Help HTML 内容 =====
        'help_ai_assistant_html': '''
<div style="font-family: 'Segoe UI', Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.7;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">AI Assistant</h2>
<p>AI Assistant is now shown as its own left-side menu section, outside the Help list. It provides a chat-style assistant for Gene2Disease Tools through a user-provided OpenAI-compatible API. It can answer software usage questions and, for supported tasks, run a local white-listed Agent workflow that produces result files and image previews.</p>

<h3 style="color: #16a085;">How to use</h3>
<ol>
<li>Enter an API Base URL, such as the <code>/v1</code> endpoint from your provider.</li>
<li>Enter your API Key, choose a default Model, or select <b>Custom...</b> to type the exact provider-specific model name.</li>
<li>Optionally set an <b>Output Folder</b>. If empty, Agent outputs are saved under the default <code>outputs/ai_tasks</code> folder.</li>
<li>Click <b>Save Settings</b>. Settings are saved locally and loaded automatically next time. The small arrow in the Settings header expands or collapses the panel.</li>
<li>Type a question or task in the chat input. Press <b>Enter</b> to send, or <b>Shift+Enter</b> for a new line. You can also drag one or more data files into the input or paste one or more file paths.</li>
</ol>

<h3 style="color: #16a085;">Agent capabilities</h3>
<ul>
<li><b>Software Q&amp;A:</b> Explains data formats, page workflows, plotting parameters, output files, and common errors.</li>
<li><b>Operation guide images:</b> When AI Assistant explains software capabilities, pages, or workflows, it can attach local UI guide screenshots for page areas such as Raw Data upload, grouping, contrast, test method, calculate/save, results, pathway analysis, visualization setup, and AI settings.</li>
<li><b>Chart previews:</b> When explaining chart types or possible outputs, it can also attach local example images such as Volcano, Heatmap, PCA, Venn, UpSet, Bubble, Network, Box/Violin, and Figure Composer previews.</li>
<li><b>Auto analysis:</b> For broad requests such as "process this file" or "see what results can be produced", the Agent inspects the uploaded table, or merges multiple raw expression files with the same method as Data Matrix Analysis, then runs matching supported software analyses and plots.</li>
<li><b>Data type detection:</b> Auto analysis writes <code>dataset_profile.txt</code> and classifies expression matrices, differential-expression tables, multi-group p-value results, GSEA/enrichment tables, gene-disease network data, pathway/GMT mappings, gene lists, and generic summary tables before choosing tools.</li>
<li><b>Method selection:</b> For p-value analysis, the Agent records the selected method and reason in <code>pvalue_parameters.txt</code>. Raw count matrices use DESeq2; normalized/log-scale matrices use the matching two-group, paired, unequal-variance, or non-parametric workflow supported by the software.</li>
<li><b>When confirmation is needed:</b> If the expression scale or sample groups cannot be inferred safely, the Agent stops after inspection and asks for concrete parameters such as <code>data_scale=raw_count</code>, <code>data_scale=log2</code>, <code>data_scale=normalized_unlogged</code>, or <code>conditions={...}</code>.</li>
<li><b>Supported local tasks:</b> Table inspection, differential expression/abundance analysis, gene-set annotation, single-gene association search, GSEA/GSVA gene set enrichment analysis, built-in Scientific Visualization figures, Figure Composer panel output, and custom plotting template generation.</li>
<li><b>Follow-up behavior:</b> Requests such as "continue", "more figures", or "not improved enough" trigger additional supported auto-analysis when an input file is available.</li>
<li><b>Output presentation:</b> Completed tasks return the output folder, result files, image previews, figure explanations, result file roles, and reproducibility notes. Each Agent task folder also includes a top-level <code>README.txt</code> explaining what the subfolders and generated files contain. Double-click an image preview in the conversation to open the original image.</li>
<li><b>Running status:</b> While the model or Agent is working, the conversation shows a live elapsed-time card and the latest local progress message.</li>
<li><b>Reproducibility files:</b> Every Agent run writes <code>README.txt</code> at the task-folder root, plus <code>ai_reproducibility.json</code> and <code>ai_reproducibility.txt</code> with the model, API Base URL, output folder, input files, original request, user parameters, parsed inline parameters, and each step's effective tool arguments.</li>
</ul>

<h3 style="color: #16a085;">Privacy and scope</h3>
<ul>
<li>API settings are saved locally on this computer so they do not need to be entered every time.</li>
<li>API keys are never written to Agent reproducibility output files; those records only show whether a key was configured.</li>
<li>Operation guide screenshots and feature-preview images used in normal Q&amp;A are generated and cached locally. They are not sent to the model API as user data.</li>
<li>Your provider must support the selected model name. If the custom model name is wrong, the API request may fail.</li>
<li>The assistant receives a compact built-in guide to Gene2Disease Tools and your question.</li>
<li>The Agent writes new output tables, images, summaries, and logs to the configured output folder. It does not modify the original input file(s).</li>
<li>The Agent does not freely control the GUI and does not run arbitrary custom code automatically. It only executes white-listed local tools that map to supported software functions.</li>
</ul>
</div>
''',

        'help_single_gene_html': '''
<div style="font-family: 'Segoe UI', Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.7;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">Single-Gene Association Help</h2>

<h3 style="color: #16a085;">1. Overview</h3>
<p>Use this page to search one gene symbol. The software retrieves gene-disease evidence from <b>Open Targets</b>, related-gene context from <b>STRING</b>, and pathway annotations from <b>GO</b> and <b>KEGG</b>.</p>

<h3 style="color: #16a085;">2. Step-by-Step Guide</h3>
<ol>
<li><b>Enter a Gene Name:</b> Type a valid HGNC gene symbol (e.g., <code>TP53</code>, <code>APP</code>, <code>BRCA1</code>, <code>EGFR</code>) into the "Gene Name" input field. Gene names are case-insensitive.</li>
<li><b>Click "Search Disease Associations":</b> G2D queries Open Targets for disease associations and shows progress during the online request.</li>
<li><b>Review Results:</b> After the search completes, the "Search Results" area will show:
  <ul>
    <li><b>Associated Diseases:</b> All diseases linked to the gene, each with an association score (0-1, higher = stronger association).</li>
    <li><b>Related Genes (Top 10):</b> The top 10 interacting genes from the STRING protein-protein interaction database.</li>
    <li><b>GO Pathway Information:</b> Gene Ontology annotations (Biological Process, Cellular Component, Molecular Function) retrieved via ENSG ID conversion.</li>
    <li><b>KEGG Pathway Information:</b> KEGG pathway entries the gene participates in.</li>
  </ul>
</li>
<li><b>Save Results:</b> Click "Save Results" to export the complete query results. Supported formats: TXT, CSV, Excel (.xlsx).</li>
</ol>

<h3 style="color: #16a085;">3. Gene Name Input</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">Item</th><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">Description</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">Format</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Standard HGNC gene symbols (e.g., TP53, BRCA1, EGFR, APP)</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">Case Sensitivity</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Not case-sensitive; "tp53" and "TP53" are treated the same</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">Invalid Inputs</td><td style="padding: 8px; border: 1px solid #bdc3c7;">"Unknown", "NaN", "None", or empty strings are automatically rejected</td></tr>
</table>

<h3 style="color: #16a085;">4. Understanding Output Results</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">Field</th><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">Description</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">Disease Name</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Name of the associated disease from Open Targets</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">Association Score</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Overall association score (0-1). Aggregates multiple evidence types: genetic associations, somatic mutations, literature mining, animal models, etc. Higher score indicates stronger evidence of association.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">Related Genes</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Top 10 genes with the highest interaction confidence from STRING database</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">GO Pathways</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Gene Ontology annotations covering three categories: BP (Biological Process), CC (Cellular Component), MF (Molecular Function)</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">KEGG Pathways</td><td style="padding: 8px; border: 1px solid #bdc3c7;">KEGG signaling and metabolic pathways the gene participates in</td></tr>
</table>

<h3 style="color: #16a085;">5. Data Sources</h3>
<ul>
<li><b>Disease Associations:</b> <a href="https://platform.opentargets.org" style="color:#2980b9;">Open Targets Platform</a> — integrates genetic, genomic, transcriptomic, and literature evidence to compute gene-disease association scores.</li>
<li><b>Related Genes:</b> <a href="https://string-db.org" style="color:#2980b9;">STRING Database</a> — protein-protein interaction network, returning the top 10 interacting partners.</li>
<li><b>Pathway Annotations:</b> GO (Gene Ontology) and KEGG (Kyoto Encyclopedia of Genes and Genomes) databases.</li>
</ul>

<h3 style="color: #16a085;">6. AI Assistant Agent Support</h3>
<p>The standalone AI Assistant can run single-gene association tasks when the user provides a gene symbol in the chat. It can return disease associations, related genes, GO annotations, and KEGG pathway information, then save structured results in the configured output folder when executed as an Agent task.</p>

<h3 style="color: #16a085;">7. FAQ &amp; Troubleshooting</h3>
<ul>
<li><b>Q: No diseases found?</b> — Verify the gene name is a valid HGNC symbol. Some less-studied genes may have limited or no disease associations in Open Targets.</li>
<li><b>Q: Query is slow?</b> — The search relies on online API calls to Open Targets and STRING. Speed depends on your network connection.</li>
<li><b>Q: Can I search by ENSG ID?</b> — No, this page only accepts standard gene symbols. Use the Data Matrix Analysis page for ENSG-based data.</li>
<li><b>Q: How accurate are the scores?</b> — Scores are computed by Open Targets using a rigorous evidence aggregation pipeline. Higher scores reflect stronger multi-source evidence.</li>
</ul>
</div>
''',

        'help_raw_data_html': '''
<div style="font-family: 'Segoe UI', Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.7;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">Data Matrix Analysis Help</h2>

<h3 style="color: #16a085;">1. Overview</h3>
<p>This page enables you to upload gene expression matrices (CSV/Excel) and perform <b>differential expression analysis</b> by calculating p-values. It supports <b>two-group</b> comparisons with 7 selectable tests, <b>multi-group</b> comparisons using separate Omnibus and optional Post-hoc tests, optional batch correction, and flexible result filtering.</p>
<p>Data Matrix Analysis starts with an <b>Analysis Mode</b> choice. <b>General Numerical Analysis</b> treats the first column as a general feature ID and hides omics-specific controls. <b>Omics Feature Analysis</b> enables transcriptome/proteome/metabolome layer tags and optional transcriptome gene-ID mapping. This page does not draw figures directly; it writes cache-ready result and plotting-data files that can be opened later from <b>Scientific Visualization &gt; From Cache</b>. When two or more imported omics files are assigned different layers and already look like differential/statistical result tables, saving results also adds integrated <code>raw_multiomics_*</code> files for candidate ranking, evidence heatmap, correlation, Venn/UpSet, network, mapping, and report workflows. Raw expression/intensity matrices from multiple omics layers now write raw matrix-derived Multi_Omics plotting CSV files plus a readable integration note that explains their limits.</p>
<p>Data Matrix Analysis does not mirror the Gene Set Annotation species selector. Its <b>ENSG ID -&gt; Gene Symbol</b> control only converts transcriptome ENSG/ENSMUSG IDs into readable gene names. When disabled, ENSG IDs are kept exactly as provided. When enabled, choose an <b>ID Species</b>; currently supported species are <b>Human</b> and <b>Mouse</b>. Protein and metabolite IDs are kept as provided unless the user supplies a curated mapping table. KEGG pathway resources are managed from Gene Set Annotation / Species Management, not from this raw-data ENSG-to-gene-name control.</p>

<h4 style="color: #27ae60;">Multi-omics data profile and workflow</h4>
<ul>
<li><b>Analysis Mode:</b> choose <b>General Numerical Analysis</b> for general numeric feature matrices, or <b>Omics Feature Analysis</b> when transcriptome/proteome/metabolome layer tags and omics cache files are needed.</li>
<li><b>ENSG ID -&gt; Gene Symbol and Omics Layer:</b> shown only for Omics Feature Analysis. Leave <b>Convert ENSG IDs to gene names</b> unchecked to keep IDs as provided; enable it only when transcriptome ENSG/ENSMUSG IDs should be converted into gene names. Then choose Transcriptome, Proteome, or Metabolome before adding each file.</li>
<li><b>Data Profile:</b> after loading data, the page summarizes feature count, sample count, missing rate, zero rate, integer-like percentage, value range, detected data scale, and recommended method family.</li>
<li><b>Preprocessing policy:</b> the main Data Matrix Analysis workflow no longer exposes rarely used extra preprocessing controls. It focuses on data-scale recognition, group/contrast setup, statistical testing, batch correction when requested, and cache-ready result export.</li>
<li><b>Important:</b> prepare specialized protein/metabolite preprocessing upstream when needed, then import the processed matrix. RNA-seq raw-count DESeq2 paths are kept count-aware and are not silently treated as continuous normalized matrices.</li>
</ul>

<h3 style="color: #16a085;">2. Step-by-Step Guide</h3>

<h4 style="color: #27ae60;">Step 1: Upload Data</h4>
<ol>
<li>Click <b>"Add File"</b> to select a local file, or <b>"From Cache"</b> to reuse a previously loaded file.</li>
<li>Choose <b>General Numerical Analysis</b> or <b>Omics Feature Analysis</b> before loading files. In General Numerical Analysis mode, feature IDs are kept as general quantitative features. In Omics Feature Analysis mode, enable <b>ENSG ID -&gt; Gene Symbol</b> only when the first column contains ENSG/ENSMUSG IDs that should become gene names, choose the <b>Omics Layer</b>, then add the file. If different files belong to different omics layers, change the Omics Layer before adding the next file.</li>
<li>Supported formats: <b>CSV</b> (.csv) and <b>Excel</b> (.xlsx). Multiple files can be loaded and will be automatically merged if they share the same sample columns.</li>
<li>The first column is handled automatically. Human ENSG-style IDs and Mouse ENSMUSG-style IDs can be converted to gene names only when <b>Convert ENSG IDs to gene names</b> is enabled and the matching ID species is selected; gene symbols, protein/metabolite IDs, and pure numeric feature IDs are left unchanged.</li>
<li>Check <b>"Input matrix is already log2-transformed"</b> only when your matrix is already on log2 scale, such as RMA/log2-normalized expression. Leave it unchecked for non-log continuous values so the statistical workflow can use the appropriate scale handling.</li>
<li>Click <b>"Load Data"</b> to import and preview the data columns.</li>
</ol>
<p><b>Data format requirements:</b></p>
<pre style="background: #f8f9fa; padding: 10px; border-radius: 5px; border: 1px solid #dee2e6; font-size: 13px;">
gene_name    Sample1    Sample2    Sample3    Sample4
TP53         1250       890        2100       1780
BRCA1        340        280        510        470
EGFR         5600       4900       3200       3500
</pre>
<p style="color: #7f8c8d; font-size: 13px;">Rows = genes, Columns = samples. First column = gene identifier. First row = column headers.</p>

<h4 style="color: #27ae60;">Step 2: Configure Sample Groups (Data Column Settings)</h4>
<p>Three methods are available:</p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">Method</th><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">Description</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Custom Input</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Manually type group assignments in the format:<br/><code>control=[Sample1,Sample2];treatment=[Sample3,Sample4]</code><br/>Separate groups with semicolons; list samples in brackets separated by commas.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Quick Generate</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Opens a dedicated configuration page. Auto-read mode reads sample column names/counts from the loaded data and locks those detected fields; Custom mode lets you edit prefixes and counts manually.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Group Config File</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Import a CSV or Excel file with two columns: Column 1 = sample name, Column 2 = group name.<br/><pre style=\"background:#f8f9fa;padding:5px;margin:5px 0;border-radius:3px;font-size:12px;\">sample_name,group
Sample1,control
Sample2,control
Sample3,treatment
Sample4,treatment</pre></td></tr>
</table>

<h4 style="color: #27ae60;">Step 3: Set Comparison Mode and Test Method</h4>
<p><b>Comparison Mode:</b></p>
<ul>
<li><b>Two-group:</b> Select one Test Group and one Control Group from the dropdowns.</li>
<li><b>Multi-group:</b> Select multiple Test Groups and one Control Group for pairwise comparisons.</li>
</ul>
<p><b>Two-group test methods — 8 options:</b></p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 6px; border: 1px solid #bdc3c7;">Category</th><th style="padding: 6px; border: 1px solid #bdc3c7;">Method</th><th style="padding: 6px; border: 1px solid #bdc3c7;">Best For</th></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;" rowspan="5">Parametric</td><td style="padding: 6px; border: 1px solid #bdc3c7;"><b>DESeq2</b> (raw-count default)</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Raw counts from RNA-seq. Uses negative binomial model with size factor normalization.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><b>Limma-style</b> (normalized-data default)</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Normalized/log2 expression. Uses a linear model with empirical Bayes variance moderation.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Independent samples T-test</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Normally distributed continuous data with two independent groups.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Paired samples T-test</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Paired experimental design (e.g., before/after treatment on same subjects).</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">One-way ANOVA</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Parametric test for comparing two or more groups.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;" rowspan="3">Non-parametric</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Mann-Whitney U test</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Non-normally distributed independent samples.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Paired samples Wilcoxon test</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Non-normally distributed paired samples.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Kruskal-Wallis test</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Non-parametric multi-group comparison.</td></tr>
</table>
<p><b>Multi-group mode — current method design:</b></p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 6px; border: 1px solid #bdc3c7;">Control</th><th style="padding: 6px; border: 1px solid #bdc3c7;">Options</th><th style="padding: 6px; border: 1px solid #bdc3c7;">Purpose</th></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><b>Omnibus Test</b></td><td style="padding: 6px; border: 1px solid #bdc3c7;">One-way ANOVA, Welch's ANOVA, Kruskal-Wallis</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Tests whether any selected group differs overall. Welch's ANOVA is useful when group variances are unequal; Kruskal-Wallis is non-parametric.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><b>Perform Post-hoc Test</b></td><td style="padding: 6px; border: 1px solid #bdc3c7;">On / Off</td><td style="padding: 6px; border: 1px solid #bdc3c7;">When enabled, calculates pairwise group comparisons after the Omnibus test.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><b>Post-hoc Test</b></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Tukey HSD, Games-Howell, Dunn's Test, Bonferroni</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Tukey pairs naturally with ANOVA, Games-Howell with Welch-style unequal variance analysis, Dunn's Test with Kruskal-Wallis, and Bonferroni is a conservative pairwise correction option.</td></tr>
</table>

<h4 style="color: #27ae60;">Step 4: Threshold Settings</h4>
<ul>
<li><b>p-value Threshold:</b> Significance cutoff (default: 0.05). Genes with padj &lt; threshold are considered significant.</li>
<li><b>log2 fold change (log2FC) Threshold:</b> Fold change cutoff. For raw count data, default is 1.0 (2-fold change). For normalized data, default is 0.5. The software auto-detects data type and adjusts accordingly.</li>
<li><b>Adjusted P-value (padj) Threshold:</b> Adjusted p-value cutoff for multiple testing correction (Benjamini-Hochberg method).</li>
</ul>

<h4 style="color: #27ae60;">Step 5: Batch-effect Adjustment (Optional)</h4>
<p>Enable batch correction if samples come from different experimental batches. You can import one CSV/Excel metadata table whose first two columns are Sample and Batch, or select multiple expression matrices with one file per batch. Imported assignments are matched to loaded sample names (including merged-file prefixes), previewed, and copied into the editable batch field. Manual syntax remains available: <code>batch1=[Sample1,Sample3];batch2=[Sample2,Sample4]</code>. Each batch must contain samples from at least two different conditions to avoid confounding. <b>Model design</b> uses a DESeq2 batch factor for raw-count DESeq2 paths. <b>pyComBat</b> is intended for normalized/log-scale matrices; for raw counts, the software uses DESeq2 normalization first before downstream correction paths.</p>

<h4 style="color: #27ae60;">Step 6: Calculate &amp; Save</h4>
<ol>
<li>Click <b>"Run Differential Expression/Abundance Analysis"</b> to start statistical testing. A progress bar shows computation status.</li>
<li>Results are displayed in the results panel, showing the first 10 genes with gene_name, log2 fold change (log2FC), p-value, and padj.</li>
<li>Click <b>"Save Results"</b> and choose:
  <ul>
    <li><b>Save All Results:</b> Export all genes with their statistics.</li>
    <li><b>Filter Results by Threshold:</b> Only export genes passing padj and |log2 fold change (log2FC)| cutoffs.</li>
  </ul>
</li>
<li>Saved Raw Data results are organized as CSV/TXT/PDF files inside a structured folder.</li>
<li>Click <b>"Export Differential Expression/Abundance Results"</b> and choose a parent folder. The software creates <code>&lt;input_name&gt;_raw_results</code>, saves the main statistical table under <code>Raw_Data_Analysis</code>, and creates <code>Visualization_Plotting</code> chart folders only when matching plot-ready files are actually written. All generated files are also added to Temp Cache.</li>
</ol>

<h4 style="color: #27ae60;">Cache-ready files generated after saving</h4>
<p>Each save creates a short main folder named from the first input file, for example <code>RNA_seq_raw_count_raw_results</code>. The folder includes <code>README.txt</code> and <code>file_manifest.csv</code> so users can see which file belongs to Data Matrix Analysis and which file feeds each Scientific Visualization module. If result-like files from at least two omics layers were imported, Data Matrix Analysis additionally runs the same multi-omics integration module used by AI Assistant and writes <code>raw_multiomics_*</code> files under <code>Visualization_Plotting/Multi_Omics</code>. Raw matrix inputs from at least two omics layers write derived <code>omics_correlation_plot_data.csv</code>, <code>multiomics_priority_plot_data.csv</code>, <code>multiomics_evidence_heatmap_data.csv</code>, Venn/UpSet tables, and <code>raw_multiomics_integration_note.txt</code>.</p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">Folder/file</th><th style="padding: 8px; border: 1px solid #bdc3c7;">Role</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Raw_Data_Analysis/pvalue_results.csv</code> or <code>significant_pvalue_results.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Main statistical result saved from Data Matrix Analysis.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/Volcano_Plot/volcano_plot_data.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Standardized log2 fold change (log2FC)/p-value/FDR table for Volcano Plot.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/Heatmap/heatmap_matrix.csv</code> + <code>heatmap_group_config.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Processed matrix and sample groups for Heatmap.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">PCA sample coordinates for Principal Component Analysis (PCA) Plot.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Supporting_Files/QC_Review/qc_summary.csv</code> and <code>feature_qc.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Sample-level and feature-level QC tables for expression, protein, and metabolite matrices.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv</code>, <code>venn_members.csv</code>, <code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Venn and UpSet inputs plus member audit tables.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv</code>, <code>Multi_Omics_Evidence_Heatmap/multiomics_evidence_heatmap_data.csv</code>, and <code>Omics_Correlation_Plot/omics_correlation_plot_data.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Multi-omics ranking, evidence heatmap, and concordance plot inputs.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Multi_Omics/*.csv/.txt/.pdf</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Integrated result-table outputs or raw matrix-derived Multi_Omics plotting CSV files when different omics layers are imported.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>README.txt</code> and <code>file_manifest.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Human-readable folder guide and file-to-plot manifest.</td></tr>
</table>

<h3 style="color: #16a085;">3. Quick Generate Feature</h3>
<p>The Quick Generate page provides an intuitive interface for configuring sample groups. In Step 1, choose <b>Auto-read loaded columns</b> to read sample column names and counts directly from the loaded matrix; the detected prefix/count fields are then locked so they cannot be edited accidentally. Choose <b>Custom</b> when you need to type or adjust prefixes and counts manually. In Step 2, assign column ranges from the detected or custom prefixes to each group, then apply the configuration.</p>

<h3 style="color: #16a085;">4. Output Columns</h3>
<p><b>Two-group result columns:</b></p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">Column</th><th style="padding: 8px; border: 1px solid #bdc3c7;">Description</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">gene_name</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Gene symbol (auto-converted from ENSG if applicable)</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">log2fc</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Log2 fold change between test and control groups</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">pvalue</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Raw p-value from the selected statistical test</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">padj</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Adjusted p-value (Benjamini-Hochberg FDR correction)</td></tr>
</table>
<p><b>Multi-group result columns:</b></p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">Column Pattern</th><th style="padding: 8px; border: 1px solid #bdc3c7;">Description</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">omnibus_stat, omnibus_pvalue, omnibus_padj</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Overall multi-group test statistic, p-value, and FDR-adjusted p-value. Backward-compatible anova_* columns may also be present.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">groupA_vs_groupB_log2fc</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Pairwise log2 fold change between two groups when Post-hoc is enabled.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">groupA_vs_groupB_pvalue / padj</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Pairwise post-hoc p-value and adjusted p-value.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">condition_mean</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Mean expression value for each condition.</td></tr>
</table>

<h3 style="color: #16a085;">5. AI Assistant Agent Support</h3>
<p>The standalone AI Assistant can run this workflow through the local Agent when a suitable expression matrix is provided. Drag one or more data files into the AI chat input, or paste one or more file paths, then ask it to run differential expression/abundance analysis or process the file(s). When multiple raw expression files are provided, the Agent merges them by the same gene-identifier method as this page: filename prefixes are added to sample columns, files are joined by gene, and missing values are filled with -1.</p>
<ul>
<li>For broad requests, the Agent writes <code>dataset_profile.txt</code>, infers whether the file looks like an expression matrix, differential result, multi-group p-value result, enrichment table, gene-disease network table, pathway mapping, gene list, or summary table, and then runs matching supported analysis steps.</li>
<li>For expression matrices, the Agent records data-driven method selection in <code>pvalue_parameters.txt</code>. Raw non-negative integer counts are routed to DESeq2; normalized/log-scale matrices use the matching two-group, paired, unequal-variance, or non-parametric statistical-test path.</li>
<li>Generated result tables, summaries, logs, and plots are saved in a timestamped task folder.</li>
<li>The original input file(s) are not modified.</li>
</ul>

<h3 style="color: #16a085;">6. FAQ &amp; Troubleshooting</h3>
<ul>
<li><b>Q: DESeq2 fails?</b> — DESeq2 requires <b>raw integer counts</b>. If your data is already normalized (e.g., FPKM/TPM), use T-test or Mann-Whitney U instead.</li>
<li><b>Q: Very few significant genes?</b> — Try relaxing the padj threshold or the log2 fold-change threshold. Check if the data has sufficient replicates (at least 3 per group recommended).</li>
<li><b>Q: Gene names show as ENSG IDs?</b> — The page automatically detects ENSG-style IDs and first tries the local GeneInfo mapping. Remaining ENSG IDs usually mean the local mapping is missing or the online fallback could not resolve them.</li>
<li><b>Q: Can I merge multiple files?</b> — Yes, load multiple files via "Add File". Files with the same gene column will be merged horizontally by sample columns.</li>
</ul>
</div>
''',

        'help_gene_list_html': '''
<div style="font-family: 'Segoe UI', Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.7;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">Gene Set Annotation Help</h2>

<h3 style="color: #16a085;">1. Overview</h3>
<p>This page allows you to upload a file containing multiple gene names and <b>batch-query</b> their associated diseases from the Open Targets database. It also supports <b>GO, KEGG, and Reactome pathway queries</b>, including bundled Reactome annotation and optional official online enrichment, with mapping, metadata, network, and GMT exports.</p>
<p>Use the Species <b>Manage</b> button to open Species Management for KEGG pathway resources. This page supports both online download and local KEGG file import.</p>
<ul>
<li><b>Online KEGG overview:</b> click <b>Load Online Overview</b> to load KEGG organism codes, search by organism code/species name/taxonomy, review installed/downloadable status, select one or more rows, then click <b>Download Selected</b>.</li>
<li><b>Local KEGG import:</b> click <b>Import KEGG File</b> or <b>Import Local KEGG</b> to register an existing local <code>code00001.keg</code> hierarchy file, such as <code>rno00001.keg</code> or <code>dre00001.keg</code>.</li>
<li><b>Resizable overview:</b> drag the horizontal splitter between the online overview and installed-species list to make the KEGG overview table taller when reviewing many organisms.</li>
<li><b>Where it is used:</b> installed species KEGG files are used for Gene Set Annotation pathway matching and downstream pathway/GMT outputs; Data Matrix Analysis uses a separate ENSG ID -&gt; Gene Symbol switch and does not manage KEGG species files directly.</li>
</ul>

<h3 style="color: #16a085;">2. Step-by-Step Guide</h3>

<h4 style="color: #27ae60;">Step 1: Upload Gene List File</h4>
<ol>
<li>Click <b>"From local"</b> to select a gene list file path, or <b>"From Cache"</b> to reuse a cached file path, then click <b>"Load Data"</b> before querying diseases or pathways.</li>
<li>Supported formats: <b>CSV</b>, <b>Excel</b> (.xlsx), and <b>TXT</b> (one gene per line).</li>
<li>The first column must contain gene names (HGNC symbols). The first row should be a header.</li>
</ol>
<p><b>File format example:</b></p>
<pre style="background: #f8f9fa; padding: 10px; border-radius: 5px; border: 1px solid #dee2e6; font-size: 13px;">
Gene_Name
TP53
APP
BRCA1
EGFR
MAPK1
</pre>

<h4 style="color: #27ae60;">Step 2: Disease Query</h4>
<ol>
<li>In the <b>Disease Query</b> section, optionally enter a <b>Disease Name Filter</b> keyword to restrict results to diseases matching the keyword (e.g., "cancer", "Alzheimer").</li>
<li>Click <b>"Query Disease Associations"</b>. G2D queries each gene through the Open Targets API.</li>
<li>After the query completes, the <b>Disease Selection</b> panel shows all discovered diseases with checkboxes.</li>
<li>Use <b>"Select All"</b> / <b>"Deselect All"</b> buttons for batch selection.</li>
<li>Only diseases with an association score <b>&gt; 0.4</b> are displayed.</li>
<li>For the first 50 genes, <b>related genes</b> (top 10) from the STRING protein interaction database are also shown.</li>
</ol>

<h4 style="color: #27ae60;">Step 3: Pathway Query</h4>
<ol>
<li>After loading a gene file, optionally enter a <b>Pathway Filter</b> keyword, then click <b>"Query Pathway Annotations"</b>.</li>
<li><b>KEGG</b>, <b>GO</b>, and <b>Reactome</b> can be enabled independently; all three are selected by default. Rat GO uses the native MyGene species/TaxID 10116. Rat Reactome supports official native R-RNO pathways or explicit projection to Human R-HSA pathways; the bundled V97 resource remains Human-only.</li>
<li>Results are displayed in two separate panels:
  <ul>
    <li><b>Pathway-Gene Mapping:</b> Which pathways each gene belongs to.</li>
    <li><b>GO Annotation Information:</b> Detailed GO terms (BP/CC/MF) for each gene.</li>
  </ul>
</li>
<li>Pathway queries are completely independent of disease queries and can be run separately.</li>
</ol>

<h4 style="color: #27ae60;">Step 4: Save Results</h4>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">Save Option</th><th style="padding: 8px; border: 1px solid #bdc3c7;">Description</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Save Results</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Export gene-disease association data as CSV, Excel, or TXT file.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Export Network Table</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Export network-ready gene, disease, and score columns for Scientific Visualization.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Export Pathway Mapping</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Export pathway mappings as TXT and standard GMT files for Gene Set Enrichment Analysis and pathway figures.</td></tr>
</table>

<h3 style="color: #16a085;">3. GMT File Format</h3>
<p>The GMT (Gene Matrix Transposed) format is a tab-delimited file where each row represents one pathway:</p>
<pre style="background: #f8f9fa; padding: 10px; border-radius: 5px; border: 1px solid #dee2e6; font-size: 13px;">
Pathway_Name&lt;TAB&gt;Description&lt;TAB&gt;Gene1&lt;TAB&gt;Gene2&lt;TAB&gt;Gene3...
GO:0006915&lt;TAB&gt;apoptotic process&lt;TAB&gt;TP53&lt;TAB&gt;BAX&lt;TAB&gt;BCL2
hsa04110&lt;TAB&gt;Cell cycle&lt;TAB&gt;CDK2&lt;TAB&gt;CCND1&lt;TAB&gt;RB1
</pre>

<h3 style="color: #16a085;">4. AI Assistant Agent Support</h3>
<p>AI Assistant can run gene-set annotation tasks when a gene list file or gene list text is available. It can query disease associations, create network-ready tables, query pathway mappings, and pass those outputs to supported Scientific Visualization figures.</p>
<ul>
<li>Use a gene list file, or provide genes directly in the chat.</li>
<li>Generated network/pathway tables and plots are saved to the configured AI Output Folder.</li>
<li>If the task needs online databases, speed depends on Open Targets, STRING, mygene, and network availability.</li>
</ul>

<h3 style="color: #16a085;">5. FAQ &amp; Troubleshooting</h3>
<ul>
<li><b>Q: Disease query is slow?</b> — Each gene is queried individually via the Open Targets API. For large gene lists (100+), the process may take several minutes.</li>
<li><b>Q: Why only show diseases with score &gt; 0.4?</b> — This threshold filters out weak associations to focus on clinically meaningful results. Lower-scoring associations are often indirect or poorly supported.</li>
<li><b>Q: Why are only the first 50 genes queried for related genes?</b> — STRING queries are rate-limited. The first 50 genes cover the most important candidates.</li>
<li><b>Q: Can I use the GMT file elsewhere?</b> — Yes, the GMT format is a standard bioinformatics format compatible with GSEA, MSigDB, and other pathway analysis tools.</li>
</ul>
</div>
''',

        'help_pathway_html': '''
<div style="font-family: 'Segoe UI', Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.7;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">Gene Set Enrichment Analysis Help</h2>

<h3 style="color: #16a085;">1. Overview</h3>
<p>This page performs <b>Gene Set Enrichment Analysis (GSEA)</b> and <b>GSVA/ssGSEA (single-sample GSEA)</b> at the pathway level. GSEA uses the gseapy.prerank algorithm to test whether a pre-defined gene set is enriched near the top or bottom of a ranked log2 fold change (log2FC) list. GSVA/ssGSEA scores each pathway from the same loaded gene-level values and reports pathway-level GSVA scores only; it does not calculate p-value or FDR. You need two input files: a differential expression result file with log2 fold-change (log2FC) values and a GMT file defining gene sets (pathways).</p>

<h3 style="color: #16a085;">2. Input File Requirements</h3>

<h4 style="color: #27ae60;">Data File (Differential Expression Results)</h4>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">Requirement</th><th style="padding: 8px; border: 1px solid #bdc3c7;">Details</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">First column</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Gene names (HGNC symbols)</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">Required column</td><td style="padding: 8px; border: 1px solid #bdc3c7;">A column named <code>log2fc</code> (case-insensitive)</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">Formats</td><td style="padding: 8px; border: 1px solid #bdc3c7;">CSV, TXT (tab-separated), Excel (.xlsx)</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">Typical source</td><td style="padding: 8px; border: 1px solid #bdc3c7;">Export from the Data Matrix Analysis page</td></tr>
</table>
<p><b>Input scope:</b> Complete all-gene tables are recommended for standard preranked GSEA. Threshold-filtered/significant-gene tables are also accepted when they contain valid feature names and a numeric signed ranking column. Such a run uses a truncated ranked universe, so its ES, NES, P value, and FDR should not be compared directly with complete-table GSEA.</p>
<p><b>Example format:</b></p>
<pre style="background: #f8f9fa; padding: 10px; border-radius: 5px; border: 1px solid #dee2e6; font-size: 13px;">
gene_name    log2fc    pvalue    padj
TP53         2.35      0.001     0.005
BRCA1        -1.82     0.003     0.012
EGFR         0.45      0.25      0.48
</pre>

<h4 style="color: #27ae60;">Gene Set GMT File</h4>
<ul>
<li>Standard GMT format: <code>pathway_name&lt;TAB&gt;description&lt;TAB&gt;gene1&lt;TAB&gt;gene2&lt;TAB&gt;...&lt;TAB&gt;geneN</code></li>
<li>Can be generated from the <b>Gene Set Annotation</b> page with <b>Export Pathway Mapping</b>.</li>
<li>Or download from public databases (e.g., <a href="https://www.gsea-msigdb.org" style="color:#2980b9;">MSigDB</a>).</li>
<li>Pathways with fewer than 15 or more than 500 overlapping genes are automatically filtered out.</li>
</ul>

<h3 style="color: #16a085;">3. Step-by-Step Analysis</h3>
<ol>
<li><b>Load Data File:</b> Click "From local" or "From Cache" to select the differential expression result file path, then click "Load Data" to read and validate the file. The software auto-detects gene_name and log2fc columns.</li>
<li><b>Load Gene Sets:</b> Click "From local" or "From Cache" to select the GMT file path, then click "Load Gene Sets" to read the gene sets. The number of loaded pathways will be displayed.</li>
<li><b>Set Result Threshold:</b> choose the metric first, then enter the threshold. GSEA supports FDR q-value, nominal p-value, FWER p-value, NES direction/absolute NES, and hit count. GSVA/ssGSEA supports GSVA score direction/absolute score and hit count. Probability metrics use 0 to 1; score and hit-count metrics use their natural numeric ranges.</li>
<li><b>Click "Run Gene Set Enrichment Analysis":</b> G2D will:
  <ul>
    <li>Rank genes by log2 fold change (log2FC) (descending order)</li>
    <li>Remove duplicate genes (keeping the one with the largest absolute log2FC)</li>
    <li>For GSEA, run permutations and calculate ES, NES, p-value, and FDR for each pathway</li>
    <li>For GSVA/ssGSEA, calculate GSVA Score for each pathway</li>
  </ul>
</li>
<li><b>Review Results:</b> Matched pathways are shown according to the selected result threshold.</li>
</ol>

<h3 style="color: #16a085;">4. Understanding GSEA Results</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">Metric</th><th style="padding: 8px; border: 1px solid #bdc3c7;">Description</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>ES (Enrichment Score)</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Reflects the degree to which a gene set is overrepresented at the top (positive) or bottom (negative) of the ranked gene list. Positive ES = upregulated pathway; Negative ES = downregulated pathway.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>NES (Normalized ES)</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">ES normalized for gene set size, enabling comparison across gene sets of different sizes. This is the primary statistic for ranking pathways.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>p-value</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Nominal p-value from the permutation test. Indicates the statistical significance of the enrichment score for a single gene set.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>FDR</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">False Discovery Rate, adjusted for multiple hypothesis testing. FDR &lt; 0.25 is the standard GSEA significance threshold.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Hits</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Number of genes in the pathway that overlap with your input gene list.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Genes in Pathway</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Total number of genes defined in the pathway from the GMT file.</td></tr>
</table>

<h3 style="color: #16a085;">5. Saving Results</h3>
<ul>
<li><b>Save Analysis Results:</b> Export the full result table. GSEA includes ES, NES, p-value, and FDR; GSVA includes GSVA Score, pathway gene count, and hits without p-value or FDR columns.</li>
<li><b>Save Plotting Data:</b> Export data formatted for downstream visualization:
  <ul>
    <li><b>Bubble Plot:</b> Term, NES, FDR, gene count for enrichment bubble chart.</li>
    <li><b>Ridge Plot:</b> Pathway gene expression distributions for ridge plot visualization.</li>
  </ul>
</li>
</ul>

<h3 style="color: #16a085;">6. AI Assistant Agent Support</h3>
<p>AI Assistant can run pathway enrichment from a differential expression table through the same GSEA engine used by this page. If a GMT file is not provided, the Agent can use the bundled human KEGG gene sets and writes the exact GMT file used into the task output folder.</p>
<ul>
<li>Supported Agent outputs include GSEA result tables, plotting data, Bubble Plot, Ridge Plot, and downstream supported pathway figures when sufficient mapping data is available.</li>
<li>Internal running-score images generated by the enrichment engine are not treated as built-in Scientific Visualization figure types; the Agent previews only software-supported figure outputs.</li>
<li>All output tables, images, parameter files, summaries, and logs are saved in the configured AI Output Folder.</li>
</ul>

<h3 style="color: #16a085;">7. FAQ &amp; Troubleshooting</h3>
<ul>
<li><b>Q: No significant pathways found?</b> — Try using a more comprehensive GMT file (e.g., MSigDB hallmark gene sets). Ensure your data file has sufficient differentially expressed genes.</li>
<li><b>Q: What threshold should I use?</b> — For GSEA, FDR q-value &lt;= 0.25 is a common exploratory cutoff, while 0.05 or 0.1 is more stringent. Nominal p-value, FWER p-value, NES, and hit-count filters are available when you want to inspect different result aspects.</li>
<li><b>Q: Why are some pathways filtered out?</b> — Pathways with fewer than 15 or more than 500 overlapping genes are excluded to ensure statistical reliability.</li>
<li><b>Q: How long does the analysis take?</b> — With 1000 permutations, analysis typically takes 1-5 minutes depending on the number of pathways and genes.</li>
<li><b>Q: Can I use KEGG or GO gene sets?</b> — Yes, as long as they are in GMT format. You can generate these from the Gene Set Annotation page.</li>
</ul>
</div>
''',

        'help_vis_html': '''
<div style="font-family: 'Segoe UI', Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.7;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">Scientific Visualization Help</h2>

<h3 style="color: #16a085;">1. Overview</h3>
<p>This page provides <b>24 scientific figure types</b> for gene expression, enrichment, disease associations, sample QC, cross-omics evidence, candidate ranking, effect concordance, set overlap, network analysis, and composed multi-panel figures. Use the <b>Plot Modules</b> ribbon: choose a module such as Expression / QC, Set Enrichment, Networks, General, or Figure Assembly, then select a figure type. The left side shows figure-specific inputs and parameters; the right side previews the figure. Example previews are fixed demonstrations. After generating a figure from loaded data, the preview becomes editable: drag plot elements, legends, labels, and boundaries; click text or legends to adjust font size in the footer; double-click text to edit; Shift-drag inside axes to pan; use the mouse wheel to zoom. PDF files saved from editable single figures are paired with an internal editable companion file so Figure Composer can keep legends recognizable when the PDF is imported later.</p>
<p>Files saved from Data Matrix Analysis are automatically available through <b>From Cache</b>. The structured result folder follows the Scientific Visualization chart layout only for files produced in the current run: for example <code>Expression_QC/Volcano_Plot/volcano_plot_data.csv</code>, <code>Expression_QC/Heatmap/heatmap_matrix.csv</code>, <code>Expression_QC/Heatmap/heatmap_group_config.csv</code>, <code>Expression_QC/PCA_Plot/pca_plot_data.csv</code>, <code>Expression_QC/Box_Plot/box_plot_matrix.csv</code>, <code>Expression_QC/Violin_Plot/violin_plot_matrix.csv</code>, <code>Set_Enrichment/Venn_Plot/venn_plot_data.csv</code>, <code>Set_Enrichment/UpSet_Plot/upset_plot_data.csv</code>, <code>Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv</code>, <code>Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv</code>, and <code>Multi_Omics/Multi_Omics_Evidence_Heatmap/multiomics_evidence_heatmap_data.csv</code>. A single-omics run will not create empty Multi-omics folders. Open the chart folder that matches the plot you want, then load that CSV from <b>From Cache</b>.</p>
<p>AI Assistant can integrate multiple transcriptome/proteome/metabolome result tables with <code>integrate_multiomics_results</code>, and Data Matrix Analysis now automatically writes matching <code>*_raw_multiomics_*</code> outputs when imported files are tagged as different omics layers and already look like differential/statistical result tables. For raw matrices from multiple omics layers, Data Matrix Analysis writes derived <code>omics_correlation_plot_data.csv</code>, <code>multiomics_priority_plot_data.csv</code>, <code>multiomics_evidence_heatmap_data.csv</code>, Venn/UpSet tables, and a method note from the current result rows. The full result-table integration outputs include <code>multiomics_integrated_candidates.csv</code> or <code>*_raw_multiomics_integrated_candidates.csv</code> for Multi-omics Priority Plot and ranked candidate review, <code>multiomics_evidence_matrix.csv</code> or <code>*_raw_multiomics_evidence_matrix.csv</code> for Multi-omics Evidence Heatmap and per-feature evidence across omics layers, <code>multiomics_omics_summary.csv</code> for layer-level QC, <code>multiomics_candidate_followup_table.csv</code> for candidate-specific next plots and cautions, <code>multiomics_pathway_ready_features.csv</code> and <code>multiomics_pathway_ranked_genes.rnk</code> for GO/KEGG/GSEA follow-up preparation, <code>multiomics_report.md</code> for a readable interpretation report with current supported conclusions, unsupported conclusions, recommended plot reading order, and remaining analysis gaps, <code>multiomics_figure_plan.csv</code> for the recommended downstream figure/table plan, <code>multiomics_correlation_pairs.csv</code> for Omics Correlation Plot, <code>multiomics_feature_sets_for_venn.csv</code> for Venn Plot, <code>multiomics_feature_set_members.csv</code> for exact set membership audit, <code>multiomics_upset_intersections.csv</code> for UpSet Plot, and <code>multiomics_network_edges.csv</code> for Functional Evidence Network. The integration records ID-mapping limitations instead of silently inventing UniProt, HMDB, KEGG Compound, or metabolite-to-gene mappings. If a curated mapping table is available, provide it as <code>mapping_file</code> with source columns such as source_id/uniprot/hmdb/kegg_compound mapped to canonical_id/gene_symbol/target_gene.</p>

<h3 style="color: #16a085;">2. All 24 Chart and Figure Types</h3>

<h4 style="color: #27ae60;">1. Volcano Plot</h4>
<p>Visualizes differential expression results as a scatter plot of -log10(padj) vs. log2 fold change (log2FC).</p>
<ul>
<li><b>Data:</b> CSV/Excel with columns: gene_name, padj, log2fc</li>
<li><b>Modes:</b> Default (all genes), Specific Genes (highlight selected genes), Top N Genes (rank by |log2FC| or padj)</li>
<li><b>Top N selection:</b> Up, Down, or Both. Both can use N genes total or N Up plus N Down genes.</li>
<li><b>Parameters:</b> p-value threshold, log2 fold-change threshold, custom colors for Up/Down/NS genes, grid lines toggle, include padj=0 genes option</li>
</ul>

<h4 style="color: #27ae60;">2. Heatmap</h4>
<p>Displays Z-score normalized gene expression across samples with optional clustering.</p>
<ul>
<li><b>Data:</b> Expression matrix (rows=genes, columns=samples) plus an optional differential expression/abundance result table for Top N filtering</li>
<li><b>Modes:</b> All Genes, Specific Genes, Top N Differential Genes</li>
<li><b>Parameters:</b> Top N ranking by effect size or BH-adjusted Welch-test padj, total/per-direction Both selection, row/column clustering, group config file import, custom 10-color editable colorbar, gene name display</li>
</ul>

<h4 style="color: #27ae60;">3. Principal Component Analysis (PCA) Plot</h4>
<p>Displays sample-level principal component coordinates to check group separation, within-group clustering, outlier samples, and possible batch structure.</p>
<ul>
<li><b>Data:</b> Data Matrix Analysis <code>Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv</code> with columns sample, group, PC1, PC2, and optional PC3/variance-percentage columns</li>
<li><b>Parameters:</b> PC X/Y axis selection, group/sample columns, group colors, sample-label display, group ellipse display, grid lines, point size, and font sizes</li>
</ul>

<h4 style="color: #27ae60;">3b. Omics Correlation Plot</h4>
<p>Compares paired log2 fold-change (log2FC) values for the same feature across omics layers, such as transcriptome vs proteome or proteome vs metabolome targets.</p>
<ul>
<li><b>Data:</b> Load <code>Visualization_Plotting/Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv</code> or AI <code>multiomics_correlation_pairs.csv</code>. Pair-table columns include log2fc_x, log2fc_y, omics_pair, feature_name, and direction_pair. Standardized long tables with feature_key, omics_type, and log2fc are also supported.</li>
<li><b>Use:</b> Checks whether cross-omics changes are in the same direction, whether effect sizes agree, and which top features drive concordant or opposite patterns.</li>
<li><b>Parameters:</b> Pair panel limit, top feature labels, regression line, color column, grid, point size, and font sizes.</li>
</ul>

<h4 style="color: #27ae60;">3c. Multi-omics Evidence Heatmap</h4>
<p>Summarizes candidate-level evidence across transcriptome, proteome, metabolome, or mapped target layers in one compact matrix.</p>
<ul>
<li><b>Data:</b> Load <code>multiomics_evidence_matrix.csv</code> from AI multi-omics integration or <code>*_raw_multiomics_evidence_matrix.csv</code> from Data Matrix Analysis. The table should contain a feature column such as representative_feature or feature_key, plus per-layer columns such as transcriptome_log2fc, proteome_log2fc, and metabolome_log2fc.</li>
<li><b>Use:</b> Reviews which candidates are supported by multiple omics layers, whether log2 fold change (log2FC) directions are consistent, and which layers are missing or unmapped.</li>
<li><b>Reading:</b> Cell color represents log2 fold change (log2FC), the colorbar gives the scale, and blank cells mean the layer was not measured, not mapped, or lacks log2 fold change (log2FC).</li>
<li><b>Parameters:</b> Top candidate count, feature/label column selection, cell-value display, optional row clustering, and font sizes.</li>
</ul>

<h4 style="color: #27ae60;">3d. Multi-omics Priority Plot</h4>
<p>Ranks integrated candidates so the strongest follow-up features can be selected before network, pathway, or validation plots.</p>
<ul>
<li><b>Data:</b> Load <code>multiomics_integrated_candidates.csv</code> from AI multi-omics integration or <code>*_raw_multiomics_integrated_candidates.csv</code> from Data Matrix Analysis. Recommended columns include representative_feature or feature_key, candidate_omics_count, significant_omics_count, combined_rank_score, priority_class, and direction_consistency.</li>
<li><b>Use:</b> Identifies candidates supported by more omics layers, more significant layers, stronger combined ranking scores, and clearer direction-consistency classes.</li>
<li><b>Reading:</b> X-axis is the candidate priority score; bubble size is candidate omics count; ring width is significant omics count; color is priority class or direction consistency; C/S labels show candidate/significant support counts.</li>
<li><b>Parameters:</b> Top candidate count, score/support/class column selection, color mode, C/S label display, score-label display, and font sizes.</li>
</ul>

<h4 style="color: #27ae60;">4. Venn Plot</h4>
<p>Compares the unique and shared members across candidate feature sets, such as RNA DEGs, protein DEPs, metabolite candidates, pathway hits, or manually curated gene lists. The software automatically detects all non-empty sets. Simple two- or three-set overlaps are drawn as true Venn circles; four or more sets, nested/subset sets, identical sets, or disjoint sets are automatically shown as an exact intersection matrix so the figure does not imply a false area relationship. For dense multi-set work, UpSet Plot remains the preferred full intersection view.</p>
<ul>
<li><b>Data:</b> Wide table with 2-3 set columns, long table with item and set/group columns, or manual pasted feature lists. From Data Matrix Analysis, prefer <code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv</code> for direct plotting when only a few sets are needed, and <code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_members.csv</code> for member audit.</li>
<li><b>Outputs:</b> Publication-ready true Venn diagram for 2-3 sets, plus an exact-region member CSV showing which features belong to each unique or overlapping region. Use UpSet Plot for 4+ sets.</li>
<li><b>Parameters:</b> Input mode, set names, set columns, colors, fill alpha, count/percent labels, zero-region display, ID uppercase normalization, and font sizes</li>
</ul>

<h4 style="color: #27ae60;">4b. UpSet Plot</h4>
<p>Compares intersections across multiple candidate feature sets, especially when four or more sets would make a Venn diagram crowded.</p>
<ul>
<li><b>Data:</b> Precomputed intersection tables with set_signature and intersection_size, wide set tables, or long item/set membership tables. From Data Matrix Analysis, prefer <code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv</code> for single-analysis outputs and <code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/multiomics_upset_plot_data.csv</code> for automatically integrated multi-omics result-table inputs; from AI multi-omics integration, prefer <code>multiomics_upset_intersections.csv</code>.</li>
<li><b>Outputs:</b> High-resolution UpSet figure with separate set-size, set-label, and membership-matrix columns, plus an optional <code>upset_intersections.csv</code> table linking each intersection bar to the full underlying set and feature names</li>
<li><b>Parameters:</b> Input mode, signature/size/member columns, top intersections, maximum sets, sort rule, count labels, ID uppercase normalization, intersection-bar color, set-size color, active/inactive dot colors, connector-line color, per-set palette colors, and font sizes</li>
</ul>

<h4 style="color: #27ae60;">5. Network Chart</h4>
<p>Shows gene-disease associations or functional gene interaction networks.</p>
<ul>
<li><b>Data:</b> CSV/Excel with columns: gene, disease, score (from Gene Set Annotation page), or a functional edge table with source/target, gene1/gene2, or gene/pathway columns.</li>
<li><b>Layout:</b> Diseases distributed on periphery, highly connected genes centered. Dotted lines indicate STRING protein interactions.</li>
<li><b>Network category:</b> Network Chart is for gene-disease associations; Functional Evidence Network colors edges by evidence/function type; Four-Method Hub Network creates the paper-style Degree/EPC/MCC/MNC hub screening panel.</li>
<li><b>Functional evidence network:</b> Use source/target edge tables with evidence_type, network_type, interaction, relation, or edge_type columns to color lines by physical interaction, co-expression, predicted, co-localization, genetic interaction, pathway, or shared protein domains.</li>
<li><b>Four-method hub network:</b> Accepts a PPI edge table, gene/protein list, or gene-pathway membership table. Auto mode preserves a supplied gene/protein PPI table; otherwise it maps identifiers to STRING proteins and retrieves a scored physical or functional network before local Degree, EPC, MCC, and MNC ranking. Lists above 2,000 identifiers automatically use versioned public STRING protein-info and interaction files, with mapping and network filtering performed locally without sending the submitted identifiers; bulk mode requires zero added partners and provides the combined score rather than API channel scores. Gene count has no default cap. Workload protection instead uses the observed topology: 30,000 connected nodes and 500,000 retained edges by default, both configurable, with zero explicitly disabling a guard. The GUI and Agent share the expanded_v2 layout, which enlarges the four method panels and reduces unused outer/inter-panel whitespace, and export the exact settings in four_method_hub_layout_profile.csv. It also exports the full scored edges, STRING protein mapping/annotations, unmapped identifiers, query metadata, method scores for every connected protein by default, hub classes, and consensus figure. Top N controls the panel rather than truncating the result tables. Shared-pathway and feature-to-omics/status edges are query seeds, not physical PPI. EPC is a deterministic local approximation, large/dense MCC may use a recorded bounded approximation, and this workflow does not execute Cytoscape/cytoHubba.</li>
<li><b>Parameters:</b> Customizable colors for gene nodes, disease nodes, gene-disease edges, gene-gene edges, size, labels, and Top N display.</li>
</ul>

<h4 style="color: #27ae60;">6. Bubble Plot</h4>
<p>Displays GSEA enrichment results as a bubble chart where bubble size represents gene count and color represents significance.</p>
<ul>
<li><b>Data:</b> GSEA result file with columns: Term, NES, FDR (or pval), gene count</li>
<li><b>Parameters:</b> Custom title, color scheme</li>
</ul>

<h4 style="color: #27ae60;">7. Pathway Chart</h4>
<p>Horizontal bar chart showing gene counts per pathway, supporting GO classification with color-coded categories.</p>
<ul>
<li><b>Data:</b> GMT file or gene-pathway mapping data</li>
<li><b>GO Classification:</b> Automatically detects BP/CC/MF categories and applies distinct colors with a bottom legend</li>
<li><b>KEGG Mode:</b> Displays pathway IDs on the left, full names in a right-side legend</li>
</ul>

<h4 style="color: #27ae60;">8. Ridge Plot</h4>
<p>Shows the distribution of gene expression values for each enriched pathway as overlapping density curves.</p>
<ul>
<li><b>Data:</b> Requires two files: gene set enrichment result table plus differential expression/abundance result table with gene expression values</li>
<li><b>Parameters:</b> Number of top pathways to display, custom title</li>
</ul>

<h4 style="color: #27ae60;">9. Up-Down Pathway Chart</h4>
<p>Bidirectional bar chart showing upregulated and downregulated pathways side by side.</p>
<ul>
<li><b>Data:</b> GMT file plus differential expression/abundance result table with a log2fc column</li>
<li><b>Parameters:</b> Number of pathways, custom colors for up/down regulation</li>
</ul>

<h4 style="color: #27ae60;">10. Chord Diagram</h4>
<p>Circular chord diagram showing relationships between genes and pathways with expression-based coloring.</p>
<ul>
<li><b>Data:</b> Requires three files: gene-pathway mapping (GMT) + GSEA results + expression data</li>
<li><b>Parameters:</b> Number of pathways, number of genes per pathway</li>
</ul>

<h4 style="color: #27ae60;">11. Network Pathway Chart</h4>
<p>Network graph showing pathway-gene relationships as connected nodes.</p>
<ul>
<li><b>Data:</b> GMT file or gene-pathway mapping data</li>
<li><b>Parameters:</b> Custom title, color customization</li>
</ul>

<h4 style="color: #27ae60;">12. Box Plot</h4>
<p>Box-and-whisker plot comparing gene expression distributions across sample groups.</p>
<ul>
<li><b>Data:</b> Expression matrix + group configuration file (CSV: sample_name, group_name); optional padj/FDR column or sibling ranked-features file</li>
<li><b>Parameters:</b> Select a specific gene from dropdown, custom colors per group (dynamic color buttons). The gene padj is written in the plot; when absent it is calculated from the grouped matrix and BH-adjusted.</li>
</ul>

<h4 style="color: #27ae60;">13. Violin Plot</h4>
<p>Violin-shaped density plot showing expression distribution across groups, combining box plot and kernel density estimation.</p>
<ul>
<li><b>Data:</b> Expression matrix + group configuration file (same format as Box Plot)</li>
<li><b>Parameters:</b> Select a specific gene and custom colors per group; the gene padj is read or calculated and written in the plot.</li>
</ul>

<h4 style="color: #27ae60;">14. Chord Chart</h4>
<p>Circular chord diagram showing pathway-gene associations from a GMT file, with pathways and genes as two partitions.</p>
<ul>
<li><b>Data:</b> GMT file (pathway-gene associations)</li>
<li><b>Parameters:</b> Number of top pathways, number of genes per pathway, custom title</li>
</ul>

<h4 style="color: #27ae60;">15. Pie Chart</h4>
<p>Circular chart showing proportions of categories.</p>
<ul>
<li><b>Data:</b> CSV/Excel with two columns: category name and value</li>
<li><b>Parameters:</b> Custom colors, custom title</li>
</ul>

<h4 style="color: #27ae60;">16. Line Chart</h4>
<p>Line graph for trend visualization.</p>
<ul>
<li><b>Data:</b> CSV/Excel with two columns: X-axis labels and Y-axis values</li>
<li><b>Parameters:</b> Show/hide data points, show/hide grid lines, custom colors, custom title</li>
</ul>

<h4 style="color: #27ae60;">17. Bar Chart</h4>
<p>Vertical or horizontal bar chart for comparing values across categories.</p>
<ul>
<li><b>Data:</b> CSV/Excel with two columns: category name and value</li>
<li><b>Parameters:</b> Orientation (vertical/horizontal), show/hide values on bars, show/hide grid lines, custom colors, custom title</li>
</ul>

<h4 style="color: #27ae60;">18. Figure Composer</h4>
<p>Combines existing PNG/PDF figure files into a publication-style panel figure.</p>
<ul>
<li><b>Data:</b> Previously generated image files or user-selected PNG/PDF files</li>
<li><b>Layout:</b> Configure rows, columns, panel labels, panel titles, figure title, footer note, spacing, borders, and optional grid helpers</li>
<li><b>Use case:</b> Combine volcano, pathway, heatmap, network, or other saved figures into one downloadable figure for reports, slides, or manuscripts</li>
</ul>

<h3 style="color: #16a085;">3. Common Operations</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">Operation</th><th style="padding: 8px; border: 1px solid #bdc3c7;">Description</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>From local / From Cache</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Select a local file path or a cached file first, then click the row-level <b>Load Data</b> button to read columns, validate the file, and refresh chart-specific controls.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Format Hint (?)</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Click the (?) icon next to file input fields to view the expected data format for that chart type.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Color Customization</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Click colored buttons to open a color picker dialog. Colors are applied immediately to the chart.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Figure Title</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Enter a figure title, or leave it blank to use the default title.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Legend Toggle</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Use Hide Legend / Show Legend to control legend visibility.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Maximize / Restore</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Use Maximize for full-screen review and Restore to return.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Background</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Choose export background: Auto, Transparent, or White. Auto exports regular charts with transparent backgrounds and Figure Composer outputs with a white background.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Padding</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Controls whitespace around exported images. Use smaller values for tighter cropping, or larger values when labels/legends need more room.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Save Image</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Export only the selected format using the current Background and Padding settings. PDF is the default for publication-ready output; PNG, JPEG, and SVG remain available when selected.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Generate Button</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Click "Generate" to render the figure with the current settings. The figure appears in the right-side preview panel.</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>AI Assistant Image Preview</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Images generated by the AI Agent are previewed in the conversation. Double-click a preview to open the original image.</td></tr>
</table>

<h3 style="color: #16a085;">4. Data Matrix Analysis cache file guide</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0; font-size: 13px;">
<tr style="background: #ecf0f1;"><th style="padding: 6px; border: 1px solid #bdc3c7;">Cache file</th><th style="padding: 6px; border: 1px solid #bdc3c7;">Use in Scientific Visualization</th></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/Volcano_Plot/volcano_plot_data.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Volcano Plot input with log2fc, p-value/FDR, significance status, and feature identifiers.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/Heatmap/heatmap_matrix.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Heatmap processed expression/intensity matrix.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/Heatmap/heatmap_group_config.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Heatmap sample-to-group configuration.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/PCA_Plot/pca_sample_qc.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Sample-level mean, median, missing rate, zero rate, and other QC metrics; useful before PCA interpretation.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Supporting_Files/QC_Review/feature_qc.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Feature-level QC review for detection rate, missingness, CV, group stability, and protein/metabolite matrix filtering decisions.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Built-in Principal Component Analysis (PCA) Plot input. It contains sample, group, PC1/PC2/PC3, and variance-percentage columns for sample separation and outlier review.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Omics Correlation Plot input. It contains paired log2fc_x/log2fc_y (log2 fold-change columns) values for features observed in at least two omics layers.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/raw_analysis_group_summary.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Bar, Line, Heatmap, or custom plot inputs for group means, mean differences, and feature-level summaries.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/raw_analysis_ranked_features.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Candidate feature review and follow-up plotting. Use it to choose top features for Heatmap, Box Plot, Violin Plot, or pathway/enrichment steps.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Preferred Venn Plot input. It is a wide table of significant, up, down, candidate, high-confidence, and top-ranked feature sets.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_members.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Long membership audit table showing which feature belongs to which candidate set, with log2fc, p-value, direction, rank score, and priority tier.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Exact intersection-size table for UpSet-style review when a Venn diagram would be too crowded.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_support_summary.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Single-analysis cross-omics support summary. Automatically integrated result-table inputs also create <code>multiomics_priority_plot_data.csv</code>.</td></tr>
</table>

<h3 style="color: #16a085;">5. Data Format Quick Reference</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0; font-size: 13px;">
<tr style="background: #ecf0f1;"><th style="padding: 6px; border: 1px solid #bdc3c7;">Chart</th><th style="padding: 6px; border: 1px solid #bdc3c7;">Required Columns</th></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Volcano Plot</td><td style="padding: 6px; border: 1px solid #bdc3c7;">gene_name, padj, log2fc</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Heatmap</td><td style="padding: 6px; border: 1px solid #bdc3c7;">First col = gene names, remaining cols = sample expression values</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Principal Component Analysis (PCA) Plot</td><td style="padding: 6px; border: 1px solid #bdc3c7;">sample, group, PC1, PC2; optional PC3 and variance-percentage columns</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Omics Correlation Plot</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Pair table with log2fc_x, log2fc_y, omics_pair; optional feature_name and direction_pair. Standardized long tables with feature_key, omics_type, and log2fc are also supported.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Multi-omics Evidence Heatmap</td><td style="padding: 6px; border: 1px solid #bdc3c7;">AI <code>multiomics_evidence_matrix.csv</code> or Data Matrix Analysis <code>*_raw_multiomics_evidence_matrix.csv</code> with a feature column such as representative_feature or feature_key, plus per-layer <code>*_log2fc</code> columns and optional <code>*_significant</code>/<code>*_candidate</code> flags.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Multi-omics Priority Plot</td><td style="padding: 6px; border: 1px solid #bdc3c7;">AI <code>multiomics_integrated_candidates.csv</code> or Data Matrix Analysis <code>*_raw_multiomics_integrated_candidates.csv</code> with representative_feature or feature_key, candidate_omics_count, significant_omics_count, combined_rank_score, priority_class, and direction_consistency.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Venn Plot</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Wide set table, long item/set membership table, or manual feature lists; Data Matrix Analysis <code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv</code> is the preferred cached input. The chart auto-detects all non-empty sets, draws true Venn circles only for simple 2-3 set overlaps, and switches to an exact intersection matrix for four or more sets, nested/subset sets, identical sets, or disjoint sets. Use UpSet Plot for the most detailed dense multi-set intersection view.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">UpSet Plot</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Precomputed set_signature/intersection_size table, wide set columns, or long item/set table; Data Matrix Analysis <code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv</code>, Data Matrix Analysis <code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/multiomics_upset_plot_data.csv</code>, and AI <code>multiomics_upset_intersections.csv</code> are preferred cached inputs. The plot separates set-size bars, labels with n values, and the membership matrix so long names stay readable. Intersection bars, set-size bars, active dots, inactive dots, connector lines, and per-set palette colors can be adjusted.</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Network Chart</td><td style="padding: 6px; border: 1px solid #bdc3c7;">gene, disease, score; or functional edge table with source/target, gene1/gene2, or gene/pathway columns plus optional function/category columns</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Bubble Plot</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Term, NES, FDR (or pval)</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Pathway Chart</td><td style="padding: 6px; border: 1px solid #bdc3c7;">GMT format or pathway-gene mapping</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Ridge / Up-Down</td><td style="padding: 6px; border: 1px solid #bdc3c7;">GSEA file + p-value file with log2fc</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Box/Violin Plot</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Expression matrix + group config (sample_name, group_name)</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Chord Chart/Diagram</td><td style="padding: 6px; border: 1px solid #bdc3c7;">GMT file (pathway-gene associations)</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Pie/Line/Bar</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Two columns: category/label, numeric value</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Figure Composer</td><td style="padding: 6px; border: 1px solid #bdc3c7;">PNG/PDF figure files to be arranged into rows and columns</td></tr>
</table>

<h3 style="color: #16a085;">6. AI Assistant Agent Support</h3>
<p>AI Assistant can generate supported Scientific Visualization outputs from user-provided or previously generated files, and can also integrate multiple transcriptome/proteome/metabolome result tables into cache-ready candidate, Multi-omics Priority Plot, Multi-omics Evidence Heatmap, Omics Correlation, Venn, UpSet, and network data files. It prefers built-in figure functions, uses the same application plotting code where available, previews generated images in the conversation, and saves selected figure formats to the configured AI Output Folder.</p>
<ul>
<li>Supported Agent plot outputs include Volcano, Heatmap, PCA, Venn, UpSet, Network, Functional Evidence Network, Four-Method Hub Network, Functional Gene Network, Bubble, Pathway, Ridge, Up-Down Pathway, Chord, Network Pathway, Box, Violin, Pie, Line, Bar, and Figure Composer outputs.</li>
<li>For requests outside built-in chart types, the Agent can prepare a custom plotting template and parameter notes, but it does not automatically run arbitrary custom code.</li>
<li>Double-click an AI-generated image preview in the conversation to open the original image.</li>
</ul>

<h3 style="color: #16a085;">7. FAQ &amp; Troubleshooting</h3>
<ul>
<li><b>Q: Figure is blank after clicking Generate?</b> — Check the input format with the (?) icon, load the file, then generate the figure again.</li>
<li><b>Q: Colors look wrong?</b> — Click the color buttons to reset custom colors. Default colors are optimized for readability.</li>
<li><b>Q: How to use cached files?</b> — Files saved from other analysis pages are automatically cached in the sidebar. Click "From Cache" to select them.</li>
<li><b>Q: Can I save as vector format?</b> — Yes, choose PDF or SVG in the save dialog for high-quality vector output suitable for publications.</li>
<li><b>Q: Chart too small to read?</b> — Click "Maximize" to view in full-screen mode, or save as PDF and open externally.</li>
<li><b>Q: Why does the saved image have a transparent background?</b> — Regular charts use transparent export in Auto mode. Change Background to White if you need a white canvas.</li>
<li><b>Q: How do I combine multiple charts?</b> — Select Figure Composer, choose the saved image files, configure rows/columns and panel labels, then export the composed figure.</li>
</ul>
</div>
''',
    },

    'zh': {
        # ===== 窗口标题 =====
        'window_title': 'Gene2Disease',
        'app_title': 'Gene2Disease',

        # ===== 侧边栏分区标题 =====
        'sidebar_page_selection': '页面选择',
        'sidebar_cache_files': '缓存文件',
        'sidebar_ai_assistant': 'AI助手',
        'sidebar_help': '帮助',

        # ===== 侧边栏设置 =====
        'sidebar_font_size': '字体大小',
        'sidebar_language': '语言',
        'sidebar_font_small': '小',
        'sidebar_font_medium': '中',
        'sidebar_font_large': '大',
        'sidebar_lang_english': 'English',
        'sidebar_lang_chinese': '中文',

        # ===== 缓存文件子栏 =====
        'sidebar_temp_files': '临时文件',
        'sidebar_files': '已保存文件',
        'sidebar_no_temp_files': '暂无临时文件',
        'sidebar_no_files': '暂无文件',
        'storage_import_folder': '导入文件默认目录：',
        'storage_output_folder': '输出目录：',

        # ===== 6个页面名称 =====
        'page_raw_data': '数据矩阵分析',
        'page_gene_list': '基因集注释',
        'page_single_gene': '单基因关联',
        'page_pathway': '基因集富集分析',
        'page_vis': '科学可视化',
        'rra_title': '标准稳健秩聚合（RRA）',
        'rra_instruction': '可加载一张包含条目标识与至少两个数值证据列的表格，也可加载多张已经排序的排名文件。请确认每个排序方向和候选全集 N；标准 RRA 中各排名列表等权。',
        'rra_input_group': '排名证据表',
        'rra_input_mode': '输入模式：',
        'rra_mode_wide': '单表中的多个得分列',
        'rra_mode_lists': '多张有序排名文件',
        'rra_file_label': '输入表：',
        'rra_load_table': '加载表格',
        'rra_ranked_files': '排名列表文件：',
        'rra_add_ranked_files': '添加排名文件',
        'rra_load_ranked_files': '加载排名列表',
        'rra_config_group': 'RRA 设置',
        'rra_item_column': '条目标识列：',
        'rra_columns_label': '排名列与方向（至少选择两列）：',
        'rra_select_numeric': '选择数值列',
        'rra_clear_selection': '清空选择',
        'rra_universe_size': '候选全集 N（0 = 当前行数）：',
        'rra_missing_policy': '缺失项处理：',
        'rra_tie_method': '并列名次：',
        'rra_exact': '使用 exact 校正（高级；数值不稳定）',
        'rra_fdr': 'BH 阈值：',
        'rra_run': '运行标准 RRA',
        'rra_save': '保存结果',
        'rra_results_group': 'RRA 结果',

        # ===== 5个Help名称 =====
        'help_workflow': '完整分析流程',
        'help_raw_data': '数据矩阵分析',
        'help_gene_list': '基因集注释',
        'help_single_gene': '单基因关联',
        'help_pathway': '基因集富集分析',
        'help_vis': '科学可视化',
        'help_ai_assistant': 'AI Assistant',
        'help_title_prefix': '帮助',
        'help_window_title': '{page} 使用帮助',
        'help_content_missing': '当前页面暂无帮助内容。',

        # ===== 通用按钮 =====
        'btn_browse': 'From local',
        'btn_browse_ellipsis': 'From local',
        'btn_search': '搜索',
        'btn_save': '保存',
        'btn_draw': '绘制',
        'btn_clear': '清空',
        'btn_send': '发送',
        'btn_stop': '停止',
        'btn_pause': '暂停',
        'btn_resume': '继续',
        'btn_cancel': '取消',
        'btn_clear_chat': '清空对话',
        'btn_load': '加载',
        'btn_from_cache': '从缓存选择',
        'btn_hide_legend': '隐藏图例',
        'btn_show_legend': '显示图例',
        'btn_reset_view': '重置视图',
        'btn_save_image': '保存图片',
        'btn_close_window': '关闭窗口',
        'btn_close': '关闭',
        'btn_add_file': '添加文件',
        'btn_remove_selected': '移除选中',
        'btn_clear_all': '全部清除',
        'btn_load_data': '加载数据',
        'btn_refresh_gene_list': '刷新基因列表',

        # ===== 通用标签 =====
        'label_data_file': '数据文件：',
        'label_title': '标题：',
        'label_chart_type': '图表类型：',
        'label_selected_font': '选中字号：',
        'label_chart_preview': '图表预览',

        # ===== 通用占位符 =====
        'placeholder_leave_empty_default_title': '留空则使用默认标题',
        'ai_input_placeholder': '输入问题或描述任务。需要分析或绘图时，可以拖入数据文件，或粘贴一个或多个文件路径。',

        # ===== 通用复选框 =====
        'checkbox_show_grid_lines': '显示网格线',
        'checkbox_row_clustering': '行聚类',
        'checkbox_col_clustering': '列聚类',

        # ===== 通用对话框标题 =====
        'dialog_error': '错误',
        'dialog_success': '成功',
        'dialog_warning': '警告',
        'msg_ai_clear_chat_title': '清空当前对话',
        'msg_ai_clear_chat_text': '确定要清空当前对话吗？\n\n这会清除当前聊天中的消息、运行日志和临时任务状态，但不会删除已经生成的结果文件，也不会删除本地保存的 API 设置。',
        'msg_ai_clear_chat_busy_suffix': '\n\n当前 AI 任务正在运行；确认后会先中断当前任务。',
        'dialog_save_successful': '保存成功',
        'dialog_save_failed': '保存失败',
        'dialog_searching': '搜索中',
        'dialog_loading': '加载中',
        'dialog_saving_results': '正在保存结果',
        'dialog_select_color': '选择颜色',
        'dialog_file_format': '文件格式',

        # ===== Page 1: 单基因搜索 =====
        'page1_title': '单基因疾病关联搜索',
        'page1_instruction': '请输入基因名称，系统将搜索与该基因相关的疾病',
        'page1_group_gene_input': '基因信息输入',
        'page1_label_gene_name': '基因名称：',
        'page1_placeholder_gene': '例如：TP53、APP',
        'page1_btn_search': '搜索关联疾病',
        'page1_group_results': '搜索结果',
        'page1_placeholder_results': '搜索结果将显示在此处...',
        'page1_btn_save_results': '保存结果',
        'page1_msg_input_error': '输入错误',
        'page1_msg_enter_gene': '请输入基因名称',
        'page1_msg_invalid_gene': '无效的基因名称，请输入有效的基因名',
        'page1_msg_searching_gene': '正在搜索基因...',
        'page1_msg_no_diseases_found': '未找到该基因的相关疾病',
        'page1_msg_no_results': '没有可保存的结果',
        'page1_save_dialog_title': '保存单基因搜索结果',

        # ===== Page 2: 原始数据分析 =====
        'page2_title': '上传原始数据并计算p值',
        'page2_instruction': '请上传CSV或Excel格式的原始数据文件，系统将计算p值并显示结果。\n数据格式要求：行为 feature 或基因，列为样本。第一列为 feature/基因标识符，第一行为列标题。',
        'page2_group_upload': '上传数据文件',
        'page2_note_format': '注意：支持CSV和Excel文件。第一列将被视为 feature/基因标识符。\n具有相同样本列的多个文件将自动合并。',
        'page2_label_analysis_mode': '分析模式：',
        'page2_mode_numeric': '纯数值计算',
        'page2_mode_omics': '组学分析',
        'page2_label_species': '物种：',
        'page2_label_id_conversion': 'ENSG ID 转基因名：',
        'page2_checkbox_id_conversion': '将 ENSG ID 转换为基因名',
        'page2_label_id_species': 'ID 物种：',
        'page2_status_id_conversion_off': '未启用转换：ENSG ID 将保持原样',
        'page2_status_human_id_supported': '已支持：Human ENSG ID 转基因名',
        'page2_status_mouse_id_supported': '已支持：Mouse ENSMUSG ID 转基因名',
        'page2_status_no_protein_metabolite_conversion': '此处仅转换转录组 ENSG/ENSMUSG ID；蛋白组和代谢组 ID 保持原样',
        'page2_label_omics_type': '组学类型：',
        'page2_label_data_type': '输入尺度：',
        'page2_checkbox_log2_scale': '输入矩阵已经过 log2 转换',
        'page2_tooltip_log2': '仅当上传的表达/强度矩阵本身已经是 log2 尺度时勾选。\n这不同于保存显著基因时使用的 |log2FC| 结果筛选。',
        'page2_label_extra_log_transform': '额外 log 转换：',
        'page2_tooltip_extra_log_transform': '用于非 log 连续矩阵的可选预处理；当输入矩阵标记为已 log2 转换时会禁用。',
        'page2_label_normalization': '归一化：',
        'page2_label_missing_filter': '缺失率 >',
        'page2_label_imputation': '缺失填补：',
        'page2_preprocess_note': 'Data Matrix Analysis 不会自动套用额外预处理；蛋白组/代谢组如需专门预处理，请先导入已处理好的连续矩阵。RNA raw-count 的 PyDESeq2 流程保持不变。',
        'page2_group_col_info': '数据列信息',
        'page2_placeholder_col_info': '加载数据后，数据列信息将显示在此处...',
        'page2_group_col_settings': '数据列设置',
        'page2_radio_custom_input': '自定义输入所有数据列',
        'page2_radio_quick_generate': '快速生成列配置',
        'page2_radio_group_file': '使用分组文件',
        'page2_group_custom_input': '自定义输入',
        'page2_custom_format_example': '格式示例：control=[file1_sample1,file1_sample2];test=[file2_sample1,file2_sample2]',
        'page2_custom_placeholder': '输入格式：condition_name=[column1,column2,...];...\n示例：control=[file1_Sample1,file1_Sample2];test=[file2_Sample1,file2_Sample2]',
        'page2_btn_submit_custom': '提交自定义配置',
        'page2_group_quick_generate': '快速生成',
        'page2_quick_desc': '使用快速生成配置列分组，可选择自动读取或自定义列设置。\n点击下方按钮打开完整配置页面。',
        'page2_btn_open_quick_config': '打开快速配置',
        'page2_quick_status_none': '尚未配置',
        'page2_btn_submit_quick': '提交快速配置',
        'page2_group_group_file': '分组文件配置',
        'page2_group_file_note': '导入分组文件（CSV/Excel，包含两列：列名和组名）',
        'page2_placeholder_group_file': '选择分组配置文件...',
        'page2_btn_submit_group_file': '提交分组文件配置',
        'page2_placeholder_group_preview': '加载后分组文件预览将显示在此处...',
        'page2_label_contrast': '对比设置：',
        'page2_group_contrast': '对比设置',
        'page2_label_comparison_mode': '对比模式：',
        'page2_mode_two_group': '两组对比',
        'page2_mode_multi_group': '多组对比',
        'page2_label_test_group': '实验组：',
        'page2_label_control_group': '对照组：',
        'page2_label_test_groups_multi': '实验组（勾选后与对照组比较）：',
        'page2_group_test_method': '统计检验方法',
        'page2_label_select_method': '选择检验方法：',
        'page2_label_select_test_method': '选择检验方法：',
        'page2_label_omnibus_test': '总体检验：',
        'page2_checkbox_posthoc': '执行事后检验',
        'page2_label_posthoc_test': '事后检验：',
        'page2_separator_parametric': '── 参数检验 ──',
        'page2_separator_nonparametric': '── 非参数检验 ──',
        'page2_method_deseq2': 'PyDESeq2（推荐用于原始计数数据）',
        'page2_method_deseq2_r': 'R DESeq2（Bioconductor；原始计数数据）',
        'page2_separator_r_bioconductor': '── R / Bioconductor ──',
        'page2_checkbox_deseq2_lfc_shrinkage': '使用自适应 MAP 收缩 log2FC',
        'page2_note_deseq2_lfc_shrinkage': '使用 PyDESeq2 重尾自适应 MAP 先验，并非调用外部 R apeglm。启用后，保存结果中的 log2fc 为收缩值；Wald pvalue 和 padj 仍来自未收缩拟合。',
        'page2_method_limma': 'Limma-style（推荐用于标准化数据）',
        'page2_checkbox_limma_lfc_shrinkage': '应用 predFCm-style 经验贝叶斯收缩 log2FC',
        'page2_note_limma_lfc_shrinkage': '在 eBayes 方差调节后应用高斯预测经验贝叶斯收缩。启用后，保存结果中的 log2fc 为收缩值；moderated t、pvalue 和 padj 仍来自未收缩的 OLS 系数。',
        'page2_method_ttest_ind': '独立样本T检验',
        'page2_method_ttest_paired': '配对样本T检验',
        'page2_method_anova': '单因素方差分析',
        'page2_method_welch_anova': "Welch's ANOVA",
        'page2_method_kruskal_wallis': 'Kruskal-Wallis',
        'page2_label_p_adjust_method': '总体 p 值校正：',
        'page2_label_two_group_p_adjust_method': 'p 值校正：',
        'page2_adjust_bh': 'Benjamini-Hochberg（BH）',
        'page2_adjust_by': 'Benjamini-Yekutieli（BY）',
        'page2_group_fisher': '分层 Fisher 合并（可选）',
        'page2_checkbox_fisher': '各分层独立运行当前方法，再用 Fisher 法合并 p 值',
        'page2_label_fisher_method': 'p 值组合方法：',
        'page2_fisher_method_none': '不组合分层',
        'page2_fisher_method_fisher': 'Fisher 法',
        'page2_label_fisher_strata': '分层列：',
        'page2_note_fisher': '请加载包含“样本、分组、分层”列的分组设计文件。至少需要 2 个分层，且每个分层内每个入选组至少有 2 个样本。',
        'page2_method_tukey': 'Tukey HSD',
        'page2_method_games_howell': 'Games-Howell',
        'page2_method_dunn': "Dunn's Test",
        'page2_method_bonferroni': 'Bonferroni',
        'page2_method_mannwhitney': 'Mann-Whitney U检验',
        'page2_method_wilcoxon': '配对样本Wilcoxon检验',
        'page2_method_kruskal': 'Kruskal-Wallis检验',
        'page2_group_batch': '批次校正（可选）',
        'page2_checkbox_enable_batch': '启用批次校正',
        'page2_label_batch_method': '批次校正方法：',
        'page2_batch_method_design': '模型设计（DESeq2批次因子）',
        'page2_batch_method_pycombat': 'pyComBat（标准化/log2矩阵）',
        'page2_batch_import_note': '可导入“样本—批次”元数据表，或选择多个数据矩阵（每个文件作为一个批次）。导入结果会回填到下方并可继续编辑。',
        'page2_batch_file_placeholder': '选择批次元数据文件，或选择多个分批次数据文件……',
        'page2_btn_browse_batch_files': '浏览文件……',
        'page2_batch_preview_placeholder': '导入的批次分配将在此预览……',
        'page2_batch_note': '也可手动输入批次信息（与上述生物学分组不同）：\n格式：batch1=[file1_col1,file1_col2];batch2=[file2_col1,file2_col2]',
        'page2_batch_placeholder': '示例：batch1=[file1_Sample1,file1_Sample2];batch2=[file2_Sample1,file2_Sample2]\n每个批次应包含来自不同条件的样本（使用带文件名前缀的新列名）',
        'page2_btn_calculate': '计算p值',
        'page2_save_option_all': '保存全部结果',
        'page2_save_option_filter': '按阈值筛选结果',
        'page2_checkbox_significance_filter': 'P值',
        'page2_significance_metric_adjusted': '校正P值（padj/FDR）',
        'page2_significance_metric_nominal': '原始P值（pvalue）',
        'page2_label_significance_threshold': '阈值：',
        'page2_checkbox_log2fc_filter': '|log2FC|',
        'page2_checkbox_base_mean_filter': 'baseMean',
        'page2_base_mean_filter_tooltip': '保留 baseMean 大于或等于阈值的结果。DESeq2 的 baseMean 是拟合模型中全部样本的标准化计数均值。此项仅筛选最终结果，不重新拟合模型或计算 P/FDR。',
        'page2_label_filter_operator': '>',
        'page2_label_padj_threshold': 'padj阈值：',
        'page2_placeholder_padj': 'p值阈值',
        'page2_label_log2fc_threshold': '|log2FC| >',
        'page2_placeholder_log2fc': 'log2FC阈值',
        'page2_btn_save_pvalue': '保存p值结果',
        'page2_group_results': 'p值计算结果',
        'page2_placeholder_results': '计算结果将显示在此处，保存时可设置阈值筛选padj值...',
        'page2_msg_select_file': '请先选择数据文件',
        'page2_dialog_select_group_file': '选择分组配置文件',
        'page2_msg_load_group_first': '请先加载分组文件',

        # ===== Page 3: 基因列表查询 =====
        'page3_title': '基因列表疾病与通路查询',
        'page3_instruction': '请上传包含基因名称的CSV或Excel文件，然后按需要运行疾病查询或通路查询。\n文件要求：单列基因数据，第一行为表头。',
        'page3_group_upload': '上传基因列表文件',
        'page3_label_species': '物种：',
        'page3_label_gene_file': '基因列表文件：',
        'page3_label_disease_filter': '疾病名称过滤：',
        'page3_placeholder_disease_filter': '留空查询所有疾病，输入内容可过滤包含该疾病的基因，并可额外搜索可能的关联疾病',
        'page3_note_format': '注意：文件数据第一列必须是基因名称，可包含多个基因名。第一行为表头。支持CSV和Excel格式。',
        'page3_example_format': '文件格式示例：\nGene_Name\nTP53\nAPP\nBRCA1\n...',
        'page3_group_disease_query': '疾病查询',
        'page3_btn_query_diseases': '查询疾病',
        'page3_group_disease_selection': '疾病选择（查询完成后显示）',
        'page3_checkbox_select_all': '全选/取消全选',
        'page3_group_results': '查询结果',
        'page3_placeholder_results': '查询结果将显示在此处...',
        'page3_group_pathway_query': '基因通路查询',
        'page3_label_pathway_analysis': '通路分析：',
        'page3_kegg_resource': 'KEGG',
        'page3_go_resource': 'GO',
        'page3_reactome_resource': 'Reactome',
        'page3_reactome_mode_bundled': '内置注释（V97）',
        'page3_reactome_mode_online': '官方在线富集',
        'page3_reactome_mode_online_native': '官方在线富集（原生物种）',
        'page3_reactome_mode_batch_native': '官方分批注释（原生物种；无全局P值/FDR）',
        'page3_reactome_mode_online_human': '官方在线富集（投射到 Human）',
        'page3_label_pathway_input_filter': '输入行：',
        'page3_checkbox_pathway_input_filter': '启用筛选',
        'page3_pathway_input_mode_adjusted': '按校正P值/FDR筛选',
        'page3_pathway_input_mode_nominal': '按原始P值筛选',
        'page3_pathway_input_mode_any_stratum': '任一分层原始P值',
        'page3_pathway_input_mode_top_n': '按指定列取前N项',
        'page3_pathway_input_column_auto': '自动选择列',
        'page3_pathway_input_threshold': '阈值：',
        'page3_pathway_input_top_n': '前N项：',
        'page3_label_pathway_filter': '通路筛选：',
        'page3_placeholder_pathway_filter': '留空查询全部通路；输入通路 ID、名称或 GO 术语时仅保留匹配通路',
        'page3_btn_query_pathways': '查询通路',
        'page3_label_metabolite_mapping': '代谢物映射 CSV/GMT：',
        'page3_placeholder_metabolite_mapping': '可选：特征到 KEGG Compound 的映射 CSV，或代谢物到通路的 CSV/GMT',
        'page3_pathway_tip': '提示：请先加载特征文件。KEGG、GO 和 Reactome 可独立勾选，默认全部启用；通路查询与疾病查询相互独立。',
        'page3_group_pathway_gene_mapping': '通路-基因映射信息',
        'page3_placeholder_pathway_mapping': '通路-基因映射结果将显示在此处...',
        'page3_group_go_annotation': 'GO注释信息',
        'page3_placeholder_go_annotation': 'GO注释结果将显示在此处...',
        'page3_group_reactome_annotation': 'Reactome 注释',
        'page3_placeholder_reactome_annotation': 'Reactome 通路注释结果将在查询后显示。',
        'page3_btn_save_pathway_results': '保存通路查询结果',
        'page3_btn_save_results': '保存结果',
        'page3_btn_save_network_data': '保存网络图数据',
        'page3_dialog_select_gene_file': '选择基因列表文件',
        'page3_msg_select_file': '请先选择基因列表文件',

        # ===== Page 4: 通路集分析 =====
        'page4_title': '通路集水平分析',
        'page4_instruction': '请上传完整统计/排序特征表和通路/基因集CSV/GMT文件。GSEA使用全部有效排序基因；ORA可选择原始P值或调整P/FDR，并可附加|log2FC|阈值。对于已经筛选好的基因列表，可关闭ORA基因筛选；若方向选择“全部”，必须提供更大的实验检测基因背景。',
        'page4_group_upload': '文件上传',
        'page4_label_data_file': '排序特征表：',
        'page4_label_gmt_file': '通路/基因集CSV/GMT文件：',
        'page4_btn_load_data': '加载数据',
        'page4_btn_load_gene_sets': '加载基因集',
        'page4_group_method': '分析方法选择',
        'page4_radio_gsea': 'GSEA分析',
        'page4_radio_gsva': 'GSVA分析',
        'page4_group_fdr': '结果阈值设置',
        'page4_group_ora_options': 'ORA前景与背景',
        'page4_ora_significance_col': 'ORA原始P值/调整P/FDR列：',
        'page4_ora_apply_filter': '按P/FDR及可选|log2FC|筛选基因',
        'page4_ora_threshold': '所选P/FDR <=：',
        'page4_ora_abs_log2fc': '|log2FC| >=：',
        'page4_ora_filter_note': '关闭筛选后将忽略P/FDR和|log2FC|阈值。将全部输入基因作为前景时，必须提供更大的自定义背景。',
        'page4_group_redundancy': '可选通路去冗余',
        'page4_label_threshold_metric': '阈值指标：',
        'page4_label_fdr': '阈值数值：',
        'page4_placeholder_fdr': '请输入阈值',
        'page4_fdr_default': '（默认值：{value}）',
        'page4_metric_fdr_le': 'FDR/q-value <=',
        'page4_metric_pval_le': 'p-value <=',
        'page4_metric_fwerp_le': 'FWER p-value <=',
        'page4_metric_abs_nes_ge': 'abs(NES) >=',
        'page4_metric_nes_ge': 'NES >=',
        'page4_metric_nes_le': 'NES <=',
        'page4_metric_abs_gsva_ge': 'abs(GSVA score) >=',
        'page4_metric_gsva_ge': 'GSVA score >=',
        'page4_metric_gsva_le': 'GSVA score <=',
        'page4_metric_hits_ge': '命中基因数 >=',
        'page4_group_control': '分析控制',
        'page4_btn_run_analysis': '运行分析',
        'page4_group_results': '分析结果',
        'page4_placeholder_results': '分析结果将显示在此处...',
        'page4_btn_save_results': '保存分析结果',
        'page4_btn_save_plotting_data': '保存绘图数据',
        'page4_dialog_select_data': '选择数据文件',
        'page4_dialog_select_gmt': '选择通路CSV/GMT文件',
        'page4_msg_select_data': '请先选择数据文件',
        'page4_msg_no_log2fc': '数据文件中未找到log2fc列\n请确保数据包含名为"log2fc"的列（不区分大小写）',

        # ===== Page 5: 可视化绘图 =====
        'page5_title': '可视化绘图',
        'page5_group_param': '参数设置',
        'vis_preview_example_note': '示例预览：例图只用于展示版式和大致效果，例图本身不支持元素拖动、文字修改、边界调整、平移或缩放。使用自己的数据生成图像后，才会进入可编辑结果图模式。',
        'vis_preview_editable_note': '可编辑结果图：这张图来自已加载数据，支持拖动图像元素、拖动图例/文字类标签、点击文字或图例后在底部调整字号、双击文字修改内容、拖动绘图区边界、按住 Shift 在坐标轴内平移，并可用鼠标滚轮缩放。',

        # Chart names
        'vis_volcano_plot': '火山图',
        'vis_heatmap': '热图',
        'vis_pca_plot': 'PCA图',
        'vis_omics_correlation_plot': '多组学相关图',
        'vis_multiomics_evidence_heatmap': '多组学证据热图',
        'vis_multiomics_priority_plot': '多组学优先级图',
        'vis_venn_plot': '韦恩图',
        'vis_upset_plot': 'UpSet图',
        'vis_network_chart': '网络图',
        'vis_bubble_plot': '气泡图',
        'vis_pathway_chart': '通路图',
        'vis_ridge_plot': '峰峦图',
        'vis_up_down_pathway': '上调下调通路图',
        'vis_chord_diagram': '弦表图',
        'vis_network_pathway': '网络通路图',
        'vis_box_plot': '箱线图',
        'vis_violin_plot': '小提琴图',
        'vis_chord_chart': '弦图',
        'vis_pie_chart': '饼图',
        'vis_line_chart': '折线图',
        'vis_bar_chart': '柱状图',
        'vis_figure_composer': '拼图编辑',

        # 火山图
        'vis_volcano_info': '数据来源：从差异分析页面导出的结果文件\n必需列：gene_name、log2fc，以及所选的 pvalue 或 padj 显著性列',
        'vis_volcano_placeholder': '差异分析结果文件（gene_name、pvalue/padj、log2fc）...',
        'vis_volcano_label_pvalue': 'P值阈值：',
        'vis_volcano_label_log2fc': 'Log2FC阈值：',
        'vis_volcano_label_method': '绘图方式：',
        'vis_volcano_method_default': '默认',
        'vis_volcano_method_specific': '特定基因火山图',
        'vis_volcano_method_topn': 'Top N 基因',
        'vis_volcano_label_n': 'N值：',
        'vis_volcano_label_regulation': '调控类型：',
        'vis_volcano_up': '上调',
        'vis_volcano_down': '下调',
        'vis_volcano_both': '两者',
        'vis_volcano_label_up_color': '上调颜色：',
        'vis_volcano_label_down_color': '下调颜色：',
        'vis_volcano_label_ns_color': '不显著颜色：',
        'vis_volcano_checkbox_padj_zero': '包含padj=0的基因',
        'vis_volcano_label_specific_genes': '特定基因（逗号分隔）：',
        'vis_volcano_placeholder_genes': '请输入基因名称，用逗号分隔',
        'vis_volcano_btn_draw': '绘制火山图',

        # 热图
        'vis_heatmap_info': '数据来源：原始基因表达数据文件\n格式要求：第一列为基因名称GeneID，其他列为不同样本/组的表达值，数据将进行Z-score标准化',
        'vis_heatmap_placeholder': '原始表达数据文件（第一列基因名称GeneID，其他列为样本表达值）...',
        'vis_heatmap_label_display': '显示方式：',
        'vis_heatmap_display_all': '默认（所有基因）',
        'vis_heatmap_display_specific': '特定基因',
        'vis_heatmap_display_topn': 'Top N 差异基因',
        'vis_heatmap_label_zscore': 'Z-score范围：',
        'vis_heatmap_label_specific_genes': '特定基因（逗号分隔）：',
        'vis_heatmap_placeholder_genes': '请输入基因名称，用逗号分隔',
        'vis_heatmap_label_import_config': '导入分组配置：',
        'vis_heatmap_placeholder_config': 'CSV/Excel：第一列=样本名，第二列=组名',
        'vis_heatmap_label_group1': '第一组（对照组）：',
        'vis_heatmap_label_group2': '第二组（实验组）：',
        'vis_heatmap_label_colorbar': '色条：',
        'vis_heatmap_btn_draw': '绘制热图',

        # PCA图
        'vis_pca_info': '数据来源：Data Matrix Analysis 通过 From Cache 读取 Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv\n必需列：sample、group、PC1、PC2；可选列：PC3 和 PC 方差解释比例列',

        # Omics Correlation Plot
        'vis_omics_correlation_info': '数据来源：AI 或 Data Matrix Analysis 通过 From Cache 读取 Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv\n必需列：log2fc_x、log2fc_y、omics_pair；可选列：feature_name、direction_pair。也支持包含 feature_key、omics_type、log2fc 的标准化长表。',
        'vis_multiomics_evidence_heatmap_info': '数据来源：AI 的 multiomics_evidence_matrix.csv 或 Data Matrix Analysis 的 *_raw_multiomics_evidence_matrix.csv，可通过 From Cache 读取\n必需列：representative_feature 或 feature_key，以及各组学层的 *_log2fc 列；可选 *_significant 列会在显著/候选证据格中标记 *。',
        'vis_multiomics_priority_plot_info': '数据来源：AI 的 multiomics_integrated_candidates.csv 或 Data Matrix Analysis 的 *_raw_multiomics_integrated_candidates.csv，可通过 From Cache 读取\n推荐列：representative_feature 或 feature_key、candidate_omics_count、significant_omics_count、combined_rank_score、priority_class 和 direction_consistency。',

        # 韦恩图
        'vis_venn_info': '数据来源：From Cache 中的 feature 列表 CSV/TXT/XLSX，或手动粘贴列表\n支持格式：集合宽表、item/set 长表，或手动列表。软件会自动识别所有非空集合。简单 2-3 组会画真实韦恩圆；4 组及以上、子集/嵌套、完全相同或互不相交的集合会自动改成精确交集矩阵，避免圆面积误导。交集很多时建议使用 UpSet 图。',

        # 网络图
        'vis_network_info': '数据来源：从"基因列表查询"页面导出的结果文件\n文件：基因-疾病关联数据（基因名、疾病、分数列）\n网络特征：疾病排列在外围，连接数多的基因居中，虚线表示STRING互作',
        'vis_network_label_gene_disease': '基因-疾病数据：',
        'vis_network_placeholder': '基因列表查询导出文件（基因名、疾病、分数）...',
        'vis_network_label_topn': '显示基因数量：',
        'vis_network_label_score': '分数阈值：',
        'vis_network_label_min_degree': '最小度数：',
        'vis_network_label_gene_node': '基因节点：',
        'vis_network_label_disease_node': '疾病节点：',
        'vis_network_label_dg_edge': '疾病-基因边：',
        'vis_network_label_gg_edge': '基因-基因边：',
        'vis_network_cytoscape_group': 'Cytoscape API 导出（可选）',
        'vis_network_use_cytoscape': '如果可用，使用 Cytoscape/CyREST API',
        'vis_network_cytoscape_url_label': 'CyREST 地址：',
        'vis_network_cytoscape_status': '仅用于功能网络边表。若 Cytoscape/CyREST 不可访问，软件会保存本地高清图和 XGMML 文件。',
        'vis_network_btn_draw': '绘制网络图',

        # 气泡图
        'vis_bubble_info': '数据来源：从"通路集分析"页面导出的GSEA分析结果文件\n必需列：Term（通路名）、NES（富集分数）、FDR q-val/fdr（校正p值），可选Genes列',
        'vis_bubble_placeholder': '通路集分析导出的GSEA结果文件（Term、NES、FDR q-val列）...',
        'vis_bubble_label_topn': '显示通路数量：',
        'vis_bubble_label_fdr': 'FDR阈值：',
        'vis_bubble_label_nes': 'NES阈值：',
        'vis_bubble_btn_draw': '绘制气泡图',

        # 通路图
        'vis_pathway_info': '数据来源：从"基因列表查询"页面保存的通路查询结果（GMT文件）\n格式要求：GMT文件或包含gene_name和pathway列的CSV/Excel文件',
        'vis_pathway_placeholder': '通路查询导出的GMT文件或gene_name、pathway列文件...',
        'vis_pathway_label_topn': '显示通路数量：',
        'vis_pathway_label_mingenes': '最少基因数：',
        'vis_pathway_checkbox_go_split': '按BP/CC/MF分类显示GO',
        'vis_pathway_btn_draw': '绘制通路图',

        # 峰峦图
        'vis_ridge_info': '数据来源：从"通路集分析"页面导出的GSEA结果文件和从"p值计算"页面导出的结果文件\nGSEA数据必需列：Term（通路名）、NES（标准化富集分数）\np值数据必需列：gene_name、padj（校正p值）、log2fc（差异表达值）',
        'vis_ridge_label_gsea_file': 'GSEA文件：',
        'vis_ridge_placeholder_gsea': 'GSEA结果文件（Term、NES）...',
        'vis_ridge_label_pvalue_file': 'p值文件：',
        'vis_ridge_placeholder_pvalue': 'p值结果文件（gene_name、padj、log2fc）...',
        'vis_ridge_label_topn': '显示通路数量：',
        'vis_ridge_label_pvalue_threshold': 'P值阈值：',
        'vis_ridge_label_log2fc_threshold': 'Log2FC阈值：',
        'vis_ridge_btn_draw': '绘制峰峦图',

        # 上调下调通路图
        'vis_updown_info': '数据来源：从"基因列表查询"页面保存的通路查询结果（GMT文件）和从"原始数据分析"页面导出的p值结果文件\nGMT文件格式要求：包含gene_name和pathway列的CSV/Excel文件或GMT文件\np值文件格式要求：包含gene_name和log2fc列，用于确定基因的上调/下调方向',
        'vis_updown_label_gmt': 'GMT文件：',
        'vis_updown_placeholder_gmt': '通路查询GMT文件或gene_name、pathway列文件...',
        'vis_updown_label_pvalue': 'p值文件：',
        'vis_updown_placeholder_pvalue': 'p值结果文件（gene_name、log2fc）...',
        'vis_updown_label_topn': '显示通路数量：',
        'vis_updown_label_mingenes': '最少基因数：',
        'vis_updown_btn_draw': '绘制上调下调通路图',

        # 弦表图 (Chord Diagram)
        'vis_chord_info': '数据来源：从"基因列表查询"或通路集分析页面保存的基因-通路关系表\n格式要求：优先使用包含gene_name和pathway列的CSV/Excel文件，也支持GMT文件',
        'vis_chord_label_gp_file': '基因-通路文件：',
        'vis_chord_placeholder_gp': 'CSV基因-通路关系表（gene_name、pathway），或GMT文件...',
        'vis_chord_label_gsea_file': 'GSEA文件：',
        'vis_chord_placeholder_gsea': 'GSEA结果文件（Term、NES、pvalue）...',
        'vis_chord_label_expr_file': '表达数据文件：',
        'vis_chord_placeholder_expr': '基因表达数据文件（gene_name、log2fc）...',
        'vis_chord_label_topn': '显示通路数量：',
        'vis_chord_label_up_color': '上调颜色：',
        'vis_chord_label_down_color': '下调颜色：',
        'vis_chord_label_pathway_up': '通路上调颜色：',
        'vis_chord_label_pathway_down': '通路下调颜色：',
        'vis_chord_btn_draw': '绘制弦表图',

        # 网络通路图
        'vis_np_info': '数据来源：从"通路集分析"页面导出的结果文件或GMT基因通路关联文件\n格式要求：GMT文件或包含gene_name和pathway列的CSV/Excel文件\n网络通路图特征：通路以圆圈表示，大小基于基因数量，连线表示共享基因，连接多的通路居中',
        'vis_np_placeholder': '通路查询导出GMT文件或gene_name、pathway列文件...',
        'vis_np_label_topn': '显示通路数量：',
        'vis_np_label_mingenes': '最少基因数：',
        'vis_np_label_min_common': '最少共有基因：',
        'vis_np_label_node_color': '节点颜色：',
        'vis_np_label_edge_color': '边颜色：',
        'vis_np_btn_draw': '绘制网络通路图',

        # 箱线图
        'vis_box_info': '数据来源：表达量/丰度矩阵和分组设计\n格式要求：第一列为基因/特征名，其余列为样本值；程序会读取或计算所选基因的padj并写在图中。',
        'vis_box_placeholder': '原始数据文件（第一列为基因名称，后跟样本）...',
        'vis_box_label_groups': '组数量：',
        'vis_box_label_import_config': '导入分组配置：',
        'vis_box_placeholder_config': 'CSV/Excel：第一列=样本名，第二列=组名',
        'vis_box_label_select_gene': '选择基因：',
        'vis_box_label_colors': '组颜色：',
        'vis_box_btn_draw': '绘制箱线图',

        # 小提琴图
        'vis_violin_info': '数据来源：表达量/丰度矩阵和分组设计\n格式要求：第一列为基因/特征名，其余列为样本值；程序会读取或计算所选基因的padj并写在图中。',
        'vis_violin_placeholder': '原始数据文件...',
        'vis_violin_label_groups': '组数量：',
        'vis_violin_label_import_config': '导入分组配置：',
        'vis_violin_placeholder_config': 'CSV/Excel：第一列=样本名，第二列=组名',
        'vis_violin_label_select_gene': '选择基因：',
        'vis_violin_label_colors': '组颜色：',
        'vis_violin_btn_draw': '绘制小提琴图',

        # 弦图
        'vis_cc_info': '数据来源：从"通路集分析"页面导出的GMT文件或基因-通路关联文件\n格式要求：GMT文件（pathway_name\\t描述\\tgene1\\tgene2\\t...）\n弦图特征：通路以弧形扇区显示，连线表示通路之间共享的基因',
        'vis_cc_placeholder': 'GMT文件，包含通路-基因关联...',
        'vis_cc_label_pathway_count': '通路数量：',
        'vis_cc_label_max_genes': '每通路最大基因数：',
        'vis_cc_label_transparency': '透明度：',
        'vis_cc_label_colors': '分类颜色：',
        'vis_cc_btn_draw': '绘制弦图',

        # 饼图
        'vis_pie_info': '数据来源：包含名称和数值列的CSV/Excel文件\n格式：第一列=分类名称，第二列=数值',
        'vis_pie_placeholder': '包含名称和数值列的CSV/Excel文件...',
        'vis_pie_label_colors': '分类颜色：',
        'vis_pie_color_hint': '加载数据后自动检测分类',
        'vis_pie_btn_draw': '绘制饼图',

        # 折线图
        'vis_line_info': '数据来源：包含名称和数值列的CSV/Excel文件\n格式：第一列=名称（X轴），第二列=数值（Y轴）',
        'vis_line_placeholder': '包含名称和数值列的CSV/Excel文件...',
        'vis_line_checkbox_show_points': '显示数据点',
        'vis_line_label_colors': '折线颜色：',
        'vis_line_btn_draw': '绘制折线图',

        # 柱状图
        'vis_bar_info': '数据来源：包含名称和数值列的CSV/Excel文件\n格式：第一列=名称（分类），第二列=数值',
        'vis_bar_placeholder': '包含名称和数值列的CSV/Excel文件...',
        'vis_bar_checkbox_show_values': '显示数值标签',
        'vis_bar_label_orientation': '方向：',
        'vis_bar_vertical': '垂直',
        'vis_bar_horizontal': '水平',
        'vis_bar_label_colors': '柱形颜色：',
        'vis_bar_btn_draw': '绘制柱状图',

        # ===== 通用颜色标签 =====
        'color_up_regulated': '上调颜色：',
        'color_down_regulated': '下调颜色：',

        # ===== 右键菜单 =====
        'menu_open': '\U0001f4c2 打开',
        'menu_view_info': '\U0001f50d 查看信息',
        'menu_move_to_files': '\U0001f4c1 移动到文件',
        'menu_rename': '\u270f\ufe0f 重命名',
        'menu_delete': '\U0001f5d1\ufe0f 删除',

        # ===== ImageDisplayWindow =====
        'img_window_title': '图片显示',
        'img_save_filter': 'PDF文件 (*.pdf);;PNG文件 (*.png);;JPEG文件 (*.jpg *.jpeg);;SVG文件 (*.svg);;所有文件 (*)',

        # ===== Format hint =====
        'format_hint_tooltip': '点击查看文件格式',

        # ===== Font Size ComboBox =====
        'font_size_small': '小',
        'font_size_medium': '中',
        'font_size_large': '大',

        # ===== Language ComboBox =====
        'lang_english': '英文',
        'lang_chinese': '中文',

        # ===== 颜色工具提示 =====
        'tooltip_click_select_color': '点击选择颜色',

        # ===== QMessageBox 动态文本 =====
        'msg_image_saved_to': '图片已保存至：{path}',
        'msg_error_saving_image': '保存图片失败：\n{error}',
        'msg_enter_gene_name': '请输入基因名称',
        'msg_invalid_gene_name': '无效的基因名称，请输入有效的基因名',
        'msg_no_results_to_save': '没有可保存的结果',
        'msg_excel_requires_pandas': '保存Excel文件需要安装pandas库',
        'msg_results_saved_to': '结果已保存至：{path}',
        'msg_error_saving_file': '保存文件出错：\n{error}',
        'msg_no_cache_rows_match_filter': '没有行符合当前保存/筛选设置。',
        'msg_no_cache_table_built': '无法从当前结果生成可缓存的标准结果表。',
        'msg_generated_files_list': '已生成文件：',
        'msg_additional_saved_analysis_files': '已按结果文件夹结构整理分析和多组学整合结果文件：',
        'msg_load_group_first': '请先加载分组文件',
        'msg_group_config_applied': '分组文件配置已应用。\n分组：{groups}',
        'msg_failed_apply_group': '应用分组文件配置失败：\n{error}',
        'msg_select_data_file': '请先选择数据文件',
        'msg_unsupported_format': '不支持的文件格式：{path}',
        'msg_data_loaded_success': '数据加载成功，包含 {genes} 个基因和 {cols} 列数据（加上GeneID列）',
        'msg_file_not_found': '文件未找到：{path}',
        'msg_cannot_open_file': '无法打开文件：{error}',
        'msg_file_already_exists': '名为"{name}"的文件已存在。',
        'msg_failed_rename': '重命名文件失败：\n{error}',
        'msg_confirm_delete': '确认删除',
        'msg_confirm_delete_text': '确定要从缓存中移除"{name}"吗？',
        'msg_failed_delete': '删除文件失败：\n{error}',
        'msg_no_cache_files': '没有可用的缓存文件。\n请先通过 From local 加载文件。',
        'msg_unsupported_file_format': '不支持的文件格式，请使用CSV、TXT或Excel格式',
        'msg_data_min_2_cols': '数据文件必须至少包含2列：基因名和log2fc',
        'msg_no_log2fc_column': '未找到可用于排序的列\n请添加log2fc、rank_score、signed_rank_score或类似带方向的排序列',
        'msg_data_file_not_exist': '选择的数据文件不存在',
        'msg_error_loading_data': '加载数据文件出错：\n{error}',
        'msg_select_gmt_file': '请先选择通路CSV/GMT文件',
        'msg_gmt_file_not_exist': '选择的通路CSV/GMT文件不存在',
        'msg_cannot_read_encoding': '无法读取文件，请检查文件编码',
        'msg_load_data_first': '请先加载数据文件',
        'msg_load_gmt_first': '请先加载通路CSV/GMT文件',
        'msg_load_process_data_first': '请先加载并处理数据文件',
        'msg_invalid_fdr': '无效的FDR阈值输入：{error}\n将使用默认值0.25',
        'msg_invalid_threshold': '无效的阈值输入：{error}',
        'msg_threshold_probability_range': '概率类阈值必须在 0 到 1 之间。',
        'msg_threshold_count_range': '数量类阈值必须大于或等于 0。',
        'msg_analysis_failed': '运行{method}分析出错：\n{error}',
        'msg_no_gsea_results': '没有GSEA分析结果可保存',
        'msg_analysis_saved_to': '分析结果已保存至：{path}',
        'msg_error_reading_gene_file': '读取基因文件出错：\n{error}',
        'msg_gene_list_loaded_file': '已加载基因列表文件：{file}',
        'msg_gene_list_loaded_count': '已加载基因：{count} 个唯一基因',
        'msg_gene_list_loaded_status': '已从 {file} 加载 {count} 个基因',
        'msg_click_load_data_gene_list': '请选择基因列表文件后点击“加载数据”。',
        'msg_select_file_first': '请先选择文件。',
        'msg_no_load_data_handler': '没有为 {plot_type} 定义“加载数据”处理逻辑。',
        'msg_visualization_input_loaded': '已加载可视化输入：{summary}',
        'msg_add_files_first': '请先添加{description}。',
        'msg_files_loaded_failed': '已加载 {loaded} 个文件，失败 {failed} 个：\n{files}',
        'msg_files_loaded_status': '已加载 {loaded} 个{description}。',
        'msg_multi_group_input_loaded': '已加载 {group} 的{field}：{file}{shape}',
        'msg_add_two_complete_groups': '请至少添加两个完整分组后再进行比较。',
        'msg_select_group_config_file_first': '请先选择分组配置文件。',
        'msg_add_data_files_first': '请先添加数据文件。',
        'dialog_assign_group_config': '分配分组配置',
        'prompt_select_config_data_file': '请选择这个分组配置对应的数据文件：',
        'label_group': '分组',
        'vis_field_data_file': '数据文件',
        'vis_field_gene_set_file': '基因集文件',
        'vis_field_gsea_file': 'GSEA 文件',
        'vis_field_pvalue_file': 'p-value 文件',
        'vis_desc_selected_files': '已选择文件',
        'vis_desc_volcano_files': '火山图文件',
        'vis_desc_heatmap_files': '热图文件',
        'vis_desc_network_files': '网络图文件',
        'vis_desc_bubble_files': '气泡图文件',
        'vis_desc_ridge_gsea_files': '峰峦图 GSEA 文件',
        'vis_desc_ridge_pvalue_files': '峰峦图 p-value 文件',
        'vis_desc_comparison_files': '比较文件',
        'btn_cache_short': '缓存',
        'dialog_info': '提示',
        'msg_select_cached_file': '请选择一个缓存文件：',
        'msg_no_groups_yet': '还没有分组。请至少添加两个分组后再比较。',
        'tooltip_group_color': '分组颜色',
        'tooltip_gene_color': '基因颜色',
        'tooltip_disease_color': '疾病颜色',
        'placeholder_group_name': '分组名称',
        'placeholder_click_select': '点击 ... 选择',
        'msg_not_selected': '未选择',
        'dlg_select_multi_group_field_file': '选择{field}',
        'dlg_select_dataset_file': '选择数据文件',
        'dlg_select_gsea_result_file': '选择 GSEA 结果文件',
        'dlg_select_pvalue_result_file': '选择 p-value 结果文件',
        'dlg_select_gsea_file': '选择 GSEA 文件',
        'dlg_select_pvalue_file': '选择 p-value 文件',
        'dlg_select_gsea_from_cache': '从缓存选择 GSEA 文件',
        'dlg_select_pvalue_from_cache': '从缓存选择 p-value 文件',
        'dlg_select_group_config_file': '选择分组配置文件',
        'vis_field_group_config_file': '分组配置文件',
        'label_shared_overlap': '共享/重叠：',
        'label_expression_file': '表达文件',
        'tooltip_heatmap_data_config_pending': '数据：{data}\n分组配置：未分配',
        'tooltip_heatmap_data_config_assigned': '数据：{data}\n分组配置：{config}',
        'msg_no_cache_directory': '未找到缓存目录。',
        'msg_failed_load_file': '加载失败：{file}',
        'msg_failed_load_file_detail': '加载 {file} 失败：{error}',
        'msg_add_one_figure_file': '请至少添加一个图像文件。',
        'msg_figure_load_failed': '图像加载失败',
        'msg_multi_group_network_requires': '多组网络图至少需要 2 个数据集。\n请继续添加文件。',
        'msg_multi_group_heatmap_requires': '多组热图至少需要 2 个数据集。\n请继续添加文件。',
        'msg_file_missing_required_columns': "文件“{file}”缺少必需列：{columns}。",
        'msg_group_missing_required_columns': '{group} 的数据必须包含列：{columns}。',
        'msg_group_file_missing_required_columns': '{group} 的{file_type}必须包含列：{columns}。',
        'msg_need_two_valid_datasets': '至少需要 2 个有效数据集。',
        'msg_need_two_valid_pathway_groups': '至少需要两个有效的通路图分组。',
        'msg_need_two_valid_updown_groups': '至少需要两个有效的上下调通路分组。',
        'msg_need_two_valid_chord_groups': '至少需要两个有效的弦图分组。',
        'msg_need_two_valid_network_pathway_groups': '至少需要两个有效的网络通路图分组。',
        'msg_need_two_valid_chord_chart_groups': '至少需要两个有效的 Chord Chart 分组。',
        'msg_need_two_valid_pie_groups': '至少需要两个有效的饼图分组。',
        'msg_need_two_valid_line_groups': '至少需要两个有效的折线图分组。',
        'msg_need_two_valid_bar_groups': '至少需要两个有效的柱状图分组。',
        'msg_no_valid_datasets_loaded': '没有加载到有效数据集。',
        'msg_multi_group_network_failed': '多组网络图生成失败。',
        'msg_multi_group_network_error': '多组网络图出错：\n{error}',
        'msg_multi_group_bubble_failed': '多组气泡图生成失败。',
        'msg_multi_group_bubble_error': '多组气泡图出错：\n{error}',
        'msg_multi_group_heatmap_error': '多组热图生成失败：\n{error}',
        'msg_multi_group_ridge_error': '多组峰峦图生成失败：\n{error}',
        'msg_ridge_plot_failed_detail': '峰峦图生成失败：\n{error}',
        'title_multi_group_heatmap': '多组热图',
        'msg_multi_group_not_supported': '暂不支持“{chart}”的多组比较。\n当前支持：火山图、热图、网络图、气泡图、峰峦图、通路图、上下调通路图、弦图、网络通路图、Chord Chart、饼图、折线图、柱状图。',
        'msg_add_two_datasets_comparison': '请至少添加 2 个用于比较的数据集。',
        'msg_add_two_valid_datasets_comparison': '请至少添加 2 个有效数据集后再比较。',
        'msg_failed_generate_plot_check_format': '图像生成失败，请检查数据格式。',
        'msg_plot_error': '绘图错误',
        'msg_failed_create_comparison_plot': '创建比较图失败：\n{error}',
        'msg_config_assigned_summary': '分组配置已分配给：{selected}\n发现分组：{groups}\n总样本数：{count}',
        'msg_config_need_2_cols_short': '配置文件至少需要 2 列（sample, group）。',
        'msg_could_not_parse_config': '无法解析配置文件：{error}',
        'msg_select_venn_file_or_manual': '请先选择韦恩图数据文件，或切换到手动文本模式。',
        'msg_venn_file_empty': '选择的韦恩图数据文件为空，或无法加载。',
        'msg_venn_requires_two_auto_sets': '韦恩图至少需要自动检测到两个非空集合。请使用宽格式集合表或长格式 item/set 成员表。',
        'msg_venn_requires_two_sets': '韦恩图至少需要两个非空集合。',
        'msg_pca_generation_failed': 'PCA 图生成失败。',
        'msg_multiomics_evidence_heatmap_failed': '多组学证据热图生成失败。',
        'msg_multiomics_priority_plot_failed': '多组学优先级图生成失败。',
        'msg_omics_correlation_plot_failed': '多组学相关图生成失败。',
        'msg_venn_generation_failed': '韦恩图生成失败。',
        'msg_upset_generation_failed': 'UpSet 图生成失败。',
        'msg_categories_detected': '检测到 {count} 个类别',
        'tooltip_line_color': '折线 {index} 颜色',
        'tooltip_bar_color': '柱子 {index} 颜色',
        'msg_error_during_query': '查询过程中出错：\n{error}',
        'msg_no_results_save': '没有可保存的结果',
        'msg_select_disease_or_gene': '请至少选择一个疾病或关联基因',
        'msg_no_chart_to_save': '没有可保存的图表。',
        'msg_chart_saved_to': '图表已保存至：\n{path}',
        'msg_failed_save_chart': '保存图表失败：\n{error}',
        'msg_data_must_contain_padj_log2fc': '数据必须包含padj和log2fc列',
        'msg_data_must_contain_significance_log2fc': '按当前显著性指标绘图时，数据必须包含 {significance_col} 和 log2fc 列。',
        'msg_enter_gene_names': '请输入基因名称',
        'msg_volcano_generation_failed': '火山图生成失败',
        'msg_draw_failed': '绘图失败',
        'msg_failed_draw_volcano': '绘制火山图失败：{error}',
        'msg_select_gene_disease_file': '请先选择基因-疾病数据文件',
        'msg_data_must_contain_gene_disease': '数据必须包含Gene name/gene_name和Disease/disease列',
        'msg_network_generation_failed': '网络图生成失败',
        'msg_failed_draw_network': '绘制网络图失败：{error}',
        'msg_data_min_2_cols_heatmap': '数据至少需要两列：基因名和样本数据',
        'msg_select_group1_cols': '请选择第一组（对照组）的列',
        'msg_select_group2_cols': '请选择第二组（实验组）的列',
        'msg_cols_not_exist': '以下列在数据中不存在：{cols}',
        'msg_no_numeric_data': '所选列中未找到数值数据',
        'msg_genes_not_found': '数据中未找到任何指定的基因',
        'msg_heatmap_generation_failed': '热图生成失败',
        'msg_failed_draw_heatmap': '生成热图失败：{error}',
        'msg_data_must_contain_nes': '数据必须包含NES列',
        'msg_data_must_contain_term': '数据必须包含Term列',
        'msg_data_must_contain_fdr': '数据必须包含FDR相关列（FDR q-val、FDR、fdr）',
        'msg_bubble_generation_failed': '气泡图生成失败，可能没有符合条件的通路',
        'msg_failed_draw_bubble': '绘制气泡图失败：{error}',
        'msg_query_failed': '查询失败',
        'msg_plot_failed': '绘图失败',
        'msg_drawing_failed': '绘图失败',
        'msg_input_error': '输入错误',
        'msg_data_format_error': '数据格式错误',
        'msg_source_file_not_found': '源文件未找到：\n{path}',
        'msg_failed_copy_file': '复制文件失败：\n{error}',

        # ===== Quick Config / Data Loading 消息 =====
        'msg_data_loaded_single': '数据加载成功，包含 {genes} 个基因和 {cols} 列数据（加上GeneID列）',
        'msg_data_loaded_merged': '成功合并 {count} 个文件！\n共 {genes} 个基因和 {cols} 列数据（加上GeneID列）',
        'msg_loading_failed': '加载失败',
        'msg_error_loading_file': '加载文件出错：\n{error}',
        'msg_enter_prefix': '请至少输入一个前缀',
        'msg_invalid_range_format': "前缀 '{prefix}' 的范围格式 '{range}' 无效。\n请使用如 1-3 的格式",
        'msg_invalid_column_numbers': "前缀 '{prefix}' 的列号 '{range}' 无效。\n请使用逗号分隔的数字",
        'msg_column_not_exist': "列 '{col}' 在数据中不存在。\n可用列：{available}",
        'msg_configure_2_groups': '请至少配置2个组',
        'msg_config_applied': '配置已应用！\n\n已配置 {count} 个组：\n{info}\n\n现在可以选择实验组和对照组进行p值计算。',
        'msg_failed_apply_config': '应用配置失败：\n{error}',
        'msg_enter_condition_config': '请输入条件配置',
        'msg_column_not_exist_title': '列不存在',
        'msg_columns_not_exist_detail': '以下列在数据中不存在：\n{detail}',
        'msg_condition_config_success': '条件配置成功！请选择实验组和对照组进行p值计算。',
        'msg_condition_format_error': '条件配置格式错误：\n{error}',
        'msg_config_applied_status': '配置已应用：{info}',

        # ===== Save Success 消息 =====
        'msg_save_successful': '保存成功',
        'msg_pvalue_saved': '{message}',
        'msg_network_saved': '网络图数据已保存至：{path}\n共保存 {count} 条基因-疾病关联记录',
        'msg_bubble_saved': '气泡图数据已保存至：{path}\n共保存 {count} 条通路记录\n数据格式：Term、NES、FDR q-val、Genes',

        # ===== 其他动态文本 =====
        'msg_unsupported_file_format_group': '不支持的文件格式',
        'msg_file_min_2_cols': '错误：文件必须至少有2列（列名、组名）',
        'msg_image_preview': '图片预览',
        'msg_edit_text_title': '编辑文本',
        'msg_edit_text_prompt': '修改文本：',

        # ===== 额外工具提示 =====
        'tooltip_node_color': '点击选择节点颜色',
        'tooltip_edge_color': '点击选择边颜色',
        'tooltip_pathway_count': '显示的通路数量（按基因数量降序排列）',
        'tooltip_max_genes': '每条通路保留的最大基因数',
        'tooltip_line_color': '线条颜色',
        'tooltip_file_format': '点击查看文件格式',

        # ===== p值计算相关消息 =====
        'msg_configure_2_groups_diff': '请至少配置2个组用于差异表达分析',
        'msg_condition_config_n_groups': '条件配置成功，共 {count} 个组！请选择实验组和对照组进行p值计算。',
        'msg_failed_generate_config': '生成条件配置失败：\n{error}',
        'msg_load_data_first_calc': '请先加载数据',
        'msg_configure_conditions_first': '请先配置条件并选择实验组和对照组',
        'msg_test_control_same': '实验组和对照组不能相同',
        'msg_batch_no_config': '已启用批次校正但未提供批次配置。\n\n请输入批次信息，如：batch1=[file1_col1,file1_col2];batch2=[file2_col1,file2_col2]',
        'msg_batch_missing_samples': '以下样本不在批次配置中：\n{samples}',
        'msg_batch_need_2_batches': '批次校正需要至少2个不同的批次。\n当前配置只有1个批次。',
        'msg_batch_confounded': '每个批次都必须至少包含两个生物学分组的样本。存在混杂的批次：{batches}',
        'msg_batch_parse_error': '解析批次配置失败：\n{error}',
        'dlg_select_batch_files': '选择批次元数据或分批次数据文件',
        'msg_select_batch_file_first': '请先选择批次元数据文件或分批次数据文件。',
        'msg_batch_files_loaded': '已导入 {batches} 个批次，共覆盖 {samples} 个样本。',
        'msg_batch_file_load_failed': '导入批次文件失败：\n{error}',
        'msg_display_error': '显示错误',
        'msg_display_error_detail': '已收到结果但显示失败：\n{error}\n{trace}',
        'msg_calculation_failed': '计算失败',
        'msg_calculation_error': '计算p值出错：\n{error}',
        'msg_lfc_shrinkage_failed_title': 'LFC shrinkage 未完全成功',
        'msg_lfc_shrinkage_failed_detail': '用户已勾选 LFC shrinkage，但有 {failure_count} 个可估计特征收缩失败（成功 {success_count} 个）。\n\n这些失败行的 log2fc 已使用未收缩的原始估计值保存；pvalue 和 padj 仍来自未收缩模型，不受此次回退影响。\n\n本身不可估计的特征：{not_estimable_count} 个（不计为 shrinkage 失败）。',
        'msg_select_2_test_groups': '请至少选择2个实验组',
        'msg_select_control_group': '请选择对照组',
        'msg_select_2_diff_groups': '请至少选择2个不同的组',

        # ===== 更多动态消息 =====
        'msg_multi_group_saved': '多组对比结果已保存至：\n{path}',
        'msg_invalid_padj_threshold': '请输入有效的padj阈值数字：{error}',
        'msg_invalid_log2fc_threshold': '请输入有效的|log2FC|阈值数字：{error}',
        'msg_duplicate_file': '重复文件',
        'msg_file_already_in_list': '该文件已在列表中。',
        'msg_no_selection': '未选择',
        'msg_select_file_to_remove': '请选择要移除的文件。',
        'msg_select_gene_list_file': '请先选择基因列表文件',
        'msg_unsupported_format_csv_excel': '不支持的文件格式，请使用CSV或Excel格式',
        'msg_no_query_results': '没有可保存的查询结果',
        'msg_select_gene_file_first': '请先在“基因列表疾病与通路查询”页面中选择基因文件',
        'msg_file_not_exist': '所选文件不存在！',
        'msg_excel_requires_pandas': '读取Excel文件需要安装pandas库！',
        'msg_unsupported_format_short': '不支持的文件格式！',
        'msg_failed_read_genes': '未能从文件中读取有效的基因名称！',
        'msg_pathway_analysis_saved': '通路分析结果已保存至：\n{path}\n\n包含文件：\n{files}',
        'msg_initializing_pvalue': '正在初始化p值计算...',
        'msg_calculating_pvalues': '计算p值',
        'msg_data_loaded_log2fc': '排序特征表加载成功！\n特征列：{gene_col}\n排序列：{log2fc_col}\n共包含 {count} 个特征',
        'msg_error_loading_data_file': '加载数据文件出错：\n{error}',
        'msg_gmt_loaded': '{message}',
        'msg_error_loading_gmt': '加载通路CSV/GMT文件出错：\n{error}',
        'msg_not_go_data': '加载的数据似乎不是GO通路数据。将作为普通通路图显示。',
        'msg_pathway_chart_failed': '通路图生成失败',
        'msg_ridge_failed': '峰峦图生成失败',
        'msg_no_valid_data_files': '没有有效的数据文件',
        'msg_updown_failed': '上调下调通路图生成失败',
        'msg_chord_failed': '弦表图生成失败',
        'msg_display_failed': '显示失败',
        'msg_violin_display_error': '显示小提琴图出错：\n{error}',
        'msg_select_data_first': '请先选择数据文件',
        'msg_select_or_enter_gene': '请选择或输入基因名称',
        'msg_gene_not_found': '未找到基因：{gene}',
        'msg_violin_no_data': '绘制小提琴图失败，基因 {gene} 可能没有有效数据',
        'msg_violin_draw_error': '显示小提琴图出错：\n{error}',
        'msg_select_gmt_data_file': '请先选择GMT数据文件',
        'msg_no_pathway_gene_data': '未找到有效的通路-基因数据。',
        'msg_need_gene_pathway_cols': '数据必须包含gene_name和pathway列，或使用GMT格式。',
        'msg_chord_chart_failed': '弦图生成失败',
        'msg_pie_chart_failed': '饼图生成失败',
        'msg_line_chart_failed': '折线图生成失败',
        'msg_bar_chart_failed': '柱状图生成失败',
        'msg_generic_draw_error': '错误：{error}',
        'msg_load_data_before_config': '请先加载数据文件再导入分组配置。',
        'msg_config_need_2_cols': '配置文件必须至少有2列：\n第1列：样本名称\n第2列：组名',
        'msg_heatmap_2_groups_warning': '热图需要恰好2个组（对照组和实验组）。\n发现 {count} 个组：{groups}。\n将第一个作为对照组，第二个作为实验组。',
        'msg_config_imported': '配置已导入',
        'msg_import_failed': '导入失败',
        'msg_error_reading_config': '读取配置文件出错：\n{error}',

        # ===== QProgressDialog 文本 =====
        'progress_searching_gene': '正在搜索基因...',
        'progress_preparing_save': '正在准备保存...',
        'progress_loading_data': '正在加载数据文件...',
        'progress_initializing_pvalue': '正在初始化p值计算...',
        'progress_initializing_multi': '正在初始化多组分析...',
        'progress_querying_diseases': '正在查询基因-疾病关联...',
        'progress_querying_pathways': '正在查询基因通路...',
        'progress_cancel': '取消',
        'progress_percent_status': '进度：{percent}%',
        'progress_elapsed_status': '已运行：{seconds}秒',
        'progress_calculating_pvalues': '计算p值',
        'progress_multi_group_calc': '多组p值计算',
        'progress_querying_title': '查询通路',
        'progress_reading_gene_file': '正在读取基因文件...',
        'progress_running_analysis': '正在运行{method}分析，请稍候...',
        'progress_loading': '正在加载数据...',
        'progress_saving_results': '保存结果',
        'progress_search_title': '搜索中',
        'progress_loading_title': '加载中',
        'progress_query_title': '查询进度',
        'progress_saving_network': '保存网络图数据',
        'progress_select_cache': '从缓存选择',
        'progress_drawing_volcano': '绘制火山图',
        'progress_drawing_heatmap': '绘制热图',
        'progress_drawing_bubble': '绘制气泡图',
        'progress_analyzing': '分析中',

        # ===== 重命名对话框 =====
        'dialog_rename': '重命名',
        'dialog_rename_prompt': '请输入新名称：',

        # ===== 保存对话框标题 =====
        'dialog_save_chart_image': '保存图表图片',
        'dialog_save_failed': '保存失败',
        'dialog_no_cache_files': '无缓存文件',
        'dialog_confirm_delete': '确认删除',
        'dialog_analysis_failed': '分析失败',

        # ===== QFileDialog 标题 =====
        'dlg_save_image': '保存图片',
        'dlg_save_single_gene_results': '保存单基因搜索结果',
        'dlg_select_group_config_file': '选择分组配置文件',
        'dlg_save_multi_group_pvalue': '选择多组 Raw Data 结果保存文件夹',
        'dlg_save_pvalue_results': '选择 Raw Data 结果保存文件夹',
        'dlg_select_data_file': '选择数据文件',
        'dlg_select_gene_list_file': '选择基因列表文件',
        'dlg_save_pathway_results': '保存通路查询结果',
        'dlg_save_gene_list_results': '保存基因列表查询结果',
        'dlg_save_network_data': '保存网络图数据',
        'dlg_select_data_file_log2fc': '选择数据文件',
        'dlg_select_gmt_file': '选择通路CSV/GMT文件',
        'dlg_save_analysis_results': '保存分析结果',
        'dlg_save_bubble_data': '保存气泡图数据',

        # ===== setLabelText 进度文本 =====
        'progress_reading_file': '正在读取文件 {idx}/{total}: {name}...',
        'progress_merging_data': '正在按基因名合并数据文件...',
        'progress_loading_gene_info': '正在加载基因信息...',
        'progress_reading_gene_file': '正在读取基因文件...',
        'progress_querying_go': '正在查询GO注释...',
        'progress_querying_kegg': '正在查询KEGG通路...',

        # ===== 未注册的控件文本 =====
        'page2_note_custom_format': '格式示例：control=[file1_sample1,file1_sample2];test=[file2_sample1,file2_sample2]',
        'page2_note_group_file': '导入 CSV/Excel：前两列为样本和分组；后续列可选作协变量或 Fisher 分层',
        'page2_group_covariates': '协变量（可选）',
        'page2_checkbox_enable_covariates': '在统计模型中校正所选协变量',
        'page2_checkbox_standardize_covariates': '在每个拟合模型/分层内对连续协变量进行 Z 标准化',
        'btn_browse': 'From local',
        'btn_from_cache_group': '从缓存',
        'page2_label_select_test_method': '选择检验方法：',
        'quick_config_step1': '第1步：定义列前缀',
        'quick_config_step2': '第2步：配置分组',
        'quick_config_column_source': '列来源：',
        'quick_config_auto_columns': '自动读取已加载列',
        'quick_config_custom_columns': '自定义',
        'quick_config_source_hint': '自动模式会从已加载数据读取样本列名和数量，识别后的字段不可修改；选择自定义后可手动编辑。',
        'quick_config_prefix_count': '前缀数量：',

        # ===== Visualization QCheckBox =====
        'vis_checkbox_show_grid': '显示网格线',
        'vis_checkbox_include_padj_zero': '包含所选显著性值为0的基因',
        'vis_checkbox_row_cluster': '行聚类',
        'vis_checkbox_col_cluster': '列聚类',
        'vis_label_col_cluster_mode': '列模式：',
        'vis_checkbox_go_split': '按BP/CC/MF分类显示GO',
        'vis_label_pvalue_file': 'p值文件：',

        # ===== Visualization ComboBox =====
        'vis_volcano_method_default': '默认',
        'vis_volcano_method_specific': '特定基因火山图',
        'vis_volcano_method_topn': '前N个基因',
        'vis_volcano_regulation_up': '上调',
        'vis_volcano_regulation_down': '下调',
        'vis_volcano_regulation_both': '全部',
        'vis_heatmap_method_default': '默认（所有基因）',
        'vis_heatmap_method_specific': '特定基因',
        'vis_heatmap_method_topn': '前N个差异基因',
        'vis_heatmap_regulation_up': '上调',
        'vis_heatmap_regulation_down': '下调',
        'vis_heatmap_regulation_both': '全部',
        'vis_top_rank_label_metric': 'TOP N排序依据：',
        'vis_top_rank_metric_log2fc': 'Log2FC',
        'vis_top_rank_metric_padj': '校正P值（padj）',
        'vis_top_rank_metric_pvalue': '原始P值（pvalue）',
        'vis_significance_metric_label': '显著性指标：',
        'vis_significance_metric_adjusted': '校正P值（padj）',
        'vis_significance_metric_raw': '原始P值（pvalue）',
        'vis_significance_threshold_label': '显著性阈值：',
        'vis_top_rank_label_both_mode': '上下调选择方式：',
        'vis_top_rank_both_overall': '上下调合计TOP N',
        'vis_top_rank_both_each_direction': '上下调各TOP N',
        'vis_heatmap_col_mode_within_group': '组内聚类',
        'vis_heatmap_col_mode_none': '不聚类',
        'vis_heatmap_col_mode_all': '全部样本聚类',
        'vis_bar_vertical': '纵向',
        'vis_bar_horizontal': '横向',

        # ===== 状态栏消息 =====
        'status_query_cancelled': '查询已取消',
        'status_query_completed': '查询已完成',
        'status_query_failed': '查询失败',
        'status_differential_cancelled': '差异分析已取消',

        # ===== 数据列信息 =====
        'msg_columns_info': '数据包含以下列（来自{count}个文件）：',

        # ===== info_label 文本 =====
        'info_pdf_preview': 'PDF预览',
        'info_page_indicator': '第 {current} / {total} 页  （第{start}-{end}行，共{all}行）',

        # ===== ImageDisplayWindow =====
        'img_btn_save': '保存图片',
        'img_btn_close': '关闭窗口',

        # ===== pvalue_display 动态文本 =====
        'display_comparison': '对比组：{test} vs {ref}',
        'display_total_gene_results': '共 {count} 个基因p值计算结果',
        'display_first_10': '前10条结果：',
        'display_querying_mygene': '正在查询mygene获取 {count} 个未映射的ENSG ID...',
        'display_multi_group_completed': '多组对比完成。',
        'display_total_gene_results_multi': '共 {count} 个基因结果',
        'display_sig_genes_anova': '显著基因（ANOVA padj < 0.05）：{count}',
        'display_sig_genes_omnibus': '显著基因（总体检验 padj < 0.05）：{count}',
        'display_result_columns': '结果列：{cols}',

        # ===== gene_list_result_display 动态文本 =====
        'display_gene_list_reduced': '基因列表从 {orig} 缩减至 {new}（去重和移除无效基因）',
        'display_starting_query': '开始查询 {count} 个基因的关联疾病...',
        'display_disease_filter': '疾病筛选条件：包含\'{filter}\'的疾病',
        'display_no_disease_filter': '未设置疾病筛选条件，将显示所有找到的疾病',
        'display_query_cancelled': '查询已取消',
        'display_differential_cancelled': '差异分析已取消。没有生成结果表。',
        'display_query_gene': '{num}. 查询基因：{gene}',
        'display_found_diseases': '   发现 {count} 个关联疾病：',
        'display_disease_item': '     {idx}. {disease}（来源：{source}，关联评分：{score}）',
        'display_possible_genes': '   可能关联的基因（前10个）：',
        'display_query_completed': '查询完成！发现有相关疾病报告的基因：{count}',
        'display_total_diseases': '搜索到的疾病类型总数：{count}',
        'display_score_note': '（注：仅显示关联评分 > 0.4 的疾病）',
        'display_related_gene_item': '     [{idx}] 关联基因 {related} 对应疾病 {disease}，对应基因 {gene}，数据库来源：STRING',

        # ===== GO/KEGG 结果显示 =====
        'display_go_title': '基因GO通路信息：',
        'display_go_pathway': '通路：{id}',
        'display_go_error': 'GO查询过程中出错：{error}',
        'display_go_no_pathway_gt1': '  未找到包含1个以上基因的通路信息',
        'display_go_no_pathway': '  未找到通路信息',
        'display_kegg_title': '基因KEGG通路信息：',
        'display_kegg_processing': '正在处理通路信息...',
        'display_kegg_pathway': '通路：{name}',
        'display_kegg_contains_genes': '  包含基因：{genes}',
        'display_kegg_no_pathway_gt1': '  未找到包含1个以上基因的通路信息',
        'display_kegg_no_pathway': '  未找到通路信息',
        'display_kegg_not_found': '所有基因均未找到KEGG通路信息',
        'display_kegg_unable_load': '无法加载KEGG通路数据',
        'display_kegg_error': 'KEGG查询过程中出错：{error}',

        # ===== GSEA/GSVA 分析结果显示 =====
        'display_starting_analysis': '开始 {method} 分析...',
        'display_data_file': '数据文件：{path}',
        'display_gmt_file': '通路CSV/GMT文件：{path}',
        'display_analysis_progress': '分析进行中...',
        'display_analysis_complete': '分析完成！',
        'display_analysis_results': '分析结果：',
        'display_total_pathways': '通路总数：{count}',
        'display_sig_pathways_fdr': '显著通路（FDR < {threshold}）：{count}',
        'display_sig_pathways_pval': '显著通路（p-value < 0.05）：{count}',
        'display_sig_pathways_threshold': '符合阈值的通路（{threshold}）：{count}',
        'display_sig_list_fdr': '显著通路列表（按FDR排序）：',
        'display_sig_list_pval': '显著通路列表（按p-value排序）：',
        'display_sig_list_threshold': '符合阈值的通路列表：',
        'display_header_gsea': '通路名称\t\tES\t\tNES\t\tp-value\tFDR',
        'display_header_gsva': '通路名称\t\tGSVA评分',
        'display_showing_top20': '... 共 {count} 个显著通路，仅显示前20个',
        'display_no_sig_fdr': '未发现显著富集通路（FDR < {threshold}）',
        'display_no_sig_pval': '未发现显著富集通路（p-value < 0.05）',
        'display_no_sig_threshold': '没有通路符合当前阈值（{threshold}）',

        # ===== result_display 文本 =====
        'display_error_querying': '查询出错：{error}',
        'display_database_source': '数据库来源：{db}',
        'display_searching_gene': '正在搜索基因：{gene}',
        'display_associated_diseases': '该基因的关联疾病如下：',
        'display_disease_single': '{disease}（关联评分：{score}）',
        'display_disease_numbered': '第{idx}个关联疾病：{disease}（关联评分：{score}）',
        'display_associated_genes_top10': '关联基因（前10个）：',
        'display_analysis_failed': '分析失败！',
        'display_error_message': '错误信息：{error}',
        'page2_padj_label': 'padj阈值：',

        # ===== 物种管理 =====
        'species_mgr_title': '物种管理',
        'species_mgr_add': '导入 KEGG 文件',
        'species_mgr_import_local_kegg': '导入本地 KEGG',
        'species_mgr_remove': '删除',
        'species_mgr_rename': '重命名',
        'species_mgr_back': '返回',
        'species_mgr_name_label': '物种名称：',
        'species_mgr_file_label': 'KEGG文件：',
        'species_mgr_name_placeholder': '例如：Rattus norvegicus',
        'species_mgr_file_placeholder': '选择本地 .keg 文件...',
        'species_mgr_kegg_file_filter': 'KEGG文件 (*.keg);;所有文件 (*)',
        'species_mgr_local_import_note': '本地导入支持 KEGG 层级文件，文件名需类似 code00001.keg，例如 rno00001.keg 或 dre00001.keg。软件会用前缀作为 KEGG 物种代码。',
        'species_mgr_builtin': '（内置）',
        'species_mgr_btn_manage': '管理',
        'species_mgr_confirm_delete': "确定要删除物种 '{name}' 吗？关联的KEGG文件也将被移除。",
        'species_mgr_add_success': "物种 '{name}' 添加成功。",
        'species_mgr_delete_success': "物种 '{name}' 已删除。",
        'species_mgr_rename_success': "物种已重命名为 '{name}'。",
        'species_mgr_name_exists': '物种名称已存在。',
        'species_mgr_invalid_file': '无效的 .keg 文件，请选择有效的KEGG层级文件。',
        'species_mgr_cannot_delete_builtin': '无法删除内置物种。',
        'species_mgr_cannot_rename_builtin': '无法重命名内置物种。',
        'species_mgr_enter_name': '请输入物种名称。',
        'species_mgr_select_file': '请选择一个 .keg 文件。',
        'species_mgr_new_name': '新名称：',
        'species_mgr_rename_title': '重命名物种',
        'species_mgr_add_title': '导入本地 KEGG 物种文件',
        'species_mgr_confirm_delete_title': '确认删除',
        'species_mgr_browse': 'From local',
        'species_mgr_kegg_pathways': 'KEGG通路',
        'species_mgr_no_species': '暂无配置物种。',
        'species_mgr_online_title': '在线 KEGG 物种总览',
        'species_mgr_online_hint': '加载 KEGG 物种代码后，可在线下载物种 KEGG 层级文件，也可以导入已有的本地 .keg 文件。',
        'species_mgr_fetch_overview': '加载在线总览',
        'species_mgr_download_selected': '下载选中物种',
        'species_mgr_download_selected_count': '下载选中物种（{count}）',
        'species_mgr_save_overview': '保存总览CSV',
        'species_mgr_downloadable_only': '只看可下载',
        'species_mgr_select_visible_downloadable': '勾选当前可下载',
        'species_mgr_clear_selection': '清空选择',
        'species_mgr_online_count': '显示 {shown}/{total} 个物种；可下载 {downloadable} 个',
        'species_mgr_search_placeholder': '搜索代码、物种名、分类...',
        'species_mgr_col_select': '选择',
        'species_mgr_col_t_number': 'T编号',
        'species_mgr_col_code': '代码',
        'species_mgr_col_name': '物种',
        'species_mgr_col_taxonomy': '分类',
        'species_mgr_col_status': '状态',
        'species_mgr_status_installed': '已安装',
        'species_mgr_status_available': '可下载',
        'species_mgr_fetching': '正在加载 KEGG 物种总览...',
        'species_mgr_no_online_rows': 'KEGG 未返回可用物种记录。',
        'species_mgr_fetch_success': '已加载 {count} 个 KEGG 物种。',
        'species_mgr_fetch_failed': '加载 KEGG 物种总览失败：{error}',
        'species_mgr_fetch_first': '请先加载在线 KEGG 物种总览。',
        'species_mgr_overview_saved': 'KEGG 物种总览已保存到：\n{path}',
        'species_mgr_select_online_species': '请先选择一个或多个在线物种。',
        'species_mgr_already_installed': '{name}（{code}）已经安装。',
        'species_mgr_downloading': '正在下载 {code} 的 KEGG 层级文件...',
        'species_mgr_downloading_batch': '正在下载 {current}/{total}：{code}',
        'species_mgr_refreshing_installed': '正在刷新已安装物种列表...',
        'species_mgr_refreshing_controls': '正在更新资源选择器...',
        'species_mgr_refreshing_online': '正在刷新 KEGG 总览状态...',
        'species_mgr_finalizing': '正在完成物种下载...',
        'species_mgr_invalid_download': '{code} 的 KEGG 层级文件为空或无效。',
        'species_mgr_download_success': '已下载并安装 {name}（{code}）。',
        'species_mgr_download_failed': '下载/安装物种失败：{error}',
        'species_mgr_selected_already_installed': '选中的物种都已经安装。',
        'species_mgr_download_batch_success': '已下载并安装 {count} 个物种。',
        'species_mgr_download_batch_partial': '已下载 {success} 个物种；{failed} 个失败：\n{errors}',
        'species_mgr_download_batch_failed': '没有成功安装物种。失败信息：\n{errors}',

        # ===== Help HTML 内容 =====
        'help_ai_assistant_html': '''
<div style="font-family: Microsoft YaHei, Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.8;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">AI Assistant</h2>
<p>AI Assistant 现在已经作为左侧菜单中的独立入口显示，不再放在 Help 列表里。它通过用户自行提供的 OpenAI-compatible API 提供聊天式助手能力，既可以回答软件使用问题，也可以在支持范围内通过本地白名单 Agent 流程直接生成结果文件和图片预览。</p>

<h3 style="color: #16a085;">使用方式</h3>
<ol>
<li>填写 API Base URL，例如服务商提供的 <code>/v1</code> 地址。</li>
<li>填写 API Key，先从默认 Model 中选择；如果服务商模型不在列表中，选择 <b>Custom...</b> 后手动输入服务商支持的准确模型名。</li>
<li>可以设置 <b>Output Folder</b>。若留空，Agent 会默认把结果保存到 <code>outputs/ai_tasks</code> 文件夹。</li>
<li>点击 <b>Save Settings</b> 后，本机将自动保存设置并在下次打开时加载。Settings 标题栏右侧的小箭头可展开或收起设置区域。</li>
<li>在聊天输入框输入问题或任务。按 <b>Enter</b> 发送，按 <b>Shift+Enter</b> 换行。需要分析或绘图时，可把一个或多个数据文件拖入输入框，或直接粘贴一个或多个文件路径。</li>
</ol>

<h3 style="color: #16a085;">Agent 能做什么</h3>
<ul>
<li><b>软件问答：</b>解释数据格式、页面流程、绘图参数、输出文件和常见报错。</li>
<li><b>操作引导图：</b>当 AI Assistant 讲解软件能力、页面或具体流程时，可以附带本地 UI 引导截图，例如 Raw Data 的上传、分组、对比、统计方法、计算/保存、结果区，以及通路分析、可视化配置、AI 设置等区域。</li>
<li><b>图表示例图：</b>当讲解图表类型或可能输出时，也可以附带本地示例图片，例如火山图、热图、气泡图、网络图、箱线图/小提琴图和 Figure Composer 预览。</li>
<li><b>自动分析：</b>对于“处理这个文件”“看看能出什么结果”等宽泛请求，Agent 会先检查表格结构；如果提供的是多个原始表达文件，会按 Data Matrix Analysis 的同一方式先合并；如果提供的是多个转录组/蛋白组/代谢组结果表，会使用多组学整合工具生成候选排序、Omics Correlation 输入、韦恩图输入、UpSet 交集输入和网络边表，再自动匹配当前软件支持的分析和图像。</li>
<li><b>支持的本地任务：</b>表格检查、p 值分析、基因列表查询、单基因搜索、GSEA/GSVA 通路分析、内置可视化绘图、Figure Composer 组合图，以及自定义绘图模板生成。</li>
<li><b>连续追问：</b>当用户说“继续”“更多图”“不够智能”“没改进”等，并且已经有输入文件时，Agent 会继续运行支持范围内的自动分析，不再反复要求确认。</li>
<li><b>结果展示：</b>任务完成后会返回输出目录、结果文件、图片预览、图像解释、结果文件用途和复现信息。每个 Agent 任务文件夹最外层都会生成 <code>README.txt</code>，说明子文件夹和各类结果文件分别包含什么。对话中的图片预览支持双击打开原图。</li>
<li><b>运行状态：</b>模型思考或 Agent 执行时，对话区会显示实时已用时间和最近一步本地进度。</li>
<li><b>复现文件：</b>每次 Agent 运行都会在任务文件夹最外层写入 <code>README.txt</code>，并写入 <code>ai_reproducibility.json</code> 和 <code>ai_reproducibility.txt</code>，记录模型、API Base URL、输出目录、输入文件、原始问题、用户参数、从问题中解析出的参数，以及每一步实际使用的工具参数。</li>
</ul>

<h3 style="color: #16a085;">隐私和范围</h3>
<ul>
<li>API 设置会保存在本机，避免每次重新输入。</li>
<li>API Key 不会写入 Agent 的复现输出文件；复现记录只显示是否已配置密钥。</li>
<li>普通问答中使用的操作引导图和功能示例图会在本地生成和缓存，不会作为用户数据发送给模型 API。</li>
<li>服务商必须支持当前选择或自定义输入的模型名；模型名写错时，API 请求可能失败。</li>
<li>助手会收到一份简短的软件内置说明和你的问题。</li>
<li>Agent 会把新的结果表、图片、摘要和日志写入设置的输出目录，不会修改原始输入文件。</li>
<li>Agent 不能自由控制 GUI，也不会自动运行任意自定义代码；它只能执行与软件功能对应的白名单本地工具。</li>
</ul>
</div>
''',

        'help_single_gene_html': '''
<div style="font-family: Microsoft YaHei, Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.8;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">单基因搜索帮助</h2>

<h3 style="color: #16a085;">1. 功能概述</h3>
<p>本页面用于搜索单个基因的疾病关联信息。系统将查询 <b>Open Targets</b> 平台获取基因-疾病关联评分，从 <b>STRING</b> 蛋白互作网络获取相关基因，并检索 <b>GO</b> 和 <b>KEGG</b> 通路注释信息。</p>

<h3 style="color: #16a085;">2. 详细使用步骤</h3>
<ol>
<li><b>输入基因名：</b>在"基因名称"输入框中输入标准的HGNC基因符号（如 <code>TP53</code>、<code>APP</code>、<code>BRCA1</code>、<code>EGFR</code>）。基因名不区分大小写。</li>
<li><b>点击"搜索关联疾病"：</b>系统开始通过Open Targets API进行查询，进度条将实时显示查询状态。</li>
<li><b>查看结果：</b>查询完成后，"搜索结果"区域将依次显示：
  <ul>
    <li><b>关联疾病：</b>与该基因相关的所有疾病及其关联评分（0-1，越高表示关联越强）。</li>
    <li><b>相关基因（前10个）：</b>STRING蛋白互作数据库中互作置信度最高的前10个基因。</li>
    <li><b>GO通路信息：</b>基因本体注释（生物过程BP、细胞组分CC、分子功能MF），通过ENSG ID转换获取。</li>
    <li><b>KEGG通路信息：</b>该基因参与的KEGG信号通路和代谢通路。</li>
  </ul>
</li>
<li><b>保存结果：</b>点击"保存结果"导出完整查询结果，支持TXT、CSV、Excel（.xlsx）三种格式。</li>
</ol>

<h3 style="color: #16a085;">3. 基因名输入说明</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">项目</th><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">说明</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">输入格式</td><td style="padding: 8px; border: 1px solid #bdc3c7;">标准HGNC基因符号（如 TP53、BRCA1、EGFR、APP）</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">大小写</td><td style="padding: 8px; border: 1px solid #bdc3c7;">不区分大小写，"tp53"和"TP53"效果相同</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">无效输入</td><td style="padding: 8px; border: 1px solid #bdc3c7;">"Unknown"、"NaN"、"None"或空字符串将被自动拒绝</td></tr>
</table>

<h3 style="color: #16a085;">4. 输出结果说明</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">字段</th><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">说明</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">疾病名称</td><td style="padding: 8px; border: 1px solid #bdc3c7;">来自Open Targets平台的关联疾病名称</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">关联评分</td><td style="padding: 8px; border: 1px solid #bdc3c7;">综合关联评分（0-1），整合了遗传关联、体细胞突变、文献挖掘、动物模型等多种证据类型。分数越高表示关联证据越充分。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">相关基因</td><td style="padding: 8px; border: 1px solid #bdc3c7;">STRING数据库中互作置信度最高的前10个基因</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">GO通路</td><td style="padding: 8px; border: 1px solid #bdc3c7;">基因本体注释，包含三大类：BP（生物过程）、CC（细胞组分）、MF（分子功能）</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">KEGG通路</td><td style="padding: 8px; border: 1px solid #bdc3c7;">该基因参与的KEGG信号通路和代谢通路</td></tr>
</table>

<h3 style="color: #16a085;">5. 数据来源</h3>
<ul>
<li><b>疾病关联：</b><a href="https://platform.opentargets.org" style="color:#2980b9;">Open Targets平台</a> — 整合遗传学、基因组学、转录组学和文献证据计算基因-疾病关联评分。</li>
<li><b>相关基因：</b><a href="https://string-db.org" style="color:#2980b9;">STRING数据库</a> — 蛋白-蛋白互作网络，返回互作最强的前10个基因。</li>
<li><b>通路注释：</b>GO（基因本体）和KEGG（京都基因与基因组百科全书）数据库。</li>
</ul>

<h3 style="color: #16a085;">6. AI Assistant Agent 支持</h3>
<p>独立菜单中的 AI Assistant 可以在聊天中接收单个基因名，并通过 Agent 执行类似本页面的搜索任务。它可以返回疾病关联、相关基因、GO 注释和 KEGG 通路信息；如果作为 Agent 任务执行，还会把结构化结果保存到设置的输出目录。</p>

<h3 style="color: #16a085;">7. 常见问题</h3>
<ul>
<li><b>问：没有找到关联疾病？</b> — 请确认基因名是否为有效的HGNC标准符号。部分研究较少的基因可能在Open Targets中没有疾病关联记录。</li>
<li><b>问：查询速度较慢？</b> — 搜索需要在线调用Open Targets和STRING的API接口，速度取决于网络连接状况。</li>
<li><b>问：能否用ENSG ID搜索？</b> — 不支持，本页面仅接受标准基因符号。如需使用ENSG数据，请使用"原始数据分析"页面。</li>
<li><b>问：评分的可靠性如何？</b> — 评分由Open Targets采用严格的证据聚合流程计算，分数越高代表多来源证据越充分。</li>
</ul>
</div>
''',

        'help_raw_data_html': '''
<div style="font-family: Microsoft YaHei, Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.8;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">原始数据分析帮助</h2>

<h3 style="color: #16a085;">1. 功能概述</h3>
<p>本页面用于上传基因表达矩阵（CSV/Excel格式）并进行<b>差异表达分析</b>，计算p值。支持<b>两组对比</b>的7种检验方法，也支持<b>多组对比</b>中的总体检验（Omnibus）和可选事后检验（Post-hoc），同时提供批次校正和灵活的结果筛选。</p>
<p>在多组学场景中，本页面也可以准备 <b>转录组</b>、<b>蛋白组</b>、<b>代谢组</b> 和 <b>纯数据处理</b> 矩阵。Data Matrix Analysis 不直接出图，而是生成可缓存、可复用的结果表和绘图数据文件；后续在 <b>Scientific Visualization &gt; From Cache</b> 中加载这些文件进行科研出图。若导入文件被标记为至少两个不同组学层，并且这些文件本身已经是包含 feature、log2FC/status、p-value/FDR/status 的差异或统计结果表，保存结果时还会自动增加 <code>raw_multiomics_*</code> 多组学整合结果文件，用于候选排序、证据热图、相关性、Venn/UpSet、网络、ID 映射和报告。如果导入的是至少两个组学层的原始表达/强度矩阵，软件会从当前结果行生成 raw matrix-derived 的 Multi_Omics 绘图 CSV，并额外写入 integration note 说明限制。</p>
<p>Data Matrix Analysis 不再直接镜像 Gene Set Annotation 的 Species 下拉框，而是使用独立的 <b>ENSG ID 转基因名</b> 设置。该设置只负责把原始数据第一列中的转录组 ENSG/ENSMUSG ID 转换为可读基因名：未勾选时，ENSG ID 会完全按原样保留；勾选 <b>将 ENSG ID 转换为基因名</b> 后，才会显示 <b>ID 物种</b> 下拉框。目前支持 <b>Human</b> 和 <b>Mouse</b>：Human ENSG 样式 ID 优先使用本地 GeneInfo，再使用 MyGene 在线 fallback；Mouse ENSMUSG 样式 ID 使用 MyGene 在线 fallback。蛋白组和代谢组 ID 默认保持原样，若要进行严格生物学整合，需要用户提供整理好的映射表。KEGG pathway 资源属于 Gene Set Annotation / Species Management 和通路分析，不属于 Raw Data 的 ENSG 转基因名控件；用户可以在 Species Management 中在线下载物种 KEGG 层级文件，也可以导入已有的本地 <code>code00001.keg</code> 文件。</p>

<h4 style="color: #27ae60;">多组学数据识别与预处理</h4>
<ul>
<li><b>分析模式：</b>这是必选的单选项。选择“纯数值计算”时，第一列按普通 feature ID 处理，不显示 ENSG 转基因名和组学选项；选择“组学分析”时才显示 ENSG ID 转基因名开关和组学类型。</li>
<li><b>ENSG ID 转基因名和组学类型：</b>仅在组学分析中显示，并放在 <b>Add File</b> 上方。不需要转换时不勾选 <b>将 ENSG ID 转换为基因名</b>，软件会保留原始 ID；只有第一列为转录组 ENSG/ENSMUSG ID 时再勾选，并在弹出的 <b>ID 物种</b> 下拉框中选择 Human 或 Mouse。然后选择 Transcriptome、Proteome 或 Metabolome 中的一个组学类型，再导入文件。文件会固定使用导入时选择的组学类型。</li>
<li><b>Data Profile：</b>加载数据后显示 feature 数、样本数、缺失率、零值率、整数型比例、数值范围、识别到的数据尺度和推荐方法。</li>
<li><b>预处理策略：</b>Data Matrix Analysis 主流程不再展示不常用的额外预处理控件，页面重点放在数据尺度识别、分组/对比设置、统计检验、可选批次校正，以及可直接用于绘图的结果文件导出。</li>
<li><b>蛋白组/代谢组连续矩阵：</b>如果项目需要缺失过滤、填补、特殊归一化或批量定量软件推荐的预处理，请先在上游完成，再把处理后的矩阵导入这里做统计和绘图缓存文件生成。</li>
<li><b>注意：</b>RNA-seq raw count 的 DESeq2 路径会保持计数模型逻辑，raw count 不会在进入 DESeq2 前被 log2 转换；log2FC 是统计结果中的效应量，不是把原始计数先转成 log2 后再建模。</li>
</ul>

<h3 style="color: #16a085;">2. 详细使用步骤</h3>

<h4 style="color: #27ae60;">第一步：上传数据</h4>
<ol>
<li>点击<b>"添加文件"</b>选择本地文件，或点击<b>"从缓存选择"</b>复用之前加载的文件。</li>
<li>加载文件前先选择“纯数值计算”或“组学分析”。纯数值计算不显示 ENSG 转基因名和组学后缀；组学分析时，请先在 <b>Add File</b> 上方决定是否勾选 <b>将 ENSG ID 转换为基因名</b>，只有勾选后才需要选择 ID 物种；然后设置 <b>Omics Type</b>，再导入文件。该文件级标签会写入 QC、分组和多组学缓存文件，后续绘图时可识别样本来自转录组、蛋白组或代谢组。如果不同文件属于不同组学层，请在添加下一个文件前切换 <b>Omics Type</b>。若上传文件已经是带 feature、log2FC/status 和 p-value/FDR/status 列的组学结果表，这些标签也会用于保存后的 <code>raw_multiomics_*</code> 自动整合输出。</li>
<li>支持格式：<b>CSV</b>（.csv）和<b>Excel</b>（.xlsx）。可加载多个文件，若样本列名一致将自动合并。</li>
<li>第一列类型会自动判断：只有勾选 <b>将 ENSG ID 转换为基因名</b> 并选择匹配物种时，Human ENSG 样式 ID 和 Mouse ENSMUSG 样式 ID 才会转换为基因名；已经是 gene symbol 的 ID、蛋白/代谢物 ID 和纯数值 feature ID 会保持原样。</li>
<li>若数据已经过log2转换（如RMA标准化的芯片数据），勾选<b>"数据已经过log2转换"</b>。否则系统将自动进行log2(x+1)转换。</li>
<li>点击<b>"加载数据"</b>导入并预览数据列信息。</li>
</ol>
<p><b>数据格式要求：</b></p>
<pre style="background: #f8f9fa; padding: 10px; border-radius: 5px; border: 1px solid #dee2e6; font-size: 13px;">
gene_name    Sample1    Sample2    Sample3    Sample4
TP53         1250       890        2100       1780
BRCA1        340        280        510        470
EGFR         5600       4900       3200       3500
</pre>
<p style="color: #7f8c8d; font-size: 13px;">行=基因，列=样本。第一列=基因标识符，第一行=列标题。</p>

<h4 style="color: #27ae60;">第二步：配置样本分组（数据列设置）</h4>
<p>提供三种分组方式：</p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">方式</th><th style="padding: 8px; border: 1px solid #bdc3c7; text-align: left;">说明</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>自定义输入</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">手动输入分组配置，格式：<code>control=[Sample1,Sample2];treatment=[Sample3,Sample4]</code><br/>用分号分隔组，方括号内用逗号分隔样本名。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>快速生成</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">打开专用配置页面。自动读取模式会从已加载数据读取样本列名和数量，并锁定识别出的字段；自定义模式可手动编辑前缀和数量。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>分组配置文件</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">导入包含两列的CSV或Excel文件：第一列=样本名，第二列=组名。</td></tr>
</table>

<h4 style="color: #27ae60;">第三步：设置对比模式和检验方法</h4>
<p><b>对比模式：</b></p>
<ul>
<li><b>两组对比：</b>从下拉菜单选择一个实验组和一个对照组。</li>
<li><b>多组对比：</b>选择多个实验组和一个对照组，进行成对比较。</li>
</ul>
<p><b>两组对比检验方法：共8种</b></p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 6px; border: 1px solid #bdc3c7;">类别</th><th style="padding: 6px; border: 1px solid #bdc3c7;">方法</th><th style="padding: 6px; border: 1px solid #bdc3c7;">适用场景</th></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;" rowspan="5">参数检验</td><td style="padding: 6px; border: 1px solid #bdc3c7;"><b>DESeq2</b>（原始计数默认）</td><td style="padding: 6px; border: 1px solid #bdc3c7;">RNA-seq原始计数数据，使用负二项分布模型和大小因子标准化。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><b>Limma-style</b>（标准化数据默认）</td><td style="padding: 6px; border: 1px solid #bdc3c7;">标准化或log2表达矩阵，使用线性模型和经验贝叶斯方差调节。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">独立样本T检验</td><td style="padding: 6px; border: 1px solid #bdc3c7;">正态分布的连续数据，两个独立组。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">配对样本T检验</td><td style="padding: 6px; border: 1px solid #bdc3c7;">配对实验设计（如同一受试者治疗前/后）。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">单因素方差分析(ANOVA)</td><td style="padding: 6px; border: 1px solid #bdc3c7;">两组或多组的参数检验。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;" rowspan="3">非参数检验</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Mann-Whitney U检验</td><td style="padding: 6px; border: 1px solid #bdc3c7;">非正态分布的独立样本。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">配对样本Wilcoxon检验</td><td style="padding: 6px; border: 1px solid #bdc3c7;">非正态分布的配对样本。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Kruskal-Wallis检验</td><td style="padding: 6px; border: 1px solid #bdc3c7;">非参数的多组比较。</td></tr>
</table>
<p><b>多组对比：当前方法设计</b></p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 6px; border: 1px solid #bdc3c7;">控件</th><th style="padding: 6px; border: 1px solid #bdc3c7;">选项</th><th style="padding: 6px; border: 1px solid #bdc3c7;">用途</th></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><b>Omnibus Test（总体检验）</b></td><td style="padding: 6px; border: 1px solid #bdc3c7;">One-way ANOVA、Welch's ANOVA、Kruskal-Wallis</td><td style="padding: 6px; border: 1px solid #bdc3c7;">判断多个组之间是否存在总体差异。Welch's ANOVA 适合方差不齐，Kruskal-Wallis 为非参数方法。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><b>Perform Post-hoc Test</b></td><td style="padding: 6px; border: 1px solid #bdc3c7;">开启 / 关闭</td><td style="padding: 6px; border: 1px solid #bdc3c7;">开启后，在总体检验之后继续计算两两组间比较。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><b>Post-hoc Test（事后检验）</b></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Tukey HSD、Games-Howell、Dunn's Test、Bonferroni</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Tukey 常与 ANOVA 搭配，Games-Howell 适合 Welch/方差不齐场景，Dunn's Test 常与 Kruskal-Wallis 搭配，Bonferroni 是更保守的两两校正选项。</td></tr>
</table>

<h4 style="color: #27ae60;">第四步：阈值设置</h4>
<ul>
<li><b>p值阈值：</b>显著性截断值（默认0.05），padj小于该值的基因被认为显著。</li>
<li><b>log2FC阈值：</b>差异倍数截断值。原始计数数据默认1.0（2倍变化），标准化数据默认0.5。系统自动检测数据类型并相应调整。</li>
<li><b>padj阈值：</b>校正p值截断值（Benjamini-Hochberg多重检验校正）。</li>
</ul>

<h4 style="color: #27ae60;">第五步：批次校正（可选）</h4>
<p>若样本来自不同实验批次，可启用批次校正。可以导入一个前两列为“样本、批次”的 CSV/Excel 元数据表，也可以选择多个表达矩阵并将每个文件视为一个批次。软件会按已加载的样本名（包括合并文件时添加的文件名前缀）自动匹配、预览，并回填到可编辑的批次框。仍可手动输入：<code>batch1=[Sample1,Sample3];batch2=[Sample2,Sample4]</code>。每个批次必须包含至少两个不同条件的样本，以避免混杂效应。<b>模型设计</b>会在原始计数 DESeq2 路径中加入 batch 因子；<b>pyComBat</b>主要用于标准化或 log2 矩阵，若是原始计数路径，软件会优先进行 DESeq2 标准化，再进入后续校正流程。</p>

<h4 style="color: #27ae60;">第六步：计算与保存</h4>
<ol>
<li>点击<b>"计算p值"</b>开始分析，进度条将显示计算状态。</li>
<li>结果显示在结果面板中，展示前10个基因的gene_name、log2FC、p值和padj。</li>
<li>点击<b>"保存结果"</b>选择：
  <ul>
    <li><b>保存全部结果：</b>导出所有基因的统计结果。</li>
    <li><b>按阈值筛选结果：</b>仅导出通过padj和|log2FC|截断值的基因。</li>
  </ul>
</li>
<li>Raw Data 保存结果会以 CSV/TXT/PDF 形式整理到结构化结果文件夹中。</li>
<li>点击 <b>"保存p值结果"</b> 后选择父文件夹。软件会自动创建 <code>&lt;输入文件名&gt;_raw_results</code> 主目录，把主统计结果放在 <code>Raw_Data_Analysis</code>，只在确实写入绘图数据时创建 <code>Visualization_Plotting</code> 对应子文件夹，并自动加入 Temp Cache。</li>
</ol>

<h4 style="color: #27ae60;">保存后自动生成的缓存文件</h4>
<p>每次保存都会生成一个用第一个输入文件命名的短主目录，例如 <code>RNA_seq_raw_count_raw_results</code>。主目录里有 <code>README.txt</code> 和 <code>file_manifest.csv</code>，用于说明每个文件属于 Data Matrix Analysis 还是对应哪一个 Scientific Visualization 图像模块。如果导入的是至少两个组学层的结果表，Data Matrix Analysis 会额外调用与 AI Assistant 相同的多组学整合模块，并把 <code>raw_multiomics_*</code> 文件写到 <code>Visualization_Plotting/Multi_Omics</code>。如果导入的是至少两个组学层的原始矩阵，则生成 <code>omics_correlation_plot_data.csv</code>、<code>multiomics_priority_plot_data.csv</code>、<code>multiomics_evidence_heatmap_data.csv</code>、Venn/UpSet 表和 <code>raw_multiomics_integration_note.txt</code>。</p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">文件夹/文件</th><th style="padding: 8px; border: 1px solid #bdc3c7;">用途</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Raw_Data_Analysis/pvalue_results.csv</code> 或 <code>significant_pvalue_results.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">Data Matrix Analysis 页面保存的主统计结果。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/Volcano_Plot/volcano_plot_data.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">火山图使用的 log2FC、p 值/FDR 和变化方向结果表。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/Heatmap/heatmap_matrix.csv</code> + <code>heatmap_group_config.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">热图使用的处理后矩阵和样本分组表。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">PCA Plot 使用的样本坐标。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Supporting_Files/QC_Review/qc_summary.csv</code> 和 <code>feature_qc.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">表达、蛋白、代谢矩阵的样本层面和 feature 层面 QC 表。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv</code>、<code>venn_members.csv</code>、<code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">韦恩图、UpSet 图和集合成员复核输入。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv</code>、<code>Multi_Omics_Evidence_Heatmap/multiomics_evidence_heatmap_data.csv</code> 和 <code>Omics_Correlation_Plot/omics_correlation_plot_data.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">多组学候选排序、证据热图和组学一致性图输入。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Multi_Omics/raw_multiomics_*.csv/.txt/.pdf</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">导入不同组学结果表时自动生成的完整多组学整合输出。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><code>README.txt</code> 和 <code>file_manifest.csv</code></td><td style="padding: 8px; border: 1px solid #bdc3c7;">主结果文件夹说明和“文件对应哪个页面/图”的清单。</td></tr>
</table>

<h3 style="color: #16a085;">3. 快速生成功能</h3>
<p>快速生成页面用于配置样本分组。第 1 步可以选择 <b>自动读取已加载列</b>，系统会从已加载矩阵中读取样本列名和数量，并锁定识别出的前缀/数量字段，避免误改；也可以选择 <b>自定义</b>，手动输入或调整前缀和数量。第 2 步再把检测到或自定义的列范围分配到各个分组，然后应用配置。</p>

<h3 style="color: #16a085;">4. 输出列说明</h3>
<p><b>两组对比结果列：</b></p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">列名</th><th style="padding: 8px; border: 1px solid #bdc3c7;">说明</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">gene_name</td><td style="padding: 8px; border: 1px solid #bdc3c7;">基因符号（若原始数据为ENSG ID则自动转换）</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">log2fc</td><td style="padding: 8px; border: 1px solid #bdc3c7;">实验组与对照组之间的log2差异倍数</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">pvalue</td><td style="padding: 8px; border: 1px solid #bdc3c7;">所选统计检验方法的原始p值</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">padj</td><td style="padding: 8px; border: 1px solid #bdc3c7;">校正p值（Benjamini-Hochberg FDR校正）</td></tr>
</table>
<p><b>多组对比结果列：</b></p>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">列名模式</th><th style="padding: 8px; border: 1px solid #bdc3c7;">说明</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">omnibus_stat, omnibus_pvalue, omnibus_padj</td><td style="padding: 8px; border: 1px solid #bdc3c7;">多组总体检验统计量、p值和FDR校正p值。为兼容旧结果，可能同时包含 anova_* 列。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">groupA_vs_groupB_log2fc</td><td style="padding: 8px; border: 1px solid #bdc3c7;">开启事后检验时，两两组间的 log2FC。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">groupA_vs_groupB_pvalue / padj</td><td style="padding: 8px; border: 1px solid #bdc3c7;">两两事后检验的p值和校正p值。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">condition_mean</td><td style="padding: 8px; border: 1px solid #bdc3c7;">每个条件下的平均表达值。</td></tr>
</table>

<h3 style="color: #16a085;">6. AI Assistant Agent 支持</h3>
<p>独立菜单中的 AI Assistant 可以在提供合适表达矩阵后，通过本地 Agent 执行本页面对应的流程。把一个或多个数据文件拖入 AI 聊天输入框，或粘贴一个或多个文件路径，然后让它计算 p 值或处理文件即可。提供多个原始表达文件时，Agent 会按本页面同样的方法合并：第一列作为基因标识，样本列加文件名前缀，按基因横向合并，缺失值填 -1。</p>
<ul>
<li>对于宽泛请求，Agent 会先检查表格列名和数据类型，再判断是表达矩阵还是差异结果，并运行匹配的软件分析步骤。</li>
<li>对于表达矩阵，Agent 会把数据驱动的方法选择写入 <code>pvalue_parameters.txt</code>。非负整数型 raw count 会走 DESeq2；标准化或 log2 矩阵会走对应的统计检验路径。</li>
<li>生成的结果表、摘要、日志和图片会保存到带时间戳的任务文件夹。</li>
<li>Agent 不会修改原始输入文件。</li>
</ul>

<h3 style="color: #16a085;">7. 常见问题</h3>
<ul>
<li><b>问：DESeq2运行失败？</b> — DESeq2需要<b>原始整数计数数据</b>。若数据已经标准化（如FPKM/TPM），请改用T检验或Mann-Whitney U检验。</li>
<li><b>问：显著基因很少？</b> — 尝试放宽 padj阈值或log2FC阈值。检查数据是否有足够的生物学重复（建议每组至少3个样本）。</li>
<li><b>问：基因名显示为ENSG ID？</b> — 系统会自动识别 ENSG 样式 ID 并优先用本地 GeneInfo 转换；如果仍显示 ENSG，通常表示本地映射缺失或该 ID 未能通过在线 fallback 查询到符号。</li>
<li><b>问：能否合并多个文件？</b> — 可以，通过"添加文件"加载多个文件，相同基因列的文件将按样本列水平合并。</li>
</ul>
</div>
''',

        'help_gene_list_html': '''
<div style="font-family: Microsoft YaHei, Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.8;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">基因列表查询帮助</h2>

<h3 style="color: #16a085;">1. 功能概述</h3>
<p>本页面支持上传包含多个基因名称的文件，<b>批量查询</b>其关联疾病信息。同时支持独立勾选 <b>KEGG、GO 和 Reactome 通路查询</b>，三者默认全部启用；Reactome 可使用内置注释或官方在线富集，并可导出映射、元数据、网络数据和 GMT 文件。</p>
<p>点击物种 <b>Manage</b> 按钮可以打开<b>物种管理</b>，用于管理 KEGG 通路资源。该页面同时支持在线下载和本地 KEGG 文件导入。</p>
<ul>
<li><b>在线 KEGG 总览：</b>点击 <b>加载在线总览</b> 后，可按物种代码、物种名或分类搜索，查看已安装/可下载状态，勾选一个或多个物种，再点击 <b>下载选中物种</b>。</li>
<li><b>本地 KEGG 导入：</b>点击 <b>导入 KEGG 文件</b> 或 <b>导入本地 KEGG</b>，可以注册已有的本地 <code>code00001.keg</code> 层级文件，例如 <code>rno00001.keg</code> 或 <code>dre00001.keg</code>。</li>
<li><b>总览框可拉伸：</b>在线总览表和已安装物种列表之间有横向分隔条，拖动它可以把 KEGG 总览表拉高，方便查看大量物种。</li>
<li><b>使用位置：</b>已安装的物种 KEGG 文件用于 Gene Set Annotation 的通路匹配和后续 pathway/GMT 输出；Data Matrix Analysis 使用独立的 ENSG ID 转基因名开关，不直接管理 KEGG 物种文件。</li>
</ul>

<h3 style="color: #16a085;">2. 使用步骤</h3>

<h4 style="color: #27ae60;">步骤一：上传基因列表文件</h4>
<ol>
<li>点击<b>"From local"</b>选择本地文件路径，或点击<b>"从缓存选择"</b>选择已缓存文件；随后点击对应行的<b>"加载数据"</b>，软件才会读取列名、校验文件并刷新后续控件。</li>
<li>支持格式：<b>CSV</b>、<b>Excel</b>（.xlsx）、<b>TXT</b>（每行一个基因名）。</li>
<li>第一列必须为基因名称（HGNC标准符号），第一行为表头。</li>
</ol>
<p><b>文件格式示例：</b></p>
<pre style="background: #f8f9fa; padding: 10px; border-radius: 5px; border: 1px solid #dee2e6; font-size: 13px;">
Gene_Name
TP53
APP
BRCA1
EGFR
MAPK1
</pre>

<h4 style="color: #27ae60;">步骤二：疾病查询</h4>
<ol>
<li>（可选）在<b>"疾病名称过滤"</b>栏输入关键词，限定查询特定疾病（如"cancer"、"Alzheimer"）。</li>
<li>点击<b>"查询疾病"</b>，系统逐一通过 Open Targets API 查询每个基因。</li>
<li>查询完成后，<b>"疾病选择"</b>面板显示所有发现的疾病及复选框。</li>
<li>使用<b>"全选"</b>/<b>"取消全选"</b>按钮批量操作。</li>
<li>仅显示关联评分 <b>&gt; 0.4</b> 的疾病，过滤弱关联。</li>
<li>前50个基因还会额外查询 <b>STRING蛋白互作数据库</b>，显示关联最密切的前10个相关基因。</li>
</ol>

<h4 style="color: #27ae60;">步骤三：通路查询</h4>
<ol>
<li>加载基因文件后，在"基因通路查询"区域点击<b>"查询通路"</b>。</li>
<li><b>KEGG</b>、<b>GO</b> 和 <b>Reactome</b> 均可独立启用，默认全部勾选。Rat GO 使用 MyGene 原生物种/TaxID 10116；Rat Reactome 可查询官方原生 R-RNO 通路，或显式投射到 Human R-HSA 通路。内置 V97 资源仅支持 Human。</li>
<li>结果分两个面板显示：
  <ul>
    <li><b>通路-基因映射：</b>各通路包含哪些基因。</li>
    <li><b>GO注释信息：</b>各基因的GO详细注释（BP/CC/MF三大类）。</li>
  </ul>
</li>
<li>通路查询与疾病查询功能<b>相互独立</b>，可分别执行。</li>
</ol>

<h4 style="color: #27ae60;">步骤四：保存结果</h4>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">保存选项</th><th style="padding: 8px; border: 1px solid #bdc3c7;">说明</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>保存结果</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">导出基因-疾病关联数据为 CSV、Excel 或 TXT 文件。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>保存网络图数据</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">导出适用于网络图可视化的数据（gene, disease, score 列），可直接在可视化页面加载。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>保存通路查询结果</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">导出通路映射为 TXT 和 <b>GMT文件</b>。GMT文件为标准格式，可直接用于通路集分析页面的GSEA分析。</td></tr>
</table>

<h3 style="color: #16a085;">3. GMT文件格式</h3>
<p>GMT（Gene Matrix Transposed）是制表符分隔的文件格式，每行代表一个通路：</p>
<pre style="background: #f8f9fa; padding: 10px; border-radius: 5px; border: 1px solid #dee2e6; font-size: 13px;">
通路名&lt;TAB&gt;描述&lt;TAB&gt;基因1&lt;TAB&gt;基因2&lt;TAB&gt;基因3...
GO:0006915&lt;TAB&gt;apoptotic process&lt;TAB&gt;TP53&lt;TAB&gt;BAX&lt;TAB&gt;BCL2
hsa04110&lt;TAB&gt;Cell cycle&lt;TAB&gt;CDK2&lt;TAB&gt;CCND1&lt;TAB&gt;RB1
</pre>

<h3 style="color: #16a085;">4. AI Assistant Agent 支持</h3>
<p>当用户提供基因列表文件或直接输入基因列表时，AI Assistant 可以通过 Agent 执行类似本页面的任务。它可以查询疾病关联、生成网络图数据、查询通路映射，并把这些输出继续交给支持的可视化图表，例如网络图、热图、通路图、网络通路图、弦图和上调下调通路图。</p>
<ul>
<li>可以使用基因列表文件，也可以在聊天中直接提供基因名。</li>
<li>生成的网络/通路表格和图像会保存到设置的 AI Output Folder。</li>
<li>如果任务需要在线数据库，速度会受 Open Targets、STRING、mygene 和网络状态影响。</li>
</ul>

<h3 style="color: #16a085;">5. 常见问题</h3>
<ul>
<li><b>问：疾病查询很慢？</b> — 每个基因通过 Open Targets API 逐一查询，基因数量较多时（100+）可能需要数分钟。</li>
<li><b>问：为什么只显示评分 &gt; 0.4 的疾病？</b> — 此阈值过滤了弱关联，保留有临床意义的结果。低于此分数的关联通常为间接关联或证据不足。</li>
<li><b>问：为什么只有前50个基因查询相关基因？</b> — STRING数据库查询有频率限制，前50个基因覆盖了最重要的候选基因。</li>
<li><b>问：GMT文件可以在其他工具中使用吗？</b> — 可以。GMT是标准的生物信息学格式，兼容GSEA、MSigDB等通路分析工具。</li>
</ul>
</div>
''',

        'help_pathway_html': '''
<div style="font-family: Microsoft YaHei, Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.8;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">通路集分析帮助</h2>

<h3 style="color: #16a085;">1. 功能概述</h3>
<p>本页面支持通路水平的<b>基因集富集分析（GSEA）</b>和 <b>GSVA/ssGSEA</b>。GSEA 使用 gseapy.prerank 算法，判断预定义基因集是否富集在按 log2FC 排序列表的上端或下端；GSVA/ssGSEA 使用同一份基因水平数值为每条通路计算 GSVA Score，不计算 p-value 和 FDR。需要两个输入文件：包含 log2FC 的差异表达结果文件和定义基因集（通路）的 GMT 文件。</p>

<h3 style="color: #16a085;">2. 输入文件要求</h3>

<h4 style="color: #27ae60;">数据文件（差异表达结果）</h4>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">要求</th><th style="padding: 8px; border: 1px solid #bdc3c7;">详情</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">第一列</td><td style="padding: 8px; border: 1px solid #bdc3c7;">基因名称（HGNC标准符号）</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">必需列</td><td style="padding: 8px; border: 1px solid #bdc3c7;">必须包含名为 <code>log2fc</code> 的列（不区分大小写）</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">支持格式</td><td style="padding: 8px; border: 1px solid #bdc3c7;">CSV、TXT（制表符分隔）、Excel（.xlsx）</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;">常见来源</td><td style="padding: 8px; border: 1px solid #bdc3c7;">从"原始数据分析"页面导出的结果文件</td></tr>
</table>
<p><b>格式示例：</b></p>
<pre style="background: #f8f9fa; padding: 10px; border-radius: 5px; border: 1px solid #dee2e6; font-size: 13px;">
gene_name    log2fc    pvalue    padj
TP53         2.35      0.001     0.005
BRCA1        -1.82     0.003     0.012
EGFR         0.45      0.25      0.48
</pre>

<h4 style="color: #27ae60;">基因集GMT文件</h4>
<ul>
<li>标准GMT格式：<code>通路名&lt;TAB&gt;描述&lt;TAB&gt;基因1&lt;TAB&gt;基因2&lt;TAB&gt;...&lt;TAB&gt;基因N</code></li>
<li>可从<b>"基因列表查询"</b>页面生成（点击"保存通路查询结果"按钮）。</li>
<li>也可从公共数据库下载（如 <a href="https://www.gsea-msigdb.org" style="color:#2980b9;">MSigDB</a>）。</li>
<li>与输入基因重叠少于15个或多于500个基因的通路将被自动过滤。</li>
</ul>

<h3 style="color: #16a085;">3. 分析步骤</h3>
<ol>
<li><b>加载数据文件：</b>点击"From local"或"从缓存选择"先选择差异表达结果文件，再点击"加载数据"，系统才会读取并检测 gene_name 和 log2fc 列。</li>
<li><b>加载基因集文件：</b>点击"From local"或"从缓存选择"先选择 GMT 文件路径，再点击"加载基因集"，页面才会读取基因集并显示加载的通路数量。</li>
<li><b>设置结果阈值：</b>先选择指标，再输入阈值。GSEA 支持 FDR/q-value、nominal p-value、FWER p-value、NES方向/绝对NES、命中基因数；GSVA/ssGSEA 仅支持 GSVA score 方向/绝对值和命中基因数。概率类指标范围为 0~1，分数和命中数按其实际数值范围填写。</li>
<li><b>点击"运行分析"：</b>系统将执行以下操作：
  <ul>
    <li>按 log2FC 降序排列基因</li>
    <li>去除重复基因（保留绝对值最大的 log2FC）</li>
    <li>GSEA 执行置换检验，并计算每条通路的 ES、NES、p值和 FDR</li>
    <li>GSVA/ssGSEA 计算每条通路的 GSVA Score</li>
  </ul>
</li>
<li><b>查看结果：</b>结果表会显示符合当前所选阈值的通路。</li>
</ol>

<h3 style="color: #16a085;">4. GSEA结果解读</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">指标</th><th style="padding: 8px; border: 1px solid #bdc3c7;">含义</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>ES（富集分数）</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">反映基因集在排序基因列表顶端（正值）或底端（负值）的富集程度。正值表示通路上调，负值表示通路下调。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>NES（标准化富集分数）</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">根据基因集大小标准化后的ES，可用于不同基因集之间的比较，是通路排序的主要指标。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>p值</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">置换检验的名义p值，表示单个基因集富集分数的统计显著性。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>FDR</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">错误发现率，经多重假设检验校正。<b>FDR &lt; 0.25</b> 是GSEA的标准显著性阈值。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Hits</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">输入基因列表中属于该通路的基因数量。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>通路基因数</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">GMT文件中该通路定义的总基因数。</td></tr>
</table>

<h3 style="color: #16a085;">5. 保存结果</h3>
<ul>
<li><b>保存分析结果：</b>导出完整结果表。GSEA 包含 ES、NES、p值和 FDR；GSVA 只包含 GSVA Score、通路基因数和命中数，不包含 p-value 或 FDR 列。</li>
<li><b>保存绘图数据：</b>导出适用于下游可视化的数据：
  <ul>
    <li><b>气泡图数据：</b>Term、NES、FDR、基因数量，可直接绘制气泡图。</li>
    <li><b>峰峦图数据：</b>各通路基因的表达分布数据，用于峰峦图可视化。</li>
  </ul>
</li>
</ul>

<h3 style="color: #16a085;">6. AI Assistant Agent 支持</h3>
<p>AI Assistant 可以从差异表达结果表出发，通过与本页面一致的 GSEA 引擎运行通路富集分析。如果用户没有提供 GMT 文件，Agent 可以使用内置的人类 KEGG 基因集，并把实际使用的 GMT 文件写入任务输出目录，方便检查和复用。</p>
<ul>
<li>Agent 支持输出 GSEA 结果表、绘图数据、气泡图、峰峦图，并在映射数据足够时继续生成支持的通路相关图像。</li>
<li>富集引擎内部生成的 running-score 图片不作为内置 Scientific Visualization 图表展示；Agent 只预览软件支持的图像输出。</li>
<li>所有结果表、图片、参数文件、摘要和日志都会保存到设置的 AI Output Folder。</li>
</ul>

<h3 style="color: #16a085;">7. 常见问题</h3>
<ul>
<li><b>问：未发现显著通路？</b> — 尝试使用更全面的GMT文件（如MSigDB hallmark基因集），或确认数据文件中有足够的差异表达基因。</li>
<li><b>问：阈值应该怎么选？</b> — GSEA 探索性分析常用 FDR/q-value &lt;= 0.25，更严格时可用 0.05 或 0.1。也可以按 nominal p-value、FWER p-value、NES 或命中基因数筛选，用于从不同角度查看结果。</li>
<li><b>问：为什么部分通路被过滤？</b> — 与输入基因重叠少于15个或多于500个基因的通路会被排除，以保证统计可靠性。</li>
<li><b>问：分析需要多长时间？</b> — 执行1000次置换检验，根据通路和基因数量不同，通常需要1-5分钟。</li>
<li><b>问：可以使用KEGG或GO基因集吗？</b> — 可以，只要是GMT格式即可。可在"基因列表查询"页面生成。</li>
</ul>
</div>
''',

        'help_vis_html': '''
<div style="font-family: Microsoft YaHei, Arial, sans-serif; padding: 20px; color: #2c3e50; line-height: 1.8;">
<h2 style="color: #2980b9; border-bottom: 2px solid #2980b9; padding-bottom: 8px;">可视化绘图帮助</h2>

<h3 style="color: #16a085;">1. 功能概述</h3>
<p>本页面提供 <b>24种图表与组合图类型</b>，用于可视化基因表达、通路富集、疾病关联数据、样本层面 QC 结构、跨组学证据矩阵、候选优先级排序、跨组学效应量一致性、候选 feature 集合交集、网络分析，以及制作多面板组合图。顶部使用 <b>Plot Modules</b> 模块导航：先选择 Expression / QC、Set Enrichment、Networks、General 或 Figure Assembly 等大类，再在下方文字导航中选择具体图表。左侧显示对应的参数配置面板，右侧为实时预览区域。内置例图是固定版式示范，不用于测试拖动编辑。使用已加载数据绘图后，预览区会变成可编辑结果图：可拖动图像元素、拖动图例/文字类标签、点击文字或图例后在底部调整字号、双击文字修改内容、拖动绘图区边界、按住 Shift 在坐标轴内平移数据范围，并可使用鼠标滚轮缩放。由可编辑单图保存出的 PDF 会同时配套内部可编辑文件，之后导入拼图时会尽量保留图例识别、拖动与隐藏能力。</p>
<p>Data Matrix Analysis 保存的文件会自动进入 <b>From Cache</b>。结构化结果文件夹只为本次实际生成的文件创建 Scientific Visualization 对应图像模块：例如 <code>Expression_QC/Volcano_Plot/volcano_plot_data.csv</code>、<code>Expression_QC/Heatmap/heatmap_matrix.csv</code>、<code>Expression_QC/Heatmap/heatmap_group_config.csv</code>、<code>Expression_QC/PCA_Plot/pca_plot_data.csv</code>、<code>Expression_QC/Box_Plot/box_plot_matrix.csv</code>、<code>Expression_QC/Violin_Plot/violin_plot_matrix.csv</code>、<code>Set_Enrichment/Venn_Plot/venn_plot_data.csv</code>、<code>Set_Enrichment/UpSet_Plot/upset_plot_data.csv</code>、<code>Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv</code>、<code>Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_data.csv</code> 和 <code>Multi_Omics/Multi_Omics_Evidence_Heatmap/multiomics_evidence_heatmap_data.csv</code>。单组学运行不会生成空的 Multi_Omics 文件夹。用户要画哪个图，就进入对应图像文件夹，从 <b>From Cache</b> 加载对应 CSV。</p>
<p>AI Assistant 可以用 <code>integrate_multiomics_results</code> 整合多个转录组、蛋白组、代谢组结果表；Data Matrix Analysis 在导入文件被标记为不同组学层且文件本身已经像差异/统计结果表时，也会自动写出对应的 <code>*_raw_multiomics_*</code> 整合结果。主要输出包括 <code>multiomics_integrated_candidates.csv</code> 或 <code>*_raw_multiomics_integrated_candidates.csv</code>（可用于 Multi-Omics Priority Plot 和跨组学候选排序）、<code>multiomics_evidence_matrix.csv</code> 或 <code>*_raw_multiomics_evidence_matrix.csv</code>（可用于 Multi-Omics Evidence Heatmap，展示每个候选在各组学层的 log2FC、p/FDR、方向和显著性证据矩阵）、<code>multiomics_omics_summary.csv</code>（组学层面 QC 摘要）、<code>multiomics_candidate_followup_table.csv</code>（每个候选的下一步图和解释注意事项）、<code>multiomics_pathway_ready_features.csv</code> 和 <code>multiomics_pathway_ranked_genes.rnk</code>（GO/KEGG/GSEA 后续分析准备文件）、<code>multiomics_report.md</code>（可读解释报告，包含当前支持的结论、不能下的结论、推荐读图顺序和仍缺失的分析流程）、<code>multiomics_figure_plan.csv</code>（后续图表/表格计划）、<code>multiomics_correlation_pairs.csv</code>（Omics Correlation Plot 输入）、<code>multiomics_feature_sets_for_venn.csv</code>（韦恩图宽表输入）、<code>multiomics_feature_set_members.csv</code>（集合成员复核表）、<code>multiomics_upset_intersections.csv</code>（UpSet 交集输入）和 <code>multiomics_network_edges.csv</code>（Functional Evidence Network 边表）。该流程会记录 ID 映射限制，不会静默伪造 UniProt、HMDB、KEGG Compound 或代谢物-基因映射。如果有人工整理好的映射表，可以用 <code>mapping_file</code> 传入，常见列包括 source_id/uniprot/hmdb/kegg_compound 到 canonical_id/gene_symbol/target_gene。</p>

<h3 style="color: #16a085;">2. 全部24种图表与组合图类型</h3>

<h4 style="color: #27ae60;">1. 火山图（Volcano Plot）</h4>
<p>以散点图形式展示差异表达结果，横轴为 log2FC，纵轴为 -log10(padj)。</p>
<ul>
<li><b>数据：</b>CSV/Excel，需包含列：gene_name, padj, log2fc</li>
<li><b>模式：</b>默认（全部基因）、特定基因（高亮选定基因）、Top N（标注最显著的N个基因）</li>
<li><b>参数：</b>p值阈值、log2FC阈值、上调/下调/不显著颜色自定义、网格线开关、是否包含padj=0的基因</li>
</ul>

<h4 style="color: #27ae60;">2. 热图（Heatmap）</h4>
<p>展示Z-score标准化后的基因表达量矩阵，支持聚类分析。</p>
<ul>
<li><b>数据：</b>表达矩阵（行=基因，列=样本）+ 可选p值结果文件（用于Top N筛选）</li>
<li><b>模式：</b>全部基因、特定基因、Top N差异基因</li>
<li><b>参数：</b>行/列聚类开关、分组配置文件导入、10色可编辑色条、基因名称显示开关</li>
</ul>

<h4 style="color: #27ae60;">3. PCA图（PCA Plot）</h4>
<p>展示样本层面的主成分坐标，用于检查组间是否分离、组内是否聚集、是否有离群样本或潜在批次结构。</p>
<ul>
<li><b>数据：</b>Data Matrix Analysis 生成的 <code>Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv</code>，包含 sample、group、PC1、PC2，可选 PC3 和方差解释比例列</li>
<li><b>参数：</b>PC X/Y 轴选择、分组列/样本列、分组颜色、是否显示样本名、是否显示分组椭圆、网格线、点大小和字体大小</li>
</ul>

<h4 style="color: #27ae60;">3b. 多组学相关图（Omics Correlation Plot）</h4>
<p>比较同一个 feature 在不同组学层中的成对 log2FC，例如转录组 vs 蛋白组、蛋白组 vs 代谢组靶点，用于检查跨组学方向一致性和效应量协调性。</p>
<ul>
<li><b>数据：</b>加载 <code>Visualization_Plotting/Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv</code> 或 AI 的 <code>multiomics_correlation_pairs.csv</code>。配对表列包括 log2fc_x、log2fc_y、omics_pair、feature_name、direction_pair；也支持 feature_key、omics_type、log2fc 形式的标准化长表。</li>
<li><b>用途：</b>查看不同组学变化是否同向、效应大小是否协调，以及哪些重点 feature 驱动一致或相反的模式。</li>
<li><b>参数：</b>组学对面板数量、Top feature 标签、回归线、颜色列、网格、点大小和字体大小。</li>
</ul>

<h4 style="color: #27ae60;">3c. 多组学证据热图（Multi-Omics Evidence Heatmap）</h4>
<p>把候选 feature 在转录组、蛋白组、代谢组或映射靶点层的证据压缩到一张矩阵图中，适合作为多组学整合后的第一张总览图。</p>
<ul>
<li><b>数据：</b>加载 AI 多组学整合生成的 <code>multiomics_evidence_matrix.csv</code>，或 Data Matrix Analysis 自动整合生成的 <code>*_raw_multiomics_evidence_matrix.csv</code>。表格应包含 representative_feature 或 feature_key 等 feature 列，以及 transcriptome_log2fc、proteome_log2fc、metabolome_log2fc 等各组学层 <code>*_log2fc</code> 列。</li>
<li><b>用途：</b>查看哪些候选被多个组学层共同支持、log2FC 方向是否一致，以及哪些层存在未检测、未映射或缺失证据。</li>
<li><b>阅读：</b>颜色代表 log2FC，<code>*</code> 表示该组学层达到显著/候选证据，空白格表示未测到、未映射或没有可用 log2FC。</li>
<li><b>参数：</b>Top 候选数量、feature/label 列选择、是否显示格内数值、是否聚类行、字体大小。</li>
</ul>

<h4 style="color: #27ae60;">3d. 多组学优先级图（Multi-Omics Priority Plot）</h4>
<p>把整合后的候选 feature 按跨组学支持强度排序，适合在做网络、通路或验证图之前先筛出最值得跟进的候选。</p>
<ul>
<li><b>数据：</b>加载 AI 多组学整合生成的 <code>multiomics_integrated_candidates.csv</code>，或 Data Matrix Analysis 自动整合生成的 <code>*_raw_multiomics_integrated_candidates.csv</code>。推荐列包括 representative_feature 或 feature_key、candidate_omics_count、significant_omics_count、combined_rank_score、priority_class 和 direction_consistency。</li>
<li><b>用途：</b>查看哪些候选被更多组学层支持、显著层数更多、综合排序更靠前、方向一致性和优先级类别更清楚。</li>
<li><b>阅读：</b>横轴为候选优先级分数，气泡大小表示候选组学支持数，外圈宽度表示显著组学数，颜色表示优先级类别或方向一致性，C/S 标签表示 candidate/significant 支持数。</li>
<li><b>参数：</b>Top 候选数量、分数/支持数/类别列选择、颜色模式、C/S 标签、分数标签和字体大小。</li>
</ul>

<h4 style="color: #27ae60;">4. 韦恩图（Venn Plot）</h4>
<p>比较 2 到 3 个候选 feature 集合的独有和共有成员，例如 RNA 差异基因、蛋白差异结果、代谢物候选、通路命中结果或手工整理的候选基因列表。</p>
<ul>
<li><b>数据：</b>2-3 个集合列的宽表、包含 item 与 set/group 列的长表，或手动粘贴的 feature 列表。若来自 Data Matrix Analysis，集合较少时优先使用 <code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv</code> 直接作图，用 <code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_members.csv</code> 复核成员来源。</li>
<li><b>输出：</b>软件会自动识别所有非空集合。简单 2-3 组输出科研出图用真实韦恩圆；4 组及以上、子集/嵌套、完全相同或互不相交时自动改用精确交集矩阵，避免圆面积误导；同时可导出 exact region 成员 CSV，记录每个独有/交集区域或矩阵交集列对应的具体 feature 名称。交集很多时建议进一步使用 UpSet 图。</li>
<li><b>参数：</b>输入模式、集合名称、集合列、颜色、填充透明度、数量/百分比标签、零区域显示、ID 大写归一化和字体大小</li>
</ul>

<h4 style="color: #27ae60;">4b. UpSet图（UpSet Plot）</h4>
<p>用于比较多个候选 feature 集合的交集，尤其适合集合达到 4 个或更多、韦恩图会显得拥挤的多组学场景。</p>
<ul>
<li><b>数据：</b>包含 set_signature 和 intersection_size 的预计算交集表、宽表集合列，或包含 item 与 set/group 列的长表。Data Matrix Analysis 单次分析优先使用 <code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv</code>；Data Matrix Analysis 自动多组学整合优先使用 <code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/multiomics_upset_plot_data.csv</code>；AI 多组学整合优先使用 <code>multiomics_upset_intersections.csv</code>。</li>
<li><b>输出：</b>高清 UpSet 交集图，图中把 set size 柱子、集合名称和 membership matrix 分成独立区域；可额外导出 <code>upset_intersections.csv</code>，把每个交集柱对应到完整集合名和具体 feature 名称</li>
<li><b>参数：</b>输入模式、signature/size/member 列、Top 交集数、最大集合数、排序方式、数量标签、ID 大写归一化、交集柱颜色、集合大小柱颜色、active/inactive dots、连接线、每个集合的 palette 颜色和字体大小</li>
</ul>

<h4 style="color: #27ae60;">5. 网络图（Network Chart）</h4>
<p>以网络图形式展示基因-疾病关联关系，也支持功能基因互作网络。</p>
<ul>
<li><b>数据：</b>CSV/Excel，可包含 gene, disease, score（来自基因列表查询页面），也可使用 source/target、gene1/gene2 或 gene/pathway 形式的功能网络边表。</li>
<li><b>布局：</b>疾病分布在外围，连接数多的基因居中，虚线表示STRING蛋白互作关系</li>
<li><b>网络分类：</b>Network Chart 用于基因-疾病关联；Functional Evidence Network 用不同颜色连线表示证据/功能类型；Four-Method Hub Network 用于论文式 Degree、EPC、MCC、MNC 四方法 hub 基因筛选面板。</li>
<li><b>功能证据网络：</b>输入 source/target 边表，并用 evidence_type、network_type、interaction、relation 或 edge_type 等列区分 physical interaction、co-expression、predicted、co-localization、genetic interaction、pathway、shared protein domains 等连线类型。</li>
<li><b>四方法 hub 网络：</b>可输入 PPI 边表、基因/蛋白列表或基因-通路成员表。自动模式会保留已有的基因/蛋白 PPI 边表；其他输入先映射为 STRING 蛋白并查询带评分的物理或功能网络，再在本地执行 Degree、EPC、MCC、MNC 排名。超过 2,000 个标识符时，自动模式使用带版本的 STRING 公共蛋白信息和互作文件，在本地完成映射及网络过滤，不发送用户提交的标识符；批量模式要求新增互作蛋白数为 0，且只含综合评分而不含 API 通道分项评分。基因数量默认不设上限，改由实际网络规模保护：默认最多 30,000 个连通节点和 500,000 条保留边，两项均可配置，设为 0 表示明确关闭对应保护。绘图工具和 Agent 统一使用 expanded_v2 布局，放大四个方法子图、缩小画布外围及子图间空白，并将精确设置导出为 four_method_hub_layout_profile.csv。默认还会输出完整评分 PPI 边、STRING 蛋白映射与注释、未映射标识符、查询元数据、全部连通蛋白的方法评分、hub 分类和共识图；Top N 只控制图中面板，不会截断结果表。共享通路及 feature-to-omics/status 连线只作为查询种子，不会被当成物理 PPI。EPC 为确定性的本地近似算法，大型/稠密网络的 MCC 可能使用有记录的有界近似；该流程不会执行 Cytoscape/cytoHubba。</li>
<li><b>参数：</b>基因节点、疾病节点、基因-疾病连线、基因-基因连线颜色、节点大小、标签和 Top N 显示数量可调整。</li>
</ul>

<h4 style="color: #27ae60;">6. 气泡图（Bubble Plot）</h4>
<p>展示GSEA富集结果，气泡大小表示基因数量，颜色表示显著性。</p>
<ul>
<li><b>数据：</b>GSEA结果文件，需包含列：Term, NES, FDR（或pval）, gene count</li>
<li><b>参数：</b>自定义标题、配色方案</li>
</ul>

<h4 style="color: #27ae60;">7. 通路图（Pathway Chart）</h4>
<p>水平条形图展示各通路包含的基因数量，支持GO分类着色。</p>
<ul>
<li><b>数据：</b>GMT文件或基因-通路映射数据</li>
<li><b>GO分类：</b>自动检测BP/CC/MF三大类，分别着色并在底部显示图例</li>
<li><b>KEGG模式：</b>左侧显示通路ID，右侧图例显示完整通路名称</li>
</ul>

<h4 style="color: #27ae60;">8. 峰峦图（Ridge Plot）</h4>
<p>以重叠的密度曲线展示各富集通路中基因的表达分布。</p>
<ul>
<li><b>数据：</b>需要两个文件：GSEA结果文件 + p值结果文件（含基因表达数据）</li>
<li><b>参数：</b>显示的Top通路数量、自定义标题</li>
</ul>

<h4 style="color: #27ae60;">9. 上调下调通路图（Up-Down Pathway Chart）</h4>
<p>双向条形图，左右分别展示上调和下调通路。</p>
<ul>
<li><b>数据：</b>GMT文件 + p值结果文件（含log2fc列）</li>
<li><b>参数：</b>通路数量、上调/下调颜色自定义</li>
</ul>

<h4 style="color: #27ae60;">10. 弦表图（Chord Diagram）</h4>
<p>环形弦图展示基因与通路之间的关系，基于表达量着色。</p>
<ul>
<li><b>数据：</b>需要三个文件：基因-通路映射（GMT）+ GSEA结果 + 表达数据</li>
<li><b>参数：</b>通路数量、每条通路显示的基因数</li>
</ul>

<h4 style="color: #27ae60;">11. 网络通路图（Network Pathway Chart）</h4>
<p>以网络图形式展示通路-基因关系。</p>
<ul>
<li><b>数据：</b>GMT文件或基因-通路映射数据</li>
<li><b>参数：</b>自定义标题、颜色自定义</li>
</ul>

<h4 style="color: #27ae60;">12. 箱线图（Box Plot）</h4>
<p>展示不同样本分组中特定基因的表达量分布。</p>
<ul>
<li><b>数据：</b>表达矩阵 + 分组配置文件（CSV：样本名, 组名）；可选padj/FDR列或同目录ranked-features文件</li>
<li><b>参数：</b>从下拉菜单选择特定基因、各分组颜色自定义（动态颜色按钮）。图中显示该基因的padj；缺失时根据分组矩阵检验并进行BH校正。</li>
</ul>

<h4 style="color: #27ae60;">13. 小提琴图（Violin Plot）</h4>
<p>结合箱线图和核密度估计，展示各分组表达量分布的形状。</p>
<ul>
<li><b>数据：</b>表达矩阵 + 分组配置文件（格式同箱线图）</li>
<li><b>参数：</b>选择特定基因、各分组颜色自定义；图中会读取或计算该基因的padj。</li>
</ul>

<h4 style="color: #27ae60;">14. 弦图（Chord Chart）</h4>
<p>环形弦图展示GMT文件中通路与基因的关联关系，通路和基因分别占据两个分区。</p>
<ul>
<li><b>数据：</b>GMT文件（通路-基因关联）</li>
<li><b>参数：</b>Top通路数量、每条通路基因数、自定义标题</li>
</ul>

<h4 style="color: #27ae60;">15. 饼图（Pie Chart）</h4>
<p>圆形图展示各类别的占比。</p>
<ul>
<li><b>数据：</b>CSV/Excel，两列：类别名称、数值</li>
<li><b>参数：</b>自定义颜色、自定义标题</li>
</ul>

<h4 style="color: #27ae60;">16. 折线图（Line Chart）</h4>
<p>折线图用于展示数据趋势变化。</p>
<ul>
<li><b>数据：</b>CSV/Excel，两列：X轴标签、Y轴数值</li>
<li><b>参数：</b>数据点显示/隐藏、网格线开关、自定义颜色、自定义标题</li>
</ul>

<h4 style="color: #27ae60;">17. 柱状图（Bar Chart）</h4>
<p>纵向或横向柱状图，用于比较各类别的数值大小。</p>
<ul>
<li><b>数据：</b>CSV/Excel，两列：类别名称、数值</li>
<li><b>参数：</b>方向（纵向/横向）、数值标签显示/隐藏、网格线开关、自定义颜色、自定义标题</li>
</ul>

<h4 style="color: #27ae60;">18. Figure Composer（组合图）</h4>
<p>将已有 PNG/PDF 图像文件组合成适合展示、汇报或论文排版的多面板图。</p>
<ul>
<li><b>数据：</b>已生成的图片文件，或用户手动选择的 PNG/PDF 文件</li>
<li><b>布局：</b>可设置行数、列数、面板标签、面板标题、总标题、底部说明、间距、边框和辅助网格</li>
<li><b>用途：</b>把火山图、通路图、热图、网络图等结果整合为一张可下载的组合图</li>
</ul>

<h3 style="color: #16a085;">3. 通用操作说明</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0;">
<tr style="background: #ecf0f1;"><th style="padding: 8px; border: 1px solid #bdc3c7;">操作</th><th style="padding: 8px; border: 1px solid #bdc3c7;">说明</th></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>From local / 从缓存选择</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">先选择本地文件路径或侧边栏缓存文件，再点击对应行的<b>加载数据</b>按钮读取列名、校验文件并刷新图表专属控件。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>格式提示 (?)</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">点击文件输入框旁的 (?) 图标查看该图表所需的数据格式。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>颜色自定义</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">点击颜色按钮打开颜色选择器，修改后立即应用到图表。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>自定义标题</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">在标题输入框中填写自定义标题，留空则使用默认标题。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>图例开关</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">使用"隐藏图例"/"显示图例"按钮控制图例的显示与隐藏。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>最大化 / 还原</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">点击"最大化"全屏查看图表，点击"还原"返回正常视图。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Background</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">设置导出背景：Auto、Transparent 或 White。Auto 模式下普通图表默认透明背景，Figure Composer 默认白色背景。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>Padding</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">设置导出图片周围留白。数值越小裁剪越紧，若标题、标签或图例容易被裁切，可适当增大。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>保存图片</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">按照当前 Background 和 Padding 设置只导出当前选择的格式。默认使用 PDF，适合论文级矢量输出；如选择 PNG、JPEG 或 SVG，则只保存对应格式。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>绘制按钮</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">点击"绘制"按钮，使用当前参数渲染图表，结果显示在右侧预览面板。</td></tr>
<tr><td style="padding: 8px; border: 1px solid #bdc3c7;"><b>AI Assistant 图片预览</b></td><td style="padding: 8px; border: 1px solid #bdc3c7;">AI Agent 生成的图片会在对话中预览，双击预览图可打开原图。</td></tr>
</table>

<h3 style="color: #16a085;">4. Data Matrix Analysis 缓存文件使用指南</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0; font-size: 13px;">
<tr style="background: #ecf0f1;"><th style="padding: 6px; border: 1px solid #bdc3c7;">缓存文件</th><th style="padding: 6px; border: 1px solid #bdc3c7;">在可视化绘图中的用途</th></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/Volcano_Plot/volcano_plot_data.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">火山图输入，包含 log2fc、p 值/FDR、显著性状态和 feature 标识。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/Heatmap/heatmap_matrix.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">热图使用的处理后表达/强度矩阵。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/Heatmap/heatmap_group_config.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">热图的样本分组配置文件。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/PCA_Plot/pca_sample_qc.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">样本均值、中位数、缺失率、零值率等 QC 指标，可辅助 PCA 解释。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Supporting_Files/QC_Review/feature_qc.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">feature 层面 QC，用于复核检出率、缺失率、CV、组内稳定性，以及蛋白组/代谢组过滤和插补是否合理。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/PCA_Plot/pca_plot_data.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">内置 PCA 图输入数据，包含 sample、group、PC1/PC2/PC3 和方差解释比例，用于检查样本分离、离群样本和潜在批次结构。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Multi_Omics/Omics_Correlation_Plot/omics_correlation_plot_data.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">Omics Correlation Plot 输入数据，记录至少两个组学层共同出现的 feature 的成对 log2fc_x/log2fc_y。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/General/group_summary_for_bar_line_plots.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">组均值、均值差、feature 摘要，可用于柱状图、折线图、热图或自定义图。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Expression_QC/Heatmap/heatmap_ranked_features.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">候选 feature 复核与后续作图，便于选择热图、箱线图、小提琴图或富集分析对象。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">韦恩图优先输入文件，宽表列已经整理为 significant、up、down、candidate、high-confidence 和 top-ranked 等候选集合。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_members.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">长表成员审查文件，用于查看每个 feature 为什么进入某个集合，并保留 log2fc、p 值、方向、排序分数和优先级。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">UpSet图优先输入文件，记录精确集合签名、交集大小和成员名称，适合集合较多、韦恩图会显得拥挤时使用。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;"><code>Visualization_Plotting/Multi_Omics/Multi_Omics_Priority_Plot/multiomics_priority_plot_support_summary.csv</code></td><td style="padding: 6px; border: 1px solid #bdc3c7;">单次分析内的跨组学证据汇总表；若导入多个组学结果表，还会生成 <code>multiomics_priority_plot_data.csv</code>。</td></tr>
</table>

<h3 style="color: #16a085;">5. 数据格式速查表</h3>
<table style="border-collapse: collapse; width: 100%; margin: 10px 0; font-size: 13px;">
<tr style="background: #ecf0f1;"><th style="padding: 6px; border: 1px solid #bdc3c7;">图表</th><th style="padding: 6px; border: 1px solid #bdc3c7;">所需列/格式</th></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">火山图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">gene_name, padj, log2fc</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">热图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">第一列=基因名，其余列=样本表达值</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">PCA图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">sample, group, PC1, PC2；可选 PC3 和方差解释比例列</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">多组学相关图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">配对表：log2fc_x, log2fc_y, omics_pair；可选 feature_name、direction_pair。也支持 feature_key、omics_type、log2fc 形式的标准化长表。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">韦恩图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">集合宽表、包含 item 和 set/group 的长表，或手动 feature 列表；Data Matrix Analysis 的 <code>Visualization_Plotting/Set_Enrichment/Venn_Plot/venn_plot_data.csv</code> 是推荐缓存输入。软件会自动识别所有非空集合，简单 2-3 组画真实韦恩圆；4 组及以上、子集/嵌套、完全相同或互不相交时自动切换为精确交集矩阵。交集很多、需要系统比较多集合组合时请使用 UpSet 图。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">UpSet图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">包含 set_signature/intersection_size 的预计算交集表、宽表集合列，或 item/set 长表；Data Matrix Analysis 的 <code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/upset_plot_data.csv</code>、Data Matrix Analysis 自动整合的 <code>Visualization_Plotting/Set_Enrichment/UpSet_Plot/multiomics_upset_plot_data.csv</code> 和 AI 的 <code>multiomics_upset_intersections.csv</code> 是推荐缓存输入。图上会把 set size、带 n 值的集合名和交集矩阵分栏显示，避免长名称挤压点阵；交集柱、集合大小柱、active dots、inactive dots、连接线和每个集合的 palette 颜色都可以调整。</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">网络图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">gene, disease, score；或 source/target、gene1/gene2、gene/pathway 功能边表，可选 function/category 列</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">气泡图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">Term, NES, FDR（或pval）</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">通路图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">GMT格式或通路-基因映射</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">峰峦图 / 上调下调图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">GSEA文件 + 含log2fc的p值文件</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">箱线图 / 小提琴图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">表达矩阵 + 分组配置（sample_name, group_name）</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">弦图 / 弦表图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">GMT文件（通路-基因关联）</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">饼图 / 折线图 / 柱状图</td><td style="padding: 6px; border: 1px solid #bdc3c7;">两列：类别/标签, 数值</td></tr>
<tr><td style="padding: 6px; border: 1px solid #bdc3c7;">Figure Composer</td><td style="padding: 6px; border: 1px solid #bdc3c7;">PNG/PDF 图片文件，按行列组合成多面板图</td></tr>
</table>

<h3 style="color: #16a085;">6. AI Assistant Agent 支持</h3>
<p>AI Assistant 可以基于用户提供的文件或之前生成的结果文件，调用支持的可视化绘图功能生成图像；也可以先整合多个转录组/蛋白组/代谢组结果表，生成可缓存的候选表、Omics Correlation 输入表、韦恩图输入表、UpSet 交集输入表和网络边表。它会优先使用软件内置绘图函数，尽量复用与本页面一致的绘图代码，在对话中预览生成图片，并把 PNG/PDF 等结果保存到设置的 AI Output Folder。</p>
<ul>
<li>Agent 支持生成火山图、热图、PCA图、韦恩图、UpSet图、网络图、功能基因网络图、气泡图、通路图、峰峦图、上调下调通路图、弦图、网络通路图、箱线图、小提琴图、饼图、折线图、柱状图和 Figure Composer 组合图。</li>
<li>对于超出内置图表类型的需求，Agent 可以准备自定义绘图模板和参数说明，但不会自动运行任意自定义代码。</li>
<li>在对话中双击 AI 生成的图片预览，可以打开原图。</li>
</ul>

<h3 style="color: #16a085;">7. 常见问题</h3>
<ul>
<li><b>问：点击绘制后图表空白？</b> — 请检查数据文件格式是否符合要求，点击 (?) 图标查看格式提示。</li>
<li><b>问：颜色显示不正确？</b> — 点击颜色按钮重新设置。默认颜色已针对可读性进行优化。</li>
<li><b>问：如何使用缓存文件？</b> — 在其他分析页面保存的文件会自动缓存到侧边栏。点击"从缓存选择"只会填入路径，仍需要点击对应行的"加载数据"来读取和刷新控件。</li>
<li><b>问：能否保存为矢量格式？</b> — 可以，保存时选择 PDF 或 SVG 格式，适用于论文发表等高质量输出需求。</li>
<li><b>问：图表太小看不清？</b> — 点击"最大化"全屏查看，或保存为PDF后用外部软件打开。</li>
<li><b>问：为什么保存出来是透明背景？</b> — 普通图表在 Auto 模式下默认透明背景；如果需要白底，请把 Background 改为 White。</li>
<li><b>问：怎么把多张图合成一张？</b> — 选择 Figure Composer，加载已保存的图片文件，设置行列、面板标签和标题，然后导出组合图。</li>
</ul>
</div>
''',
    },
}



