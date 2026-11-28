from html import escape

from .help_charts import render_chart_guide
from .translations import TRANSLATIONS


def zh_control_label(key):
    return TRANSLATIONS["zh"][key]


def _workflow(zh, file_name):
    if zh:
        return (
            "选择工具并串联分析",
            [
                ("从当前输入出发", (
                    ("矩阵", "有特征×样本矩阵时进入数据矩阵分析。确定输入尺度和统计设计，运行分析并导出结果。"),
                    ("基因列表或单个标识符", "有候选列表时进入基因集注释。要逐个查看疾病证据、相关基因或功能信息时，进入单基因关联。"),
                    ("差异表和基因集", "进入基因集富集分析。根据问题选择排序富集、前景与背景富集，或单一剖面的富集评分。"),
                    ("分析结果或已整理的数据", "进入科学可视化，选与输入相符的图形模块。已有面板可送入 Figure Composer 拼版。"),
                    ("对话任务", "进入 AI Assistant，配置服务、附上所需文件，并描述分析、查询、绘图或导出要求。"),
                )),
                ("按顺序完成并检查每一步", (
                    ("先准备文件", "保留列标题，核对标识符、样本名、单位和尺度。把样本分组、批次或其他必要元数据与矩阵列名对齐。"),
                    ("设置并运行", "选择合适的页面。通过本地选择或缓存填入路径，再对每个输入点击相应的加载按钮。核对列、分组、对比、方法和阈值后开始运行。"),
                    ("分用途保存", "保留完整统计表供复查和预排序 GSEA。按所选规则筛出的候选用于注释或其他下游任务。富集完成后分别保存统计结果和绘图数据。"),
                    ("衔接下一页", "从缓存或输出目录找到上一步保存的文件。确认新页面读到正确的方法、对比和显著性列，再生成图形或报告。"),
                )),
                ("通用界面、缓存和文件预览", (
                    ("字体与语言", f"在侧栏用“{zh_control_label('sidebar_font_size')}”和“{zh_control_label('sidebar_language')}”调整界面字体和中英文。在“{zh_control_label('sidebar_help')}”下选择主题，或点击控件标题旁的帮助标记。"),
                    ("目录", f"在数据矩阵分析中展开“Setting”，设置“{zh_control_label('storage_import_folder')}”和“{zh_control_label('storage_output_folder')}”，再点击“Save Setting”。AI Assistant 可以另设任务输出目录。导出时可另选位置。"),
                    ("临时文件和持久缓存", f"“{zh_control_label('sidebar_temp_files')}”列出本次会话的临时副本和中间结果。右键可打开、查看信息、重命名或删除，也可用“移动到文件”将需要保留的文件移入“{zh_control_label('sidebar_files')}”。删除操作会实际移除对应缓存目录内的文件，操作前可查看文件信息核对路径，并将需保留的结果另存到输出目录。"),
                    ("文件信息", "双击缓存项或选择查看信息，进入文件信息页。核对路径与预览内容。较长表格可翻页，点击返回回到原页面。"),
                    ("退出", f"先确认正在运行的任务。需要继续使用本次会话的中间文件时，保存到输出目录、移入“{zh_control_label('sidebar_files')}”，或按退出提示保留临时副本。"),
                )),
            ],
            "",
        )
    return (
        "Choose tools and connect analysis stages",
        [
            ("Start from the available input", (
                ("Matrix", "Open Data Matrix Analysis for a feature-by-sample matrix. Set the input scale and statistical design, run the analysis, and export results."),
                ("Gene list or single identifier", "Use Gene Set Annotation for a candidate list. Use Single-Gene Association to inspect disease evidence, related genes, or functions for a single gene."),
                ("Differential table and gene sets", "Open Gene Set Enrichment Analysis. Choose ranked enrichment, foreground/background enrichment, or a single-profile score."),
                ("Analysis results or plot-ready data", "Open Scientific Visualization and select a module that matches the input. Use Figure Composer to assemble existing panels."),
                ("Chat task", "Open AI Assistant, configure the provider, attach required files, and describe the analysis, query, plot, or export you need."),
            )),
            ("Run and review each stage", (
                ("Prepare files", "Keep headers and check identifiers, sample names, units, and scale. Match the group, batch, and other metadata to matrix columns."),
                ("Configure and run", "Choose local files or From Cache, then use the relevant load button for each input. Check columns, design, contrast, method, and thresholds before running."),
                ("Keep outputs for their intended purpose", "Save a complete statistical table for review and preranked GSEA. Use the filtered candidates for annotation or another downstream task. Export enrichment results and plotting data separately."),
                ("Continue to the next page", "Find the upstream output in cache or your output folder. Verify the method, contrast, and significance column before drawing or reporting results."),
            )),
            ("Global controls, cache, and file preview", (
                ("Font and language", "Use Font Size and Language in the sidebar. Open Help by topic, or select the help marker beside a supported control heading."),
                ("Folders", "In Data Matrix Analysis, expand Setting and save the default import and output folders. AI Assistant has its own optional output folder. Export dialogs allow another destination."),
                ("Temporary files and persistent cache", "Temp Files lists session copies and intermediates. Its menu offers open, view information, move to Files, rename, and delete. Use Files for persistent cached outputs. Delete removes the corresponding file within the cache directory. Review its path in file information and export results you need to retain before deleting."),
                ("File information", "Double-click a cache entry or select View Information. Review the path and contents, use the page controls for longer previews, and return to the previous page."),
                ("Exit", "Check any running task. Save intermediates you need to the output folder, move them to Files, or choose to keep session copies when closing."),
            )),
        ],
        "",
    )


def _raw_data(zh, file_name):
    complete = file_name("pvalue_results.csv")
    subset = file_name("significant_pvalue_results.csv")
    if zh:
        return (
            "从矩阵导入到统计结果导出",
            [
                ("设置并载入矩阵", (
                    ("保存目录设置", f"展开“Setting”。分别浏览或填写“{zh_control_label('storage_import_folder')}”和“{zh_control_label('storage_output_folder')}”，再点击“Save Setting”。"),
                    ("选择分析模式", f"通用数值矩阵选择“{zh_control_label('page2_mode_numeric')}”。转录组、蛋白组和代谢组使用“{zh_control_label('page2_mode_omics')}”，并在添加每个文件前选择相应的组学类型。"),
                    ("设置 ID 与测量尺度", "转录组需要 Ensembl 基因 ID 转换时，启用转换并选择 Human 或 Mouse。添加每份文件前，按真实尺度设置“输入矩阵已经过 log2 转换”。类型和尺度会随文件记录，选中已有条目可核对。要更正已有条目，移除后以正确设置重新添加并加载。原始计数用于计数模型，标准化或 log 尺度值用于相应连续数据方法。"),
                    ("管理输入列表并加载", f"使用“{zh_control_label('btn_add_file')}”或“{zh_control_label('btn_from_cache')}”添加路径。用“{zh_control_label('btn_remove_selected')}”删除选中条目，或用“{zh_control_label('btn_clear_all')}”清空列表。选好后点击“{zh_control_label('btn_load_data')}”。"),
                    ("检查列和数据画像", "查看 ID 列、样本列与识别出的数据规模、尺度、缺失信息和方法建议。多文件加载后，使用当前表显示的样本名配置分组，尤其注意文件来源前缀。"),
                )),
                ("建立分组和对比", (
                    ("手动配置", f"选择“{zh_control_label('page2_radio_custom_input')}”。按 group_name=[sample_column_1,sample_column_2] 的语法填写，多个组用英文分号分隔。点击“{zh_control_label('page2_btn_submit_custom')}”，检查对比下拉框是否出现预期组名。样本名单使用加载后显示的完整列名。"),
                    ("快速配置", f"选择“{zh_control_label('page2_radio_quick_generate')}”，点击“{zh_control_label('page2_btn_open_quick_config')}”。自动模式读取实际前缀和匹配样本，自定义模式手动设置前缀及数量。填写 Number of Groups、Custom Name 和 Sets，再为每条 Prefix / Columns 规则指定范围。编号从 1 开始，可用 1-3、1,2,3 或 1,4-5。自动模式编号对应匹配列表的位置，自定义模式生成前缀加编号的列名。点击 Apply Configuration，返回后复核组内样本数。"),
                    ("分组文件", f"选择“{zh_control_label('page2_radio_group_file')}”，选好 CSV、TSV 或 Excel 后在该行点击“{zh_control_label('btn_load_data')}”。前两列为样本和组别，后续列可提供 Fisher 分层及协变量。查看预览，核对列名、重复样本和组大小，再用“{zh_control_label('page2_btn_submit_group_file')}”应用。批次校正在下方批次区域单独配置。"),
                    ("两组对比", "选两组模式并指定实验组和对照组。正 log2FC 对应实验组相对对照组升高。配对检验前核对配对关系及样本顺序。"),
                    ("多组对比", "选多组模式并核对参与的组。使用对照式对比时，选对照并勾选要比较的实验组。查看总体检验和各事后对比各自的统计列。"),
                )),
                ("选择和配置统计方法", (
                    ("计数或连续值", "原始 RNA-seq 计数可用 PyDESeq2 或 R DESeq2。连续表达或丰度可用 limma 风格方法，或按设计选独立样本 t 检验、配对 t 检验、Mann–Whitney U 或配对 Wilcoxon 等。原生 R limma-voom 可在 AI Assistant 中明确请求。"),
                    ("总体和事后检验", "多组时选择 ANOVA、Welch ANOVA 或 Kruskal–Wallis 等适合设计的总体检验，并设置 BH 或 BY 校正。需要定位组间差异时启用事后检验，选匹配的 Tukey、Games–Howell 或 Dunn。"),
                    ("效应收缩", "两组 PyDESeq2 会显示自适应 MAP LFC 收缩，两组 Limma-style 会显示预测经验贝叶斯 LFC 收缩，均默认关闭。启用后保存的 log2fc 为收缩效应，pvalue 与 padj 仍来自原拟合。R DESeq2 不显示此 PyDESeq2 收缩开关。后续效应阈值会作用于保存的 log2fc。"),
                    ("协变量", "载入含额外列的分组元数据，启用模型协变量，分别多选 Continuous 和 Categorical 项。同一列只能选一种类型，且不能重复选作 Fisher 分层。按设计决定是否在每个模型或分层内标准化连续项。配对 t 检验及当前秩检验路径不支持同时调整协变量。"),
                    ("Fisher 分层合并", "在分组表第三列或后续列提供分层变量，选择 Fisher 法并指定该列。至少需要两个独立分层，且每层每个入选组至少两个样本。保持各层对比方向一致，核对样本、组别和分层值完整对应，再查看分层与合并统计。"),
                    ("批次校正", "必要时启用批次校正。按方法选择在 DESeq2 模型中加入批次因子，或对归一化与 log2 矩阵使用 pyComBat。加载样本–批次表或每批一个的数据文件，检查并编辑识别出的样本分配。"),
                )),
                ("运行、解读和保存", (
                    ("运行统计", f"核对设置后点击“{zh_control_label('page2_btn_calculate')}”，运行差异表达或丰度分析。查看进度、数据校验提示和统计结果。"),
                    ("阅读表格", "检查特征标识、对比方向、log2FC、原始 p 值、校正 p 值及可用的 baseMean。多组结果还要检查总体统计与成对对比。"),
                    ("完整导出", f"选择“{zh_control_label('page2_save_option_all')}”，再点击“{zh_control_label('page2_btn_save_pvalue')}”。两组模式下，完整表通常为 {complete}。检查输出路径和用于后续绘图的子目录。"),
                    ("阈值导出", f"选择“{zh_control_label('page2_save_option_filter')}”，至少启用一个条件。p 值严格小于阈值，|log2FC| 严格大于阈值，baseMean 大于或等于阈值。多个勾选条件必须同时满足，保存时直接筛选已有统计结果。两组模式下，筛选表通常为 {subset}。核对所选原始或校正指标、比较符号及保留行数。"),
                    ("继续分析", "用完整差异表做预排序 GSEA。用匹配的候选 ID 做注释。按图形模块从缓存加载火山图、热图、PCA 或其他已产出的绘图表。"),
                )),
            ],
            "",
        )
    return (
        "Import a matrix, analyze it, and export the results",
        [
            ("Configure and load matrix inputs", (
                ("Save the folders", "Expand Setting, choose the Default Import Folder and Output Folder, then click Save Setting."),
                ("Choose an analysis mode", "Select General Numerical Analysis for a generic numerical matrix. Use Omics Feature Analysis for transcriptome, proteome, or metabolome inputs and select the layer before adding each file."),
                ("Set ID conversion and scale", "Enable supported transcriptome Ensembl conversion and select Human or Mouse when needed. Before adding each file, set Input matrix is already log2-transformed from its actual scale. Each file retains its layer and scale. Review existing entries and remove/re-add/reload any entry that needs correction. Use raw counts for count models and a continuous-data method for normalized or log-scale values."),
                ("Manage the list and load", "Use Add File or From Cache to select paths. Remove Selected drops chosen entries and Clear All empties the list. Click Load Data when your inputs are ready."),
                ("Review columns and the data profile", "Check the ID and sample columns, dimensions, scale, missingness, and the method suggestion. Group samples by the displayed column names after loading, including any source prefixes added during a merge."),
            )),
            ("Define groups and contrasts", (
                ("Manual group design", "Select Manual group definition and enter group_name=[sample_column_1,sample_column_2], separating groups with semicolons. Click Apply Group Design and check that the expected names appear in the contrast selectors. Use complete column names from the loaded table."),
                ("Quick configuration", "Select Auto-detect groups from column names and click Open Group Editor. Auto mode reads actual prefixes and matching samples. Custom mode lets you enter prefixes and counts. Set Number of Groups, Custom Name, and Sets, then choose Prefix / Columns rules. Indices start at 1 and accept 1-3, 1,2,3, or 1,4-5. Auto mode indexes the matched list. Custom mode generates prefix-plus-index names. Click Apply Configuration and review group sizes on return."),
                ("Group-file design", "Select Import group design file and load a CSV, TSV, or Excel file on its row. Its first two columns are sample and group. Later fields can supply Fisher strata or covariates. Review the preview, names, duplicates, and group sizes, then click Apply Group File. Configure batch adjustment separately in the batch area."),
                ("Two-group comparison", "Set the case and control groups. Positive log2FC means higher values in the case group. For a paired test, verify the pairing and sample order."),
                ("Multi-group comparison", "Review which groups are included. For comparisons against a common control, set it and select the case groups. Inspect omnibus and post-hoc contrast results separately."),
            )),
            ("Select and configure the statistics", (
                ("Counts or continuous values", "Use PyDESeq2 or R DESeq2 for raw RNA-seq counts. For continuous expression or abundance, choose a limma-style model or a design-appropriate independent t-test, paired t-test, Mann–Whitney U, or paired Wilcoxon test. Request native R limma-voom in AI Assistant."),
                ("Omnibus and post-hoc tests", "Choose ANOVA, Welch ANOVA, or Kruskal–Wallis as appropriate and set BH or BY adjustment. Enable post-hoc analysis to locate differences and select Tukey, Games–Howell, or Dunn as appropriate."),
                ("Effect shrinkage", "Two-group PyDESeq2 exposes adaptive MAP LFC shrinkage, while two-group Limma-style exposes predictive empirical-Bayes LFC shrinkage. Both start off. Enabling one saves a shrunken log2fc while pvalue and padj retain their original-fit origin. R DESeq2 does not expose the PyDESeq2 switch. Subsequent effect filtering uses the saved log2fc."),
                ("Covariates", "Load group metadata with extra columns, enable covariates, and select one or more Continuous and Categorical fields. Give each field one type and keep the Fisher stratum separate. Choose within-model or within-stratum standardization as appropriate. Paired t-tests and current rank-test paths reject simultaneous covariate adjustment."),
                ("Stratified Fisher combination", "Provide a stratum field in the third or later design columns. Select Fisher's method and that field. Require at least two independent strata and two samples per selected group in each. Keep contrasts consistent and align sample, group, and stratum values, then inspect separate and combined statistics."),
                ("Batch correction", "Enable batch adjustment if needed. Choose a batch factor in the DESeq2 model or pyComBat on a normalized/log2 matrix. Load sample-to-batch metadata or one matrix per batch, then check and edit assigned samples as needed."),
            )),
            ("Run, interpret, and save", (
                ("Run the analysis", "Review all settings, click Run Differential Expression/Abundance Analysis, and check progress, validation messages, and the result area."),
                ("Read the results", "Check feature identifiers, contrast direction, log2FC, raw and adjusted p values, and baseMean where available. For multi-group results, also review the omnibus and pairwise fields."),
                ("Export everything", f"Choose Export all results and export. A complete two-group table is usually {complete}. Check the output location and any plot-ready subfolders."),
                ("Export a filtered subset", f"Choose Export threshold-filtered results and enable at least one condition. P-values must be strictly below their cutoff, absolute log2FC strictly above, and baseMean at or above. All enabled conditions must pass. Export filters the existing statistics. A filtered two-group result is usually {subset}. Check the raw or adjusted metric, operators, and retained rows."),
                ("Continue downstream", "Use the complete table for preranked GSEA, the appropriate candidate IDs for annotation, and the matching plot-ready output for volcano, heatmap, PCA, or other charts."),
            )),
        ],
        "",
    )


def _gene_list(zh, file_name):
    if zh:
        return (
            "基因集注释的输入、查询和导出",
            [
                ("准备和加载基因列表", (
                    ("确定列表来源", "准备有列标题的基因列表或包含基因标识的统计结果。用筛选结果作为候选时，先保留其对比方向、显著性列和筛选条件。"),
                    ("选择物种并加载", f"选择对应物种，通过“{zh_control_label('btn_browse_ellipsis')}”或“{zh_control_label('btn_from_cache')}”选择输入，再点击“{zh_control_label('btn_load_data')}”。检查用于查询的标识符列和实际读入的行。"),
                )),
                ("查询和导出疾病关联", (
                    ("设置范围", f"按需填写“{zh_control_label('page3_label_disease_filter')}”输入框。点击“{zh_control_label('page3_btn_query_diseases')}”，再查看返回的疾病及其证据。"),
                    ("选择和查看疾病", "在疾病选择区单独勾选所需疾病，或用全选与取消全选。检查每个疾病对应的输入基因、关联分数和查询结果。"),
                    ("保存表格或网络输入", "用保存结果留存疾病关联表，用保存网络图数据生成可用于 Network Chart 的输入。作图前检查基因、疾病和关联分数列。"),
                )),
                ("查询通路并导出映射", (
                    ("选择注释库", "按需要勾选 KEGG、GO、Reactome，并核对物种支持的资源。Reactome 可选内置注释、本物种在线富集、本物种批量注释或映射到人的在线富集。按所需的物种和结果类型选择模式。"),
                    ("控制查询行", f"勾选“{zh_control_label('page3_checkbox_pathway_input_filter')}”后，可按校正 p 值或 FDR、原始 p 值、任一分层的原始 p 值，或按选定列取 Top N。核对列与阈值。关闭筛选可使用已加载的列表。"),
                    ("按通路或代谢物查询", "需要时填写通路名称筛选。分析代谢物时，从本地或缓存选择匹配的 Metabolite Mapping CSV/GMT，需要替换时可清空映射再选择。"),
                    ("浏览结果分区", "在通路–基因映射中核对命中条目及成员。在 GO 和 Reactome 分区查看相应术语、类别或稳定 ID。统计富集的显著性可到富集页计算和核对。"),
                    ("导出下游输入", "保存通路查询结果，按产出类型保留映射表和可用的 GMT。进行标准预排序 GSEA 时，另准备与研究物种匹配的完整基因集库。"),
                )),
                ("管理 KEGG 物种资源", (
                    ("浏览在线物种", "从物种旁的管理入口打开物种管理。加载在线列表，使用代码、名称或分类搜索，并按已安装或可下载状态确认资源。"),
                    ("安装、导入和维护", "选择所需物种进行批量下载，或通过本地导入使用有效的 KEGG 层级文件。可在已安装列表管理名称或移除可移除的资源。"),
                    ("回到注释页", "返回后重新选定物种，对照标识符和资源，再运行查询。按需要导出在线资源列表留存。"),
                )),
            ],
            "",
        )
    return (
        "Load, query, and export gene-set annotations",
        [
            ("Prepare and load the input", (
                ("Choose the list", "Prepare a headered gene list or a statistical table with gene identifiers. For candidates from a filtered result, keep the contrast, significance column, and selection rules."),
                ("Set the species and load", "Choose the matching species. Select the file through From local or From Cache, then click Load Data. Check the identifier column and loaded rows."),
            )),
            ("Query and export disease associations", (
                ("Set the scope", "Apply a disease name filter when needed. Click Query Disease Associations and review the returned diseases and evidence."),
                ("Choose diseases to review", "Select diseases individually or use the select-all control. Check input genes, association scores, and results for each selected disease."),
                ("Save results or network inputs", "Use Export Results for the association table and Export Network Table for Network Chart. Check the gene, disease, and score fields before drawing."),
            )),
            ("Query pathways and export mappings", (
                ("Select resources", "Enable the relevant KEGG, GO, or Reactome resources for the species. Reactome offers bundled annotation, online enrichment in the native species, native-species batch annotation, and online enrichment projected to Human. Choose the desired organism and result type."),
                ("Control the query rows", "With Apply filter enabled, choose adjusted p value/FDR, raw p value, any-stratum raw p value, or Top N by a selected column. Check the field and cutoff. Disable the filter to use the loaded list."),
                ("Set a pathway filter or metabolite mapping", "Enter a pathway name filter if needed. For metabolite inputs, load the matching Metabolite Mapping CSV/GMT from disk or cache. Clear or replace the mapping as needed."),
                ("Review the results by resource", "Check matched entries and members in Pathway-Gene Mapping. Use the GO and Reactome results to review terms, categories, and stable IDs. Use the enrichment page for statistical enrichment estimates."),
                ("Export downstream inputs", "Export Pathway Mapping and retain the mapping and available GMT. Supply a complete species-matched library for standard preranked GSEA."),
            )),
            ("Manage species resources", (
                ("Browse organisms", "Open Manage beside the species selector. Load the online overview and search by code, name, or taxonomy. Check the installed and downloadable statuses."),
                ("Install, import, and maintain", "Download selected available organisms or import a valid local KEGG hierarchy. Use the installed list to rename or remove resources where offered."),
                ("Return to annotation", "Select the species again after managing its resource, check identifier compatibility, and run the query. Export the online overview if you need a copy."),
            )),
        ],
        "",
    )


def _single_gene(zh, file_name):
    if zh:
        return (
            "查询并复核单基因关联",
            [
                ("输入和搜索", (
                    ("输入标识符", "在基因名称栏输入待核查的标准基因符号。当前单基因疾病查询按 human 解析标识符，输入前核对符号所属物种。"),
                    ("执行查询", "点击搜索关联疾病，等待关联结果。查询为空时，检查符号、别名与在线资源的连通性。"),
                )),
                ("阅读结果与保存", (
                    ("查看疾病证据", "逐项查看疾病名称、关联分数和可见的数据库证据。如需与本次数据比较，同时打开统计结果，核对同一基因的对比方向和效应。"),
                    ("查看相关基因和功能", "按结果区的类别查看相关基因、GO 注释和 KEGG 通路，核对数据来源。可在基因集注释页对多个候选做相同资源的批量查询。"),
                    ("导出和复查", "使用保存结果，选择导出位置，打开导出文件确认基因标识、查询结果和要保留的证据。"),
                )),
            ],
            "",
        )
    return (
        "Search and review a single gene",
        [
            ("Enter and search", (
                ("Enter the identifier", "Type the standard gene symbol in Gene Name. The current single-gene disease lookup resolves identifiers using human as its species, so check the organism associated with the symbol."),
                ("Perform the query", "Click Search Disease Associations and wait for the result area. On an empty result, check the symbol, aliases, and connectivity to the lookup resources."),
            )),
            ("Read and export the results", (
                ("Review disease evidence", "Inspect each disease title, association score, and available database evidence. For comparison with your own data, open the corresponding row in your statistical result and check its contrast and effect."),
                ("Review related genes and functions", "Use the related-gene, GO, and KEGG result sections and check the underlying source. Use Gene Set Annotation to inspect the same type of resource across multiple candidates."),
                ("Export and verify", "Choose Export Results, select a destination, and open the exported file to check its gene identifier, results, and evidence."),
            )),
        ],
        "",
    )


def _pathway(zh, file_name):
    if zh:
        return (
            "配置、运行和导出基因集富集结果",
            [
                ("分别加载特征数据和基因集", (
                    ("载入统计表或数值剖面", f"在统计表输入行选择本地文件或通过“From Cache”选文件，再点击“{zh_control_label('page4_btn_load_data')}”。预排序 GSEA 使用完整可排序特征表，ORA 依设置使用统计表或已筛选的名单，单剖面 ssGSEA 使用所选样本或数值列。"),
                    ("载入通路库", f"在第二行选择 CSV、GMT 或支持的 KEGG 层级文件，再点击“{zh_control_label('page4_btn_load_gene_sets')}”。核对集合范围、物种和 ID。GMT 包含集合名、描述或稳定 ID 以及由制表符分隔的成员。"),
                    ("指定列和物种", "核对 Gene ID、GSEA Rank、ORA p 值或 FDR、log2FC、适用的组学类型列和物种。只有所选方法使用的列需要参与相应计算。"),
                )),
                ("按研究问题选择方法", (
                    ("GSEA", "选 GSEA，使用连续排序列。需要方向时使用有符号的统计量。运行前确认对比方向及输入表的参与特征。"),
                    ("ORA", "选 ORA，需要从统计表筛前景时启用基因过滤，选择原始或校正 p 值列，并按需设置绝对效应阈值与上下调方向。输入已是前景名单时，按需要关闭重复筛选。"),
                    ("检查背景", "在完整统计表模式下，默认背景来自其中可用的特征。存在预先定义的检测背景时，载入自定义背景，确认它涵盖可匹配的前景成员。"),
                    ("ORA + GSEA 与 ssGSEA", "要从同一输入执行前景富集和完整排名时选 ORA + GSEA，核对两套所需列。只对一个样本或指定数值剖面评分时选单剖面 ssGSEA，并确认评分列。"),
                )),
                ("阈值、去冗余、运行和保存", (
                    ("设定结果阈值", "选择对当前方法有效的指标和阈值。GSEA 可按 p 值、FDR 或 NES 等查看，ORA 可按显著性或富集量查看，单剖面 ssGSEA 可按分数或命中数查看。"),
                    ("可选通路去冗余", "启用后选择适合当前基因集的相似性方法与阈值。GO 可用 Wang，其他集合可用 Jaccard 或重叠系数。是否使用代表条目生成下游图，另由对应选项控制。"),
                    ("运行并检查", "点击运行分析。核对匹配的特征数、映射后的集合大小、输出方法和对比方向。结果稀少时检查 ID、集合覆盖和设置的筛选条件。"),
                    ("按方法读表", "GSEA 重点看 ES、NES、显著性和可用的 leading-edge 成员。ORA 重点看前景与背景比例、富集倍数和显著性。ssGSEA 读选定剖面的得分。"),
                    ("保存分析和绘图数据", "选择完整或筛选后的保存范围，分别使用保存分析结果和保存绘图数据。GSEA 用含有效 NES 的表接气泡图、山脊图或上下调通路图；ORA 可用命中成员映射接通路图或关系图；单剖面 ssGSEA 按 GSVA Score 阅读评分，整理通路与评分两列后可接通用图表。"),
                )),
            ],
            "",
        )
    return (
        "Configure, run, and export gene-set enrichment",
        [
            ("Load feature data and gene-set definitions separately", (
                ("Load the statistical table or numeric profile", "Select a local or cached input on the statistical table row and click Load Data. Use a complete rankable table for GSEA, a statistical table or screened list for ORA, and the chosen sample or numerical column for single-profile ssGSEA."),
                ("Load the library", "Choose a CSV, GMT, or supported KEGG hierarchy on the second row and click Load Gene Sets. Check the collection, species, and IDs. A GMT row holds a name, description or stable ID, and tab-separated members."),
                ("Map columns and species", "Review the gene ID, GSEA rank, ORA p-value or FDR, log2FC, applicable omics type, and species. Configure the columns used by the method you selected."),
            )),
            ("Choose the appropriate method", (
                ("GSEA", "Select GSEA and a continuous ranking column. Use a signed statistic when direction matters. Review the orientation and eligible features before running."),
                ("ORA", "Select ORA. To screen a statistical table for the foreground, enable gene filters, select the raw or adjusted p-value column, and set any absolute-effect and direction constraints. For an already screened list, disable further screening when appropriate."),
                ("Review the background", "The default complete-table background uses its eligible features. Load a custom measured background when specified by the design, and check that it covers the eligible foreground."),
                ("ORA + GSEA or ssGSEA", "Choose ORA + GSEA to run both foreground and ranked analyses and review the inputs for each. Choose single-profile ssGSEA to score a sample or numeric profile and confirm its score column."),
            )),
            ("Set thresholds, run, and export", (
                ("Result threshold", "Choose a metric and cutoff appropriate to the method. GSEA offers significance and NES measures, ORA offers significance and enrichment measures, and ssGSEA offers profile scores or hit counts."),
                ("Optional redundancy reduction", "Select a similarity method and cutoff for the gene-set type. Options include Wang for GO and Jaccard or overlap for other applicable sets. A separate option selects representative pathways for downstream figures."),
                ("Run and check", "Click the analysis button. Check feature matches, gene-set sizes after matching, the calculated method, and the contrast. If few rows are available, check IDs, overlap, and filter settings."),
                ("Interpret the method-specific fields", "Review ES, NES, significance, and any leading-edge members for GSEA. Use foreground and background ratios, fold enrichment, and significance for ORA. Review the selected profile score for ssGSEA."),
                ("Save results and plotting data", "Choose full or filtered output as needed and export the enrichment results and plot-ready table separately. Use valid GSEA NES values for bubble, ridge, or up-down pathway plots. Use ORA hit-member mappings for pathway or relationship charts. Read single-profile ssGSEA values in GSVA Score and prepare pathway/score columns for a general chart."),
            )),
        ],
        "",
    )


def _vis(zh, file_name):
    reference = render_chart_guide(zh, file_name)
    if zh:
        return (
            "按绘图模块选择输入、设置参数和导出",
            [
                ("通用绘图流程", (
                    ("选择类别和图种", "使用 Plot Modules 的分类与图种列表。下方按分类介绍每个模块的用途、输入、设置和读图方法。"),
                    ("加载数据", f"在支持的模块选择单数据或多组模式。使用本地文件或“From Cache”选路径。普通图形在对应行点击“{zh_control_label('btn_load_data')}”，多组学面板的主、次输入点击“Load Data”。多输入时核对数据集名、顺序和各自的列。"),
                    ("核对字段", "用输入框旁的格式提示核对列。匹配特征、样本、类别、p 值或效应等字段。需要分组、注释、边表或第二数据源的图形，逐行加载并检查键值能否对齐。"),
                    ("配置筛选和外观", "确认显著性列、方向、Top N 和显示范围。按模块设置色板、类别与方向颜色、标题、字体、图形尺寸、标签、边距和图例。"),
                    ("绘制、预览和保存", "点击对应生成按钮，检查预览中的数据、标签和图例。按需重置或放大预览，设置背景和留白，再点击“Save Image”选择可用的栅格或矢量格式。"),
                )),
                ("表达与质控", (
                    ("火山图", "选择特征、log2FC 和显著性列，分别设置 p 值和效应阈值、重点标签及颜色，并核对图中展示的比较方向。"),
                    ("热图、箱线图和小提琴图", "加载表达或丰度矩阵，需要分组配置时另加载对应文件。选择特征和样本组，热图检查逐行 Z-score、色标范围及聚类，箱线图和小提琴图检查分布与样本点显示。"),
                    ("PCA", "加载样本坐标，选择可用主成分并核对样本名、组别和解释方差。预览样本分布与组间结构。"),
                    ("组学相关、证据和优先级", "加载已对齐的特征或通路配对、各组学层的效应或整合后的候选评分。按模块检查比较对象、效应含义、证据层和排序列。"),
                )),
                ("集合、富集和网络", (
                    ("Venn 和 UpSet", "在 Venn 中加载集合列或用手动文本列表，核对识别出的集合名和成员。在 UpSet 中选成员表或预计算交集输入，映射集合与成员或签名与计数，并设置交集显示范围与颜色。"),
                    ("富集与路径图", "气泡图和山脊图使用相应富集绘图表，核对通路、得分、显著性及分组。气泡图填写通路名称后会保留匹配项，包括未达阈值的条目，需结合原始 FDR 阅读。通路图、上下调通路图、网络通路图和弦图按提示加载统计或通路映射数据，选定显示条目与方向。"),
                    ("疾病、功能证据和 Hub 网络", "基因–疾病网络使用关联边和分数。功能证据网络使用带有明确证据类型的边。四方法 Hub 网络使用 PPI 边或按设置查询 STRING，检查物种、置信度、网络类型和标注范围。"),
                    ("Cytoscape 导出", f"打开“{zh_control_label('vis_network_cytoscape_group')}”区域。运行可访问的 Cytoscape 实例，配置连接后导出并核对节点、边和属性。"),
                )),
                ("多组学面板与通用图表", (
                    ("多组学面板", "先选具体面板，在“Primary plotting data”中点击“Load Data”。需要第二份输入时，在“Secondary plotting data”中同样加载。按面板设置组间比较、状态转换或时间轨迹，并核对特征或通路键、组别、时间列及图形样式。"),
                    ("饼图、折线图和柱状图", "先将数据整理为每个类别或观测位置对应所需数值的表。折线图和柱状图的单数据输入按前两列读取横轴或类别与数值，饼图优先识别类别和数值列名。比较多个系列时逐份加载并设置组名、颜色，再调整图形支持的标记、方向和字体。"),
                )),
                ("Figure Composer 拼版", (
                    ("添加和排列面板", "可添加当前图、已保存图或缓存图。选择面板后可移除、上移或下移。在画布中拖面板移动，拖边缘或角点修改尺寸。"),
                    ("设置面板和整图", "编辑面板标签、标题和标签位置。设置整图行列、标题、页脚、边距、对齐辅助和边框，检查渲染后的位置。"),
                    ("编辑与导出", "支持的 PDF 面板可按需要 Release Group 或重新成组。检查源图格式和可编辑性，预览整图，再导出目标格式。"),
                )),
            ],
            reference,
        )
    return (
        "Select plot inputs, configure settings, and export",
        [
            ("Common plotting workflow", (
                ("Choose a category and module", "Use Plot Modules to select the category and chart. The guide below groups modules by category and explains their purpose, inputs, settings, and interpretation."),
                ("Load the data", "Where available, choose single or multi-group mode. Select local or cached files, then click Load Data on each input row. For multiple inputs review dataset names, order, and each input's columns."),
                ("Map the fields", "Use the format hint to check feature, sample, category, significance, and effect fields. Load any required group, annotation, edge, or secondary input separately and verify the matching keys."),
                ("Configure filtering and style", "Check significance metric, direction, Top N, and display range. Set palette, group and direction colors, titles, fonts, dimensions, labels, padding, and legends as needed."),
                ("Generate, review, and save", "Run the selected renderer and inspect data, labels, and legends. Use the preview controls, set background and spacing, and export an available raster or vector format."),
            )),
            ("Expression and quality control", (
                ("Volcano plot", "Set feature, log2FC, and significance columns. Select p-value and effect cutoffs, highlight labels, and colors. Check the contrast orientation shown."),
                ("Heatmap, box plot, and violin plot", "Load an expression or abundance matrix and a matching group configuration when needed. Choose features and sample groups. For heatmaps, review row-wise Z-scores, color range, and clustering. For box and violin plots, review distributions and individual-point display."),
                ("PCA", "Load sample coordinates, select available components, and check sample labels, groups, and explained variance. Review the sample layout and group structure."),
                ("Omics correlation, evidence, and priority", "Use aligned feature or pathway comparisons, per-layer effects, or integrated candidate scores. Check relationships, effect meaning, evidence layers, and ranking fields."),
            )),
            ("Set, enrichment, and network charts", (
                ("Venn and UpSet", "Load member sets or use Manual Text Lists in Venn. Check detected members and labels. In UpSet choose member data or precomputed intersections, map set and item or signature and size fields, and adjust display range and colors."),
                ("Enrichment and pathway charts", "For bubble and ridge plots, select the corresponding export and check pathway, score, significance, and group fields. Entering pathway names in a bubble plot retains matching terms, including those below the cutoffs, so review their source FDR. For pathway, up-down, network pathway, and chord plots, load the indicated results or mappings and choose entries and direction."),
                ("Disease, functional evidence, and hub networks", "Use association edges and scores for a gene–disease network and typed edges for a functional evidence network. For Four-Method Hub Network, load PPI edges or configure STRING lookup, checking species, confidence, type, and label scope."),
                ("Cytoscape export", "Modules that offer Cytoscape API export can connect to a running Cytoscape instance. Configure the endpoint, export, and inspect nodes, edges, and attributes in Cytoscape."),
            )),
            ("Multi-omics panels and general charts", (
                ("Multi-omics panels", "Choose the specific panel and load Primary plotting data. Load Secondary plotting data when required. Set group comparison, state transition, time course, or cyclic trajectory as available, and verify feature or pathway keys, labels, and style."),
                ("Pie, line, and bar charts", "Prepare one value per intended category or observation. Single-data line and bar charts use the first two columns for x or category and value. Pie charts first recognize category and value column names. For multiple series, load inputs separately and set group names and colors, then use the chart's marker, orientation, and font controls."),
            )),
            ("Figure Composer", (
                ("Add and arrange panels", "Add the current plot, saved figures, or cached figures. Select an entry to remove it or move it up or down. Drag a panel on the canvas to move it and drag an edge or corner to resize it."),
                ("Set panel and sheet details", "Edit panel labels, titles, and label positions. Set rows, columns, overall title, footer, alignment aids, margins, and borders, then review the layout."),
                ("Edit and export", "Release Group or regroup a supported PDF panel as needed. Review source formats and editability before exporting the assembled figure."),
            )),
        ],
        reference,
    )


def _ai_assistant(zh, file_name):
    readme = file_name("README.txt")
    completion = file_name("completion_report.txt")
    manual = file_name("ai_manual_reproduction_guide.md")
    record = file_name("ai_reproducibility.txt")
    tasks = file_name("ai_tasks")
    if zh:
        return (
            "配置、运行和复查 AI Assistant 任务",
            [
                ("模型设置与会话管理", (
                    ("保存连接设置", "展开 AI Settings，填写 OpenAI 兼容的 API Base URL 和 API Key，在 Model 输入框填写供应商提供的模型名，点击 Save Settings。"),
                    ("设置目录与过程记录", f"设置任务输出目录，留空时使用应用输出目录下的 {tasks}。在过程记录中选择自动、详细或标准，按需要保留工具、参数和中间过程。"),
                    ("组织对话", "用 New Chat 开新会话，或选已有会话继续。需要整理时用 New Project 建立项目，并用会话或项目的菜单实施可用的重命名、置顶、移动和删除操作。"),
                )),
                ("准备请求和文件", (
                    ("软件操作问答", "说明要使用的功能或遇到的界面问题。可询问输入格式、操作步骤、图种和输出含义。"),
                    ("数据任务", "将所需文件拖入会话，或粘贴文件路径。说明每个文件的用途、要处理的表或列、输入尺度、分组和对比方向。使用同名附件时区分来源。"),
                    ("明确分析条件和交付", "说明方法偏好、显著性列、过滤规则、是否继续下游分析、需要的表和图，以及导出格式。用 Enter 发送，用 Shift+Enter 换行。"),
                )),
                ("按任务类型设置操作", (
                    ("检查和统计", "可要求查看表格结构、合并兼容矩阵、运行差异分析、联合 PCA、生存或 Cox 分析。提供对应的样本分组、协变量或随访信息，按需要明确 R DESeq2 或原生 R limma-voom。"),
                    ("合并跨数据集证据", "可要求秩合并、Fisher 合并、差异结果 Meta 分析或多组学整合。逐一标明数据集与组学层、输入表角色、可对齐的标识符和统一的对比方向。"),
                    ("生物注释和富集", "可请求基因集注释、单基因关联、Reactome 查询、GSEA、ORA、通路串扰或适用的代谢物富集。说明物种、输入列表、基因集或背景要求。"),
                    ("查询已保存结果", "提供文件或指明先前可信的输出。可要求浏览、取列、排序、排名、过滤、去重和汇总，并明确 p 值列、比较符号和需要的前几项。"),
                    ("绘图和拼版", "指明已准备的数据和绘图模块、各列角色、阈值和外观。可生成支持的内置图、组合图及定制绘图模板。"),
                    ("多任务和缓存", "可提供任务说明和相关输入，要求先检查每项所需的文件、匹配关系与可执行性，再处理具备条件的任务。复用现有结果或强制重算时，在请求中注明。"),
                )),
                ("跟踪进度、核对输出和复现", (
                    ("回答澄清", "在同一会话补充软件询问的输入、列、配对关系、方向或参数。运行中可查看状态、耗时与进度，必要时中止。"),
                    ("查看输出", f"按回答中的链接打开输出目录和图表，先看 {readme}，再查结果、图、参数、报告和日志。部分完成时用 {completion} 核对完成和待处理项。"),
                    ("复现和继续", f"查阅 {manual} 和 {record} 获取分析输入、方法和参数。可在同一会话继续查询，或载入明确的结果重新发起后续任务。"),
                    ("清理当前对话", f"点击“{zh_control_label('btn_clear_chat')}”并确认后，会清空当前会话的消息、运行日志及临时任务状态，并把清空后的历史保存到本地会话。运行中清空还会触发任务取消。需要保留聊天内容时可用 New Chat 开新会话，需要删除整个会话条目时使用会话列表菜单。"),
                )),
            ],
            "",
        )
    return (
        "Configure, run, and review AI Assistant tasks",
        [
            ("Model settings and conversations", (
                ("Save the connection", "Expand AI Settings and enter the OpenAI-compatible API Base URL and API Key. Enter the provider-specific model name in Model, then click Save Settings."),
                ("Choose output and record settings", f"Set the task output folder. An empty field uses {tasks} within the application output folder. Choose Auto, Detailed, or Standard process recording for the needed per-step records and intermediates."),
                ("Organize conversations", "Use New Chat or open an existing conversation. Create a project with New Project and use the conversation or project menus for available actions such as rename, pin, move, and delete."),
            )),
            ("Prepare and send the request", (
                ("Ask about the software", "Name the operation or interface problem. Ask about formats, workflows, controls, plots, or the meaning of an output."),
                ("Attach analysis inputs", "Drag files into the conversation or paste paths. State the role of each file, the table or columns to use, input scale, groups, and contrast direction. Distinguish same-named attachments by source."),
                ("Set conditions and deliverables", "State the method, significance column, filter rules, downstream scope, tables, plots, and export formats. Press Enter to send or Shift+Enter for a new line."),
            )),
            ("Configure requests by task type", (
                ("Inspection and statistical analysis", "Ask to inspect tables, merge compatible matrices, run differential analysis, joint PCA, survival, or Cox analysis. Supply the applicable inputs, design, and follow-up information. Request R DESeq2 or native R limma-voom explicitly when required."),
                ("Combine evidence across datasets", "Request rank aggregation, Fisher combination, differential-result meta-analysis, or multi-omics integration. Label each dataset and omics layer and describe table roles, matching IDs, and consistent contrast directions."),
                ("Annotation and enrichment", "Request gene-set annotation, a single-gene lookup, Reactome, GSEA, ORA, pathway crosstalk, or supported metabolite enrichment. State species, input sets, gene sets, and background where appropriate."),
                ("Query saved results", "Provide a file or name the relevant prior output. Request row inspection, column selection, sorting, ranking, filters, deduplication, or summaries. Name significance columns, operators, and any row limits."),
                ("Plots and panel assembly", "Name the prepared input and plotting module, column roles, settings, and style. Request available built-in plots, figure composition, or a supported custom plotting template."),
                ("Task collections and cache", "Supply the instructions and inputs for a task collection. Ask the Assistant to check file roles and feasibility before running the supported items. Specify when to reuse a result or force recomputation."),
            )),
            ("Follow progress, review outputs, and reproduce", (
                ("Answer clarification", "In the same chat, supply any requested inputs, column names, pairs, direction, or settings. Review status, elapsed time, and progress while running. Stop the task if needed."),
                ("Review artifacts", f"Use the links in the answer to open output files and figures. Read {readme} for the folder contents. For partial tasks, use {completion} to see completed and unfinished work."),
                ("Reproduce and continue", f"Review {manual} and {record} for inputs, methods, and parameters. Continue in the same chat or attach an explicit result for a follow-up task."),
                ("Clear the current chat", "After confirmation, Clear Chat clears the current conversation's messages, run logs, and temporary task state and saves the cleared history locally. Clearing during execution also requests task cancellation. Use New Chat to start another conversation while retaining the current history, or use the conversation list menu to delete the entire conversation entry."),
            )),
        ],
        "",
    )


_LESSONS = {
    "workflow": _workflow,
    "raw_data": _raw_data,
    "gene_list": _gene_list,
    "single_gene": _single_gene,
    "pathway": _pathway,
    "vis": _vis,
    "ai_assistant": _ai_assistant,
}


def render_tutorial(page, lang, file_name):
    title, sections, reference = _LESSONS[page](lang == "zh", file_name)
    blocks = []
    for heading, steps in sections:
        instructions = "".join(
            f'<li style="margin:0 0 8px 0;"><b>{escape(label)}</b> {instruction}</li>'
            for label, instruction in steps
        )
        blocks.append(f'<h3 style="color:#146d63;">{escape(heading)}</h3><ol>{instructions}</ol>')
    return (
        '<h2 style="color:#1f6fab; margin-top:24px;">'
        f'<a name="help-example-{page}-tutorial"></a>{escape(title)}</h2>'
        + "".join(blocks) + reference
    )
