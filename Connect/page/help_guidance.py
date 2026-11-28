from html import escape


_SECTION_LABELS = {
    "zh": {
        "input-formats": ("输入结构与填写方式", ("输入", "结构或格式", "填写与加载")),
        "handoff": ("输出与下一步", ("文件或结果", "用途与有效字段", "下一步")),
        "troubleshooting": ("按顺序排查", ("遇到的情况", "先检查", "接着处理")),
    },
    "en": {
        "input-formats": ("Input structures and entry formats", ("Input", "Structure or format", "Prepare and load")),
        "handoff": ("Outputs and next steps", ("File or result", "Purpose and usable fields", "Next step")),
        "troubleshooting": ("Troubleshoot in order", ("Situation", "Check first", "Then")),
    },
}


def _workflow(zh, file_name, page_link):
    if zh:
        return {
            "input-formats": (
                ("表达或丰度矩阵", "首列为特征标识，其余为样本数值列。",
                 f"进入 {page_link('raw_data', '数据矩阵分析')}，按本页的矩阵和分组模板准备输入。"),
                ("候选列表与完整统计表", "候选列表用于注释，完整统计表提供全部可排序特征。",
                 f"分别进入 {page_link('gene_list', '基因集注释')} 或 {page_link('pathway', '基因集富集分析')}。"),
                ("已有结果与图表", "按图种核对坐标、效应、显著性或成员关系。",
                 f"进入 {page_link('vis', '科学可视化')}，按具体模块的输入说明加载。"),
            ),
            "handoff": (
                ("临时文件", "本次会话的副本与中间结果。", "查看文件信息确认路径，导出需要长期保留的结果。"),
                ("已保存文件", "可跨会话使用的缓存文件。", "可用“从缓存选择”加载。删除操作会实际删除缓存目录内的对应文件。"),
                ("用户选择的输出目录", "保存分析、绘图和任务产物。", "保留文件及其方法、分组、对比与阈值记录，按后续页面的输入要求加载。"),
            ),
            "troubleshooting": (
                ("找不到上一步的输出", "在保存成功提示或任务回答中确认导出位置。",
                 "查看缓存项的文件信息，核对完整路径，再从对应页面加载。"),
                ("选了路径但页面没有数据", "确认每个输入行都已点击加载按钮。", "检查预览是否显示当前文件的列和行，再设置参数。"),
                ("准备清理缓存", "查看要删除项的路径和文件用途。", "将需要保留的结果另存到输出目录，再删除相应缓存副本。"),
            ),
        }
    return {
        "input-formats": (
            ("Expression or abundance matrix", "Feature identifiers in the first column and sample values in the remaining columns.",
             f"Open {page_link('raw_data', 'Data Matrix Analysis')} and use its matrix and group templates."),
            ("Candidate list or complete statistical table", "Candidates support annotation. Complete statistics supply all rankable features.",
             f"Open {page_link('gene_list', 'Gene Set Annotation')} or {page_link('pathway', 'Gene Set Enrichment Analysis')} as appropriate."),
            ("Existing result or figure", "Check the chart's coordinates, effects, significance, or memberships.",
             f"Open {page_link('vis', 'Scientific Visualization')} and follow the selected module's input guide."),
        ),
        "handoff": (
            ("Temp Files", "Session copies and intermediate outputs.", "Review the full path in file information and export results needed for later use."),
            ("Files", "Cached files retained across sessions.", "Load through From Cache. Delete removes the corresponding file within the cache directory."),
            ("Selected output folder", "Analysis, plotting, and task artifacts.", "Keep the files and their method, group, contrast, and threshold records for the next page."),
        ),
        "troubleshooting": (
            ("An earlier output is missing", "Check the export destination in the save confirmation or task answer.",
             "Review the full path in cache file information, then load it on the appropriate page."),
            ("A selected path has no loaded data", "Check that Load Data was clicked on each input row.", "Review the current file's columns and rows before setting parameters."),
            ("Preparing to clean the cache", "Review the selected item's path and purpose.", "Export results you need to retain, then delete the appropriate cache copies."),
        ),
    }


def _raw_data(zh, file_name, page_link):
    matrix = "<code>feature_id, sample_column_1, sample_column_2, …</code>"
    groups = "<code>sample, group</code>"
    metadata = "<code>sample, group, batch, stratum, continuous_covariate, categorical_covariate</code>"
    manual = "<code>group_name=[sample_column_1,sample_column_2];another_group=[sample_column_3,sample_column_4]</code>"
    complete = file_name("pvalue_results.csv")
    subset = file_name("significant_pvalue_results.csv")
    multi_complete = file_name("multi_group_results.csv")
    multi_subset = file_name("significant_multi_group_results.csv")
    volcano = file_name("volcano_plot_data.csv")
    heatmap = file_name("heatmap_matrix.csv")
    heatmap_groups = file_name("heatmap_group_config.csv")
    pca = file_name("pca_plot_data.csv")
    statistics_folder = file_name("Raw_Data_Analysis")
    plotting_folder = file_name("Visualization_Plotting/Expression_QC")
    multiomics_folder = file_name("Visualization_Plotting/Multi_Omics")
    if zh:
        return {
            "input-formats": (
                ("数值矩阵", matrix, "本模板展示列名。每行填写一个特征及各样本测量值，首列保留特征 ID。"),
                ("分组表", groups, "使用有标题的 CSV、TSV 或 Excel，前两列依次为样本名和组名。每行一个样本，样本名与加载后显示的矩阵列名一致。"),
                ("含额外元数据的分组表", metadata, "前两列仍为样本和组别。加载后从额外列选择 Fisher 分层和连续或分类协变量。需要批次校正时，在批次区域另行导入样本–批次表或填写批次定义。"),
                ("手动分组语法", manual, "将占位符换成实际组名和样本列名，用英文分号分隔组，用英文逗号分隔组内样本，然后点击“提交自定义配置”。"),
                ("样本–批次表", "<code>Sample, Batch</code>", "每行填写一个样本及其所属批次，在批次区域选择并加载。样本名采用当前矩阵列名，导入后核对并编辑批次定义。"),
                ("快速配置中的列范围", "<code>1-3</code>、<code>1,2,3</code> 或 <code>1,4-5</code>", "范围两端都包含，编号从 1 开始。自动模式按对应前缀的实际匹配列表编号，自定义模式按前缀与编号生成列名。"),
            ),
            "handoff": (
                (statistics_folder, "所选输出根目录中的原始统计结果区。", "先核对保存成功提示给出的根目录，再从此处查找当前模式的完整或筛选结果。"),
                (complete, "完整两组统计结果，保留特征、log2FC、pvalue 和 padj 等字段。",
                 f"在 {page_link('pathway', '基因集富集分析')} 的排序特征表输入行加载，用于预排序 GSEA。"),
                (subset, "按所选条件筛出的候选。",
                 f"在 {page_link('gene_list', '基因集注释')} 的列表输入行加载，核对实际查询的 ID。"),
                (f"{multi_complete} / {multi_subset}", "多组总体与事后统计的完整表或阈值筛选表。", "先区分总体检验与具体对比的统计字段。需要对某一组对开展后续分析时，按该对比整理特征、效应及 p 值列。"),
                (volcano, "火山图绘图输入。",
                 f"在 {page_link('vis', '科学可视化')} 的 Volcano Plot 输入行加载。"),
                (f"{heatmap} + {heatmap_groups}", "数值矩阵与匹配的样本分组。",
                 "在 Heatmap 中分别加载矩阵和分组配置。Box Plot、Violin Plot 使用各自导出的矩阵与分组文件。"),
                (pca, "已计算的样本主成分坐标。", "在 PCA Plot 中加载，选择可用的主成分轴。"),
                (plotting_folder, "按图种整理的 Volcano_Plot、Heatmap、PCA_Plot、Box_Plot 和 Violin_Plot 等子目录，具体内容以本次实际生成项为准。", "为每个图种选择同一批导出的对应数据与分组，结合缓存项的完整路径确认来源。"),
                (multiomics_folder, "多组学分析产生时提供的相关性、优先级、证据矩阵及 Integration_Report 等输出。", "先检查分析记录与层别，再按本软件对应模块的字段要求使用实际生成的绘图表或整合结果。"),
            ),
            "troubleshooting": (
                ("分组提示找不到样本列", "先加载矩阵，查看合并后实际显示的列名及来源前缀。", "逐项修改分组表或手动名单中的样本名，再加载并应用设计。"),
                ("方法与数据尺度不匹配", "核对原始整数计数、归一化数值或已取 log2 的值。", "设置已转换标记和适用方法，再确认数据画像中的识别结果。"),
                ("配对检验的结果与预期不同", "逐对核对两组的样本顺序和对应关系。", "在分组配置中按一致的配对顺序排列，并检查缺失样本。"),
                ("协变量或 Fisher 设计被拒绝", "检查元数据是否完整、同一列是否重复选为不同角色，以及当前统计方法是否支持协变量。", "再核对各层入选组及样本数，确保至少两个独立分层且每层每个入选组至少两个样本。"),
                ("批次配置不可拟合", "检查批次导入预览和可编辑定义，确认入选样本都有且只有一个批次。", "核对至少两个批次及组别与批次的交叉分配，再确认批次方法与输入尺度匹配。"),
                ("部分特征没有有效 p 值", "查看这些行的有效观测数、缺失值、常量值和运行提示。", "回到输入矩阵和设计查明原因，保留完整结果用于区分未通过筛选和未能计算的特征。"),
                ("导出筛选后行数异常", "核对正在保存的对比、原始或校正 p 值列、比较符号与启用的条件。", "对照完整结果逐项检查阈值，并确认保存范围。"),
            ),
        }
    return {
        "input-formats": (
            ("Numeric matrix", matrix, "This template shows column names. Enter one feature per row with its sample measurements and retain the feature ID in the first column."),
            ("Group table", groups, "Use a headered CSV, TSV, or Excel table. The first two columns identify sample and group. Use one row per sample and match the matrix column names displayed after loading."),
            ("Group table with metadata", metadata, "Keep sample and group first. Select Fisher strata and continuous or categorical covariates from later columns after loading. For batch adjustment, separately import sample/batch metadata or enter a batch definition in the batch area."),
            ("Manual grouping syntax", manual, "Replace placeholders with actual group and sample-column names. Separate groups with semicolons and samples with commas, then click Apply Group Design."),
            ("Sample/batch metadata", "<code>Sample, Batch</code>", "Enter one sample and its batch per row. Select and load in the batch area. Match current matrix column names, then review and edit the imported definition."),
            ("Group Editor column range", "<code>1-3</code>, <code>1,2,3</code>, or <code>1,4-5</code>", "Both range endpoints are included and indices start at 1. Auto mode indexes the prefix's actual matched list. Custom mode generates prefix-plus-index names."),
        ),
        "handoff": (
            (statistics_folder, "Statistical results under the selected output root.", "Check the root in the save confirmation, then find the complete or filtered table for the active analysis mode here."),
            (complete, "Complete two-group statistics with identifiers, log2FC, pvalue, and padj where applicable.",
             f"Load on the ranked feature table row in {page_link('pathway', 'Gene Set Enrichment Analysis')} for preranked GSEA."),
            (subset, "Candidates selected under the chosen filters.",
             f"Load as the input list in {page_link('gene_list', 'Gene Set Annotation')} and check the query identifiers."),
            (f"{multi_complete} / {multi_subset}", "Complete or threshold-filtered multi-group omnibus and post-hoc statistics.", "Distinguish omnibus and contrast-specific fields. For downstream analysis of one comparison, prepare its feature, effect, and p-value columns."),
            (volcano, "Volcano-ready differential results.",
             f"Load in Volcano Plot in {page_link('vis', 'Scientific Visualization')}."),
            (f"{heatmap} + {heatmap_groups}", "Numeric matrix and matching sample groups.",
             "Load the matrix and group configuration separately in Heatmap. Use the dedicated exported matrix/group pair for Box Plot or Violin Plot."),
            (pca, "Previously calculated sample principal-component coordinates.", "Load in PCA Plot and choose available component axes."),
            (plotting_folder, "Chart-specific folders such as Volcano_Plot, Heatmap, PCA_Plot, Box_Plot, and Violin_Plot, according to the artifacts actually generated.", "Pair each chart's data and groups from the same export and check full cache paths to confirm their source."),
            (multiomics_folder, "Correlation, priority, evidence-matrix, and Integration_Report outputs when produced by multi-omics analysis.", "Review analysis records and layers, then use the generated plotting or integration tables according to the target module's field requirements."),
        ),
        "troubleshooting": (
            ("Sample columns cannot be found", "Load the matrix and inspect the displayed names, including any merge prefixes.", "Match names in the group table or manual design, then reload and apply the design."),
            ("The method conflicts with the input scale", "Check whether values are raw integer counts, normalized measurements, or already log2-transformed.", "Set the scale flag and appropriate method, then review the data profile."),
            ("A paired result is unexpected", "Review sample order and pair correspondence in both groups.", "Use a consistent pair order in the group design and check missing samples."),
            ("Covariate or Fisher validation fails", "Check complete metadata, conflicting field roles, and method compatibility with covariates.", "Then check groups and sample counts within strata. Require at least two independent strata and two samples per selected group in each."),
            ("The batch design cannot be fitted", "Review the import preview and editable definition. Assign each included sample to exactly one batch.", "Check at least two batches and group-by-batch coverage, then confirm the batch method matches the scale."),
            ("Some features have no valid p-value", "Inspect valid observations, missing or constant values, and run messages for those rows.", "Review the source matrix and design, and retain complete results to distinguish uncomputed features from filtered ones."),
            ("A filtered export has unexpected rows", "Check the contrast, raw or adjusted p-value field, operators, and enabled conditions.", "Review each cutoff against the complete result and confirm the export scope."),
        ),
    }


def _gene_list(zh, file_name, page_link):
    fields = "<code>gene_name</code>"
    if zh:
        return {
            "input-formats": (
                ("基因列表", fields, "保留列标题，每行一个基因标识。载入后检查实际识别的查询列和物种。"),
                ("从差异结果取候选", "<code>gene_name, log2fc, pvalue, padj</code>", "根据实际需要保留统计列，再在“启用筛选”中选择列、指标和阈值。"),
            ),
            "handoff": (
                ("疾病关联结果导出", "保存所选疾病及其关联基因、分数。", "用于复核和报告。绘图时使用“保存网络图数据”生成的表。"),
                ("保存网络图数据", "<code>gene, disease, score</code>",
                 f"在 {page_link('vis', '科学可视化')} 的 Network Chart 输入行加载。"),
                ("通路成员映射", "<code>gene_name, pathway</code> 及导出时提供的注释字段。", "用于 Pathway Chart、Chord Diagram、Network Pathway Chart 或 Chord Chart 的成员输入。"),
                ("注释导出的 GMT", "本次查询命中条目和成员。",
                 f"用于核对命中映射。进行预排序 GSEA 时，在 {page_link('pathway', '基因集富集分析')} 另选物种与 ID 匹配的完整基因集库。"),
            ),
            "troubleshooting": (
                ("查询行数与输入不同", "先检查实际识别的 ID 列和“启用筛选”的状态。", "核对所选统计列、阈值或 Top N，再检查参与查询的名单。"),
                ("没有匹配到通路", "核对物种、ID 类型及所选资源。", "检查通路名称过滤和资源覆盖，代谢物查询还要检查映射文件。"),
                ("网络表缺少预期疾病", "检查疾病名称过滤和疾病选择区的勾选项。", "确认保留范围后重新保存网络图数据。"),
            ),
        }
    return {
        "input-formats": (
            ("Gene list", fields, "Keep a header and one identifier per row. Review the detected query column and species after loading."),
            ("Candidates from differential results", "<code>gene_name, log2fc, pvalue, padj</code>", "Retain the statistics needed for selection and set the field, metric, and cutoff under Apply filter."),
        ),
        "handoff": (
            ("Association result export", "Selected diseases, associated genes, and scores.", "Use for review and reporting. Use Export Network Table when preparing the network input."),
            ("Export Network Table", "<code>gene, disease, score</code>",
             f"Load in Network Chart in {page_link('vis', 'Scientific Visualization')}."),
            ("Pathway membership export", "<code>gene_name, pathway</code> and available annotations.", "Load memberships in Pathway Chart, Chord Diagram, Network Pathway Chart, or Chord Chart."),
            ("GMT from annotation", "Terms and members matched by the current query.",
             f"Review the matched annotations. For preranked GSEA in {page_link('pathway', 'Gene Set Enrichment Analysis')}, select a complete species- and ID-matched library."),
        ),
        "troubleshooting": (
            ("The query contains a different number of rows", "Review the detected ID column and Apply filter state.", "Check the statistical field, threshold, or Top N and inspect the selected list."),
            ("No pathway matches", "Check species, identifier type, and selected resources.", "Review the pathway-name filter and resource coverage, plus the mapping file for metabolite queries."),
            ("Expected diseases are absent from a network table", "Review the disease-name filter and selected diseases.", "Confirm the desired scope and export the network table again."),
        ),
    }


def _single_gene(zh, file_name, page_link):
    if zh:
        return {
            "input-formats": (
                ("基因名称输入", "一个标准基因符号。", "当前单基因疾病查询按 human 解析。输入前确认符号所属物种。"),
            ),
            "handoff": (
                ("单基因查询导出", "当前查询的疾病、相关基因及可用功能信息。", "打开保存结果核对查询对象、数据来源和已返回的分区。"),
                ("继续批量核查", "将待核对的候选整理为带列标题的基因列表。",
                 f"进入 {page_link('gene_list', '基因集注释')}，按其物种与资源设置执行相应查询。"),
            ),
            "troubleshooting": (
                ("疾病结果为空", "先检查标准符号及其物种，当前入口按 human 解析。", "核对别名及在线查询连通性，然后重新查询。"),
                ("部分功能分区为空", "查看对应分区的数据来源和查询提示。", "按该资源核对标识符和网络连接，再检查其覆盖范围。"),
            ),
        }
    return {
        "input-formats": (
            ("Gene Name", "One standard gene symbol.", "The current single-gene disease lookup resolves identifiers using human. Check the symbol's organism before searching."),
        ),
        "handoff": (
            ("Single-gene result export", "Returned disease, related-gene, and available functional information.", "Open the saved result and check the query identifier, sources, and returned sections."),
            ("Continue with batch review", "Prepare a headered list of candidate identifiers.",
             f"Open {page_link('gene_list', 'Gene Set Annotation')} and use its species and resource settings for the relevant query."),
        ),
        "troubleshooting": (
            ("No disease associations return", "Check the standard symbol and its organism. This entry uses human.", "Review aliases and online connectivity, then query again."),
            ("A functional section is empty", "Review that section's source and query message.", "Check identifiers, connection, and coverage for the corresponding resource."),
        ),
    }


def _pathway(zh, file_name, page_link):
    ranked = "<code>gene_name, ranking_value, pvalue, padj, log2fc</code>"
    background = "<code>gene_name</code>"
    gmt = '<pre style="font-family:Arial;">set_name\tdescription_or_id\tmember_id_1\tmember_id_2</pre>'
    if zh:
        return {
            "input-formats": (
                ("排序特征表", ranked, "用自己的列名填写并在页面映射。GSEA Rank Column 选连续排序值，ORA 显著性和效应列按所选筛选条件设置。"),
                ("已筛选的 ORA 前景", "<code>gene_name</code>", "加载带列标题的名单，按需要关闭重复基因筛选，并提供覆盖这些成员的实验背景。"),
                ("ORA 自定义背景", background, "使用带列标题的 CSV、制表符 TXT 或 Excel。每行一个参与检测的背景 ID，和前景使用可匹配的标识体系。"),
                ("GMT 基因集库", gmt, "上面的 \t 表示实际制表符。每行一个集合，前两字段为名称和描述或稳定 ID，其后逐列为成员。填写时用实际制表符分隔字段。"),
                ("单剖面 ssGSEA", "<code>gene_name, profile_value</code>", "在排名列选择需要评分的那个样本或数值剖面，并核对基因集的物种和 ID。"),
            ),
            "handoff": (
                ("GSEA 统计或绘图表", "Term、有效 NES、FDR，以及 Genes 中的前缘成员。",
                 f"在 {page_link('vis', '科学可视化')} 的 Bubble Plot、Ridge Plot 或 Up-Down Pathway Chart 加载。"),
                ("ORA 统计表", "Fold Enrichment、前景/背景比例、p 值与 FDR。", "按富集倍数和显著性读表，需要通用图时先整理要显示的通路与数值列。"),
                ("ORA 命中成员映射", "<code>gene_name, pathway</code>，对应 ORA 命中成员。", "用 Pathway Chart、Chord Diagram、Network Pathway Chart 或 Chord Chart 展示成员关系。"),
                ("ssGSEA 评分表", "Term 和 GSVA Score，NES 列为空。", "按 GSVA Score 解释单剖面评分，整理成通路与评分两列后可用 Bar Chart 或 Line Chart。"),
                (file_name("*_gene_pathway_data.csv"), "GSEA 为前缘成员，ORA 为命中成员，另有方法和证据类型字段。", "作为关系图的成员输入，并根据 analysis_method、evidence_type 核对成员含义。"),
            ),
            "troubleshooting": (
                ("GSEA 无可用结果——先看排名", "确认加载的是完整可排序表，并选中正确的 ID 与连续排名列。", "核对去除缺失和无效值后仍有足够的可排序特征。"),
                ("接着检查 ID 与物种", "核对排序特征与基因集使用的 ID 类型、物种及符号。", "阅读最大匹配成员数提示，判断是否是标识符无法对应。"),
                ("然后检查集合大小", "当前 GSEA 默认使用匹配后成员数为 15–500 的集合。", "核对提示中的集合总数和最大匹配成员数，再检查输入是否只有少量候选或基因集库是否完整。"),
                ("有结果但显示或导出很少", "检查所选方法、阈值指标和数值，以及完整或筛选后的保存范围。", "区分统计结果、代表条目视图和成员映射，按所需用途保存。"),
                ("ORA 背景或前景异常", "检查前景过滤、对比方向以及背景是否覆盖可匹配的前景。", "核对输入名单和检测背景，再检查各通路的前景/背景计数。"),
            ),
        }
    return {
        "input-formats": (
            ("Ranked feature table", ranked, "Use your column names and map them on the page. Select continuous values for GSEA Rank Column and choose ORA significance and effect fields for the enabled filters."),
            ("Preselected ORA foreground", "<code>gene_name</code>", "Load a headered list, disable repeated gene screening when appropriate, and supply a measured background covering the members."),
            ("Custom ORA background", background, "Use a headered CSV, tab-separated TXT, or Excel table. Enter one measured background ID per row in a format matching the foreground."),
            ("GMT library", gmt, "The displayed \t means an actual tab. Each row contains a set name, description or stable ID, then one member per field. Separate fields with actual tab characters."),
            ("Single-profile ssGSEA", "<code>gene_name, profile_value</code>", "Select the desired sample or numeric profile as the rank column and check library species and identifiers."),
        ),
        "handoff": (
            ("GSEA result or plotting table", "Term, valid NES, FDR, and leading-edge members in Genes.",
             f"Load in Bubble Plot, Ridge Plot, or Up-Down Pathway Chart in {page_link('vis', 'Scientific Visualization')}."),
            ("ORA result table", "Fold Enrichment, foreground/background ratios, p-values, and FDR.", "Interpret enrichment and significance. Prepare pathway/value columns when using a general chart."),
            ("ORA hit-member mapping", "<code>gene_name, pathway</code> for ORA hits.", "Display memberships with Pathway Chart, Chord Diagram, Network Pathway Chart, or Chord Chart."),
            ("ssGSEA score table", "Term and GSVA Score. NES is empty.", "Interpret GSVA Score as the single-profile score and prepare pathway/score columns for Bar Chart or Line Chart."),
            (file_name("*_gene_pathway_data.csv"), "GSEA leading-edge members or ORA hits, with method and evidence fields.", "Use as relationship-chart membership input and review analysis_method and evidence_type."),
        ),
        "troubleshooting": (
            ("No GSEA result, first check the ranking", "Load a complete rankable table and choose the correct ID and continuous rank fields.", "Check the number of valid ranked features after missing or invalid values are excluded."),
            ("Next check IDs and organism", "Match identifier type, organism, and symbols across the ranked table and library.", "Read the reported maximum matched-member count to diagnose identifier overlap."),
            ("Then check set sizes", "Current GSEA defaults retain sets with 15–500 matched members.", "Review set count and maximum overlap, then check whether the input is only a small candidate list or the library is incomplete."),
            ("Few results are displayed or exported", "Review method, threshold metric and value, and complete versus filtered export scope.", "Identify statistical results, representative-term views, and member mappings and save the desired output."),
            ("Unexpected ORA foreground or background", "Check foreground screening, contrast direction, and background coverage of matched foreground IDs.", "Review the lists and measured background, then inspect pathway foreground/background counts."),
        ),
    }


def _vis(zh, file_name, page_link):
    native = file_name(".mplfig")
    if zh:
        return {
            "input-formats": (
                ("按图种选择输入", "使用本页 36 个模块详解中的字段要求。", "先选择图种，再对每个输入行分别加载矩阵、分组或关系表。"),
                ("通用柱状图或折线图", "<code>category_or_x, numeric_value</code>", "先将所需类别或横轴与数值整理到前两列，再加载。"),
            ),
            "handoff": (
                ("当前绘图预览", "核对图例、坐标、数据范围与标签。", "用 Save Image 保存，或在 Figure Composer 用 Add Current Plot 加入当前图。"),
                (native, "软件保存的可编辑绘图对象。", "与同目录、同文件名主体的 PDF 一起保留，以便 Figure Composer 自动关联。"),
                ("已保存图片或 PDF", "可用于拼版的面板。", "在 Figure Composer 用 Add Figures 或 From Cache 加入，再调整布局和标签。"),
            ),
            "troubleshooting": (
                ("文件已选但无法绘制", "先确认各输入行已经加载，再按模块说明核对必需列。", "检查实际使用的字段、可用数值和附加输入。"),
                ("绘图条目数与预期不同", "检查当前图种的 Top N、阈值及名称筛选含义。", "回查分析方法和数据来源，按图例与源表核对保留项。"),
                ("图例或文字被裁切", "查看预览中的图幅、边距、标签和图例位置。", "调整该模块提供的尺寸与字体选项，再预览和导出。"),
            ),
        }
    return {
        "input-formats": (
            ("Chart-specific input", "Use the fields specified in the guide to all 36 modules.", "Choose the chart, then load each required matrix, group table, or edge table on its own row."),
            ("General bar or line chart", "<code>category_or_x, numeric_value</code>", "Prepare the intended x/category and numeric value in the first two columns before loading."),
        ),
        "handoff": (
            ("Current plot preview", "Review legends, axes, scope, and labels.", "Save through Save Image or use Add Current Plot in Figure Composer."),
            (native, "Application-saved editable plot objects.", "Keep with the same-stem PDF in the same folder for automatic association in Figure Composer."),
            ("Saved image or PDF", "Panels available for composition.", "Use Add Figures or From Cache in Figure Composer, then adjust layout and labels."),
        ),
        "troubleshooting": (
            ("A selected file cannot be plotted", "Check that every input row was loaded and required fields match the module guide.", "Review selected columns, numeric values, and secondary inputs."),
            ("The displayed item count is unexpected", "Review the selected chart's Top N, thresholds, and name-filter rules.", "Check the analysis method, source data, legends, and retained rows."),
            ("Text or legends are clipped", "Inspect dimensions, spacing, labels, and legend placement in the preview.", "Adjust the module's size and font controls, then preview and export again."),
        ),
    }


def _ai_assistant(zh, file_name, page_link):
    if zh:
        return {
            "input-formats": (
                ("任务说明", "文件角色、表或列、输入尺度、组名、对比方向、方法、阈值、交付文件。",
                 "用自己的文件与字段填写这些信息，同名文件说明各自来源。"),
                ("运行中的补充", "当前会话内的澄清回答和所需输入。", "按任务询问补充对应列或参数，继续查看任务状态和输出链接。"),
            ),
            "handoff": (
                (file_name("README.txt"), "任务生成时提供的目录与产物说明。", "先读目录说明，再打开实际生成的结果表、图和参数。"),
                (file_name("completion_report.txt"), "部分完成任务的完成项与待处理项。", "据此核对缺少的输入或条件，并在当前会话补充。"),
                (f'{file_name("ai_manual_reproduction_guide.md")} + {file_name("ai_reproducibility.txt")}',
                 "实际输入、方法、参数及复现记录。", "按记录手动复查分析，或明确指向可信结果发起后续任务。"),
            ),
            "troubleshooting": (
                ("模型连接未成功", "核对 API Base URL、Model、API Key 及服务返回的错误。", "更正设置并 Save Settings，再按错误提示确认服务是否可用。"),
                ("任务需要澄清", "查看当前任务缺少的字段、输入或对比。", "在同一会话回答该问题，并明确新增文件的用途。"),
                ("任务只完成一部分", "查看 completion_report 与已有产物。", "补齐待处理项所需输入，再明确要继续完成的步骤。"),
                ("准备清空当前对话", "确认是否还需要当前消息历史及正在运行的任务。", "需要保留历史时用 New Chat。确认 Clear Chat 后会保存清空后的历史并请求取消活动任务。"),
            ),
        }
    return {
        "input-formats": (
            ("Task description", "File roles, tables or columns, scale, groups, contrast, method, thresholds, and deliverables.",
             "Supply these details using your own files and fields. Distinguish same-named inputs by source."),
            ("Follow-up during a task", "Clarification answers and required inputs in the current conversation.", "Provide the requested columns or parameters and review task status and output links."),
        ),
        "handoff": (
            (file_name("README.txt"), "A task's folder and artifact guide when generated.", "Read it first, then inspect the actual results, figures, and parameters."),
            (file_name("completion_report.txt"), "Completed and pending work for a partial task.", "Review missing inputs or conditions and supply them in the current chat."),
            (f'{file_name("ai_manual_reproduction_guide.md")} + {file_name("ai_reproducibility.txt")}',
             "Recorded inputs, methods, parameters, and reproduction instructions.", "Use these to review the analysis or identify a trusted result for a follow-up task."),
        ),
        "troubleshooting": (
            ("The model connection fails", "Check API Base URL, Model, API Key, and the service error.", "Correct the settings, click Save Settings, and use the returned error to review service availability."),
            ("A task needs clarification", "Review the missing field, input, or contrast requested by the task.", "Answer in the same conversation and identify the role of each added file."),
            ("A task is partially complete", "Review the completion report and existing artifacts.", "Supply the pending items' required inputs and specify the steps to continue."),
            ("Preparing to clear the chat", "Check whether its message history or active task is still needed.", "Use New Chat to retain history. Confirmed Clear Chat saves the cleared history and requests active-task cancellation."),
        ),
    }


_GUIDES = {
    "workflow": _workflow,
    "raw_data": _raw_data,
    "gene_list": _gene_list,
    "single_gene": _single_gene,
    "pathway": _pathway,
    "vis": _vis,
    "ai_assistant": _ai_assistant,
}


def build_guidance(page, lang, file_name, page_link):
    language = "zh" if lang == "zh" else "en"
    tables = _GUIDES[page](language == "zh", file_name, page_link)
    sections = []
    for anchor, rows in tables.items():
        title, headers = _SECTION_LABELS[language][anchor]
        heading = "".join(
            f'<th align="left" style="background:#edf4fa;">{escape(label)}</th>'
            for label in headers
        )
        body = "".join(
            "<tr>" + "".join(f'<td valign="top">{cell}</td>' for cell in row) + "</tr>"
            for row in rows
        )
        table = f'<table cellspacing="0" cellpadding="7" border="1"><tr>{heading}</tr>{body}</table>'
        sections.append((anchor, title, table))
    return sections
