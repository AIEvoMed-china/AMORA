from html import escape

from page.translations import APP_FULL_NAME, APP_NAME

from .help_charts import CHART_GUIDE_LABELS
from .help_guidance import build_guidance
from .help_matrix_controls import matrix_reference_sections
from .help_tutorials import render_tutorial, zh_control_label


HELP_PAGE_ORDER = [
    ("help_workflow", "help_workflow_html"),
    ("help_raw_data", "help_raw_data_html"),
    ("help_gene_list", "help_gene_list_html"),
    ("help_single_gene", "help_single_gene_html"),
    ("help_pathway", "help_pathway_html"),
    ("help_vis", "help_vis_html"),
    ("help_ai_assistant", "help_ai_assistant_html"),
]

HELP_PAGE_TARGETS = {
    "workflow": None,
    "raw_data": 0,
    "gene_list": 1,
    "single_gene": 2,
    "pathway": 3,
    "vis": 4,
}

_LINK_STYLE = "color:#b9252d; font-weight:700; text-decoration:none;"


def _file(name):
    return f'<span style="font-family:Arial;">&quot;{escape(name)}&quot;</span>'


def _link(page, text):
    return f'<a href="amora://page/{page}" style="{_LINK_STYLE}">{escape(text)}</a>'


def _target(page, control, text):
    return f'<a href="amora://target/{page}/{control}" style="{_LINK_STYLE}">{escape(text)}</a>'


def _help_section(page, anchor, text):
    return f'<a href="amora://help/{page}#help-example-{page}-{anchor}" style="{_LINK_STYLE}">{escape(text)}</a>'


def _workflow(lang):
    if lang == "zh":
        return (
            f"{APP_NAME} 完整分析流程",
            f"{APP_NAME} 的全称是 {APP_FULL_NAME}。按手头的数据进入对应页面。红色页面名打开功能页，红色控件名定位到相应控件。",
            [
                ("start", "从矩阵开始", (
                    f"在 {_link('raw_data', '数据矩阵分析')} 导入表达量或丰度矩阵。确认样本列、输入尺度、分组和对比方向后，运行差异分析。",
                    f"在页面顶部展开“Setting”，设置“{zh_control_label('storage_import_folder')}”和“{zh_control_label('storage_output_folder')}”。通过“{zh_control_label('btn_from_cache')}”可选择本次会话生成的中间文件。",
                )),
                ("annotation", "从基因列表或单个基因开始", (
                    f"将候选基因列表交给 {_link('gene_list', '基因集注释')}，查询疾病关联或 GO、KEGG、Reactome 注释。",
                    f"使用 {_link('single_gene', '单基因关联')} 复核某个基因的疾病证据、相关基因和可用通路注释。",
                )),
                ("enrichment", "从差异结果开始", (
                    f"进入 {_link('pathway', '基因集富集分析')}。预排序 GSEA 使用完整的排序特征表。ORA 使用定义清楚的前景与背景。ssGSEA 接受单个样本或单个数值剖面。",
                )),
                ("visualize", "从结果表开始作图", (
                    f"在 {_link('vis', '科学可视化')} 选择图形模块，通过“{zh_control_label('btn_from_cache')}”或本地路径选文件，再点击该行的加载按钮。",
                    f"火山图可使用 {_file('volcano_plot_data.csv')}。有分组的热图可使用 {_file('heatmap_matrix.csv')} 和 {_file('heatmap_group_config.csv')}。",
                )),
                ("agent", "通过对话运行分析", (
                    f"在 {_link('ai_assistant', 'AI Assistant')} 中附上数据，并说明对比、阈值和需要的结果。可在“{zh_control_label('sidebar_help')}”中打开 AI Assistant 主题查看任务目录与复现记录。",
                )),
            ],
        )
    return (
        f"{APP_NAME} analysis workflow",
        f"In {APP_NAME} ({APP_FULL_NAME}), start with the page that matches your input. Red page links open a tool and red control links locate the corresponding control.",
        [
            ("start", "Start with a matrix", (
                f"Load an expression or abundance matrix in {_link('raw_data', 'Data Matrix Analysis')}. Check the sample columns, input scale, groups, and contrast direction before running differential analysis.",
                "Expand <b>Setting</b> at the top of the page to set the Default Import Folder and Output Folder. Use From Cache to select intermediate files from the current session.",
            )),
            ("annotation", "Start with a gene list or an individual gene", (
                f"Send candidate genes to {_link('gene_list', 'Gene Set Annotation')} for disease associations or GO, KEGG, and Reactome annotations.",
                f"Open {_link('single_gene', 'Single-Gene Association')} to review a gene's disease evidence, related genes, and available pathway annotations.",
            )),
            ("enrichment", "Start with differential results", (
                f"Open {_link('pathway', 'Gene Set Enrichment Analysis')}. Use a complete ranked feature table for preranked GSEA. Define a foreground and background for ORA. Use one sample or one numeric profile for ssGSEA.",
            )),
            ("visualize", "Plot an existing result", (
                f"Choose a module in {_link('vis', 'Scientific Visualization')}. Select a local file or use From Cache, then click Load Data on that input row.",
                f"Use {_file('volcano_plot_data.csv')} for a volcano plot, or pair {_file('heatmap_matrix.csv')} with {_file('heatmap_group_config.csv')} for a grouped heatmap.",
            )),
            ("agent", "Run an analysis from chat", (
                f"Attach data in {_link('ai_assistant', 'AI Assistant')} and specify the contrast, thresholds, and deliverables. The AI Assistant Help topic explains the task folder and reproduction records.",
            )),
        ],
    )


def _raw_data(lang):
    title = "数据矩阵分析" if lang == "zh" else "Data Matrix Analysis"
    intro = (
        "按页面区域逐项说明导入、分组、对比、统计方法和导出控件，并提供输入模板与结果衔接。"
        if lang == "zh" else
        "Use the control-by-control guide for import, groups, contrasts, statistics, and export, with input templates and downstream file guidance."
    )
    return title, intro, matrix_reference_sections(lang, _target)


def _gene_list(lang):
    if lang == "zh":
        return (
            "基因集注释",
            "用一批基因查询疾病关联或通路注释，并导出后续可视化或富集分析所需的表格。",
            [
                ("upload_gene_list_file", "导入基因列表", (
                    f"通过 {_target('gene_list', 'add_gene_file', zh_control_label('btn_browse_ellipsis'))} 或“{zh_control_label('btn_from_cache')}”选择列表，再点击 {_target('gene_list', 'load_gene_list', zh_control_label('btn_load_data'))}。列表可用一列基因符号，保留列标题。",
                    "核对标识符类型和物种。用源自差异分析的列表时，先确认其筛选指标、阈值和表达方向。",
                )),
                ("disease_association_query", "查询疾病关联", (
                    f"如需缩小范围，先填写“{zh_control_label('page3_label_disease_filter')}”输入框，再点击 {_target('gene_list', 'query_diseases', zh_control_label('page3_btn_query_diseases'))}。查询后结合关联分数和数据库证据阅读结果。",
                )),
                ("disease_selection", "选择疾病", (
                    "在疾病选择区勾选要查看的疾病，再检查对应的基因及关联分数。需要比较多个疾病时，可保留多个选项。",
                )),
                ("query_results", "导出疾病结果", (
                    "“保存结果”用于留存查询表。“保存网络图数据”导出 Network Chart 的输入。作图前核对基因、疾病和关联分数字段。",
                )),
                ("pathway_annotation_query", "查询通路和管理物种", (
                    f"选择 GO、KEGG 或 Reactome，再点击 {_target('gene_list', 'query_pathways', zh_control_label('page3_btn_query_pathways'))}。可用“{zh_control_label('page3_checkbox_pathway_input_filter')}”限制输入行。导出前检查使用的物种与资源。",
                    "KEGG 物种管理提供在线物种列表、下载和本地导入。可搜索物种代码或名称，再选择要使用的 KEGG 层级资源。",
                )),
                ("pathway_gene_mapping", "导出映射和基因集", (
                    "“保存通路查询结果”可导出通路与命中基因的映射及相应 GMT。运行标准预排序 GSEA 时，使用与研究物种匹配的完整基因集库。",
                    "GMT 每行一个基因集，先写名称和描述或稳定 ID，之后列出成员基因，各字段用制表符分隔。",
                )),
                ("go_annotation_information", "查看 GO 和 Reactome 注释", (
                    "可按 GO 的 Biological Process、Molecular Function、Cellular Component 阅读归类。检查 Reactome 的通路名称和稳定 ID。解释富集显著性时，使用基因集富集分析的统计结果。",
                )),
            ],
        )
    return (
        "Gene Set Annotation",
        "Query disease associations or pathway annotations for a list of genes and export tables for visualization or enrichment.",
        [
            ("upload_gene_list_file", "Load a gene list", (
                f"Choose {_target('gene_list', 'add_gene_file', 'From local')} or From Cache, then click {_target('gene_list', 'load_gene_list', 'Load Data')}. A list can use one headered column of gene symbols.",
                "Check the identifier type and species. For a list derived from differential analysis, check the filter metric, threshold, and direction used to create it.",
            )),
            ("disease_association_query", "Query disease associations", (
                f"Enter a disease name filter if you need to narrow the lookup, then click {_target('gene_list', 'query_diseases', 'Query Disease Associations')}. Review the association scores alongside the database evidence.",
            )),
            ("disease_selection", "Select diseases", (
                "Choose diseases in the selection panel after the query. Review the associated genes and scores, and select multiple diseases to compare their entries.",
            )),
            ("query_results", "Export disease results", (
                "Use Export Results for the query table and Export Network Table for Network Chart. Check the gene, disease, and score fields before drawing.",
            )),
            ("pathway_annotation_query", "Query pathways and manage species", (
                f"Select GO, KEGG, or Reactome and click {_target('gene_list', 'query_pathways', 'Query Pathway Annotations')}. Apply a pathway filter to narrow the displayed results and check the species and resource before exporting.",
                "KEGG species management supports an online organism list, downloads, and local imports. Search by organism code or name and select a compatible KEGG hierarchy.",
            )),
            ("pathway_gene_mapping", "Export mappings and gene sets", (
                "Use Export Pathway Mapping to save pathway-to-hit mappings and applicable GMT files. For standard preranked GSEA, supply a complete gene-set collection for the study species.",
                "Each GMT row contains the set name, a description or stable ID, and the member genes, separated by tabs.",
            )),
            ("go_annotation_information", "Review GO and Reactome annotations", (
                "Review GO terms by Biological Process, Molecular Function, and Cellular Component. Check Reactome pathway names and stable IDs. Use the statistical results from Gene Set Enrichment Analysis to interpret enrichment significance.",
            )),
        ],
    )


def _single_gene(lang):
    if lang == "zh":
        return (
            "单基因关联",
            "查看某个基因的疾病证据、相关基因和可用的 GO、KEGG 注释。",
            [
                ("gene_query", "输入基因并搜索", (
                    f"在 {_target('single_gene', 'gene_name', zh_control_label('page1_label_gene_name'))} 后的输入框填写待查询基因的标准符号，再点击 {_target('single_gene', 'search_disease', zh_control_label('page1_btn_search'))}。当前疾病查询以 human 为默认解析物种。若结果为空，先核对符号所属物种、标准名称、别名和网络连接。",
                )),
                ("association_results", "解读和保存结果", (
                    "结合 Open Targets 的证据与分数解读疾病关联。相关基因可从 STRING 网络查看，并可结合 GO 功能与 KEGG 通路做后续核查。",
                    f"点击“保存结果”可导出查询内容。需要一次查询多个基因时，可进入 {_link('gene_list', '基因集注释')}。",
                )),
            ],
        )
    return (
        "Single-Gene Association",
        "Review disease evidence, related genes, and available GO and KEGG annotations for an individual gene.",
        [
            ("gene_query", "Enter a gene and search", (
                f"Enter the standard symbol for the gene of interest in {_target('single_gene', 'gene_name', 'Gene Name')}, then click {_target('single_gene', 'search_disease', 'Search Disease Associations')}. The current disease lookup resolves identifiers using human by default. For an empty result, check the symbol's organism, standard name, aliases, and connection.",
            )),
            ("association_results", "Interpret and export results", (
                "Read disease associations alongside Open Targets evidence and scores. Review related genes from STRING and use GO functions and KEGG pathways for follow-up.",
                f"Use Export Results to save the query. Use {_link('gene_list', 'Gene Set Annotation')} for batch lookup.",
            )),
        ],
    )


def _pathway(lang):
    if lang == "zh":
        return (
            "基因集富集分析",
            "按问题选择预排序 GSEA、ORA、ORA + GSEA，或单剖面 ssGSEA。",
            [
                ("file_upload", "分别加载特征表和基因集", (
                    f"在 {_target('pathway', 'ranked_gene_table', zh_control_label('page4_label_data_file'))} 所在行选择输入表，点击“{zh_control_label('page4_btn_load_data')}”。在 {_target('pathway', 'gmt_file', zh_control_label('page4_label_gmt_file'))} 所在行选择 CSV、GMT 或 KEGG 层级资源，点击“{zh_control_label('page4_btn_load_gene_sets')}”。两个输入行都可以通过“From Cache”选文件。",
                    f"预排序 GSEA 使用完整差异表{_file('pvalue_results.csv')}和完整基因集库。检查物种和 ID 类型是否匹配。",
                )),
                ("analysis_method", "选择与输入匹配的方法", (
                    f"在 {_target('pathway', 'method_settings', zh_control_label('page4_group_method'))} 中，GSEA 使用包含所有可排序特征的表格及带方向的连续统计量，如 log2FC。ORA 使用筛选集，ORA + GSEA 会分别输出两种方法的结果。",
                    "单剖面 ssGSEA 对一个样本或指定数值列进行评分。将剖面分数作为富集活性指标解读。",
                )),
                ("threshold_fdr_settings", "设置阈值、前景和背景", (
                    f"在 {_target('pathway', 'threshold_settings', zh_control_label('page4_group_fdr'))} 中选择可用指标和值。ORA 的前景可按原始 P 值、校正 P 值或 FDR 选择，也可关闭基因过滤来使用已筛选列表。",
                    "为 ORA 提供实际参与检测且可匹配的背景特征。当所有输入行都作为前景时，加载更大的实验背景，并确认前景基因属于该背景。",
                )),
                ("run_controls", "运行并检查匹配情况", (
                    f"核对输入列、ID 与方向后，点击 {_target('pathway', 'run_enrichment', zh_control_label('page4_btn_run_analysis'))}。结果少时先查看有多少特征匹配基因集，再核对方向、大小限制和阈值。",
                )),
                ("optional_redundancy", "可选通路去冗余", (
                    "需要代表性通路视图时启用去冗余。GO 可用 Wang 语义相似度，KEGG、Reactome 和自定义基因集可用基因重叠。代表性视图基于已有结果。",
                )),
                ("enrichment_results", "解读与导出", (
                    "查看 GSEA 的 ES、NES、P 值、FDR 和命中成员。ORA 重点查看前景及背景比例、富集倍数和显著性。ssGSEA 查看剖面分数。",
                    f"用“保存分析结果”导出统计表，用“保存绘图数据”导出可视化输入。在 {_link('vis', '科学可视化')} 中，GSEA 的有效 NES 可用于气泡图、山脊图或上下调通路图。ORA 可使用命中成员映射绘制通路或关系图。单剖面 ssGSEA 的评分列为 GSVA Score，可整理为通路与评分两列后绘制通用图表。",
                )),
            ],
        )
    return (
        "Gene Set Enrichment Analysis",
        "Choose preranked GSEA, ORA, ORA + GSEA, or single-profile ssGSEA for the question and input.",
        [
            ("file_upload", "Load feature data and gene sets", (
                f"Select an input in {_target('pathway', 'ranked_gene_table', 'Ranked Feature Table')} and click Load Data. Select a CSV, GMT, or KEGG hierarchy in {_target('pathway', 'gmt_file', 'Pathway/Gene Set CSV/GMT File')} and click Load Gene Sets.",
                f"For preranked GSEA, use the complete differential table {_file('pvalue_results.csv')} or an equivalent full table together with a full gene-set collection. Match the species and identifier type.",
            )),
            ("analysis_method", "Choose the method", (
                f"In {_target('pathway', 'method_settings', 'Gene Set Enrichment Method')}, use GSEA with all rankable features and a signed continuous statistic such as log2FC. ORA analyzes a foreground set. ORA + GSEA produces results for both methods.",
                "Single-profile ssGSEA scores gene sets for one sample or a selected numeric column. Interpret its values as profile scores.",
            )),
            ("threshold_fdr_settings", "Set thresholds, foreground, and background", (
                f"Choose an available metric and value in {_target('pathway', 'threshold_settings', 'Significance Threshold')}. For ORA, select foreground genes by raw P, adjusted P, or FDR, or disable the gene filter to use an already screened list.",
                "Use the detectable and mappable features of the experiment as the ORA background. If every input row is foreground, supply a larger experimental background that contains those genes.",
            )),
            ("run_controls", "Run and inspect matches", (
                f"Check columns, identifiers, and direction, then click {_target('pathway', 'run_enrichment', 'Run Gene Set Enrichment Analysis')}. For sparse results, check gene-set matches, direction, size limits, and thresholds.",
            )),
            ("optional_redundancy", "Optional pathway redundancy reduction", (
                "Enable redundancy reduction for a representative-pathway view. GO can use Wang semantic similarity. KEGG, Reactome, and custom sets can use gene overlap. This view summarizes the computed results.",
            )),
            ("enrichment_results", "Read and export results", (
                "GSEA provides ES, NES, p values, FDR, and matched members. For ORA, inspect foreground and background ratios, fold enrichment, and significance. For ssGSEA, review the profile scores.",
                f"Use Export Gene Set Enrichment Results for the statistical table and Export Plot-Ready Table for plotting. In {_link('vis', 'Scientific Visualization')}, use valid GSEA NES values for bubble, ridge, or up-down pathway plots, and ORA hit-member mappings for pathway or relationship charts. Single-profile ssGSEA uses GSVA Score, which can be prepared as pathway/score columns for a general chart.",
            )),
        ],
    )


def _vis(lang):
    if lang == "zh":
        return (
            "科学可视化",
            "加载分析结果或已整理的绘图表，在相应模块配置列、阈值和样式，再预览和保存图像。",
            [
                ("plot_modules", "按数据选择绘图模块", (
                    f"在 {_target('vis', 'plot_modules', 'Plot Modules')} 中选择类别。表达与质控包含火山图、热图、PCA、箱线图、小提琴图、多组学相关图、证据热图和优先级图。集合与富集共 9 个模块，包括 Venn Plot、UpSet Plot、Bubble Plot、Pathway Chart、Ridge Plot、Up-Down Pathway Chart、Chord Diagram、Network Pathway Chart 和 Chord Chart。",
                    "网络类包含基因–疾病网络、功能证据网络和四方法 Hub 网络。多组学图形共 12 个面板，包括 Pathway Overlap UpSet、Pathway-Omics Enrichment Matrix、Group Effect Correlation 和 Cross-Layer NES Profiles。通用图表包含柱状、折线和饼图，Figure Composer 用于组合面板。",
                    f"打开{_help_section('vis', 'chart-guide', CHART_GUIDE_LABELS['zh'])}，按分类查看每种图的输入、设置和读图方法。",
                )),
                ("input_mode", "选择并加载数据", (
                    f"在支持的模块中选择单数据或多组模式。用本地文件按钮或“From Cache”选定路径。普通图形的输入行点击“{zh_control_label('btn_load_data')}”，多组学面板的主、次输入点击“Load Data”。热图、箱线图等需要分组标注时，也要加载对应的分组文件。",
                    f"从矩阵分析导出文件绘制分组热图时，将 {_file('heatmap_matrix.csv')} 与对应的 {_file('heatmap_group_config.csv')} 配对使用。比较多个数据集时，为各数据集设置不同标签。",
                )),
                ("column_settings", "按图种核对输入列", (
                    f"火山图可加载 {_file('volcano_plot_data.csv')}，核对特征名、log2FC、原始 p 值或校正 p 值。PCA 图可加载 {_file('pca_plot_data.csv')}，核对 sample、group、PC1、PC2 及可用的方差解释比例。",
                    "UpSet 或 Venn 需要集合归属信息。网络图需要节点或边的对应字段，富集气泡图使用含 Term、NES 和 FDR 的 GSEA 结果。可点击模块输入旁的“？”查看格式要求。",
                )),
                ("parameter_settings", "阈值和排序", (
                    f"画火山图时，先在 {_target('vis', 'volcano_data_file', 'Data File:')} 所在行加载差异结果。选择原始或校正 p 值，检查阈值、|log2FC| 和需要标注的特征，再点击 {_target('vis', 'draw_plot', zh_control_label('vis_volcano_btn_draw'))}。",
                )),
                ("display_settings", "图例和显示范围", (
                    "按需设置 Top N、绘制范围、图例、网格和背景。图中保留项数与分析时使用的统计筛选设置分别调整。",
                )),
                ("colors", "颜色", (
                    "按对比、组别或上调和下调配置颜色，在相关面板之间保持对应关系一致。",
                )),
                ("size_text_settings", "尺寸与字体", (
                    "根据标签长度调整图幅、标题、刻度、边距与旋转角度。网络图可进一步调整节点和连线的大小与标签。",
                )),
                ("preview_save", "预览、保存和拼版", (
                    f"预览时检查列映射、图例、边距和标签。点击 {_target('vis', 'save_image', 'Save Image')}，按模块提供的格式导出，例如 PNG、SVG 或 PDF。",
                    "在 Figure Composer 中加载已生成的面板，设置顺序、面板标签和布局，再导出整图。",
                )),
            ],
        )
    return (
        "Scientific Visualization",
        "Load analysis results or plot-ready tables, set columns, thresholds, and styles, then preview and save the figure.",
        [
            ("plot_modules", "Choose a module for your data", (
                f"Open {_target('vis', 'plot_modules', 'Plot Modules')} and choose a category. Expression &amp; QC includes volcano, heatmap, PCA, box, violin, omics correlation, evidence heatmap, and priority plots. Set &amp; Enrichment has nine modules, including Venn Plot, UpSet Plot, Bubble Plot, Pathway Chart, Ridge Plot, Up-Down Pathway Chart, Chord Diagram, Network Pathway Chart, and Chord Chart.",
                "Network includes gene–disease, functional evidence, and four-method hub networks. Multi-Omics Figures has twelve panels, including Pathway Overlap UpSet, Pathway-Omics Enrichment Matrix, Group Effect Correlation, and Cross-Layer NES Profiles. General Charts includes bar, line, and pie charts. Use Figure Composer to assemble panels.",
                f"Open the {_help_section('vis', 'chart-guide', CHART_GUIDE_LABELS['en'])} to find inputs, settings, and interpretation by category.",
            )),
            ("input_mode", "Select and load inputs", (
                "Choose single-data or multi-group mode where the module supports it. Select paths using a local picker or From Cache, then click Load Data on each input row. For group annotations in a heatmap or box plot, load the matching sample group file as well.",
                f"For a grouped heatmap from the matrix exports, pair {_file('heatmap_matrix.csv')} with its {_file('heatmap_group_config.csv')}. Use distinct dataset labels when comparing multiple inputs.",
            )),
            ("column_settings", "Check the input columns", (
                f"For a volcano plot, use {_file('volcano_plot_data.csv')} and check feature labels, log2FC, and the raw or adjusted p-value column. For PCA, use {_file('pca_plot_data.csv')} and check sample, group, PC1, PC2, and any explained-variance columns.",
                "UpSet and Venn plots need set membership. Network charts need node or edge fields. Enrichment bubble plots use GSEA results with Term, NES, and FDR. Use the format hint next to the module input to check its columns.",
            )),
            ("parameter_settings", "Thresholds and ranking", (
                f"Load the differential result in the volcano module's {_target('vis', 'volcano_data_file', 'Data File')} row. Select raw or adjusted p values, check the p-value and |log2FC| thresholds and labels, then click {_target('vis', 'draw_plot', 'Generate Volcano Plot')}.",
            )),
            ("display_settings", "Display range and legend", (
                "Set Top N, plot range, legend, grid, and background as needed. Adjust display limits separately from statistical selection rules.",
            )),
            ("colors", "Colors", (
                "Assign colors by comparison, group, or up/down direction. Keep these assignments consistent across related panels.",
            )),
            ("size_text_settings", "Size and text", (
                "Adjust figure size, title, ticks, padding, and rotation to fit long labels. For networks, review node and edge sizing and labels.",
            )),
            ("preview_save", "Preview, save, and assemble", (
                f"Review column mappings, legends, whitespace, and labels in the preview. Choose {_target('vis', 'save_image', 'Save Image')} and a format offered by the module, such as PNG, SVG, or PDF.",
                "To combine panels, load the generated figures in Figure Composer. Arrange them, set panel labels and layout, and export the assembled figure.",
            )),
        ],
    )


def _ai_assistant(lang):
    if lang == "zh":
        return (
            "AI Assistant",
            "通过对话查询软件操作、检查数据、运行受支持的分析与绘图，以及筛选已有结果。",
            [
                ("settings", "配置模型和输出目录", (
                    f"打开 {_link('ai_assistant', 'AI Assistant')}，展开设置，填写 OpenAI 兼容的 API Base URL 和 API Key，在 Model 输入框填写服务商提供的模型名，然后点击 Save Settings。",
                    f"可单独设置 AI Assistant 的 Output Folder。留空时，任务保存到应用输出目录下的 {_file('ai_tasks')} 文件夹。API Key 保存在本机，导出的分析记录会隐藏它。",
                )),
                ("request", "附上文件并说明任务", (
                    "把一个或多个文件拖入对话框，或粘贴文件路径。按 Enter 发送，按 Shift+Enter 换行。多个文件有相同或相近名称时，请分别说明它们的用途。",
                    "说明附件各自用于什么步骤、需要的分析和交付物。涉及分组时写明实际组名和对照，涉及筛选和绘图时写明使用的指标及导出格式。",
                    "如果数据尺度、分组、对比方向或其他关键输入需要确认，按提示在同一对话补充。任务卡会显示进度、用时与可用结果。",
                )),
                ("methods", "选择分析和结果查询", (
                    "自动处理符合条件的原始 RNA-seq 计数时，默认使用 PyDESeq2。需要 R/Bioconductor DESeq2 或 limma-voom 时，在请求中明确指定。",
                    "对已保存的结果，可直接要求排序、提取前 N 项、按指定列和阈值筛选，或查询富集通路。明确区分原始 p 值、校正 p 值和 FDR。要合并组学结果，分别标明输入是原始矩阵还是已完成的差异表。",
                )),
                ("outputs", "查看任务输出和复现记录", (
                    f"先打开任务目录中的 {_file('README.txt')}，再查看结果表、图、参数和报告。任务只完成一部分时，可在 {_file('completion_report.txt')} 查看已完成项和需要补充的输入。",
                    f"需要手动复现时，查阅 {_file('ai_manual_reproduction_guide.md')} 和 {_file('ai_reproducibility.txt')}。其中记录实际使用的输入、方法与参数。任务生成的图和表可以从该任务目录打开。",
                    f"“{zh_control_label('btn_clear_chat')}”会清空并保存当前会话的消息历史，运行中执行会触发任务取消。需要保留当前历史并开始新任务时使用 New Chat。",
                )),
            ],
        )
    return (
        "AI Assistant",
        "Ask how to use the software, inspect data, run supported analyses and plots, or query existing results from chat.",
        [
            ("settings", "Configure the model and output folder", (
                f"Open {_link('ai_assistant', 'AI Assistant')}, expand settings, and enter the OpenAI-compatible API Base URL and API Key. Enter the provider-specific model name in Model, then click Save Settings.",
                f"Set an AI Assistant Output Folder if needed. When empty, tasks are saved under {_file('ai_tasks')} in the application output folder. The key is stored locally and redacted from exported analysis records.",
            )),
            ("request", "Attach files and describe the task", (
                "Drag files into the conversation or paste one or more file paths. Press Enter to send or Shift+Enter for a new line. Name the role of each file when their names are similar.",
                "State the role of each attachment and the required analysis and outputs. Identify group labels and control, then state filter metrics and plot export formats where relevant.",
                "If the Assistant asks about a scale, group, contrast direction, or other required input, answer in the same conversation. The task card shows progress, elapsed time, and available outputs.",
            )),
            ("methods", "Choose analyses and query results", (
                "Eligible raw RNA-seq counts default to PyDESeq2 in automatic analysis. Request R/Bioconductor DESeq2 or limma-voom explicitly to use those engines.",
                "For saved results, ask for a sort, top-N selection, filter on a named column and threshold, or pathway lookup. Specify raw p, adjusted p, or FDR. For multi-omics integration, say which inputs are raw matrices and which are completed differential tables.",
            )),
            ("outputs", "Review outputs and reproduction records", (
                f"Start with {_file('README.txt')} in the task folder, then open the tables, figures, parameters, and reports. For partial tasks, {_file('completion_report.txt')} records completed items and any inputs still needed.",
                f"For manual reproduction, review {_file('ai_manual_reproduction_guide.md')} and {_file('ai_reproducibility.txt')} for the recorded inputs, methods, and parameters. Open task-generated figures and tables from the task folder.",
                "Clear Chat saves a cleared message history for the current conversation and requests cancellation of an active task. Use New Chat to retain the current history while starting another task.",
            )),
        ],
    )


_TOPICS = {
    "help_workflow_html": ("workflow", _workflow),
    "help_raw_data_html": ("raw_data", _raw_data),
    "help_gene_list_html": ("gene_list", _gene_list),
    "help_single_gene_html": ("single_gene", _single_gene),
    "help_pathway_html": ("pathway", _pathway),
    "help_vis_html": ("vis", _vis),
    "help_ai_assistant_html": ("ai_assistant", _ai_assistant),
}


def build_help_html(html_key, resource_path_func, lang="en"):
    page, topic = _TOPICS[html_key]
    title, intro, sections = topic(lang)
    tutorial_label = "完整操作流程" if lang == "zh" else "Step-by-step workflow"
    reference_label = "控件与参数说明" if lang == "zh" else "Controls and settings"
    if page == "raw_data":
        reference_label = "逐项控件说明" if lang == "zh" else "Control-by-control guide"
    guidance = build_guidance(page, lang, _file, _link)
    shortcut_items = [("tutorial", tutorial_label), ("reference", reference_label)]
    if page == "vis":
        shortcut_items.insert(1, ("chart-guide", CHART_GUIDE_LABELS["zh" if lang == "zh" else "en"]))
    shortcut_items.extend((anchor, heading) for anchor, heading, _ in guidance)
    shortcuts = " · ".join(
        _help_section(page, anchor, label)
        for anchor, label in shortcut_items
    )
    tutorial = render_tutorial(page, lang, _file)
    section_links = ""
    if page == "raw_data":
        section_links = '<p>' + " · ".join(
            _help_section(page, anchor, heading) for anchor, heading, _ in sections
        ) + '</p>'
    blocks = []
    for anchor, heading, paragraphs in sections:
        body = "".join(f'<p style="margin:0 0 8px 0;">{text}</p>' for text in paragraphs)
        blocks.append(
            f'<h3 style="margin:16px 0 6px 0; color:#146d63;">'
            f'<a name="help-example-{page}-{anchor}"></a>{escape(heading)}</h3>{body}'
        )
    guidance_blocks = "".join(
        f'<h2 style="color:#1f6fab; margin-top:24px;">'
        f'<a name="help-example-{page}-{anchor}"></a>{escape(heading)}</h2>{table}'
        for anchor, heading, table in guidance
    )
    return (
        '<div style="font-family:Arial, Microsoft YaHei, sans-serif; color:#263b50;">'
        f'<h2 style="color:#1f6fab;">{escape(title)}</h2><p>{escape(intro)}</p><p>{shortcuts}</p>'
        f'{tutorial}<h2 style="color:#1f6fab; margin-top:24px;">'
        f'<a name="help-example-{page}-reference"></a>{reference_label}</h2>'
        + section_links + "".join(blocks) + guidance_blocks + "</div>"
    )
