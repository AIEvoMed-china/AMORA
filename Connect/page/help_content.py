import os
from pathlib import Path


HELP_PAGE_ORDER = [
    ("help_workflow", "help_workflow_html"),
    ("help_raw_data", "help_raw_data_html"),
    ("help_gene_list", "help_gene_list_html"),
    ("help_single_gene", "help_single_gene_html"),
    ("help_pathway", "help_pathway_html"),
    ("help_vis", "help_vis_html"),
]

HELP_PAGE_TARGETS = {
    "workflow": None,
    "raw_data": 0,
    "gene_list": 1,
    "single_gene": 2,
    "pathway": 3,
    "vis": 4,
}

_LINK_STYLE = "color:#d71920; font-weight:700; text-decoration:none;"


def _asset_uri(resource_path_func, filename):
    raw_path = resource_path_func(os.path.join("assets", "help", filename))
    normalized = str(raw_path).replace("\\", "/")
    if "://" in normalized:
        return normalized
    return Path(raw_path).resolve().as_uri()


def _link(target, text):
    return f'<a href="g2d://page/{target}" style="{_LINK_STYLE}">{text}</a>'


def _target(page, target, text):
    return f'<a href="g2d://target/{page}/{target}" style="{_LINK_STYLE}">{text}</a>'


def _anchor_id(page, anchor):
    return f"help-example-{page}-{anchor}"


def _control_examples(page, examples):
    blocks = []
    for anchor, title, controls, example in examples:
        anchor_name = _anchor_id(page, anchor)
        rows = "".join(
            "<tr>"
            f"<td style='padding:7px 8px; border:1px solid #d6e1ec; font-weight:700; color:#24435f;'>{name}</td>"
            f"<td style='padding:7px 8px; border:1px solid #d6e1ec;'>{purpose}</td>"
            f"<td style='padding:7px 8px; border:1px solid #d6e1ec;'>{usage}</td>"
            "</tr>"
            for name, purpose, usage in controls
        )
        blocks.append(f"""
<a name="{anchor_name}"></a>
<div id="{anchor_name}" style="margin:18px 0; padding:14px; border:1px solid #cfd9e6; border-left:5px solid #2f86e9; background:#fbfdff;">
  <h4 style="margin:0 0 8px 0; color:#12365c;">{title}</h4>
  <table style="border-collapse:collapse; width:100%; margin:8px 0;">
    <tr>
      <th style="padding:7px 8px; border:1px solid #d6e1ec; background:#eef6ff; text-align:left;">Control</th>
      <th style="padding:7px 8px; border:1px solid #d6e1ec; background:#eef6ff; text-align:left;">Function</th>
      <th style="padding:7px 8px; border:1px solid #d6e1ec; background:#eef6ff; text-align:left;">How to use</th>
    </tr>
    {rows}
  </table>
  <p style="margin:8px 0 0 0;"><b>Example:</b> {example}</p>
</div>
""")
    return f"""
<div style="margin-top:22px; padding-top:14px; border-top:2px solid #d8e6f3;">
<h3 style="color:#14856f;">Control Functions and Usage Examples</h3>
{''.join(blocks)}
</div>
"""


def _figure(resource_path_func, filename, caption, width=760):
    src = _asset_uri(resource_path_func, filename)
    return f"""
<div style="margin: 14px 0 22px 0;">
  <img src="{src}" width="{width}" style="border:1px solid #cfd9e6; border-radius:6px;" />
  <p style="margin:6px 0 0 0; color:#5f6f82; font-size:12px;">{caption}</p>
</div>
"""


def _steps_block(heading, steps):
    items = "".join(f"<li style='margin:8px 0;'>{step}</li>" for step in steps)
    return f"""
<div style="margin-top:18px;">
  <h3 style="color:#14856f;">{heading}</h3>
  <ol style="margin-top:8px; padding-left:24px;">{items}</ol>
</div>
"""


def _workflow_html(resource_path_func, lang):
    if lang == "zh":
        title = "Gene2DiseaseTools 完整分析流程"
        intro = (
            "这一页把参考说明中的多条流程浓缩成一条主线：先导入数据，完成差异分析，"
            "再把差异分析结果用于通路查询和疾病查询，随后进入富集分析，最后绘制图像。"
            "红色文字可以跳转到对应页面；红色按钮名会直接跳到该页面的具体控件位置。"
        )
        steps = [
            ("raw_data", "导入数据", "在 Data Matrix Analysis 载入表达量、丰度或其他 feature-by-sample 矩阵。"),
            ("raw_data", "差异分析", "设置分析模式、样本分组、对比方向和统计方法，生成差异结果。"),
            ("gene_list", "通路查询", "把显著基因列表送入 Gene Set Annotation，查询 GO/KEGG 等通路注释。"),
            ("gene_list", "疾病查询", "用同一批差异基因查询疾病关联，并可进入单基因页复核重点基因。"),
            ("pathway", "富集分析", "用差异分析结果表和 GMT 基因集运行 GSEA、GSVA 或 ssGSEA。"),
            ("vis", "图像绘制", "从缓存或结果文件加载数据，绘制火山图、热图、气泡图、网络图和组合图。"),
        ]
        details = [
            ("输入数据", "CSV、TXT、TSV 或 Excel 矩阵；第一列通常是 gene/protein/metabolite ID，后续列是样本。"),
            ("差异结果", "包含 gene ID、log2FC、p value、adjusted p value 等列，是后续注释、富集和绘图的核心文件。"),
            ("基因列表", "从差异结果中筛选显著上调、下调或全部显著基因，保存成一列 gene symbol 文件。"),
            ("通路/疾病结果", "通路注释可导出 mapping 或 GMT；疾病关联可导出表格和网络绘图数据。"),
            ("富集结果", "导出 enrichment result 和 plot-ready table，直接进入 Scientific Visualization 绘制气泡图等。"),
        ]
        operation_heading = "4. 详细操作主线"
        operation_steps = [
            (
                f"进入 {_link('raw_data', 'Data Matrix Analysis')}，先在 "
                f"{_target('raw_data', 'analysis_mode', 'Analysis Mode')} 选择分析类型。"
                "普通数值矩阵选 General Numerical Analysis；转录组、蛋白组或代谢组数据选 Omics Feature Analysis。"
            ),
            (
                f"点击 {_target('raw_data', 'add_file', 'Add File')} 选择输入矩阵；"
                f"如果文件来自本软件缓存，也可以用 From Cache。选好后点击 "
                f"{_target('raw_data', 'load_data', 'Load Data')} 读取数据，并检查样本列是否识别正确。"
            ),
            (
                f"在 {_target('raw_data', 'sample_grouping', 'Sample Grouping')} 设置 control、treat 或其他组别。"
                "可手动分组、自动识别分组名，或导入分组文件；随后设置 Contrast Setting，确认比较方向。"
            ),
            (
                f"确认统计方法和阈值后点击 {_target('raw_data', 'run_analysis', 'Run Differential Analysis')}。"
                "分析结束后保存完整差异表和筛选结果；这些文件会继续作为通路查询、疾病查询、富集分析和绘图输入。"
            ),
            (
                f"把显著基因列表载入 {_link('gene_list', 'Gene Set Annotation')}。"
                f"点击 {_target('gene_list', 'query_pathways', 'Query Pathway Annotations')} 查询 GO/KEGG 通路；"
                f"点击 {_target('gene_list', 'query_diseases', 'Query Disease Associations')} 查询疾病关联。"
            ),
            (
                f"对关键基因进入 {_link('single_gene', 'Single-Gene Association')}，输入 gene symbol 后检索，"
                "用疾病证据、相关基因、GO 和 KEGG 信息辅助解释候选基因。"
            ),
            (
                f"进入 {_link('pathway', 'Gene Set Enrichment Analysis')}，在 "
                f"{_target('pathway', 'ranked_gene_table', 'Ranked Gene Table')} 放入差异结果表，"
                "在 Gene Set GMT File 放入 Gene Set Annotation 导出的 GMT 或公共基因集，"
                f"最后点击 {_target('pathway', 'run_enrichment', 'Run Enrichment Analysis')}。"
            ),
            (
                f"进入 {_link('vis', 'Scientific Visualization')}，先在 "
                f"{_target('vis', 'plot_modules', 'Plot Modules')} 选择图类型，再加载对应 plot-ready 文件。"
                f"调整参数并预览后，点击 {_target('vis', 'save_image', 'Save Image')} 导出图片。"
            ),
        ]
        next_title = "推荐点击顺序"
        figure_caption = "主线截图示例：差异分析输入、分组设置、富集输入和可视化配置都来自参考文档。"
        stage_title = "1. 一条完整分析线"
        output_title = "2. 每一步产出什么"
    else:
        title = "Gene2DiseaseTools Complete Analysis Workflow"
        intro = (
            "This page condenses the reference manual into one route: import data, run differential analysis, "
            "use the differential result for pathway and disease queries, run enrichment, then draw figures. "
            "Red page names jump to pages; red control names jump to the matching control on that page."
        )
        steps = [
            ("raw_data", "Import Data", "Load an expression, abundance, or feature-by-sample matrix."),
            ("raw_data", "Differential Analysis", "Set analysis mode, groups, contrasts, and statistical method."),
            ("gene_list", "Pathway Query", "Query GO/KEGG pathway annotations from significant genes."),
            ("gene_list", "Disease Query", "Query disease associations and inspect important genes individually."),
            ("pathway", "Enrichment", "Run GSEA, GSVA, or ssGSEA from differential results and GMT gene sets."),
            ("vis", "Figure Drawing", "Draw volcano, heatmap, bubble, network, and composed figures."),
        ]
        details = [
            ("Input data", "CSV, TXT, TSV, or Excel matrix; first column is the feature ID, remaining columns are samples."),
            ("Differential result", "Contains gene ID, log2FC, p value, adjusted p value, and other fields used downstream."),
            ("Gene list", "Significant up, down, or all differential genes saved as a one-column gene symbol file."),
            ("Annotation result", "Pathway mappings/GMT files and disease association/network-ready tables."),
            ("Enrichment result", "Enrichment tables and plot-ready exports for Scientific Visualization."),
        ]
        operation_heading = "4. Detailed Operating Route"
        operation_steps = [
            (
                f"Open {_link('raw_data', 'Data Matrix Analysis')} and choose the data type in "
                f"{_target('raw_data', 'analysis_mode', 'Analysis Mode')}. Use General Numerical Analysis for generic "
                "numeric matrices and Omics Feature Analysis for transcriptomics, proteomics, or metabolomics data."
            ),
            (
                f"Click {_target('raw_data', 'add_file', 'Add File')} to select the matrix. If it is already in cache, "
                f"use From Cache. Then click {_target('raw_data', 'load_data', 'Load Data')} and check detected sample columns."
            ),
            (
                f"Set control/treatment groups in {_target('raw_data', 'sample_grouping', 'Sample Grouping')}. "
                "Use manual grouping, auto-detection, or a grouping file, then define the contrast direction."
            ),
            (
                f"Confirm the statistical method and thresholds, then click "
                f"{_target('raw_data', 'run_analysis', 'Run Differential Analysis')}. Save the full and filtered results."
            ),
            (
                f"Load the significant gene list in {_link('gene_list', 'Gene Set Annotation')}. Click "
                f"{_target('gene_list', 'query_pathways', 'Query Pathway Annotations')} for pathway mapping and "
                f"{_target('gene_list', 'query_diseases', 'Query Disease Associations')} for disease evidence."
            ),
            (
                f"For a key gene, open {_link('single_gene', 'Single-Gene Association')}, enter a gene symbol, and review "
                "disease evidence, related genes, GO, and KEGG information."
            ),
            (
                f"Open {_link('pathway', 'Gene Set Enrichment Analysis')}. Put the differential result into "
                f"{_target('pathway', 'ranked_gene_table', 'Ranked Gene Table')}, add a GMT file, then click "
                f"{_target('pathway', 'run_enrichment', 'Run Enrichment Analysis')}."
            ),
            (
                f"Open {_link('vis', 'Scientific Visualization')}. Choose a chart in "
                f"{_target('vis', 'plot_modules', 'Plot Modules')}, load the matching plot-ready file, tune parameters, "
                f"then click {_target('vis', 'save_image', 'Save Image')}."
            ),
        ]
        next_title = "Recommended Click Order"
        figure_caption = "Workflow screenshots from the reference document: differential input, grouping, enrichment input, and visualization setup."
        stage_title = "1. One Complete Analysis Line"
        output_title = "2. What Each Stage Produces"

    step_cells = ""
    for idx, (target, label, desc) in enumerate(steps, start=1):
        arrow = "" if idx == len(steps) else '<td style="color:#8aa0b6; font-size:22px; padding:0 6px;">-&gt;</td>'
        step_cells += f"""
<td style="vertical-align:top; border:1px solid #cfd9e6; background:#ffffff; padding:10px; min-width:118px;">
  <div style="color:#6d7f90; font-size:12px;">Step {idx}</div>
  <div style="font-size:16px; margin:4px 0;">{_link(target, label)}</div>
  <div style="font-size:12px; color:#40546a;">{desc}</div>
</td>{arrow}
"""

    detail_rows = "".join(
        f"<tr><td style='padding:8px; border:1px solid #d6e1ec; font-weight:700; color:#24435f;'>{k}</td>"
        f"<td style='padding:8px; border:1px solid #d6e1ec;'>{v}</td></tr>"
        for k, v in details
    )

    next_text = (
        f"{_link('raw_data', 'Data Matrix Analysis')} -> "
        f"{_link('gene_list', 'Gene Set Annotation')} / {_link('single_gene', 'Single-Gene Association')} -> "
        f"{_link('pathway', 'Gene Set Enrichment Analysis')} -> "
        f"{_link('vis', 'Scientific Visualization')}"
    )

    return f"""
<div style="font-family:'Segoe UI','Microsoft YaHei',Arial,sans-serif; padding:20px; color:#263b50; line-height:1.75;">
<h2 style="color:#1f6fab; border-bottom:2px solid #1f6fab; padding-bottom:8px;">{title}</h2>
<p>{intro}</p>

<h3 style="color:#14856f;">{stage_title}</h3>
<table cellspacing="0" cellpadding="0" style="border-collapse:separate; border-spacing:0; margin:10px 0 16px 0;">
<tr>{step_cells}</tr>
</table>

<h3 style="color:#14856f;">{output_title}</h3>
<table style="border-collapse:collapse; width:100%; margin:10px 0;">{detail_rows}</table>

<h3 style="color:#14856f;">3. {next_title}</h3>
<p style="background:#fff7f7; border-left:4px solid #d71920; padding:10px 12px;">{next_text}</p>

{_steps_block(operation_heading, operation_steps)}

{_figure(resource_path_func, "data_matrix_analysis.png", figure_caption)}
{_figure(resource_path_func, "data_matrix_grouping.png", "Sample Grouping / Group Editor example for statistical design.", 680)}
{_figure(resource_path_func, "gene_set_enrichment.png", "Gene Set Enrichment Analysis input area: load ranked gene table and GMT gene sets.", 680)}
{_figure(resource_path_func, "scientific_visualization.png", "Scientific Visualization configuration panel and plot module controls.", 520)}
</div>
"""


def _raw_data_supplement(resource_path_func, lang):
    if lang == "zh":
        heading = "详细使用流程：Data Matrix Analysis"
        bullets = [
            f"准备输入矩阵：第一列为 feature ID，后续列为样本；样本名建议包含清晰分组信息，例如 control_1、treat_1。",
            f"在 {_target('raw_data', 'analysis_mode', 'Analysis Mode')} 选择模式。普通数值数据用 General Numerical Analysis；组学数据用 Omics Feature Analysis，并按需要设置 ENSG ID 转基因名 或 omics type；只有第一列是 ENSG/ENSMUSG 时才勾选“将 ENSG ID 转换为基因名”。",
            f"点击 {_target('raw_data', 'add_file', 'Add File')} 选择 CSV、TXT、TSV 或 Excel；从历史输出继续分析时用 From Cache。",
            f"点击 {_target('raw_data', 'load_data', 'Load Data')} 后检查 Data Column Settings：确认 ID 列、样本列、数值列和缺失值处理是否正确。",
            f"在 {_target('raw_data', 'sample_grouping', 'Sample Grouping')} 内建立分组。可手动分配样本，也可导入分组文件；分组完成后检查组名和样本数。",
            "在 Contrast Setting 中选择比较方向，例如 treat vs control；方向会影响 log2FC 的正负号。",
            "在 Differential Expression/Abundance Test 中选择统计方法。原有 ANOVA、Welch、Kruskal 保留；多组总体 p 值可以选择 BH 或更保守的 BY 校正。原始整数 count 的两组比较继续使用 PyDESeq2。",
            f"点击 {_target('raw_data', 'run_analysis', 'Run Differential Analysis')} 运行。完成后导出完整差异结果、筛选结果和 plot-ready 文件。",
            "把导出的显著基因列表送到 Gene Set Annotation，把完整差异表送到 Gene Set Enrichment Analysis 或 Scientific Visualization。",
        ]
        caption1 = "Data Matrix Analysis 的输入与列识别区域。"
        caption2 = "Sample Grouping / Group Editor 示例，用于建立统计比较所需的分组设计。"
    else:
        heading = "Detailed Workflow: Data Matrix Analysis"
        bullets = [
            "Prepare a matrix with feature IDs in the first column and samples in subsequent columns; sample names should carry clear group labels.",
            f"Choose the mode in {_target('raw_data', 'analysis_mode', 'Analysis Mode')}. Use General Numerical Analysis for generic numeric data and Omics Feature Analysis for omics data.",
            f"Click {_target('raw_data', 'add_file', 'Add File')} for CSV, TXT, TSV, or Excel; use From Cache for previous tool outputs.",
            f"Click {_target('raw_data', 'load_data', 'Load Data')} and verify ID columns, sample columns, numeric columns, and missing-value handling.",
            f"Create groups in {_target('raw_data', 'sample_grouping', 'Sample Grouping')} by manual assignment, auto-detection, or a group file.",
            "Set the contrast direction, such as treat vs control; this direction controls the sign of log2FC.",
            "Choose a statistical method. ANOVA, Welch, and Kruskal remain available, with BH or the more conservative BY adjustment for omnibus p values. Two-group raw integer counts continue to use PyDESeq2. For independent strata, load a group design with Sample, Group, and Stratum columns, enable Stratified Fisher Combination, and select the stratum column.",
            f"Click {_target('raw_data', 'run_analysis', 'Run Differential Analysis')}, then export full, filtered, and plot-ready results.",
            "Send significant genes to Gene Set Annotation and the full ranked table to enrichment or visualization.",
        ]
        caption1 = "Data Matrix Analysis input and detected-column area."
        caption2 = "Sample Grouping / Group Editor example for statistical design."
    examples = [
        (
            "input_data_files",
            "Input Data Files",
            [
                ("Analysis Mode", "Chooses whether the input is a general numeric matrix or an omics feature matrix.", "Select this first so downstream column checks and statistics use the right assumptions."),
                ("General Numerical Analysis", "Uses generic numeric tests for tables such as scores, abundances, or measurements.", "Choose it when the rows are features and columns are samples but the data is not raw omics counts."),
                ("Omics Feature Analysis", "Enables omics-oriented preprocessing, ENSG ID -> Gene Symbol conversion, and differential-expression style output.", "Choose it for transcriptome, proteome, metabolome, or other feature-by-sample omics matrices."),
                ("ENSG ID -> Gene Symbol", "Converts transcriptome ENSG/ENSMUSG IDs to readable gene names.", "Enable Convert ENSG IDs to gene names only when the first column contains ENSG-style IDs and choose the matching ID Species."),
                ("Add File", "Selects a local CSV, TSV, TXT, XLS, or XLSX matrix.", "Click it, choose the matrix file, then confirm the file path appears in the input row."),
                ("From Cache", "Reuses files generated by this software.", "Use it when continuing from an earlier export instead of browsing the whole disk."),
                ("Load Data", "Reads the selected file and populates column detection, preview, and grouping controls.", "Click it after Add File or From Cache; do not configure contrasts before the file is loaded."),
            ],
            "For a table with rows as genes and columns as control_1/control_2/treat_1/treat_2, choose Omics Feature Analysis, click Add File, select the CSV, then click Load Data.",
        ),
        (
            "data_column_settings",
            "Data Column Settings",
            [
                ("ID column", "Defines which column contains gene, protein, metabolite, or feature names.", "Use the first feature column unless your file has a separate annotation column."),
                ("Sample columns", "Defines which columns enter differential analysis.", "Include only numeric sample columns; exclude notes, descriptions, or pathway columns."),
                ("Custom Input", "Lets you manually define sample-to-group assignments.", "Use it when sample names do not contain clear group prefixes."),
                ("Quick Generation", "Creates groups from sample-name prefixes or simple patterns.", "Use it when sample names already look like control_1 and treat_1."),
                ("Group File Configuration", "Loads an external sample/group design file.", "Use it for complex studies, batches, or many groups."),
            ],
            "If the first column is GeneSymbol and the remaining columns are samples, set GeneSymbol as the ID column and assign sample columns to control and treatment groups.",
        ),
        (
            "contrast_setting",
            "Contrast Setting",
            [
                ("Test Group", "The experimental group used as the numerator of the comparison.", "Choose the disease, treated, high-risk, or case group."),
                ("Control Group", "The baseline group used as the denominator of the comparison.", "Choose the healthy, untreated, low-risk, or reference group."),
                ("Multi-group test groups", "Allows multiple groups to be compared against one reference.", "Use it for A/B/C vs Control workflows."),
            ],
            "For tumor vs normal analysis, choose tumor as Test Group and normal as Control Group so positive log2FC means higher in tumor.",
        ),
        (
            "statistical_test_method",
            "Statistical Test Method",
            [
                ("Test method", "Selects the statistical engine used for p values.", "Use t-test for simple two-group normalized data, ANOVA for multiple groups, and PyDESeq2 for raw integer RNA-seq counts."),
                ("BH / BY", "Chooses how omnibus p values are corrected across features.", "BH is the default; select BY for a more conservative correction under arbitrary dependence."),
                ("Stratified Fisher Combination", "Runs the selected test independently in each stratum and Fisher-combines gene-aligned raw p values.", "Use only for independent strata such as sex or cohort. Provide at least 2 strata and at least 2 samples per selected group within every stratum."),
                ("p value / adjusted p value", "Controls significance filtering and downstream exports.", "Use adjusted p value for final biological interpretation when available."),
                ("log2FC threshold", "Controls effect-size filtering.", "Use a larger threshold for stricter candidate lists."),
            ],
            "For two groups with normalized expression values, choose t-test, set adjusted p value <= 0.05 and |log2FC| >= 1 for a common first-pass screen.",
        ),
        (
            "batch_correction",
            "Batch Correction (Optional)",
            [
                ("Batch column", "Identifies sample batch labels used for correction.", "Use it only when the batch information is known and reliable."),
                ("Correction method", "Applies the selected batch adjustment before testing.", "Enable it for multi-batch datasets; leave it off for single-batch data."),
            ],
            "If samples come from two sequencing runs, provide a group file with batch labels and enable batch correction before running differential analysis.",
        ),
        (
            "run_and_export",
            "Run and Export",
            [
                ("Run Differential Analysis", "Starts the selected statistical workflow.", "Click it after loading data, checking groups, selecting contrast, and choosing the method."),
                ("Save results", "Exports the full and filtered differential results.", "Save both the complete table and the significant table so later modules have enough columns."),
                ("Plot-ready cache", "Creates files formatted for visualization modules.", "Use these files from Scientific Visualization -> From Cache."),
            ],
            "Run the analysis once, inspect the result count, then save a full result table for GSEA and a filtered gene list for annotation.",
        ),
        (
            "statistical_results",
            "Statistical Results",
            [
                ("Result table", "Displays gene-level statistics such as log2FC, p value, adjusted p value, and direction.", "Sort or filter the table to inspect top candidates before export."),
                ("Export buttons", "Save results for downstream pages.", "Use the full result for enrichment and the filtered result for gene-list annotation."),
            ],
            "After differential analysis, export the full result as ranked_gene_table.csv and use it in Gene Set Enrichment Analysis.",
        ),
    ]
    return (
        _supplement_block(heading, bullets)
        + _control_examples("raw_data", examples)
        + _figure(resource_path_func, "data_matrix_analysis.png", caption1)
        + _figure(resource_path_func, "data_matrix_grouping.png", caption2)
    )


def _gene_list_supplement(resource_path_func, lang):
    if lang == "zh":
        heading = "详细使用流程：Gene Set Annotation"
        bullets = [
            "从差异分析结果中筛选显著基因，整理为一列 gene symbol、Entrez ID 或软件支持的基因 ID。",
            f"在 {_target('gene_list', 'add_gene_file', 'Browse...')} 或 From Cache 选择基因列表，然后点击 {_target('gene_list', 'load_gene_list', 'Load Data')}。",
            "检查加载日志，确认基因数量、重复项和空值；必要时回到差异结果中重新筛选。",
            f"点击 {_target('gene_list', 'query_diseases', 'Query Disease Associations')} 获得疾病关联、证据来源和网络绘图数据。",
            f"点击 {_target('gene_list', 'query_pathways', 'Query Pathway Annotations')} 获得 GO、KEGG 和 Reactome 通路映射；Reactome 可选择内置 V97 注释或官方在线富集。",
            "保存 pathway mapping、Reactome 摘要、GMT、疾病关联表和 network-ready 数据。Reactome overlap GMT 仅表示本次输入的交集，正式富集应使用完整基因集。",
        ]
        caption = "Gene Set Annotation 输入区：加载基因列表后可分别执行疾病关联和通路注释。"
    else:
        heading = "Detailed Workflow: Gene Set Annotation"
        bullets = [
            "Filter significant genes from the differential result and save one supported gene ID column.",
            f"Select the gene list with {_target('gene_list', 'add_gene_file', 'Browse...')} or From Cache, then click {_target('gene_list', 'load_gene_list', 'Load Data')}.",
            "Check the loading log for gene count, duplicates, and empty values.",
            f"Click {_target('gene_list', 'query_diseases', 'Query Disease Associations')} for disease evidence and network-ready data.",
            f"Click {_target('gene_list', 'query_pathways', 'Query Pathway Annotations')} for GO, KEGG, and Reactome mappings; Reactome can use bundled V97 annotations, official online enrichment, or annotation-only official batches without global P-values/FDR for more than 5,000 identifiers.",
            "Save pathway mappings, Reactome summaries, GMT files, disease tables, and network-ready data. The Reactome overlap GMT contains only submitted genes; use the full collection for enrichment.",
        ]
        caption = "Gene Set Annotation input area for disease and pathway annotation."
    examples = [
        (
            "upload_gene_list_file",
            "Upload Gene List File",
            [
                ("Browse...", "Selects a local gene-list file.", "Use a one-column gene symbol file exported from differential analysis."),
                ("From Cache", "Selects a gene list generated by this application.", "Use it when continuing directly from Data Matrix Analysis output."),
                ("Load Data", "Reads the selected gene list and checks its content.", "Click it before running disease or pathway queries."),
            ],
            "Save significant genes as significant_genes.csv, click Browse..., select the file, then click Load Data.",
        ),
        (
            "disease_association_query",
            "Disease Association Query",
            [
                ("Query Disease Associations", "Searches disease evidence for every loaded gene.", "Click it after the gene list is loaded and the target disease filters are set."),
                ("Disease filter", "Limits output to relevant disease names or categories.", "Use keywords such as cancer, diabetes, or inflammation when the list is broad."),
                ("Save network data", "Exports gene-disease relationships for network plotting.", "Use this output in Scientific Visualization -> Network charts."),
            ],
            "Load a list of 120 significant genes, set disease keyword to cancer, then click Query Disease Associations and export network data.",
        ),
        (
            "disease_selection",
            "Disease Selection (after query)",
            [
                ("Disease checkboxes", "Selects which returned disease terms remain in the result.", "Keep terms relevant to the biological question and uncheck unrelated broad categories."),
                ("Select all / clear", "Quickly changes the disease selection.", "Use clear when the result has many weakly related disease terms."),
            ],
            "After querying, keep cardiovascular disease and myocardial infarction terms, then export only the selected relationships.",
        ),
        (
            "query_results",
            "Query Results",
            [
                ("Disease result table", "Shows gene-disease evidence and related metadata.", "Sort by evidence or gene name to find high-priority candidates."),
                ("Save gene list", "Exports the loaded or filtered gene set.", "Use it to preserve the exact list used for annotation."),
            ],
            "Use the result table to identify high-degree disease genes, then inspect one of them in Single-Gene Association.",
        ),
        (
            "pathway_annotation_query",
            "Pathway Annotation Query",
            [
                ("Pathway keyword filter", "Restricts pathway output to a topic.", "Use apoptosis, immune, metabolism, or other pathway keywords when needed."),
                ("Reactome mode", "Selects reproducible bundled annotation or optional official online enrichment.", "Use bundled V97 for offline mapping; online mode adds p-value/FDR and falls back locally if the service is unavailable."),
                ("Query Pathway Annotations", "Maps loaded genes to GO/KEGG/Reactome records.", "Click it after the gene list is loaded; leave the keyword empty for a full scan."),
                ("Save pathway results", "Exports pathway mappings, Reactome summary/metadata, and overlap GMT files.", "Use the bundled full Reactome GMT—not the query-overlap GMT—for formal enrichment."),
            ],
            "Load upregulated genes, leave the filter blank, click Query Pathway Annotations, then save the GMT for enrichment.",
        ),
        (
            "pathway_gene_mapping",
            "Pathway-Gene Mapping",
            [
                ("Mapping table", "Shows which loaded genes belong to each pathway.", "Use it to explain why a pathway appears in downstream figures."),
                ("Export mapping", "Saves pathway-to-gene relationships.", "Use it for pathway network or chord plots."),
            ],
            "Export the mapping table and use it to draw a gene-pathway chord chart.",
        ),
        (
            "go_annotation_information",
            "GO Annotation Information",
            [
                ("GO result table", "Shows biological process, molecular function, and cellular component annotations.", "Use it to add functional interpretation to candidate genes."),
                ("GO export", "Saves GO annotations for reports or figures.", "Use exported GO data for classification plots or supplementary tables."),
            ],
            "Use GO Biological Process terms to summarize whether the gene list is enriched for immune activation or cell-cycle regulation.",
        ),
    ]
    return _supplement_block(heading, bullets) + _control_examples("gene_list", examples) + _figure(resource_path_func, "gene_set_annotation.png", caption)


def _single_gene_supplement(resource_path_func, lang):
    if lang == "zh":
        heading = "详细使用流程：Single-Gene Association"
        bullets = [
            "当差异结果、疾病网络或通路结果提示某个关键基因时，进入单基因页面复核。",
            f"在 {_target('single_gene', 'gene_name', 'Gene Name')} 输入标准 gene symbol，例如 TP53、APP 或 EGFR。",
            f"点击 {_target('single_gene', 'search_disease', 'Search Disease Associations')} 检索疾病证据、相关基因、GO 和 KEGG 信息。",
            "优先查看疾病证据来源和关联强度，再结合差异分析方向判断基因是否适合作为候选标志物。",
            "单基因页用于解释重点基因，不替代 Data Matrix Analysis 的矩阵级统计。"
        ]
        caption = "Single-Gene Association 输入区，适合复核一个候选基因。"
    else:
        heading = "Detailed Workflow: Single-Gene Association"
        bullets = [
            "Use this page when a key gene appears in differential, network, or pathway results.",
            f"Enter a standard gene symbol in {_target('single_gene', 'gene_name', 'Gene Name')}, such as TP53, APP, or EGFR.",
            f"Click {_target('single_gene', 'search_disease', 'Search Disease Associations')} to retrieve disease evidence, related genes, GO, and KEGG information.",
            "Review evidence sources and association strength, then interpret them together with differential direction.",
            "This page explains candidate genes; it does not replace matrix-level statistics.",
        ]
        caption = "Single-Gene Association input area for one candidate gene."
    examples = [
        (
            "gene_query",
            "Gene Query",
            [
                ("Gene Name", "Accepts one standard gene symbol.", "Enter symbols such as TP53, APP, EGFR, or IL6; avoid aliases when possible."),
                ("Search Disease Associations", "Queries disease links, related genes, GO, and KEGG information for the entered gene.", "Click it after entering one gene symbol."),
            ],
            "Enter TP53 in Gene Name, click Search Disease Associations, then review cancer-related evidence and pathway annotations.",
        ),
        (
            "association_results",
            "Association Results",
            [
                ("Disease evidence", "Lists diseases associated with the queried gene.", "Use it to support interpretation of a candidate gene."),
                ("Related genes", "Shows genes connected to the queried gene.", "Use related genes to expand a hypothesis or build a small validation panel."),
                ("GO / KEGG details", "Adds functional context.", "Use these annotations in reports or manuscript notes."),
            ],
            "For a key differential gene, use the disease evidence and KEGG records to decide whether it should be highlighted in the final figure.",
        ),
    ]
    return _supplement_block(heading, bullets) + _control_examples("single_gene", examples) + _figure(resource_path_func, "single_gene_association.png", caption, 520)


def _pathway_supplement(resource_path_func, lang):
    if lang == "zh":
        heading = "详细使用流程：Gene Set Enrichment Analysis"
        bullets = [
            f"在 {_target('pathway', 'ranked_gene_table', 'Ranked Gene Table')} 选择差异分析导出的完整结果表，至少应包含 gene ID 和 log2FC 或可排序统计量。",
            f"在 {_target('pathway', 'gmt_file', 'Gene Set GMT File')} 选择 Gene Set Annotation 导出的 GMT 或公共基因集 GMT。",
            f"在 {_target('pathway', 'method_settings', 'Analysis Method')} 中选择 GSEA、GSVA 或 ssGSEA；GSEA 通常适合有 log2FC 排序的差异结果。",
            f"在 {_target('pathway', 'threshold_settings', 'Threshold / FDR Settings')} 设置 FDR、p value 或展示阈值。",
            "通路去冗余是可选后处理，默认关闭。只有需要精简展示时才勾选：GO 使用 Wang 语义相似度，KEGG/Reactome/自定义基因集使用基因重叠；原始富集统计不会被重算。",
            f"点击 {_target('pathway', 'run_enrichment', 'Run Enrichment Analysis')} 运行，并在结果区检查显著通路、NES、p value 和 FDR。",
            "保存 Gene Set Enrichment Results 和 Save Plotting Data。后者可直接用于气泡图、山脊图、上下调通路图或网络通路图。",
        ]
        caption = "Gene Set Enrichment Analysis 输入区：差异表 + GMT 是核心输入。"
    else:
        heading = "Detailed Workflow: Gene Set Enrichment Analysis"
        bullets = [
            f"Choose the full differential result in {_target('pathway', 'ranked_gene_table', 'Ranked Gene Table')}; it should contain gene IDs and log2FC or another ranking statistic.",
            f"Choose a GMT file in {_target('pathway', 'gmt_file', 'Gene Set GMT File')}, either exported from Gene Set Annotation or downloaded from public gene sets.",
            f"Select GSEA, GSVA, or ssGSEA in {_target('pathway', 'method_settings', 'Analysis Method')}. GSEA is suited to log2FC-ranked differential results.",
            f"Set FDR, p value, or display thresholds in {_target('pathway', 'threshold_settings', 'Threshold / FDR Settings')}.",
            "Pathway redundancy reduction is optional and disabled by default. Enable it only for a simplified view: GO uses Wang semantic similarity, while KEGG/Reactome/custom sets use gene overlap; raw enrichment statistics are not recomputed.",
            f"Click {_target('pathway', 'run_enrichment', 'Run Enrichment Analysis')} and review significant pathways, NES, p values, and FDR.",
            "Save enrichment results and plotting data for bubble, ridge, up/down pathway, and pathway network charts.",
        ]
        caption = "Gene Set Enrichment Analysis input area: differential table plus GMT gene sets."
    examples = [
        (
            "file_upload",
            "File Upload",
            [
                ("Ranked Gene Table", "Selects the differential result table used for ranking genes.", "Use the full differential table, not only the significant subset, when running GSEA."),
                ("Gene Set GMT File", "Selects pathway or gene-set definitions.", "Use GMT exported from Gene Set Annotation or a public database."),
                ("Browse...", "Selects a local file.", "Use it when the input is outside the application cache."),
                ("From Cache", "Selects a previous application output.", "Use it for Data Matrix Analysis results or Gene Set Annotation GMT output."),
                ("Load Data", "Reads and validates the selected table or GMT.", "Click it before changing method settings if column choices depend on the file."),
            ],
            "Choose analysis_result_full.csv as Ranked Gene Table, choose exported_pathways.gmt as Gene Set GMT File, then load both files.",
        ),
        (
            "analysis_method",
            "Analysis Method",
            [
                ("GSEA", "Tests whether gene sets are enriched at the top or bottom of a ranked list.", "Use it for differential tables with log2FC or another ranking statistic."),
                ("GSVA / ssGSEA", "Scores gene-set activity across samples.", "Use these modes when the input is an expression matrix rather than only a ranked result."),
                ("Ranking metric", "Defines how genes are ordered.", "Use log2FC for direction-focused ranking or statistic score when available."),
            ],
            "For differential expression output, choose GSEA and rank genes by log2FC.",
        ),
        (
            "threshold_fdr_settings",
            "Threshold / FDR Settings",
            [
                ("FDR threshold", "Controls which enriched pathways are treated as significant.", "Use 0.25 for exploratory GSEA or 0.05 for stricter reporting."),
                ("p value threshold", "Adds a nominal significance filter.", "Use it together with FDR, not as the only criterion."),
                ("Top N display", "Limits how many pathways are prepared for plotting.", "Use a smaller number for clean figures."),
            ],
            "Set FDR <= 0.25 for first-pass GSEA, then export top pathways for a bubble plot.",
        ),
        (
            "run_controls",
            "Run Controls",
            [
                ("Run Enrichment Analysis", "Starts the enrichment calculation.", "Click it only after ranked table and GMT are both loaded."),
                ("Progress / log output", "Shows analysis status and warnings.", "Check it for missing genes, empty gene sets, or column-detection problems."),
            ],
            "After loading files and choosing GSEA, click Run Enrichment Analysis and wait for the result table to populate.",
        ),
        (
            "optional_redundancy",
            "Optional Pathway Redundancy Reduction",
            [
                ("Remove redundant pathways", "Explicitly enables post-enrichment simplification.", "Leave it unchecked for the unchanged full result."),
                ("Auto", "Uses GO Wang similarity or gene overlap according to the collection.", "Use it when one run contains known GO or pathway gene sets."),
                ("Wang cutoff", "Controls GO semantic-similarity pruning.", "The default 0.70 removes only pairs with similarity strictly above 0.70."),
                ("Jaccard / Overlap", "Controls KEGG/Reactome/custom gene-set redundancy.", "Defaults are Jaccard 0.25 or Overlap 0.50 with at least three shared genes."),
            ],
            "Run enrichment unchanged by leaving the option off; enable Auto only when a representative-pathway view is required.",
        ),
        (
            "enrichment_results",
            "Enrichment Results",
            [
                ("Gene Set Enrichment Results", "Displays enriched pathways and statistics such as NES, p value, and FDR.", "Sort by FDR or NES to select pathways for interpretation."),
                ("Save Analysis Results", "Exports the full enrichment table.", "Use it for supplementary tables."),
                ("Save Plotting Data", "Exports plot-ready data.", "Use it in Scientific Visualization for bubble, ridge, pathway, or network-pathway charts."),
            ],
            "Save Analysis Results for the report, then Save Plotting Data and draw an enrichment bubble plot.",
        ),
    ]
    return _supplement_block(heading, bullets) + _control_examples("pathway", examples) + _figure(resource_path_func, "gene_set_enrichment.png", caption, 680)


def _vis_supplement(resource_path_func, lang):
    if lang == "zh":
        heading = "详细使用流程：Scientific Visualization"
        bullets = [
            f"先在 {_target('vis', 'plot_modules', 'Plot Modules')} 选择图类型。差异结果通常对应 Volcano Plot、Heatmap；富集结果对应 Bubble、Ridge、Pathway；疾病关联结果对应 Network。",
            "优先使用 From Cache 选择 Data Matrix Analysis、Gene Set Annotation 或 Enrichment 导出的 plot-ready CSV。",
            f"以火山图为例，在 {_target('vis', 'volcano_data_file', 'Data File')} 选择差异结果，点击 Load Data 后设置 log2FC、p value、颜色、标签和展示数量。",
            f"点击 {_target('vis', 'draw_plot', 'Generate Plot')} 预览。若文字拥挤，可减少标签数量、放大图像、调整 padding 或关闭图例。",
            f"确认预览后点击 {_target('vis', 'save_image', 'Save Image')}，按论文、报告或补充图需要选择 PNG、SVG 或 PDF。",
            "多张图需要组合时，进入 Figure Composer 继续排版，保持相同字体、颜色和图例风格。",
        ]
        caption1 = "Scientific Visualization 参数配置示例。"
        caption2 = "Volcano Plot 预览示例；同类流程也适用于热图、气泡图、网络图和组合图。"
    else:
        heading = "Detailed Workflow: Scientific Visualization"
        bullets = [
            f"Choose a chart in {_target('vis', 'plot_modules', 'Plot Modules')}. Differential results fit Volcano/Heatmap; enrichment results fit Bubble/Ridge/Pathway; disease outputs fit Network.",
            "Prefer From Cache for plot-ready CSV files exported by the analysis pages.",
            f"For a volcano plot, select the differential result in {_target('vis', 'volcano_data_file', 'Data File')}, load it, then set log2FC, p value, colors, labels, and display limits.",
            f"Click {_target('vis', 'draw_plot', 'Generate Plot')} and inspect the preview. Reduce labels, maximize, adjust padding, or hide legends if crowded.",
            f"Click {_target('vis', 'save_image', 'Save Image')} and export PNG, SVG, or PDF as needed.",
            "For multi-panel figures, continue in Figure Composer and keep fonts, colors, and legends consistent.",
        ]
        caption1 = "Scientific Visualization parameter panel example."
        caption2 = "Volcano Plot preview example; the same pattern applies to heatmaps, bubble plots, networks, and composed panels."
    examples = [
        (
            "plot_modules",
            "Plot Modules",
            [
                ("Chart category", "Groups related charts such as Expression & QC, Enrichment, Network, and Composition.", "Choose a category first to narrow the chart list."),
                ("Chart type", "Selects the exact plot module.", "Use Volcano Plot for differential results, Bubble Plot for enrichment, Network Chart for relationship tables."),
                ("Sub-navigation buttons", "Quickly switch between common charts.", "Use them when comparing several plots from the same data source."),
            ],
            "Choose Enrichment as the category, select Bubble Plot, then load the plot-ready enrichment table.",
        ),
        (
            "input_mode",
            "Input Mode",
            [
                ("Single mode", "Draws one chart from one dataset.", "Use it for a single comparison such as treat vs control."),
                ("Multi-group mode", "Draws or compares multiple datasets.", "Use it for several contrasts or several cohorts."),
                ("From Cache", "Adds application-generated result files.", "Use it to avoid manually locating plot-ready CSV files."),
            ],
            "For three differential comparisons, switch to Multi-group mode and add each comparison result from cache.",
        ),
        (
            "column_settings",
            "Column Settings",
            [
                ("Gene / label column", "Defines the text label used in the chart.", "Use gene_name or pathway_name when available."),
                ("p value / FDR column", "Defines significance values.", "Choose padj/FDR for confirmatory plots or raw pvalue for exploratory plots."),
                ("Effect or score column", "Defines the plotted magnitude.", "Use log2FC for volcano plots and NES or enrichment score for pathway plots."),
            ],
            "For a volcano plot, set gene_name as label, choose padj or pvalue as the significance metric, and use log2fc as the effect column.",
        ),
        (
            "parameter_settings",
            "Parameter Settings",
            [
                ("Threshold controls", "Set p value, FDR, log2FC, top-N, or score cutoffs.", "Start with common thresholds, then tune for readability."),
                ("Color controls", "Set colors for groups, up/down directions, or chart elements.", "Use consistent colors across related figures."),
                ("Label controls", "Control which points, pathways, or genes receive text labels.", "Label only the most important features to avoid clutter."),
                ("Generate Plot", "Draws the chart in the preview area.", "Click it after loading data and checking columns."),
            ],
            "For a volcano plot, choose padj or raw pvalue, set its threshold plus |log2FC| >= 1, label the top 10 genes, then click Generate Plot.",
        ),
        (
            "display_settings",
            "Display Settings",
            [
                ("Show legend", "Turns legends on or off.", "Hide legends when labels already explain all groups."),
                ("Grid / background", "Controls visual scaffolding.", "Use light grids for quantitative comparison and clean backgrounds for presentation figures."),
                ("Top N / maximum items", "Limits how much data appears.", "Reduce this value when labels overlap."),
            ],
            "For a pathway bubble plot, show only the top 20 pathways and keep the legend visible.",
        ),
        (
            "colors",
            "Colors",
            [
                ("Palette controls", "Set chart color themes.", "Use a consistent palette for all figures in the same report."),
                ("Custom color swatches", "Override individual group or element colors.", "Use this for disease/control or up/down color consistency."),
            ],
            "Set upregulated genes to red and downregulated genes to blue, then reuse those colors in heatmap annotations.",
        ),
        (
            "size_text_settings",
            "Size and Text Settings",
            [
                ("Figure width / height", "Controls output canvas size.", "Increase width for long pathway names or many categories."),
                ("Title / label / tick font size", "Controls text readability.", "Use larger labels for slides and smaller labels for dense supplementary figures."),
                ("Padding / rotation", "Prevents text overlap.", "Rotate tick labels or increase padding when names are long."),
            ],
            "For a report figure, set width to 8, height to 6, title font to 14, label font to 11, then preview before saving.",
        ),
        (
            "preview_save",
            "Preview and Save",
            [
                ("Preview area", "Shows the generated chart before export.", "Check labels, legends, and whitespace before saving."),
                ("Save Image", "Exports the current figure.", "Choose PNG for quick reports, SVG/PDF for vector editing or publication workflows."),
                ("Figure Composer", "Combines multiple charts into one panel.", "Use it after generating several single figures."),
            ],
            "Generate a volcano plot, inspect the preview, click Save Image, and export SVG for later editing.",
        ),
    ]
    return (
        _supplement_block(heading, bullets)
        + _control_examples("vis", examples)
        + _figure(resource_path_func, "scientific_visualization.png", caption1, 520)
        + _figure(resource_path_func, "volcano_preview.png", caption2, 520)
    )


def _supplement_block(heading, bullets):
    items = "".join(f"<li style='margin:8px 0;'>{item}</li>" for item in bullets)
    return f"""
<div style="margin-top:22px; padding-top:14px; border-top:2px solid #d8e6f3;">
<h3 style="color:#14856f;">{heading}</h3>
<ol style="padding-left:24px;">{items}</ol>
</div>
"""


_SUPPLEMENTS = {
    "help_raw_data_html": _raw_data_supplement,
    "help_gene_list_html": _gene_list_supplement,
    "help_single_gene_html": _single_gene_supplement,
    "help_pathway_html": _pathway_supplement,
    "help_vis_html": _vis_supplement,
}


def build_help_html(html_key, base_html, resource_path_func, lang="en"):
    if html_key == "help_workflow_html":
        return _workflow_html(resource_path_func, lang)

    supplement_builder = _SUPPLEMENTS.get(html_key)
    if supplement_builder is None:
        return base_html

    supplement = supplement_builder(resource_path_func, lang)
    if "</div>" in base_html:
        return base_html.rsplit("</div>", 1)[0] + supplement + "\n</div>"
    return base_html + supplement
