# AMORA

**Agent-Mediated Omic Research and Analysis**

AMORA is a Windows desktop application for omics analysis, functional annotation, gene–disease association exploration, multi-omics integration, and scientific visualization. It combines a graphical workflow with an AI Assistant that runs the application's analysis tools on local files and saves inspectable results and analysis records.

AMORA was previously named **Gene2Disease**. The source layout retains the `Connect` directory and some compatibility identifiers from earlier versions.

[Windows releases](https://github.com/AIEvoMed-china/AMORA/releases) · [Quick start](#quick-start) · [Capabilities](#analysis-capabilities) · [Source installation](#run-from-source) · [CLI and MCP](#cli-and-mcp) · [Report an issue](https://github.com/AIEvoMed-china/AMORA/issues)

## Install on Windows

Download the AMORA installer from the repository's [Releases page](https://github.com/AIEvoMed-china/AMORA/releases), run it, and launch **AMORA** from the Start menu or the optional desktop shortcut.

The current installer is named `AMORA_Setup_<version>.exe`. Select the release version you need and download its EXE asset.

The complete installer includes the Python runtime, the bundled R runtime and packages, application resources, and offline GO/KEGG/Reactome resources. Python and R do not need to be installed separately for the bundled workflows. AI planning requires an OpenAI-compatible service configured by the user. Online disease, annotation, and interaction queries require access to their respective services.

## Quick start

### AI-assisted workflow

1. Open **AI Assistant** and expand **AI Settings**.
2. Enter the service's **API Base URL**, **API Key**, and **Model**. Set the task output folder if needed, then click **Save Settings**.
3. Attach the input files or provide their full paths. Identify each file's role, identifier columns, and measurement scale.
4. Describe the sample groups, reference group, method, thresholds, and outputs you need. Answer any clarification in the same conversation.
5. Review the returned tables, figures, completion status, and analysis records before continuing to a downstream step.

For a raw-count analysis, a request can follow this structure:

```text
Analyze the attached RNA-seq raw-count matrix.
Use the attached sample/group table and compare <case_group>
against <reference_group> with PyDESeq2.
Save all statistical results and a subset with padj < 0.05.
Generate a volcano plot and retain the analysis parameters.
```

For a prepared differential table:

```text
Create a volcano plot from the attached table.
Use <identifier_column>, <log2fc_column>, and <adjusted_pvalue_column>.
Apply the requested significance and effect thresholds,
then export PNG and PDF files.
```

Replace the angle-bracket placeholders with your actual group and column names. These are request templates, rather than reported analysis results.

### Graphical workflow

1. Open **Data Matrix Analysis**. Select the analysis mode and, for omics data, set the layer before adding each file.
2. Declare whether each input is already log2-transformed, add the file, and click **Load Data**. Review the detected columns and data profile.
3. Define groups manually, use **Open Group Editor**, or import a group-design table. Apply the design and verify the case/reference direction.
4. Select an appropriate two-group or multi-group method. Configure covariates, stratification, or batch adjustment when required by the design, then run the analysis.
5. Export the complete statistics and any threshold-filtered subset. Use the matching plot-ready exports in **Scientific Visualization**.
6. Continue with **Gene Set Annotation**, **Single-Gene Association**, or **Gene Set Enrichment Analysis** using inputs suited to that task.

The application's **Help** provides bilingual step-by-step instructions, input templates, control descriptions, output guidance, and explanations of all 36 visualization modules. Supported section headings also link to the relevant Help section.

## Analysis capabilities

| Area | Supported workflows |
|---|---|
| Differential analysis | PyDESeq2 and explicit R DESeq2 for raw counts, limma-style analysis for continuous measurements, and supported parametric or rank-based comparisons. Native R limma-voom can be requested through the Agent. |
| Statistical design | Two-group and multi-group comparisons, BH/BY adjustment, supported post-hoc tests, optional covariates, stratified Fisher combination, batch adjustment, and supported effect-shrinkage options. |
| Annotation and disease associations | Gene-list and single-gene queries, GO/KEGG/Reactome annotations, disease associations, and exportable member or network tables. Availability depends on species and resource coverage. |
| Enrichment | Preranked GSEA, foreground/background ORA, single-profile ssGSEA scoring, and supported metabolite enrichment workflows. |
| Evidence integration | Differential-result meta-analysis, Fisher combination, robust rank aggregation, multi-omics evidence integration, and cross-layer comparisons. |
| Additional analyses | Joint PCA, correlation analysis, survival/Cox analysis, and pathway crosstalk with the required inputs. |
| Visualization | 36 modules across expression/QC, set/enrichment, network, multi-omics, general-chart, and figure-composition categories. |

### Input formats

| Input | Structure and use |
|---|---|
| Expression or abundance matrix | A headered CSV or Excel table, with feature identifiers in the first column and sample measurements in subsequent columns. Preserve the actual measurement scale. |
| Group-design table | A headered CSV or Excel table with sample and group in the first two columns. Later columns can supply Fisher strata or continuous/categorical covariates. Sample names must match the loaded matrix columns. |
| Batch metadata | A sample-to-batch table loaded separately in the batch area, or a batch definition using the matrix sample names. |
| Differential results | Feature identifiers, effects, and the appropriate raw or adjusted significance fields. Retain all valid ranked features for preranked GSEA. |
| ORA input | A foreground list or a table from which to select it, with a suitable experimental background and compatible gene sets. |
| Single-profile ssGSEA input | Feature identifiers and one selected numeric profile, together with compatible gene sets. The interface labels this mode **GSVA / ssGSEA (single-sample GSEA)**. |
| GMT gene sets | Tab-separated set definitions: set name, description or stable identifier, then member identifiers. Match the organism and ID type to the analysis input. |

Plotting modules specify their own required columns in the interface and Help. Complete statistics, filtered candidates, enrichment statistics, and pathway-member mappings serve different downstream purposes.

## Outputs and analysis records

Agent tasks can organize their artifacts into the following structure, with contents depending on the executed tools:

```text
<task-folder>/
|-- README.txt
|-- 01_inputs/
|-- 02_results/
|-- 03_figures/
|-- 04_parameters/
|-- 05_reports/
`-- 06_logs/
```

Review the task's reading guide and completion report, when generated. Parameter and reproduction records document the actual input files, methods, and settings. Partially completed tasks identify unfinished work and the conditions needed to continue.

## Run from source

The release environment uses **Python 3.10.11 on Windows x64**. `requirements.txt` records the Python package versions in the verified AMORA runtime. A new environment still needs to install these dependencies and supply any additional runtime or database resources used by the selected workflow.

After the GitHub repository has been renamed to AMORA, run these commands in PowerShell:

```powershell
git clone https://github.com/AIEvoMed-china/AMORA.git
cd AMORA
py -3.10 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe Connect/page/MainWindow.py
```

The repository's core data, Agent knowledge files, icons, and Help assets must remain in their supplied relative locations. A GitHub source download by itself does not contain the installer's Python/R environments and large offline GO database.

For the same local R and offline-GO resources as an installed release, copy these two directories from the installed application's `_internal/resources` directory to the source locations below. Keep the complete R directory, including its package library:

```text
Connect/resources/r-runtime/
Connect/resources/go/
```

Alternatively, configure an R installation with the required packages through `AMORA_RSCRIPT` or `AMORA_BUNDLED_R_HOME`. A prepared GO resource directory can be selected through `AMORA_GO_RESOURCE_DIR`. See the [external Agent access guide](Connect/ai/external_agent_access.md) and [workflow FAQ](Connect/ai/workflow_faq.md) for workflow configuration. The Windows installer supplies these runtime resources together.

## CLI and MCP

From the repository root, using the prepared Python environment:

```powershell
# Show CLI usage.
python amora_cli.py --help

# List available analysis tools and schemas.
python amora_cli.py list-tools --pretty

# Execute a prepared plan, replacing the filename with your own plan.
python amora_cli.py run-plan plan.json --pretty

# Start the MCP stdio server.
python -m Connect.agent.mcp_server --output-root outputs/ai_tasks
```

CLI and MCP calls reuse the application's Agent executor. The [external Agent access guide](Connect/ai/external_agent_access.md) covers plan formats, file access, and client configuration.

## Installer build configuration

The maintainer's installer configuration uses `AMORA.spec`, followed by `AMORA_Setup.iss`. Building requires PyInstaller, Inno Setup, complete staged R/GO resources, and the additional release-validation inputs. These build materials are separate from the core source runtime. The historical `requirements-g2d-paper.lock.txt` used by the build configuration is separate from the current source-install dependency list.

## Documentation and support

Use the application's **Help** for each page's controls, templates, chart inputs, and troubleshooting. The [workflow FAQ](Connect/ai/workflow_faq.md) and [external Agent access guide](Connect/ai/external_agent_access.md) provide additional guidance.

For bugs or feature requests, open an [issue](https://github.com/AIEvoMed-china/AMORA/issues) with the AMORA version, reproduction steps, expected and observed behavior, and relevant non-sensitive logs.
