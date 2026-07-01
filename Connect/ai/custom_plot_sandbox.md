# Custom Plot Sandbox Guidance

This guidance is for requests where the user wants a plot that is not directly covered by the current Scientific Visualization page.

## Priority

Always recommend existing Scientific Visualization features first when they can satisfy the request. Use custom plotting only when the built-in chart types and parameters are not enough.

Current built-in chart types include Volcano Plot, Heatmap, PCA Plot, Omics Correlation Plot, Multi-Omics Evidence Heatmap, Multi-Omics Priority Plot, Venn Plot, UpSet Plot, Network Chart, Functional Evidence Network, Four-Method Hub Network, Functional Gene Network, Bubble Plot, Pathway Chart, Ridge Plot, Up-Down Pathway Chart, Chord Diagram, Network Pathway Chart, Box Plot, Violin Plot, Chord Chart, Pie Chart, Line Chart, Bar Chart, and Figure Composer.

## Current Capability Boundary

The current chat Agent can run white-listed local tools automatically after the user sends a task with enough required inputs. It can inspect tables, auto-analyze datasets, calculate p-value results, run Gene Set Annotation and Single-Gene Association lookups, run Gene Set Enrichment GSEA/GSVA, generate selected built-in plots, compose figure panels, and create custom plotting templates.

It must not claim that arbitrary custom code is executed automatically. Custom code should be drafted as `custom_plot.py` plus a user-readable `params.txt` for review. An internal `params.json` may exist only when the generated template needs machine-readable settings. If custom-code execution is added in the future, it should still require user review before running.

## Allowed Package Scope

Custom plotting examples should stay within packages already used by the application:

- pandas
- numpy
- scipy
- statsmodels
- matplotlib
- seaborn
- networkx
- adjustText
- gseapy
- PyMuPDF
- openpyxl
- scikit-posthocs

Avoid suggesting extra package installation unless the user explicitly asks.

## Disallowed Behavior

Do not generate code that uses:

- os, sys, subprocess, shutil, glob, pickle, ctypes, importlib
- eval, exec, compile
- arbitrary open/read/write outside the selected output directory
- requests or other network access
- deletion or modification of unrelated files
- direct access to API keys or local credential files

## Preferred Function Shape

Use this shape for custom plotting code:

```python
def custom_plot(inputs, params, output):
    """
    inputs: dict of preloaded pandas DataFrames, for example {"main": df}
    params: dict of user-reviewed plotting parameters
    output: dict containing safe output paths prepared by the application
    returns: dict with figure paths, optional table paths, and short messages
    """
```

The code should receive DataFrames from the application instead of reading arbitrary file paths itself.

## Parameter Details

When drafting a custom plot, provide a parameter block that the user can inspect and change. Include at least:

- input_table
- x_col and y_col when applicable
- group_col or color_col when applicable
- title
- figure width and height
- dpi
- palette or explicit colors
- font sizes
- grid setting
- label setting
- output formats such as png, pdf, svg

Example:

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
  "palette": {
    "up": "#d73027",
    "down": "#4575b4",
    "ns": "#bdbdbd"
  },
  "show_grid": true,
  "export_formats": ["pdf"]
}
```

## Output Requirements

For any custom plot workflow, tell the user that outputs should be saved or exported from a clear task folder such as:

```text
outputs/ai_tasks/<timestamp>/
```

Expected artifacts:

- generated image files such as png, pdf, svg
- processed data table if the code transforms data
- params.txt
- custom_plot.py
- ai_reproducibility.txt, with API key redacted
- internal task_summary.json when needed for audit
- run_log.txt

The chat should return the output folder, generated image paths, result table paths, and parameter/code paths so users can extract them.

## Response Style

For unsupported plot requests:

1. State whether an existing Scientific Visualization chart can satisfy the request.
2. If yes, provide the exact chart type and detailed settings.
3. If no, provide a Custom Plot Sandbox plan.
4. Include the parameter block.
5. Include safe code only when the user asks for code or clearly needs it.
6. Remind the user that arbitrary custom code execution requires review and is not automatic in the current assistant.

