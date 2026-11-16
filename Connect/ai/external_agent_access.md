# External Agent Access

Gene2DiseaseTools exposes its built-in AI Agent tools through three layers:

1. `Connect.agent.headless.Gene2DiseaseHeadlessRunner`
2. `gene2disease_cli.py` / `python -m Connect.agent.cli`
3. `python -m Connect.agent.mcp_server`

The current implementation is a thin headless bridge over the mature GUI Agent
executor. This keeps CLI and MCP behavior aligned with the desktop AI Assistant.
Future refactors can move individual `_ai_tool_*` implementations into pure
core modules without changing the CLI or MCP surface.

## CLI

Saved-result operations are exposed through `query_result_table` on GUI Agent,
CLI and MCP alike. It supports explicit row filters, sorting, Top N, field
selection, text lookup, counts and grouped summaries, without refitting any
scientific model. For example, a plan step after differential analysis can use:

```json
{"tool":"query_result_table","args":{"file_path":"last_pvalue_result","sort_by":[{"column":"padj","ascending":true}],"top_n":10,"columns":["gene_name","log2fc","pvalue","padj"]}}
```

The full query is saved to CSV alongside readable rules and an answer preview;
only the displayed preview is capped. Omit top_n to export all matching rows.

List tools:

```powershell
python gene2disease_cli.py list-tools --pretty
```

Inspect a table:

```powershell
python gene2disease_cli.py inspect-table normalized_expression_matrix.csv --pretty
```

Call one tool with JSON arguments:

```powershell
python gene2disease_cli.py call inspect_table_columns --args-json "{""file_path"":""normalized_expression_matrix.csv""}" --pretty
```

Understand a user request before any data processing:

```powershell
python gene2disease_cli.py understand-request "Run differential analysis and make a volcano plot" --input-file normalized_expression_matrix.csv --pretty
```

Read task instruction text without treating it as a data table:

```powershell
python gene2disease_cli.py call read_text_file --args-json "{""file_path"":""C:\path\to\task\question.txt""}" --pretty
```

Read every TXT file in a selected directory and return a coverage manifest:

```powershell
python gene2disease_cli.py call read_text_files --args-json "{""file_paths"":""C:\path\to\flat_tasks"",""pattern"":""*.txt"",""recursive"":false}" --allow-external-paths --pretty
```

Inspect a task folder before choosing analysis tools:

```powershell
python gene2disease_cli.py call inspect_task_bundle --args-json "{""task_dir"":""C:\path\to\task""}" --pretty
```

Inspect a root directory containing many task subfolders:

```powershell
python gene2disease_cli.py inspect-collection "C:\path\to\task_root" --pretty
```

Solve supported tasks in a task collection and write `task_answers` outputs:

```powershell
python gene2disease_cli.py solve-collection "C:\path\to\task_root" --allow-external-paths --output-root "C:\path\to\outputs" --pretty
```

Run a multi-step plan:

```powershell
python gene2disease_cli.py run-plan plan.json --pretty
```

Gene-wise Cox and pathway crosstalk are also callable through this same bridge
as `run_gene_cox_analysis` and `run_pathway_crosstalk`. Cox takes normalized
expression plus aligned clinical metadata; crosstalk takes paired GSEA/DE
dataset definitions or a prebuilt long evidence table. Use `list-tools` for the
complete current schemas and parameter constraints.

By default, the CLI only allows file paths under the Gene2DiseaseTools workspace.
Use `--allow-external-paths` only when an external agent intentionally needs to
read or write outside the project directory.

## MCP

Start the MCP stdio server:

```powershell
python -m Connect.agent.mcp_server --output-root outputs/ai_tasks
```

Example MCP client configuration:

```json
{
  "mcpServers": {
    "gene2disease-tools": {
      "command": "python",
      "args": [
        "-m",
        "Connect.agent.mcp_server",
        "--output-root",
        "outputs/ai_tasks"
      ],
      "cwd": "C:\\MyWork\\Gene2DiseaseTools"
    }
  }
}
```

MCP clients should call `tools/list` to discover tool schemas. Use
`run_agent_plan` for multi-step workflows, especially when later steps depend
on artifacts such as `last_pvalue_result`, `last_enrichment_result`,
`last_network_result`, or `last_pathway_mapping`.

## Tool Result Shape

CLI and MCP tool calls return JSON with:

- `status`: `ok` or `error`
- `task_dir`: timestamped task output folder
- `output_files`: all generated files
- `visible_output_files`: user-facing files with hidden audit JSON replaced by readable text when available
- `results`: per-tool execution results
- `progress`: captured progress events
- `summary`: full internal summary written for reproducibility

Each task still writes the normal AI Agent reproducibility files:

- `04_parameters/ai_reproducibility.txt`
- `04_parameters/task_summary.json`
- `05_reports/ai_manual_reproduction_guide.md`
- `05_reports/output_index.txt`
- `06_logs/run_log.txt`

## Recommended Integration Pattern

External agents should prefer this order:

1. Use `tools/list` or `list-tools` to inspect the schema.
2. Create one `run_agent_plan` when a workflow has multiple dependent steps.
3. Pass explicit parameters for choices that affect scientific results, such as
   `conditions`, `data_scale`, `test_method`, `pvalue_threshold`,
   `fdr_threshold`, `log2fc_threshold`, and `top_n`.
4. Read `visible_output_files` and the manual reproduction guide before
   presenting results to users.

## Detailed execution records

Cache controls are available independently of reporting: pass `force_recompute: true` to skip old cache reads and refresh valid results, or `use_cache: false` to disable reads and writes for this execution. Both keys are accepted by registered tools, `run_agent_plan`, plan JSON and runtime parameter JSON. CLI execution commands also accept `--force-recompute` and `--no-cache`. Original requests such as “不要读取缓存，重新分析” or “禁用缓存” are enforced locally even if the model omits the parameter. Defaults on child steps cannot override an inherited bypass. `force_continue` is unrelated. Cache files are preserved; bundled scientific resources are still input files. Inspect `cache_policy` in returned summaries and `04_parameters/cache_policy.json` in native analysis runs for the actual policy and bypass counters.

All CLI execution commands accept --detail-mode auto|detailed|standard. Every MCP tool accepts detail_mode and user_request. Python callers can configure Gene2DiseaseHeadlessRunner(detail_mode="detailed"). User reporting intent takes priority over an invocation setting; omitting the new argument keeps existing behavior. Reports are linked in detailed_report_path, with independent detail_record_status, detail_record_errors and detail_step_count. build_detailed_report(task_dir=...) reconstructs saved evidence without recomputation. See detailed_record_usage.md for folder layout, factual parameter provenance, full statistical tables and examples.
