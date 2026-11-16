# Agent 详细过程记录

在 AI Assistant 设置中选择「过程记录 / Process record」：`自动 / Auto`、`详细 / Detailed` 或 `标准 / Standard`。点击保存设置可设为默认。用户本次的明确要求优先于默认值；自然语言只作用于本次任务，明确说「以后都详细记录」时才保存长期设置。

自动模式识别「输出详细步骤」「保存中间结果」「每一步说明工具和参数」「完整分析过程」以及 `step-by-step report` 等表达。「请详细解释 limma 方法」属于知识问答，不会单凭这句话启动分析。

例如：

> 对 matrix.csv 做 Treatment 对 Control 的差异分析，再用 custom.gmt 做 ORA。输出详细步骤，保存全部逐基因参数、筛选去留表、前景和背景。

Agent 会保留任务理解、初始计划、实际工具、数据判断、方法选择依据、实际参数及其来源、过程事件、输入输出、子步骤、下一步、耗时及完成情况。记录描述已观察到的执行事实和证据。

默认保留现有的 01–06 文件分类；普通任务新增 `08_detailed_record`。多问题任务在 `07_tasks` 下按问题分别保存详细目录，由总任务索引连接到各问题报告。说「只把第二个问题详细记录」可限定批量任务范围。

```text
任务目录/
├─ 01_inputs/
├─ 02_results/
├─ 03_figures/
├─ 04_parameters/
├─ 05_reports/
├─ 06_logs/detailed_events.jsonl
├─ 07_tasks/…/08_detailed_record/  # 批量任务
└─ 08_detailed_record/
   ├─ 完整分析记录.html
   ├─ 完整分析记录.md
   ├─ 完整分析记录.txt
   ├─ workflow_record.json
   ├─ steps.csv
   ├─ artifact_index.csv
   ├─ parameter_provenance.csv
   ├─ record_validation.txt
   └─ steps/s0001/…
```

每一步目录包含本步说明、结构化步骤记录、参数表、材料索引及该步专用中间表。大表超过 50,000 个单元格时保存为 `.csv.gz`，保留所有行；用 `pandas.read_csv(path)` 可直接读取。

差异分析保存完整逐基因统计、真实模型输入、样本分组和可获得的设计/拟合诊断。Python limma-style 记录会注明实际 Python 实现；不会将其描述成运行了 R limma。支持的确定性 solver 同时保留已有的逐阶段材料契约。

ORA 保存每个方向的实际前景、背景、逐行去留与 ID 准备、完整通路结果和基因集覆盖/大小排除审计。GSEA 保存实际完整排序、评分列、重复 ID 规则、随机种子、置换次数、完整统计和 leading-edge 等结果；GSEA 使用完整排序表。PCA 保存实际预处理矩阵、变换规则、样本 QC、坐标和绘图数据。

文件索引包含 SHA256、尺寸、行列信息、产生步骤和消费步骤。报告使用相对路径引用同任务目录材料。移动时保留整个任务目录；原始输入默认引用原位置，不会在每一步重复复制。

`status` 表示分析的完成情况；`detail_record_status` 单独表示记录完整性，取 `complete` 或 `incomplete`。科学计算失败、依赖跳过、取消、缺失材料和记录写入失败均会如实保留；记录写入问题不会改写统计结果。缓存恢复明确标记来源和恢复材料。

## CLI、Python 和 MCP

```powershell
python gene2disease_cli.py run-plan plan.json --detail-mode detailed --output-root outputs --pretty
python gene2disease_cli.py call run_pvalue_analysis --args-json args.json --detail-mode auto --user-request "输出详细步骤，保存中间结果" --pretty
```

Python：

```python
from Connect.agent.headless import Gene2DiseaseHeadlessRunner
runner = Gene2DiseaseHeadlessRunner(detail_mode="detailed", output_root="outputs")
result = runner.execute_plan(plan, input_files=["matrix.csv"])
print(result["detailed_report_path"], result["detail_record_status"])
```

MCP 的每个工具参数均支持 `detail_mode` 和 `user_request`；`run_agent_plan` 可在一次调用中记录多个依赖步骤。普通分析结果字段继续保留，额外返回 `detailed_report_path`、`detailed_record_dir`、`detail_step_count` 和 `detail_record_errors`。

## 已完成任务的补充报告

使用 `build_detailed_report`，提供已有任务根目录 `task_dir`：

```powershell
python gene2disease_cli.py call build_detailed_report --args-json '{"task_dir":"C:/MyWork/Gene2DiseaseTools/outputs/已有任务"}' --pretty
```

该工具仅读取已保存的 workflow_record 或 task_summary 并重建报告，不运行新的分析。旧任务没有保存的内部事件和模型材料会明确标为缺失。若需要重新计算，应另外明确提出新的分析请求。

验收测试入口：`python -X utf8 -B -m unittest Connect.agent.detailed_record_tests -v`。真实样例和检查汇总见 `outputs/agent详细记录功能验收_20261013`。

完整的运行记录、完整运行日志、完整的执行记录、complete execution report、full run record 均自动启用详细记录；对应否定表达会关闭本次记录。历史批量任务补充报告会读取已有阶段材料，并保留未保存信息的缺项说明，不重跑分析。

详细模式同时生成 `08_detailed_record/分析过程说明.html`、`.md`、`.txt`。总说明按题展开完整步骤；每题在 `07_tasks/<问题>/08_detailed_record/` 有独立说明，每步有 `自然语言说明.md`。说明只使用已保存的实际参数和材料，区分题目要求、默认配置、缓存恢复与历史重建，列出答案依据和限制。原始技术报告继续保存。
