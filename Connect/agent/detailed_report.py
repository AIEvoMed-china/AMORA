"""Offline reports rendered from one factual workflow record."""
from __future__ import annotations

import csv
import html
import json
import os
from pathlib import Path
from urllib.parse import quote


def _link(path, base, *, absolute=False):
    source = Path(path).resolve()
    if absolute:
        return source.as_uri()
    try:
        return quote(os.path.relpath(source, base).replace('\\', '/'), safe='/.:' )
    except ValueError:
        return source.as_uri()


def _csv(path, rows, fields):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: json.dumps(value, ensure_ascii=False) if isinstance(value, (dict, list)) else value for key, value in row.items()})


def write_reports(recorder):
    from .task_artifacts import atomic_json, atomic_text
    record, root = recorder.record, recorder.directory
    from .readable_report import unique_children, write_readable_reports
    record["child_reports"] = unique_children(record)
    artifacts = {item["id"]: item for item in record["artifacts"]}
    def files(ids, base):
        return [f"- [{artifacts[key]['path']}]({_link(recorder.root / artifacts[key]['path'], base, absolute=artifacts[key]['external'])}) — {artifacts[key]['role']}" for key in ids if key in artifacts]
    lines = ["# 完整分析记录", "", "[阅读自然语言过程说明](分析过程说明.html)", "", f"运行：{record['run_id']}；问题：{record['question_id']}",
             f"执行状态：{record['status']}；记录状态：{record['validation']['status']}",
             f"初始/当前计划步骤：{record.get('planned_step_count', 0)}；实际动作（含子步骤）：{len(record['steps'])}",
             f"开始：{record['started_at']}；结束：{record.get('finished_at', '')}（时间包含 UTC 偏移）", "",
             "## 用户任务", "", record["request"], "", "## 任务理解与计划", ""]
    if record.get("understanding"):
        lines.extend(["```json", json.dumps(record["understanding"], ensure_ascii=False, indent=2), "```", ""])
    for name in ('environment', 'reconstruction', 'planning_outcome', 'report_revisions'):
        if record.get(name):
            lines.extend([f"### {name}", "", "```json", json.dumps(record[name], ensure_ascii=False, indent=2), "```", ""])
    for revision in record["plans"]:
        lines.append(f"### 计划版本 {revision['revision']}：{revision['reason']}")
        plan = revision["plan"]
        lines.append(str(plan.get("summary", "")))
        for index, step in enumerate(plan.get("steps", []), 1):
            lines.append(f"{index}. {step.get('goal') or step.get('tool')} — {step.get('tool')}；依赖：{step.get('depends_on') or '无'}")
        lines.append("")
    lines.extend(["## 步骤目录", ""])
    for step in record["steps"]:
        lines.append(f"- [{step['id']} {step['goal']}](#{step['id']})：{step['status']}；父步骤：{step['parent_step_id'] or '无'}")
    params = []
    for step in record["steps"]:
        folder = root / "steps" / step["id"]
        folder.mkdir(parents=True, exist_ok=True)
        body = [f"## {step['id']}：{step['goal']}", f"<a id=\"{step['id']}\"></a>", "",
                f"问题：{step['question_id']}；计划步骤：{step.get('planned_id') or '内部动作'}；父步骤：{step['parent_step_id'] or '无'}", "",
                f"记录来源：{step.get('record_origin', '本次实际执行')}", "",
                f"**目标与工具**：{step['goal']}；`{step['tool']}`", "",
                f"**选择依据**：{step['reasoning']}", "", "**数据判断与决策**：", ""]
        for decision in step["decisions"]:
            body.extend([decision["description"], "```json", json.dumps(decision["evidence"], ensure_ascii=False, indent=2), "```"])
        if not step["decisions"]:
            body.append("本步没有独立的数据判断事件；参见输入检查步骤及实际参数记录。")
        body.extend(["", "**实际输入与依赖**：", "", *files(step["inputs"], root)])
        if not step["inputs"]:
            body.append("没有单独的文件输入；请求、状态引用及内存参数见参数表。")
        body.extend(["", "**参数、来源和变更**：", "", "|参数|请求/计划值|最终记录值|来源|", "|---|---|---|---|"])
        for parameter in step["parameters"]:
            values = [parameter["name"], parameter["requested"], parameter["actual"], parameter.get('origin', '') + '; ' + parameter["source"]]
            body.append("|" + "|".join(str(value).replace("|", "\\|").replace("\n", " ") for value in values) + "|")
            params.append({"step_id": step["id"], **parameter})
        body.extend(["", "**实际处理过程**：", ""])
        body.extend(f"{i}. {message}" for i, message in enumerate(step["process"], 1))
        if not step["process"]:
            body.append("调用工具并保存返回结果；该工具没有发送更细的处理事件。")
        body.extend(["", "**结果与解释依据**：", "", step.get("outcome", ""), "```json", json.dumps(step["summary"], ensure_ascii=False, indent=2), "```", "",
                     "**完整结果及中间材料**：", "", *files(step["outputs"], root), "",
                     f"**下一步**：{step['next_step']}", "", f"**状态**：{step['status']}；耗时：{step.get('duration_seconds', 0)} 秒。",
                     f"开始：{step['started_at']}；结束：{step.get('finished_at', '尚未结束')}",
                     f"异常：{step.get('error') or '无已记录异常'}；材料缺项：{'; '.join(step['material_gaps']) or '无已记录缺项'}", ""])
        lines.extend(body)
        # Per-step links use the step directory rather than the report root.
        standalone = "\n".join(body)
        # Render links directly so external inputs are handled at any depth.
        for key in step["inputs"] + step["outputs"]:
            if key in artifacts:
                original = _link(recorder.root / artifacts[key]["path"], root, absolute=artifacts[key]['external'])
                target = _link(recorder.root / artifacts[key]["path"], folder, absolute=artifacts[key]['external'])
                standalone = standalone.replace(f"]({original})", f"]({target})")
        atomic_text(folder / "本步说明.md", standalone)
        atomic_json(folder / "step_record.json", step)
        _csv(folder / "parameters.csv", step["parameters"], ["name", "requested", "actual", "origin", "source", "history"])
        _csv(folder / "files.csv", [artifacts[key] for key in set(step["inputs"] + step["outputs"]) if key in artifacts], ["id", "path", "role", "rows", "columns", "producer_step_id", "consumer_step_ids", "bytes", "sha256"])
    lines.extend(["## 问题索引", ""])
    for child in record["child_reports"]:
        target = _link(recorder.root / child["path"], root, absolute=Path(child['path']).is_absolute())
        lines.append(f"- [{child['question_id']}]({target})：记录状态 {child['status']}")
    lines.extend(["", "## 最终答案与完成情况", "", "```json", json.dumps(record.get("execution_result"), ensure_ascii=False, indent=2), "```", "",
                  "## 记录完整性", "", *record["validation"]["missing"], *record["validation"]["errors"], "",
                  "原始输入默认引用原路径与校验值；复现需保留这些原始输入。移动报告时移动整个任务目录。"])
    markdown = "\n".join(lines) + "\n"
    atomic_text(root / "完整分析记录.md", markdown)
    atomic_text(root / "完整分析记录.txt", markdown)
    # All content is escaped; links only refer to saved local artifacts.
    cards = []
    for step in record["steps"]:
        links = []
        for key in dict.fromkeys(step["inputs"] + step["outputs"]):
            if key in artifacts:
                item = artifacts[key]
                target = _link(recorder.root / item["path"], root, absolute=item['external'])
                links.append(f'<li><a href="{html.escape(target, quote=True)}">{html.escape(item["path"])}</a> — {html.escape(item["role"])}</li>')
        content = (root / "steps" / step["id"] / "本步说明.md").read_text(encoding="utf-8")
        cards.append(f'<details id="{step["id"]}" open><summary>{html.escape(step["id"] + " " + step["goal"] + " — " + step["status"])}</summary><pre>{html.escape(content)}</pre><ul>{"".join(links)}</ul></details>')
    children = "".join(f'<li><a href="{html.escape(_link(recorder.root / c["path"], root, absolute=Path(c["path"]).is_absolute()), quote=True)}">{html.escape(str(c["question_id"]))}</a> — {html.escape(str(c["status"]))}</li>' for c in record["child_reports"])
    page = '<!doctype html><html lang="zh"><meta charset="utf-8"><title>完整分析记录</title><style>body{font:15px system-ui;max-width:1100px;margin:2rem auto;padding:1rem}pre{white-space:pre-wrap;overflow-wrap:anywhere}summary{font-weight:bold;cursor:pointer}details{border:1px solid #ccd;padding:1rem;margin:1rem 0}a{color:#1565c0}</style><h1>完整分析记录</h1><p><a href="分析过程说明.html">阅读自然语言过程说明（按问题展开）</a></p>'
    page += f'<p>计划 {record.get("planned_step_count", 0)} 步；实际动作 {len(record["steps"])}；执行 {html.escape(str(record["status"]))}；记录 {record["validation"]["status"]}</p><pre>{html.escape(record["request"])}</pre><p><a href="完整分析记录.md">完整报告与计划</a> · <a href="steps.csv">步骤目录</a> · <a href="artifact_index.csv">文件目录</a> · <a href="parameter_provenance.csv">参数来源</a></p>'
    context = {key: record[key] for key in ('understanding', 'plans', 'environment', 'reconstruction', 'planning_outcome', 'report_revisions') if key in record}
    page += '<details open><summary>任务理解、计划与运行环境</summary><pre>' + html.escape(json.dumps(context, ensure_ascii=False, indent=2)) + '</pre></details>'
    page += '<ul>' + children + '</ul>' + ''.join(cards) + '<h2>最终答案与完成情况</h2><pre>' + html.escape(json.dumps(record.get("execution_result"), ensure_ascii=False, indent=2)) + '</pre><h2>记录完整性</h2><pre>' + html.escape(json.dumps(record["validation"], ensure_ascii=False, indent=2)) + '</pre></html>'
    atomic_text(root / "完整分析记录.html", page)
    _csv(root / "steps.csv", record["steps"], ["id", "question_id", "planned_id", "parent_step_id", "goal", "tool", "status", "started_at", "finished_at", "duration_seconds", "next_step", "inputs", "outputs", "error", "material_gaps"])
    _csv(root / "artifact_index.csv", record["artifacts"], ["id", "path", "role", "external", "rows", "columns", "producer_step_id", "consumer_step_ids", "bytes", "sha256"])
    _csv(root / "parameter_provenance.csv", params, ["step_id", "name", "requested", "actual", "origin", "source", "history"])
    atomic_text(root / "record_validation.txt", json.dumps(record["validation"], ensure_ascii=False, indent=2) + "\n")
    write_readable_reports(recorder.root, record)
