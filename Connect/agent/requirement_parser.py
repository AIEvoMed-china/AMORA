"""General, read-only requirement parsing for agent requests.

The parser combines explicit deterministic signals with an optional structured
model proposal.  Explicit wording (for example a requested metric, direction,
or rounding rule) wins over inferred values, while unknown fields can still be
filled by a model upstream.
"""

from __future__ import annotations

import os
import re
import unicodedata
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from .data_contracts import RequirementSpec
from .resource_versioning import merge_resource_requirements, parse_resource_requirements


METRIC_DEFINITIONS: Sequence[Dict[str, Any]] = (
    {
        "name": "pca_pc1_variance_percent",
        "patterns": (r"\b(?:first\s+principal\s+component|pc\s*1)\b[^\n.。]{0,80}\b(?:variance|explained)\b", r"第一主成分[^。\n]{0,40}(?:方差|解释)"),
        "score": 100,
        "aliases": ["PC1 variance", "explained variance ratio", "variance_percent"],
    },
    {
        "name": "adjusted_pvalue",
        "patterns": (r"\badjusted\s+p[-\s]?value\b", r"\badj\.?\s*p(?:\.?\s*val(?:ue)?)?\b", r"\bpadj\b", r"\bfdr\b", r"\bq[-\s]?value\b", r"校正(?:后)?\s*[pPＰｐ]值", r"调整(?:后)?\s*[pPＰｐ]值"),
        "score": 100,
        "aliases": ["adj.Pval", "adj.P.Val", "adj.P.Value", "padj", "FDR", "qvalue", "q.value"],
    },
    {
        "name": "pvalue",
        "patterns": (
            r"\braw\s+p[-\s]?value\b", r"\bp[-\s]?value\b", r"\bpvalue\b",
            r"\bp\.?\s*val\b", r"[pPＰｐ]值",
            r"(?<![A-Za-z0-9_])[pPＰｐ](?=\s*(?:<=|>=|<|>|≤|≥|=))",
        ),
        "score": 95,
        "aliases": ["p.value", "P.Value", "pvalue", "PValue", "p-value", "pval"],
    },
    {
        "name": "log2_fold_change",
        "patterns": (r"\blog\s*2\s*(?:fold\s*change|fc)\b", r"\blog2fc\b", r"\blogfc\b", r"log2倍数变化"),
        "score": 92,
        "aliases": ["log2FC", "log2 fold change", "log2_fold_change", "logFC"],
    },
    {
        "name": "fold_change",
        "patterns": (r"\bfold\s*change\b", r"\bfc\b", r"倍数变化", r"差异倍数"),
        "score": 82,
        "aliases": ["FC", "fold change", "Ratio", "ratio"],
    },
    {
        "name": "correlation",
        "patterns": (r"\bcorrelation\b", r"\bpearson\b", r"\bspearman\b", r"相关(?:性|系数)?"),
        "score": 80,
        "aliases": ["correlation", "pearson_r", "spearman_rho"],
    },
    {
        "name": "expression_level",
        "patterns": (r"\bexpression\s+(?:level|value|abundance)s?\b", r"\b(?:rna|gene)\s+expression\b", r"表达(?:水平|量|值)"),
        "score": 75,
        "aliases": ["expression", "expression_level", "abundance"],
    },
    {
        "name": "count",
        "patterns": (r"\bcounts?\b", r"\bfrequency\b", r"计数", r"数量", r"频数"),
        "score": 65,
        "aliases": ["count", "counts", "frequency"],
    },
    {
        "name": "percentage",
        "patterns": (r"\bpercent(?:age)?\b", r"\bproportion\b", r"百分比", r"比例"),
        "score": 60,
        "aliases": ["percentage", "percent", "proportion"],
    },
)


ACTION_PATTERNS: Sequence[Tuple[str, int, Sequence[str]]] = (
    ("compare", 100, (r"\bcompar(?:e|ed|ing|ison)\b", r"\bversus\b", r"\bvs\.?\b", r"比较", r"对比", r"相比")),
    ("calculate", 95, (r"\bcalculat(?:e|ion)\b", r"\bcompute\b", r"\bderive\b", r"计算", r"求(?:出|取)")),
    ("extract", 90, (r"\bextract\b", r"\bretrieve\b", r"\bfind\b", r"提取", r"检索", r"找出")),
    ("lookup", 85, (r"\bwhat\s+is\b", r"\bwhich\b", r"\blook\s*up\b", r"是多少", r"是什么", r"查询")),
    ("summarize", 80, (r"\bsummari[sz]e\b", r"\boverview\b", r"总结", r"概括", r"汇总")),
    ("visualize", 78, (
        r"\bplot\b", r"\bvisuali[sz]e\b", r"\bfigure\b", r"\bupset\b", r"\bvenn\b",
        r"画图", r"绘图", r"可视化", r"热图", r"火山图", r"交集图",
    )),
    ("inspect", 75, (r"\binspect\b", r"\bpreview\b", r"\blist\s+(?:files|columns|sheets|tables)\b", r"查看", r"读取", r"列出", r"识别")),
    ("analyze", 70, (r"\banaly[sz]e\b", r"\banalysis\b", r"分析", r"处理")),
    ("report", 65, (r"\breport\b", r"报告")),
)


SOURCE_EXTENSIONS = (
    "csv", "tsv", "txt", "xlsx", "xls", "xlsm", "rds", "rda", "rdata",
    "json", "jsonl", "yaml", "yml", "toml", "parquet", "feather", "h5",
    "hdf5", "h5ad", "gmt", "vcf", "bam", "fasta", "fa", "fastq", "fq",
    "zip", "gz",
)


GENE_STOPWORDS = {
    "CSV", "TSV", "JSON", "XLSX", "RDS", "RDA", "RNA", "DNA", "PCA", "PC1",
    "FDR", "FALSE", "TRUE", "NULL", "NONE", "NA", "AND", "THE", "FOR", "FROM",
    "WITH", "BETWEEN", "NORMAL", "TUMOR", "CONTROL", "CASE", "TABLE", "SHEET",
}


ENTITY_CONTEXT_WORDS = {
    "abundance", "change", "dataset", "datasets", "differential", "expression",
    "fold", "gene", "genes", "level", "levels", "protein", "proteins", "result",
    "results", "table", "tables", "value", "values",
}


def normalize_requirement_text(value: Any) -> str:
    text = unicodedata.normalize("NFKC", str(value or ""))
    text = text.replace("\r\n", "\n").replace("\r", "\n")
    return re.sub(r"[ \t]+", " ", text).strip()


def _dedupe_strings(values: Iterable[Any]) -> List[str]:
    output: List[str] = []
    seen = set()
    for value in values:
        text = str(value or "").strip()
        key = text.casefold()
        if text and key not in seen:
            output.append(text)
            seen.add(key)
    return output


def _dedupe_dicts(values: Iterable[Mapping[str, Any]], keys: Sequence[str]) -> List[Dict[str, Any]]:
    output: List[Dict[str, Any]] = []
    seen = set()
    for item in values:
        value = dict(item)
        identity = tuple(str(value.get(key, "")).strip().casefold() for key in keys)
        if not any(identity) or identity in seen:
            continue
        output.append(value)
        seen.add(identity)
    return output


def _parse_action(text: str) -> str:
    candidates: List[Tuple[int, int, str]] = []
    for order, (name, score, patterns) in enumerate(ACTION_PATTERNS):
        matches = [re.search(pattern, text, flags=re.IGNORECASE) for pattern in patterns]
        matches = [match for match in matches if match]
        if matches:
            first_position = min(match.start() for match in matches)
            imperative_bonus = max(0, 60 - first_position * 3)
            candidates.append((score + imperative_bonus, -order, name))
    return max(candidates)[2] if candidates else "unknown"


def _parse_metrics(text: str) -> List[Dict[str, Any]]:
    metrics: List[Dict[str, Any]] = []
    if (
        re.search(r"\b(?:first\s+principal\s+component|pc\s*1)\b", text, flags=re.IGNORECASE)
        and re.search(r"\b(?:variance|explained)\b", text, flags=re.IGNORECASE)
    ):
        metrics.append({
            "name": "pca_pc1_variance_percent",
            "priority": 100,
            "explicit": True,
            "reason": "The request explicitly asks for variance explained by the first principal component.",
            "column_aliases": ["PC1 variance", "explained variance ratio", "variance_percent"],
        })
    adjusted_requested = False
    log2fc_requested = False
    for definition in METRIC_DEFINITIONS:
        if any(re.search(pattern, text, flags=re.IGNORECASE) for pattern in definition["patterns"]):
            name = str(definition["name"])
            if name == "pvalue" and adjusted_requested and not re.search(r"\braw\s+p[-\s]?value\b|原始\s*[pPＰｐ]值", text, flags=re.IGNORECASE):
                continue
            if name == "fold_change" and log2fc_requested:
                continue
            metric = {
                "name": name,
                "priority": int(definition["score"]),
                "explicit": True,
                "reason": f"The request explicitly mentions {name}.",
                "column_aliases": list(definition["aliases"]),
            }
            if not any(existing.get("name") == name for existing in metrics):
                metrics.append(metric)
            adjusted_requested = adjusted_requested or name == "adjusted_pvalue"
            log2fc_requested = log2fc_requested or name == "log2_fold_change"
    metrics.sort(key=lambda item: int(item.get("priority") or 0), reverse=True)
    return metrics


def _parse_rounding(text: str) -> Optional[int]:
    patterns = (
        r"round(?:ed|ing)?\s+(?:it\s+)?to\s+(\d{1,2})\s+decimal\s+(?:places?|points?|digits?)",
        r"(?:保留|精确到|四舍五入到)\s*([0-9一二两三四五六七八九十]{1,3})\s*位小数",
    )
    chinese_numbers = {"一": 1, "二": 2, "两": 2, "三": 3, "四": 4, "五": 5, "六": 6, "七": 7, "八": 8, "九": 9, "十": 10}
    for pattern in patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if not match:
            continue
        raw = match.group(1)
        if raw.isdigit():
            return int(raw)
        if raw in chinese_numbers:
            return chinese_numbers[raw]
    return None


def _clean_group(value: str) -> str:
    value = re.sub(r"\s+(?:samples?|groups?|conditions?)\s*$", "", value, flags=re.IGNORECASE)
    if re.search(r"\b(?:value|level|expression|abundance|change|difference|ratio)\b", value, flags=re.IGNORECASE):
        nested_context = list(re.finditer(r"\b(?:in|under)\s+", value, flags=re.IGNORECASE))
        if nested_context:
            value = value[nested_context[-1].end():]
    return value.strip(" \t\r\n,，:：;；.。?？'\"")


def _parse_comparison(text: str) -> Dict[str, Any]:
    patterns: Sequence[Tuple[str, str]] = (
        ("symmetric", r"\bcompare\s+(.{1,60}?)\s+(?:and|with)\s+(.{1,60}?)(?:[?.;\n]|$)"),
        ("directional", r"\bcompare\s+(.{1,60}?)\s+(?:to|against|vs\.?)\s+(.{1,60}?)(?:[?.;\n]|$)"),
        ("directional", r"\b(.{1,80}?)\s+compared\s+(?:with|to)\s+(.{1,80}?)(?:[?.;\n]|$)"),
        ("directional", r"\b(.{1,60}?)\s+(?:vs\.?|versus)\s+(.{1,60}?)(?:[?.;\n]|$)"),
        ("symmetric", r"\bbetween\s+(.{1,60}?)\s+and\s+(.{1,60}?)(?:[?.;\n]|$)"),
        ("directional", r"(.{1,50}?)\s*(?:相对|相比于|与)\s*(.{1,50}?)\s*(?:相比|比较)(?:[。；;？?\n]|$)"),
        ("symmetric", r"比较\s*(.{1,40}?)\s*(?:和|与)\s*(.{1,40}?)(?:[。；;？?\n]|$)"),
    )
    for mode, pattern in patterns:
        match = re.search(pattern, text, flags=re.IGNORECASE)
        if not match:
            continue
        left = _clean_group(match.group(1))
        right = _clean_group(match.group(2))
        if not left or not right:
            continue
        result: Dict[str, Any] = {"left": left, "right": right, "type": mode, "explicit": True}
        if mode == "directional":
            result.update({"numerator_or_test": left, "denominator_or_reference": right})
        return result
    return {}


def _parse_output_type(text: str, action: str) -> str:
    checks: Sequence[Tuple[str, Sequence[str]]] = (
        ("figure", (r"\bplot\b", r"\bfigure\b", r"\bchart\b", r"图(?:像|表)?", r"可视化")),
        ("table", (r"\btable\b", r"\bspreadsheet\b", r"表格", r"数据表")),
        ("list", (r"\blist\b", r"列表", r"清单")),
        ("report", (r"\breport\b", r"报告")),
        ("single_numeric_value", (r"\bsingle\s+(?:number|numeric\s+value)\b", r"\bwhat\s+is\s+the\b", r"是多少", r"一个数值")),
        ("summary", (r"\bsummary\b", r"\bsummari[sz]e\b", r"总结", r"摘要")),
    )
    for output_type, patterns in checks:
        if any(re.search(pattern, text, flags=re.IGNORECASE) for pattern in patterns):
            return output_type
    return "unspecified"


def _parse_entities(text: str) -> List[Dict[str, Any]]:
    entity_text = str(text or '')
    for source_hint in _parse_source_hints(entity_text):
        entity_text = re.sub(re.escape(source_hint), ' ', entity_text, flags=re.IGNORECASE)
    # A token such as KEGG2002 or Reactome_2022 is a resource-release
    # requirement, not a gene symbol. Remove it before broad gene heuristics.
    for requirement in parse_resource_requirements(entity_text):
        raw_match = str(requirement.get("raw_match") or "").strip()
        if raw_match:
            entity_text = re.sub(re.escape(raw_match), ' ', entity_text, flags=re.IGNORECASE)
    entities: List[Dict[str, Any]] = []
    for pattern, require_upper in (
        (r"(?:gene|protein|基因|蛋白(?:质)?)\s*(?:named|名称为|是|为|:|：)?\s*[`'\"]?([A-Za-z][A-Za-z0-9_.-]{1,30})", False),
        (r"\b(?:for|of)\s+(?:gene|protein)?\s*[`'\"]?([A-Z][A-Z0-9_.-]{1,20})\b", True),
        (r"\b([A-Za-z][A-Za-z0-9_.-]{1,30})\s+(?:gene\s+|protein\s+)?(?:expression|abundance)\b", False),
        (r"\b(?:expression|abundance)\s+(?:of|for)\s+([A-Za-z][A-Za-z0-9_.-]{1,30})\b", False),
    ):
        for match in re.finditer(pattern, entity_text, flags=re.IGNORECASE):
            value = match.group(1).strip()
            is_lowercase_context_word = (
                value.casefold() in ENTITY_CONTEXT_WORDS
                and value != value.upper()
            )
            if (
                value.upper() not in GENE_STOPWORDS
                and not is_lowercase_context_word
                and (not require_upper or value.upper() == value)
            ):
                entities.append({"type": "gene_or_protein", "value": value, "explicit": True})

    for match in re.finditer(r"(?<![A-Za-z0-9_.-])([A-Z][A-Z0-9-]{1,14}[0-9][A-Z0-9-]{0,8})(?![A-Za-z0-9_.-])", entity_text):
        value = match.group(1)
        if value.upper() not in GENE_STOPWORDS:
            entities.append({"type": "gene_or_protein", "value": value, "explicit": False})

    for match in re.finditer(r"(?:sheet|worksheet|工作表|表)\s*[`'\"]([^`'\"\n]{1,80})[`'\"]", entity_text, flags=re.IGNORECASE):
        entities.append({"type": "table_or_sheet", "value": match.group(1).strip(), "explicit": True})
    return _dedupe_dicts(entities, ("type", "value"))


def _parse_source_hints(text: str) -> List[str]:
    ext_group = "|".join(SOURCE_EXTENSIONS)
    patterns = (
        rf"[A-Za-z]:[\\/][^\n\r<>|?*\"']+?\.(?:{ext_group})(?:\.(?:gz|zip))?",
        rf"(?<![\w.\-\[])(?:\.{0,2}[\\/])?[A-Za-z0-9_][\w.()\[\]-]*(?:[\\/][A-Za-z0-9_][\w.()\[\]-]*)+\.(?:{ext_group})(?:\.(?:gz|zip))?(?![\w\]])",
        rf"(?<![\w.\-\[])[A-Za-z0-9_][\w.()\[\]-]*\.(?:{ext_group})(?:\.(?:gz|zip))?(?![\w\]])",
        rf"[`'\"]([^`'\"\n]+\.(?:{ext_group})(?:\.(?:gz|zip))?)[`'\"]",
        # Windows exports occasionally retain a space immediately before the
        # extension (for example ``gene_exp .txt``).  Preserve that exact
        # basename instead of silently dropping the selected data source.
        rf"(?<![\w.\-\[])[A-Za-z0-9_][\w.()\[\]-]*[ \t]+\.(?:{ext_group})(?:\.(?:gz|zip))?(?![\w\]])",
    )
    values: List[str] = []
    occupied_spans: List[Tuple[int, int]] = []
    for pattern in patterns:
        for match in re.finditer(pattern, text, flags=re.IGNORECASE):
            group_index = 1 if match.lastindex else 0
            start, end = match.span(group_index)
            # The relative-path and basename patterns also match substrings of
            # an absolute Windows path. Count that written path once, while
            # retaining a separately written basename elsewhere in the request.
            if any(start >= prior_start and end <= prior_end for prior_start, prior_end in occupied_spans):
                continue
            value = match.group(group_index)
            values.append(value.strip(" `\"'.,，。;；"))
            occupied_spans.append((start, end))
    return _dedupe_strings(values)


def _source_occurrence_is_in_output_list(text: str, hint: str, start: int) -> bool:
    """Recognize a filename-only item under a multi-line output heading."""

    source = str(text or "")
    line_start = source.rfind("\n", 0, start) + 1
    line_end = source.find("\n", start)
    if line_end < 0:
        line_end = len(source)
    current_line = source[line_start:line_end].strip()
    current_value = re.sub(r"^(?:[-*•]|\d+[.)、])\s*", "", current_line).strip(
        " `\"'.,，。;；"
    )
    if current_value.casefold() != str(hint or "").strip().casefold():
        return False

    extension_group = "|".join(SOURCE_EXTENSIONS)
    file_only_pattern = re.compile(
        rf"(?:[-*•]|\d+[.)、])?\s*[`\"']?[^\n`\"']+\."
        rf"(?:{extension_group})(?:\.(?:gz|zip))?[`\"']?\s*[,，;；]?\s*$",
        flags=re.IGNORECASE,
    )
    output_heading_pattern = re.compile(
        r"(?:^|\b)(?:required\s+outputs?|output\s+files?|files?\s+to\s+save|save)\s*[:：]?\s*$|"
        r"^(?:保存|输出|输出文件|结果文件|必须输出|需要输出)\s*[:：]?\s*$|"
        r"(?:只有|仅当)?.{0,30}(?:以下|下列).{0,20}(?:文件|结果)"
        r".{0,30}(?:生成|输出|保存).{0,30}(?:完成|报告)",
        flags=re.IGNORECASE,
    )
    for previous_line in reversed(source[:line_start].splitlines()):
        stripped = previous_line.strip()
        if not stripped:
            continue
        if file_only_pattern.fullmatch(stripped):
            continue
        return bool(output_heading_pattern.search(stripped))
    return False


def _source_hint_is_output_target(text: str, hint: str) -> bool:
    """Return True when every mention of a path is a requested output target."""

    lower = str(text or "").casefold()
    needle = str(hint or "").casefold()
    starts = [match.start() for match in re.finditer(re.escape(needle), lower)]
    if not starts:
        return False
    output_pattern = re.compile(
        r"(?:(?<![\\/\w])(?:required\s+outputs?|output\s+(?:files?|to|folder|directory|path)|"
        r"create|generate|write|save|produce|return|deliver|final\s+answer)\b|"
        r"(?<![\\/A-Za-z0-9_])(?:生成|创建|写入|输出|保存|返回|回传|交付|最终答案))"
        r"[^;]{0,140}$",
        flags=re.IGNORECASE,
    )
    input_binding_pattern = re.compile(
        r"(?:^|[\s,;])(?:result_files|expression_files|metadata_files|input_files|"
        r"source_files|file_path|secondary_file)\s*[:=]\s*\[?\s*$",
        flags=re.IGNORECASE,
    )
    input_array_pattern = re.compile(
        r"(?:^|[\s,;])(?:result_files|expression_files|metadata_files|input_files|"
        r"source_files)\s*[:=]\s*\[",
        flags=re.IGNORECASE,
    )
    output_only = True
    for start in starts:
        if _source_occurrence_is_in_output_list(text, hint, start):
            continue
        before = lower[max(0, start - 180):start]
        # The output label and target path are commonly written on adjacent
        # lines (``输出到：\nC:\...``).  Collapse whitespace before matching so
        # that the destination cannot be mistaken for a fifth analysis input.
        context_before = re.sub(r"\s+", " ", before)
        # A sentence such as "only generate one heatmap" may occur immediately
        # before an explicit input array.  The first array member is still an
        # input, even though an output verb remains inside the context window.
        prefix = lower[:start]
        input_array_matches = list(input_array_pattern.finditer(prefix))
        inside_explicit_input_array = bool(
            input_array_matches
            and prefix.rfind("]") < input_array_matches[-1].end()
        )
        if inside_explicit_input_array or input_binding_pattern.search(context_before):
            output_only = False
            break
        if not output_pattern.search(context_before):
            output_only = False
            break
    return output_only


def _source_hint_is_optional_companion(text: str, hint: str) -> bool:
    """Return True for a relative companion path that should be auto-discovered."""

    hint_text = str(hint or '').strip()
    if not hint_text or os.path.isabs(hint_text):
        return False
    lower = str(text or '').casefold()
    needle = hint_text.casefold()
    starts = [match.start() for match in re.finditer(re.escape(needle), lower)]
    if not starts:
        return False
    optional_pattern = re.compile(
        r"(?:优先自动读取|自动读取|自动发现|每个数据集目录|各数据集目录|"
        r"若存在|如果存在|存在时|prefer(?:entially)?\s+(?:reuse|read)|"
        r"auto(?:matically)?\s+(?:discover|read|reuse)|if\s+(?:present|available)|"
        r"same[-\s]dataset|each\s+dataset)",
        flags=re.IGNORECASE,
    )
    return all(
        optional_pattern.search(lower[max(0, start - 120):start + len(needle) + 80])
        for start in starts
    )


def _source_hint_is_redundant_basename(hint: str, source_hints: Sequence[str]) -> bool:
    """Drop a bare filename when the same request already gives its full path."""

    hint_text = str(hint or '').strip()
    if not hint_text or os.path.isabs(hint_text) or any(sep in hint_text for sep in ('\\', '/')):
        return False
    basename = os.path.basename(hint_text).casefold()
    return any(
        os.path.isabs(str(other or '').strip())
        and os.path.basename(str(other or '').strip()).casefold() == basename
        for other in source_hints
        if str(other or '').strip() != hint_text
    )


def strip_optional_companion_references(text: str) -> str:
    """Hide auto-discovered companion templates from strict source probing."""

    cleaned = str(text or '')
    for hint in _parse_source_hints(cleaned):
        if _source_hint_is_optional_companion(cleaned, hint):
            cleaned = cleaned.replace(hint, '[auto-discovered companion result]')
    return cleaned


def _parse_numeric_source_selector(text: str) -> Dict[str, Any]:
    """Parse one-based file-count/range selectors without using task numbers."""

    lower = normalize_requirement_text(text).casefold()
    first_n_patterns = (
        r"\b(?:first|top)\s+(\d+)\s+(?:(?:txt|csv|tsv|xlsx?|json|md)\s+)?"
        r"(?:files?|sources?|inputs?|documents?|texts?|tables?|worksheets?)\b",
        r"(?:\u524d)\s*(\d+)\s*(?:\u4e2a)?\s*(?:\u6587\u4ef6|\u6765\u6e90|\u8f93\u5165|\u6587\u672c|\u8868\u683c|\u5de5\u4f5c\u8868)",
    )
    for pattern in first_n_patterns:
        match = re.search(pattern, lower, flags=re.IGNORECASE)
        if match:
            count = max(1, int(match.group(1)))
            return {"mode": "first_n", "count": count, "indices": list(range(1, count + 1)), "explicit": True}

    range_patterns = (
        r"\b(?:files?|sources?|inputs?|documents?|texts?|tables?|worksheets?)\s*(?:number|no\.?|#)?\s*"
        r"(\d+)\s*(?:to|through|[-~])\s*(\d+)\b",
        r"(?:\u7b2c)\s*(\d+)\s*(?:\u4e2a)?\s*(?:\u6587\u4ef6|\u6765\u6e90|\u8f93\u5165)?\s*"
        r"(?:\u5230|\u81f3|[-~])\s*(?:\u7b2c)?\s*(\d+)\s*(?:\u4e2a)?\s*"
        r"(?:\u6587\u4ef6|\u6765\u6e90|\u8f93\u5165|\u6587\u672c|\u8868\u683c|\u5de5\u4f5c\u8868)",
    )
    for pattern in range_patterns:
        match = re.search(pattern, lower, flags=re.IGNORECASE)
        if match:
            start, end = int(match.group(1)), int(match.group(2))
            if start > end:
                start, end = end, start
            start = max(1, start)
            end = max(start, end)
            return {
                "mode": "range",
                "start": start,
                "end": end,
                "count": end - start + 1,
                "indices": list(range(start, end + 1)),
                "explicit": True,
            }

    source_noun = r"(?:\u6587\u4ef6|\u6765\u6e90|\u8f93\u5165|\u6587\u672c|\u8868\u683c|\u5de5\u4f5c\u8868)"
    chinese_list = re.search(
        r"((?:\u7b2c\s*)?\d+(?:\s*[\u3001,\uff0c\u548c\u6216\u4e0e\u53ca]\s*"
        r"(?:\u7b2c\s*)?\d+)+)\s*(?:\u4e2a)?\s*" + source_noun,
        lower,
    )
    if chinese_list:
        chinese_indices = [int(value) for value in re.findall(r"\d+", chinese_list.group(1))]
    else:
        chinese_indices = [
            int(match.group(1))
            for match in re.finditer(
                r"\u7b2c\s*(\d+)\s*(?:\u4e2a)?\s*" + source_noun,
                lower,
            )
        ]
    if chinese_indices:
        indices = sorted(set(max(1, value) for value in chinese_indices))
        return {
            "mode": "index" if len(indices) == 1 else "indices",
            "indices": indices,
            "count": len(indices),
            "explicit": True,
        }

    english_list = re.search(
        r"\b(?:files?|sources?|inputs?|documents?|texts?|tables?|worksheets?)\s+"
        r"(#?\d+(?:(?:\s*,\s*(?:(?:and|or)\s+)?|\s*;\s*|\s+(?:and|or)\s+)#?\d+)+)",
        lower,
        flags=re.IGNORECASE,
    )
    if english_list:
        indices = sorted(set(max(1, int(value)) for value in re.findall(r"\d+", english_list.group(1))))
        if indices:
            return {"mode": "indices", "indices": indices, "count": len(indices), "explicit": True}

    exact_count = re.search(
        r"\b(?:read|use|process|inspect|analy[sz]e|select|load)\s+(\d+)\s+"
        r"(?:different\s+)?(?:files?|sources?|inputs?|documents?|texts?|tables?|worksheets?)\b|"
        r"(?:\u8bfb\u53d6|\u4f7f\u7528|\u5904\u7406|\u5206\u6790|\u9009\u62e9|\u52a0\u8f7d)\s*"
        r"(\d+)\s*(?:\u4e2a)?(?:\u4e0d\u540c)?\s*"
        r"(?:\u6587\u4ef6|\u6765\u6e90|\u8f93\u5165|\u6587\u672c|\u8868\u683c|\u5de5\u4f5c\u8868)",
        lower,
        flags=re.IGNORECASE,
    )
    if exact_count:
        count = int(exact_count.group(1) or exact_count.group(2))
        count = max(1, count)
        return {
            "mode": "count",
            "count": count,
            "indices": list(range(1, count + 1)),
            "order_assumption": "natural_sort_first_n",
            "explicit": True,
        }
    return {"mode": "all", "indices": [], "explicit": False}


_SOURCE_ROLE_RULES = (
    ("validation", r"\b(?:validation|validate|verification|verify|reference\s+only|holdout)\b|\u9a8c\u8bc1|\u6821\u9a8c|\u6838\u5bf9|\u4ec5\u4f9b\u53c2\u8003"),
    ("metadata", r"\b(?:metadata|sample\s*info|phenotype|clinical\s*data|sample\s*groups?|grouping)\b|\u5143\u6570\u636e|\u6837\u672c\u4fe1\u606f|\u6837\u672c\u5206\u7ec4|\u5206\u7ec4\u4fe1\u606f"),
    ("rna_expression_matrix", r"\b(?:rna|mrna|transcriptome|transcriptomic)[_\s-]*(?:wide|expression|abundance)?[_\s-]*matrix\b|\brna[_\s-]*wide\b|RNA\u77e9\u9635|\u8f6c\u5f55\u7ec4?\u77e9\u9635"),
    ("protein_expression_matrix", r"\b(?:protein|proteome|proteomic)[_\s-]*(?:wide|expression|abundance)?[_\s-]*matrix\b|\bprotein[_\s-]*wide\b|\u86cb\u767d(?:\u7ec4)?\u77e9\u9635"),
    ("expression_matrix", r"\b(?:expression|count\s*matrix|raw\s*counts?|featurecounts|abundance\s*matrix|data\s*matrix|differential\s+expression)\b|\u8868\u8fbe(?:\u91cf)?(?:\u77e9\u9635|\u6570\u636e|\u5206\u6790)?|\u8ba1\u6570\u77e9\u9635|\u539f\u59cb\u8ba1\u6570|\u5dee\u5f02\u8868\u8fbe"),
    ("annotation", r"\b(?:annotation|annotate|mapping|identifier\s*map|gene\s*map|id\s*conversion)\b|\u6ce8\u91ca|\u6620\u5c04|\u57fa\u56e0\u8f6c\u6362|\u6807\u8bc6\u7b26\u8f6c\u6362"),
    ("gene_set", r"\b(?:gene\s*sets?|gmt|pathway\s*(?:set|mapping|database)|enrichment\s*library)\b|\u57fa\u56e0\u96c6|\u901a\u8def\u96c6|\u5bcc\u96c6\u5e93"),
    ("instruction", r"\b(?:instruction|question|prompt|task\s*description|requirements?)\b|\u4efb\u52a1\u8bf4\u660e|\u95ee\u9898\u6587\u672c|\u9700\u6c42\u8bf4\u660e"),
    ("result_table", r"\b(?:result|output|differential\s*result|enrichment\s*result)\b|\u7ed3\u679c\u8868|\u8f93\u51fa\u8868|\u5dee\u5f02\u7ed3\u679c|\u5bcc\u96c6\u7ed3\u679c"),
)

_ROLE_OPERATIONS = {
    "metadata": ["define_sample_groups", "join_sample_metadata"],
    "rna_expression_matrix": ["calculate_rna_protein_spearman"],
    "protein_expression_matrix": ["calculate_rna_protein_spearman"],
    "expression_matrix": ["analyze_expression", "calculate_statistics"],
    "annotation": ["map_identifiers", "annotate_entities"],
    "validation": ["validate_results"],
    "gene_set": ["run_pathway_enrichment"],
    "instruction": ["define_task"],
    "result_table": ["downstream_analysis", "visualize_results"],
    "custom": ["user_declared_operation"],
}


def _detect_source_role(text: str) -> str:
    for role, pattern in _SOURCE_ROLE_RULES:
        if re.search(pattern, text, flags=re.IGNORECASE):
            return role
    return ""


def _parse_source_bindings(text: str, source_hints: Sequence[str]) -> List[Dict[str, Any]]:
    """Bind explicitly mentioned files to their user-declared purpose."""

    occurrences: List[tuple[int, int, str]] = []
    lower = text.casefold()
    for hint in source_hints:
        start = lower.find(str(hint).casefold())
        if start >= 0:
            occurrences.append((start, start + len(str(hint)), str(hint)))
    occurrences.sort(key=lambda item: item[0])
    bindings: List[Dict[str, Any]] = []
    for index, (start, end, hint) in enumerate(occurrences):
        previous_end = occurrences[index - 1][1] if index else 0
        next_start = occurrences[index + 1][0] if index + 1 < len(occurrences) else len(text)
        before = text[max(previous_end, start - 100):start]
        after = text[end:min(next_start, end + 240)]
        after_clause = re.split(r"[\n\r;；。!?！？]", after, maxsplit=1)[0].strip(" ,，:：")
        before_clause = re.split(r"[\n\r;；。!?！？]", before)[-1].strip(" ,，:：")
        connector = re.match(
            r"^(?:(?:is\s+)?(?:used\s+)?(?:for|as|to)|(?:only\s+)?for|"
            r"\u7528\u4e8e|\u7528\u6765|\u4f5c\u4e3a|\u4ec5\u7528\u4e8e|\u53ea\u7528\u4e8e)\s*(.+)$",
            after_clause,
            flags=re.IGNORECASE,
        )
        purpose = connector.group(1).strip() if connector else ""
        role = _detect_source_role(purpose or after_clause)
        binding_source = "declared_purpose" if role else ""
        if not role:
            role = _detect_source_role(Path(hint).name)
            binding_source = "filename_semantics" if role else ""
        if not role:
            role = _detect_source_role(before_clause)
            binding_source = "nearby_context" if role else ""
        if not role and purpose:
            role = "custom"
            binding_source = "declared_custom_purpose"
        if not role:
            continue
        bindings.append({
            "binding_id": f"binding_{len(bindings) + 1}",
            "source_hint": hint,
            "role": role,
            "purpose": purpose or after_clause or before_clause,
            "allowed_operations": list(_ROLE_OPERATIONS.get(role) or _ROLE_OPERATIONS["custom"]),
            "exclusive": bool(re.search(r"\bonly\b|\u4ec5|\u53ea", after_clause, flags=re.IGNORECASE)),
            "binding_source": binding_source,
            "explicit": binding_source in {"declared_purpose", "declared_custom_purpose"},
        })
    return bindings


def _parse_source_selection(text: str, source_hints: Sequence[str]) -> Dict[str, Any]:
    """Preserve explicit file cardinality instead of collapsing it to one path."""

    normalized = normalize_requirement_text(text)
    lower = normalized.casefold()
    numeric_selector = _parse_numeric_source_selector(normalized)
    glob_patterns = _dedupe_strings(
        match.group(1)
        for match in re.finditer(
            r"(?:^|[\s,;，；`'\"])([^\s,;，；`'\"]*[?*][^\s,;，；`'\"]*)",
            normalized,
        )
    )
    exclude_patterns = _dedupe_strings(
        match.group(1)
        for match in re.finditer(
            r"(?:except|excluding|exclude|without|除了|排除|不包括|不要)\s*[`'\"]?([^\s,;，；`'\"]+\.[A-Za-z0-9]{1,8})",
            normalized,
            flags=re.IGNORECASE,
        )
    )
    recursive = bool(re.search(
        r"\b(?:recursive(?:ly)?|including\s+subfolders?|all\s+subfolders?|under\s+this\s+(?:folder|directory))\b|"
        r"递归|包括子文件夹|包含子文件夹|所有子文件夹|全部子文件夹|目录下所有",
        lower,
        flags=re.IGNORECASE,
    ))
    explicitly_first = bool(re.search(
        r"\b(?:only\s+the\s+first|the\s+first|first)\s+"
        r"(?:file|source|input|document|text|txt|csv|table|sheet|workbook)\b|"
        r"\b(?:read|use|process|inspect|analy[sz]e)\s+(?:only\s+)?(?:the\s+)?first(?:\s+one)?\b|"
        r"第一个(?:文件|来源|输入|文本|表格|工作表)|首个(?:文件|来源|输入)|只读第一个|仅第一个",
        lower,
        flags=re.IGNORECASE,
    ))
    quantifies_all = bool(re.search(
        r"\b(?:all|every|each)\s+(?:the\s+)?"
        r"(?:files?|sources?|inputs?|documents?|texts?|txt|csv|tsv|xlsx?|json|md|worksheets?|tables?)\b|"
        r"(?:\u5168\u90e8|\u6240\u6709|\u6bcf\u4e2a|\u9010\u4e2a|\u9010\u4e00)(?:\u7684)?\s*"
        r"(?:txt|csv|tsv|xlsx?|json|md)?\s*"
        r"(?:\u6587\u4ef6|\u6587\u672c|\u6765\u6e90|\u8f93\u5165|\u6587\u6863|\u8868\u683c|\u5de5\u4f5c\u8868)",
        lower,
        flags=re.IGNORECASE,
    ))

    include_patterns = list(glob_patterns)
    extension_terms = {
        "txt": "*.txt",
        "csv": "*.csv",
        "tsv": "*.tsv",
        "xlsx": "*.xlsx",
        "xls": "*.xls",
        "json": "*.json",
        "md": "*.md",
    }
    if quantifies_all or numeric_selector.get("explicit"):
        for extension, pattern in extension_terms.items():
            if re.search(rf"(?<![A-Za-z0-9])\.?{extension}(?:\s*文件|\s*files?)?(?![A-Za-z0-9])", lower):
                include_patterns.append(pattern)
        if re.search(r"\ball\s+text\s+files?\b|\u5168\u90e8\u6587\u672c\u6587\u4ef6|\u6240\u6709\u6587\u672c\u6587\u4ef6", lower):
            include_patterns.extend(["*.txt", "*.md", "*.markdown", "*.rst"])
    include_patterns = _dedupe_strings(include_patterns)

    explicit_paths = _dedupe_strings(
        hint for hint in source_hints
        if not _source_hint_is_output_target(text, hint)
        and not _source_hint_is_optional_companion(text, hint)
        and not _source_hint_is_redundant_basename(hint, source_hints)
    )
    if explicit_paths:
        scope = "listed"
    elif glob_patterns:
        scope = "pattern"
    elif numeric_selector.get("explicit"):
        # A concrete cardinality/range is more specific than a later phrase
        # such as "summarize each file" and must therefore win.
        scope = str(numeric_selector.get("mode") or "subset")
    elif quantifies_all:
        each_source = bool(re.search(
            r"\beach\s+(?:file|source|input|document|text|worksheet|table)\b|"
            r"(?:\u6bcf\u4e2a|\u9010\u4e2a|\u9010\u4e00)(?:\u7684)?\s*"
            r"(?:txt|csv|tsv|xlsx?|json|md)?\s*"
            r"(?:\u6587\u4ef6|\u6587\u672c|\u6765\u6e90|\u8f93\u5165|\u6587\u6863|\u8868\u683c|\u5de5\u4f5c\u8868)",
            lower,
            flags=re.IGNORECASE,
        ))
        scope = "each" if each_source else "all"
    elif explicitly_first:
        scope = "first"
    else:
        scope = "auto"

    if explicitly_first and not numeric_selector.get("explicit"):
        numeric_selector = {"mode": "first", "indices": [1], "count": 1, "explicit": True}
    if scope == "listed" and not numeric_selector.get("explicit"):
        expected_count = len(explicit_paths)
    elif numeric_selector.get("explicit"):
        expected_count = int(numeric_selector.get("count") or len(numeric_selector.get("indices") or []))
    else:
        expected_count = None

    selection_assumptions: List[str] = []
    if numeric_selector.get("order_assumption") == "natural_sort_first_n":
        selection_assumptions.append(
            "No file identities were specified for the requested count; select the first N candidates in natural filename order."
        )
    return {
        "scope": scope,
        "explicit_paths": explicit_paths,
        "include_patterns": include_patterns,
        "exclude_patterns": exclude_patterns,
        "recursive": recursive,
        "order": "natural",
        "selector": numeric_selector,
        "assumptions": selection_assumptions,
        "expected_count": expected_count,
        "enforce_coverage": scope in {"all", "each", "listed", "pattern", "first", "first_n", "range", "index", "indices", "count"},
        "explicit": scope != "auto" or bool(include_patterns or exclude_patterns),
    }


def _parse_work_unit(text: str, source_selection: Mapping[str, Any]) -> Dict[str, Any]:
    lower = normalize_requirement_text(text).casefold()
    combined = bool(re.search(
        r"\b(?:combine|combined|merge|merged|together|as\s+one)\b|合并|汇总后|作为一个整体|一起处理",
        lower,
        flags=re.IGNORECASE,
    ))
    per_task = bool(re.search(
        r"\b(?:each|every)\s+(?:task|question|request|problem)\b|"
        r"(?:\u6bcf\u4e2a|\u9010\u4e2a|\u9010\u4e00)(?:\u4efb\u52a1|\u95ee\u9898)",
        lower,
        flags=re.IGNORECASE,
    ))
    per_file = bool(re.search(
        r"\b(?:each|every)\s+(?:file|source|input|document|text)\b|"
        r"\b(?:separately|one\s+by\s+one|per[-\s]file)\b.*\b(?:files?|sources?|inputs?|documents?|texts?)\b|"
        r"(?:\u6bcf\u4e2a|\u9010\u4e2a|\u9010\u4e00)(?:\u6587\u4ef6|\u6587\u672c|\u6765\u6e90|\u8f93\u5165)",
        lower,
        flags=re.IGNORECASE,
    ))
    scope = str(source_selection.get("scope") or "auto")
    if combined:
        mode = "combined"
    elif scope in {"each", "listed"} or per_file:
        mode = "per_file"
    elif scope in {"all", "pattern", "first", "first_n", "range", "index", "indices", "count"} and re.search(r"读取|阅读|read|inspect", lower, flags=re.IGNORECASE):
        mode = "per_file"
    elif per_task:
        mode = "per_task"
    else:
        mode = "auto"
    return {
        "mode": mode,
        "instruction_role": "auto",
        "explicit": bool(combined or per_file or per_task),
    }


def _build_operations(
    action: str,
    source_selection: Mapping[str, Any],
    work_unit: Mapping[str, Any],
    source_bindings: Optional[Sequence[Mapping[str, Any]]] = None,
) -> List[Dict[str, Any]]:
    operations: List[Dict[str, Any]] = []
    if str(source_selection.get("scope") or "auto") != "auto":
        operations.append({
            "id": "read_selected_sources",
            "action": "read",
            "map_mode": "each" if work_unit.get("mode") == "per_file" else "combined",
            "source_selection": dict(source_selection),
        })
    for binding in source_bindings or []:
        binding_id = str(binding.get("binding_id") or f"binding_{len(operations) + 1}")
        allowed = [str(value) for value in binding.get("allowed_operations") or [] if str(value).strip()]
        operations.append({
            "id": f"apply_{binding_id}",
            "action": allowed[0] if allowed else "use_bound_source",
            "source_binding_id": binding_id,
            "source_hint": str(binding.get("source_hint") or ""),
            "source_role": str(binding.get("role") or "custom"),
            "purpose": str(binding.get("purpose") or ""),
            "depends_on": ["read_selected_sources"] if str(source_selection.get("scope") or "auto") != "auto" else [],
        })
    if action not in {"unknown", "inspect"}:
        prerequisite_ids = [
            str(item.get("id")) for item in operations if str(item.get("id") or "").strip()
        ]
        operations.append({
            "id": "perform_requested_action",
            "action": action,
            "map_mode": "each" if work_unit.get("mode") in {"per_file", "per_task"} else "auto",
            "depends_on": prerequisite_ids,
        })
    return operations


def _parse_transformations(text: str) -> List[Dict[str, Any]]:
    transformations: List[Dict[str, Any]] = []
    checks = (
        ("log2", (r"\blog\s*2\s+transform", r"log2转换", r"log2变换")),
        ("log", (r"\blog\s+transform", r"对数转换", r"对数变换")),
        ("normalize", (r"\bnormaliz", r"标准化", r"归一化")),
        ("scale", (r"\bscal(?:e|ing)\b", r"缩放", r"中心化")),
    )
    for name, patterns in checks:
        if any(re.search(pattern, text, flags=re.IGNORECASE) for pattern in patterns):
            transformations.append({"name": name, "explicit": True})
    return transformations


def _parse_filters(text: str) -> List[Dict[str, Any]]:
    filters: List[Dict[str, Any]] = []
    metric_pattern = r"(adjusted\s+p(?:-?value)?|adj\.?\s*p|padj|fdr|q-?value|p-?value|pvalue|(?<![A-Za-z0-9_])p|log\s*2\s*fc|log2fc|fold\s*change|校正(?:后)?p值|调整(?:后)?p值|p值)"
    for match in re.finditer(
        metric_pattern + r"\s*(<=|>=|<|>|≤|≥|=)\s*(-?\d+(?:\.\d+)?(?:e[-+]?\d+)?)",
        text,
        flags=re.IGNORECASE,
    ):
        filters.append({
            "field": re.sub(r"\s+", "_", match.group(1).lower()),
            "operator": {"≤": "<=", "≥": ">="}.get(match.group(2), match.group(2)),
            "value": float(match.group(3)),
            "explicit": True,
        })
    top_match = re.search(r"\btop\s+(\d+)\b|前\s*(\d+)\s*(?:个|项|行|名)", text, flags=re.IGNORECASE)
    if top_match:
        filters.append({
            "field": "rank",
            "operator": "top_n",
            "value": int(top_match.group(1) or top_match.group(2)),
            "explicit": True,
        })
    return filters


def _parse_aggregation(text: str) -> Dict[str, Any]:
    methods = (
        ("mean", (r"\bmean\b", r"\baverage\b", r"平均(?:值)?")),
        ("median", (r"\bmedian\b", r"中位数")),
        ("sum", (r"\bsum\b", r"总和", r"求和")),
        ("maximum", (r"\bmax(?:imum)?\b", r"最大值")),
        ("minimum", (r"\bmin(?:imum)?\b", r"最小值")),
    )
    for name, patterns in methods:
        if any(re.search(pattern, text, flags=re.IGNORECASE) for pattern in patterns):
            return {"method": name, "explicit": True}
    return {}


def _parse_constraints(text: str) -> List[str]:
    constraints: List[str] = []
    for sentence in re.split(r"(?<=[。.!?！？;；])\s*|\n+", text):
        cleaned = sentence.strip()
        if cleaned and re.search(r"\b(?:must|only|without|do\s+not|don't|cannot)\b|必须|只能|不要|不得|无需|不允许", cleaned, flags=re.IGNORECASE):
            constraints.append(cleaned[:500])
    return _dedupe_strings(constraints)


def _deterministic_spec(text: str) -> RequirementSpec:
    action = _parse_action(text)
    metrics = _parse_metrics(text)
    comparison = _parse_comparison(text)
    if action == "unknown" and comparison:
        action = "compare"
    if action == "unknown" and metrics:
        action = "lookup"
    entities = _parse_entities(text)
    ambiguities: List[Dict[str, Any]] = []
    if action == "unknown":
        ambiguities.append({"field": "action", "reason": "No explicit operation could be identified."})
    if action == "compare" and not comparison:
        ambiguities.append({"field": "comparison", "reason": "A comparison is requested but both sides or their direction were not explicit."})
    if len(metrics) > 1 and int(metrics[0].get("priority") or 0) == int(metrics[1].get("priority") or 0):
        ambiguities.append({"field": "requested_metrics", "reason": "Multiple equally strong requested metrics were detected."})

    evidence_count = sum((action != "unknown", bool(metrics), bool(entities), bool(comparison)))
    confidence = min(0.98, 0.35 + evidence_count * 0.14)
    source_hints = _parse_source_hints(text)
    source_selection = _parse_source_selection(text, source_hints)
    source_bindings = _parse_source_bindings(text, source_hints)
    work_unit = _parse_work_unit(text, source_selection)
    return RequirementSpec(
        action=action,
        target_entities=entities,
        requested_metrics=metrics,
        comparison=comparison,
        filters=_parse_filters(text),
        transformations=_parse_transformations(text),
        aggregation=_parse_aggregation(text),
        rounding_digits=_parse_rounding(text),
        requested_output=_parse_output_type(text, action),
        explicit_source_hints=source_hints,
        source_selection=source_selection,
        source_bindings=source_bindings,
        work_unit=work_unit,
        operations=_build_operations(action, source_selection, work_unit, source_bindings),
        requested_deliverables=(
            [{"type": _parse_output_type(text, action), "explicit": True}]
            if _parse_output_type(text, action) != "unspecified"
            else []
        ),
        resource_requirements=parse_resource_requirements(text),
        constraints=_parse_constraints(text),
        ambiguities=ambiguities,
        parser_source="deterministic",
        confidence=confidence,
        raw_request=text,
    )


def parse_requirement_spec(
    raw_request: str = "",
    *,
    task_text: str = "",
    model_spec: Optional[Mapping[str, Any]] = None,
) -> RequirementSpec:
    """Parse and merge a stable requirement specification.

    ``model_spec`` is optional.  When supplied, it can fill unspecified fields;
    deterministic facts explicitly present in the user/task text take priority.
    """

    raw_user_text = str(raw_request or "").replace("\r\n", "\n").replace("\r", "\n").strip()
    raw_text = "\n".join(
        str(part) for part in (raw_request, task_text) if str(part or "").strip()
    ).replace("\r\n", "\n").replace("\r", "\n").strip()
    user_text = normalize_requirement_text(raw_request)
    text = normalize_requirement_text(raw_text)
    explicit = _deterministic_spec(text)
    from .detailed_record import resolve_detail_policy
    explicit.reporting = resolve_detail_policy(raw_request, task_text=task_text)

    # NFKC is useful for semantic matching, but it changes filesystem-significant
    # characters such as full-width parentheses. Re-parse source directives from
    # the original spelling so ``多组学（old）`` cannot become the different path
    # ``多组学(old)`` on Windows.
    raw_source_hints = _parse_source_hints(raw_text)
    if raw_source_hints:
        explicit.explicit_source_hints = list(raw_source_hints)
        explicit.source_selection = _parse_source_selection(raw_text, raw_source_hints)
        explicit.source_bindings = _parse_source_bindings(raw_text, raw_source_hints)
        explicit.work_unit = _parse_work_unit(raw_text, explicit.source_selection)
        explicit.operations = _build_operations(
            explicit.action,
            explicit.source_selection,
            explicit.work_unit,
            explicit.source_bindings,
        )
    # File cardinality is an execution directive.  Task contents may contain
    # phrases such as "first principal component" or "each sample", which
    # must not override the user's own file selection instruction.
    if task_text and user_text:
        user_explicit = _deterministic_spec(user_text)
        raw_user_source_hints = _parse_source_hints(raw_user_text)
        if raw_user_source_hints:
            user_explicit.explicit_source_hints = list(raw_user_source_hints)
            user_explicit.source_selection = _parse_source_selection(
                raw_user_text, raw_user_source_hints
            )
            user_explicit.source_bindings = _parse_source_bindings(
                raw_user_text, raw_user_source_hints
            )
            user_explicit.work_unit = _parse_work_unit(
                raw_user_text, user_explicit.source_selection
            )
            user_explicit.operations = _build_operations(
                user_explicit.action,
                user_explicit.source_selection,
                user_explicit.work_unit,
                user_explicit.source_bindings,
            )
        if user_explicit.source_selection.get("explicit"):
            explicit.source_selection = dict(user_explicit.source_selection)
            explicit.work_unit = dict(user_explicit.work_unit)
            explicit.source_bindings = list(user_explicit.source_bindings)
            explicit.operations = _build_operations(
                explicit.action,
                explicit.source_selection,
                explicit.work_unit,
                explicit.source_bindings,
            )
    if not model_spec:
        return explicit
    if not isinstance(model_spec, Mapping):
        explicit.ambiguities.append({
            "field": "model_spec",
            "reason": "The optional model proposal was not an object and was ignored.",
        })
        return explicit

    proposed = RequirementSpec.from_mapping(model_spec)
    action = explicit.action if explicit.action != "unknown" else proposed.action
    metrics = _dedupe_dicts(
        [*explicit.requested_metrics, *proposed.requested_metrics],
        ("name",),
    )
    entities = _dedupe_dicts(
        [*explicit.target_entities, *proposed.target_entities],
        ("type", "value"),
    )
    ambiguities = _dedupe_dicts(
        [*explicit.ambiguities, *proposed.ambiguities],
        ("field", "reason"),
    )
    if action != "unknown":
        ambiguities = [item for item in ambiguities if item.get("field") != "action"]
    comparison = explicit.comparison or proposed.comparison
    if action == "compare" and comparison:
        ambiguities = [item for item in ambiguities if item.get("field") != "comparison"]

    source_selection = (
        explicit.source_selection
        if explicit.source_selection.get("explicit")
        else (proposed.source_selection or explicit.source_selection)
    )
    work_unit = (
        explicit.work_unit
        if explicit.work_unit.get("explicit") or explicit.work_unit.get("mode") != "auto"
        else (proposed.work_unit or explicit.work_unit)
    )
    source_bindings = _dedupe_dicts(
        [*explicit.source_bindings, *proposed.source_bindings],
        ("source_hint", "role", "purpose"),
    )
    operations = explicit.operations or proposed.operations or _build_operations(
        action,
        source_selection,
        work_unit,
        source_bindings,
    )
    return RequirementSpec(
        action=action,
        target_entities=entities,
        requested_metrics=metrics,
        comparison=comparison,
        filters=_dedupe_dicts([*explicit.filters, *proposed.filters], ("field", "operator", "value")),
        transformations=_dedupe_dicts([*explicit.transformations, *proposed.transformations], ("name",)),
        aggregation=explicit.aggregation or proposed.aggregation,
        rounding_digits=explicit.rounding_digits if explicit.rounding_digits is not None else proposed.rounding_digits,
        requested_output=explicit.requested_output if explicit.requested_output != "unspecified" else proposed.requested_output,
        reporting=explicit.reporting,
        explicit_source_hints=_dedupe_strings([*explicit.explicit_source_hints, *proposed.explicit_source_hints]),
        source_selection=dict(source_selection),
        source_bindings=source_bindings,
        work_unit=dict(work_unit),
        operations=_dedupe_dicts(operations, ("id", "action")),
        requested_deliverables=_dedupe_dicts(
            [*explicit.requested_deliverables, *proposed.requested_deliverables],
            ("type",),
        ),
        resource_requirements=merge_resource_requirements(
            explicit.resource_requirements,
            proposed.resource_requirements,
        ),
        constraints=_dedupe_strings([*explicit.constraints, *proposed.constraints]),
        ambiguities=ambiguities,
        parser_source="hybrid",
        confidence=max(explicit.confidence, proposed.confidence),
        raw_request=text,
    )


def requirement_spec_to_legacy_intent(spec: Any) -> Dict[str, Any]:
    """Adapt ``RequirementSpec`` to the pre-existing task-intent dictionary."""

    requirement = spec if isinstance(spec, RequirementSpec) else RequirementSpec.from_mapping(spec)
    metrics: List[Dict[str, Any]] = []
    for item in requirement.requested_metrics:
        metrics.append({
            "name": item.get("name", "unspecified"),
            "score": int(item.get("priority") or item.get("score") or 0),
            "reason": item.get("reason") or "Parsed from the normalized requirement specification.",
            "column_aliases": list(item.get("column_aliases") or []),
        })
    metrics.sort(key=lambda item: int(item.get("score") or 0), reverse=True)
    primary = metrics[0] if metrics else {
        "name": "unspecified",
        "score": 0,
        "reason": "No single requested metric could be determined from the full request.",
        "column_aliases": [],
    }
    raw = requirement.raw_request
    lower = raw.lower()
    operation = requirement.action
    if primary.get("name") == "pca_pc1_variance_percent":
        operation = "pca"
    elif operation in {"lookup", "extract"} and primary.get("name") != "unspecified":
        operation = "table_lookup"
    genes = [
        str(item.get("value"))
        for item in requirement.target_entities
        if item.get("type") == "gene_or_protein" and item.get("value")
    ]
    warnings = [str(item.get("reason")) for item in requirement.ambiguities if item.get("reason")]
    return {
        "raw_text": raw,
        "operation": operation,
        "primary_metric": primary,
        "metric_candidates": metrics,
        "target_entities": {"genes_or_proteins": _dedupe_strings(genes)},
        "contrast": dict(requirement.comparison),
        "source_selection": dict(requirement.source_selection),
        "source_bindings": list(requirement.source_bindings),
        "work_unit": dict(requirement.work_unit),
        "operations": list(requirement.operations),
        "resource_requirements": list(requirement.resource_requirements),
        "modality": "protein" if re.search(r"\bprotein\b|proteom|蛋白", lower) else ("transcriptome" if re.search(r"\brna\b|transcript|gene expression|转录", lower) else "unspecified"),
        "pca": {},
        "interpretation_warnings": warnings,
        "read_strategy": "Parse the complete request first, preserve explicit metric and comparison direction, then map those requirements to source evidence.",
        "requirement_spec": requirement.to_dict(),
    }
