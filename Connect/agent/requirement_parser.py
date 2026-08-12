"""General, read-only requirement parsing for agent requests.

The parser combines explicit deterministic signals with an optional structured
model proposal.  Explicit wording (for example a requested metric, direction,
or rounding rule) wins over inferred values, while unknown fields can still be
filled by a model upstream.
"""

from __future__ import annotations

import re
import unicodedata
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple

from .data_contracts import RequirementSpec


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
        "patterns": (r"\braw\s+p[-\s]?value\b", r"\bp[-\s]?value\b", r"\bpvalue\b", r"\bp\.?\s*val\b", r"[pPＰｐ]值"),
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
    ("visualize", 78, (r"\bplot\b", r"\bvisuali[sz]e\b", r"\bfigure\b", r"画图", r"绘图", r"可视化")),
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
    entities: List[Dict[str, Any]] = []
    for pattern, require_upper in (
        (r"(?:gene|protein|基因|蛋白(?:质)?)\s*(?:named|名称为|是|为|:|：)?\s*[`'\"]?([A-Za-z][A-Za-z0-9_.-]{1,30})", False),
        (r"\b(?:for|of)\s+(?:gene|protein)?\s*[`'\"]?([A-Z][A-Z0-9_.-]{1,20})\b", True),
        (r"\b([A-Za-z][A-Za-z0-9_.-]{1,30})\s+(?:gene\s+|protein\s+)?(?:expression|abundance)\b", False),
        (r"\b(?:expression|abundance)\s+(?:of|for)\s+([A-Za-z][A-Za-z0-9_.-]{1,30})\b", False),
    ):
        for match in re.finditer(pattern, text, flags=re.IGNORECASE):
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

    for match in re.finditer(r"(?<![A-Za-z0-9_.-])([A-Z][A-Z0-9-]{1,14}[0-9][A-Z0-9-]{0,8})(?![A-Za-z0-9_.-])", text):
        value = match.group(1)
        if value.upper() not in GENE_STOPWORDS:
            entities.append({"type": "gene_or_protein", "value": value, "explicit": False})

    for match in re.finditer(r"(?:sheet|worksheet|工作表|表)\s*[`'\"]([^`'\"\n]{1,80})[`'\"]", text, flags=re.IGNORECASE):
        entities.append({"type": "table_or_sheet", "value": match.group(1).strip(), "explicit": True})
    return _dedupe_dicts(entities, ("type", "value"))


def _parse_source_hints(text: str) -> List[str]:
    ext_group = "|".join(SOURCE_EXTENSIONS)
    patterns = (
        rf"[A-Za-z]:[\\/][^\n\r<>|?*\"']+?\.(?:{ext_group})(?:\.(?:gz|zip))?",
        rf"(?<![\w.\-\[])(?:\.{0,2}[\\/])?[A-Za-z0-9_][\w.()\[\]-]*(?:[\\/][A-Za-z0-9_][\w.()\[\]-]*)+\.(?:{ext_group})(?:\.(?:gz|zip))?(?![\w\]])",
        rf"(?<![\w.\-\[])[A-Za-z0-9_][\w.()\[\]-]*\.(?:{ext_group})(?:\.(?:gz|zip))?(?![\w\]])",
        rf"[`'\"]([^`'\"\n]+\.(?:{ext_group})(?:\.(?:gz|zip))?)[`'\"]",
    )
    values: List[str] = []
    for pattern in patterns:
        for match in re.finditer(pattern, text, flags=re.IGNORECASE):
            value = match.group(1) if match.lastindex else match.group(0)
            values.append(value.strip(" `\"'.,，。;；"))
    return _dedupe_strings(values)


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
    metric_pattern = r"(adjusted\s+p(?:-?value)?|adj\.?\s*p|padj|fdr|q-?value|p-?value|log\s*2\s*fc|log2fc|fold\s*change|校正(?:后)?p值|调整(?:后)?p值|p值)"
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
        explicit_source_hints=_parse_source_hints(text),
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

    text = normalize_requirement_text("\n".join(part for part in (raw_request, task_text) if str(part or "").strip()))
    explicit = _deterministic_spec(text)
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
        explicit_source_hints=_dedupe_strings([*explicit.explicit_source_hints, *proposed.explicit_source_hints]),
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
        "modality": "protein" if re.search(r"\bprotein\b|proteom|蛋白", lower) else ("transcriptome" if re.search(r"\brna\b|transcript|gene expression|转录", lower) else "unspecified"),
        "pca": {},
        "interpretation_warnings": warnings,
        "read_strategy": "Parse the complete request first, preserve explicit metric and comparison direction, then map those requirements to source evidence.",
        "requirement_spec": requirement.to_dict(),
    }
