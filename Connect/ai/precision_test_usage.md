# G2D 精度提速测试版

2026-10-19 后续版本在最新版 R 修复版基础上，将 Agent 默认优先引擎切回 PyDESeq2，沿用下面的 Python 精度实现。内置 R、DESeq2、apeglm 及其依赖继续保留，用户明确指定 R DESeq2 时调用 R 原生流程，不经过这层 Python 数值复核。详细任务记录、完整来源发现及此前修复继续保留。本次切换默认引擎不代表前次审查发现的 Python 边界验收、缓存等问题已经修复。

这是独立测试副本，默认安装在 `%LOCALAPPDATA%/Programs/Gene2DiseaseTools_PrecisionFast`，快捷方式与窗口标注 Precision Test / 精度测试版。

先验方差仍由各模型的数据估计，未固定为全局常数。离散度主优化异常或未达到梯度验收条件时，测试版用60位小数精度复核同一个负二项、Cox-Reid和先验目标；必要时进行有界的驻点搜索。它不会改用无先验目标。

Wald检验、BH校正、独立过滤候选选择、题目阈值与既有收缩方法保持原定义。这是数值实现测试，不宣称与R DESeq2、apeglm、clusterProfiler完全相同，也不承诺全部参数达到60位可靠精度。

测试版使用独立的模型/任务缓存，不读取原版的历史拟合。每个模型的记录保存在 `%LOCALAPPDATA%/Gene2DiseaseTools_PrecisionFast/precision_logs/时间_标识/`：

- `precision_summary.json`：先验方差、算法版本、数值环境、复核数量。
- `dispersion_solver_diagnostics.csv.gz`：逐基因主优化状态、原始候选离散度、是否高精度复核、最终离散度及梯度验收。
- `gene_model_parameters.csv.gz`、`design_matrix.csv`、`size_factors.csv`：模型中间参数。
- `contrast_*/unshrunk_wald_results.csv.gz`：逐基因原始统计结果。
- `contrast_*/independent_filter_candidates.csv`：全部50个过滤候选。
- `contrast_*/filter_summary.json`：所选候选、阈值、BH受检数。

Agent详细记录中还会保存 `precision_model_diagnostics` 阶段。与原版对照时，应核对输入、模型公式、逐基因参数、过滤集合和未舍入p值。答案可能因修复而改变；以题目指定方法和独立核验结果判断。

异常基因的高精度复核可能增加运行时间。首次安装可从本机原版复制AI配置到测试版目录；该配置不会写入安装包。不同数据集或样本/模型设计继续分别估计先验。

本版将 `X.T * diag(w) * X` 改写为逐元素高精度加权求和，只计算模型参数数乘模型参数数的小矩阵，避免构造样本数乘样本数的大矩阵。原生优化器对同一参数连续查询目标值和梯度时复用同一次计算。运算精度仍为60位，复核触发条件、验收阈值、先验及统计规则均沿用精度测试版；数值一致性与速度测试分别记录。

这是新的独立安装目录和用户配置目录。已经启动的旧版任务继续使用其载入的实现；安装或打开本版不会使旧进程自动提速。可待当前批次结束后，再使用本版进行对照测试。
