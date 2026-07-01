import pandas as pd
import numpy as np
import mygene
import gzip
import sys
import os
import tempfile
import contextlib
import io

# Keep PyDESeq2/joblib stable inside the desktop app.  The default loky
# process backend can leave transient joblib memmap folders behind on Windows,
# which may surface as resource_tracker FileNotFoundError warnings or crashes.
def _choose_joblib_temp_dir():
    candidates = [
        os.path.join(os.environ.get('LOCALAPPDATA') or os.path.expanduser('~'), 'Gene2DiseaseTools', 'joblib_tmp'),
        os.path.join(tempfile.gettempdir(), 'Gene2DiseaseTools_joblib_tmp'),
    ]
    for candidate in candidates:
        try:
            os.makedirs(candidate, exist_ok=True)
            if os.path.isdir(candidate):
                return candidate
        except Exception:
            continue
    return tempfile.gettempdir()

_JOBLIB_TEMP = _choose_joblib_temp_dir()
os.environ.setdefault('LOKY_MAX_CPU_COUNT', '1')
os.environ.setdefault('JOBLIB_TEMP_FOLDER', _JOBLIB_TEMP)

from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
#成功版本
# 检查是否是PyInstaller打包的frozen应用
_IS_FROZEN = getattr(sys, 'frozen', False)

# 在frozen应用中，强制禁用joblib的多进程以避免弹出多个窗口
if _IS_FROZEN:
    # 设置环境变量强制joblib使用单线程
    os.environ['LOKY_MAX_CPU_COUNT'] = '1'
    os.environ['JOBLIB_START_METHOD'] = ''
    # 尝试设置 joblib 并行后端为顺序执行
    try:
        import joblib
        joblib.parallel_backend('sequential')
    except:
        pass


def Excel_Read(datafile,head): #读入xlsx文件
    read_kwargs = {'header': head, 'index_col': 0}
    ext = os.path.splitext(str(datafile))[1].lower()
    if ext == '.xlxs':
        # Accept the common mistyped .xlxs extension when the file is a real xlsx workbook.
        read_kwargs['engine'] = 'openpyxl'
    data=pd.read_excel(datafile,**read_kwargs)
    return data
    
def GetG_ID(data):#提取Gene_ID
    return data.index


def _build_sample_batch_series(sample_columns, batch_info):
    """Return batch labels aligned to sample_columns."""
    if not batch_info:
        return None

    sample_to_batch = {}
    for batch_name, batch_samples in batch_info.items():
        for sample in batch_samples:
            sample_to_batch[str(sample)] = str(batch_name)

    missing_samples = [s for s in sample_columns if str(s) not in sample_to_batch]
    if missing_samples:
        raise ValueError(f"Samples missing from batch configuration: {missing_samples}")

    batch_labels = [sample_to_batch[str(s)] for s in sample_columns]
    if len(set(batch_labels)) < 2:
        raise ValueError("pyComBat batch correction requires at least two batches.")

    return pd.Series(batch_labels, index=sample_columns, name='batch')


def _build_condition_covariates(sample_columns, conditions):
    """Return condition covariates aligned to sample_columns so ComBat preserves biology."""
    if not conditions:
        return None

    sample_to_condition = {}
    for condition_name, condition_samples in conditions.items():
        for sample in condition_samples:
            sample_to_condition[str(sample)] = str(condition_name)

    if any(str(s) not in sample_to_condition for s in sample_columns):
        return None

    return pd.DataFrame({
        'condition': [sample_to_condition[str(s)] for s in sample_columns]
    }, index=sample_columns)


def apply_pycombat_norm(expression_df, batch_info, conditions=None, progress_callback=None):
    """
    Apply pyComBat-style batch correction to a log/normalized expression matrix.

    expression_df is genes x samples. Condition covariates are passed when available
    to preserve the biological groups while removing batch effects.
    """
    if not batch_info:
        return expression_df

    sample_columns = list(expression_df.columns)
    batch_series = _build_sample_batch_series(sample_columns, batch_info)
    covar_mod = _build_condition_covariates(sample_columns, conditions)
    expr = expression_df.astype(float)

    if progress_callback:
        progress_callback(f"Applying pyComBat batch correction on {expr.shape[1]} samples...")

    try:
        from inmoose.pycombat import pycombat_norm
    except ImportError:
        try:
            from inmoose.pycombat.pycombat_norm import pycombat_norm
        except ImportError:
            pycombat_norm = None

    if pycombat_norm is not None:
        try:
            corrected = pycombat_norm(expr, batch_series, covar_mod=covar_mod)
        except TypeError:
            try:
                corrected = pycombat_norm(expr, batch_series, mod=covar_mod)
            except TypeError:
                corrected = pycombat_norm(expr, batch_series)
        corrected_df = pd.DataFrame(corrected, index=expr.index, columns=expr.columns)
    else:
        try:
            from pycombat import Combat
        except ImportError as exc:
            raise ImportError(
                "pyComBat batch correction requires the 'inmoose' package "
                "(preferred) or the 'pycombat' package. Please install one of them."
            ) from exc

        combat = Combat()
        y = expr.T.values
        x = None
        if covar_mod is not None:
            x = pd.get_dummies(covar_mod['condition'], drop_first=True).astype(float).values

        fit_transform = getattr(combat, 'fit_transform', None)
        if fit_transform is None:
            fit_transform = getattr(combat, 'fit_trasnform', None)
        if fit_transform is None:
            raise ImportError("The installed pycombat package does not expose a compatible Combat.fit_transform API.")

        corrected_values = fit_transform(Y=y, b=batch_series.values, X=x, C=None)
        corrected_df = pd.DataFrame(corrected_values, index=expr.columns, columns=expr.index).T

    corrected_df = corrected_df.replace([np.inf, -np.inf], np.nan)
    if corrected_df.isna().any().any():
        corrected_df = corrected_df.fillna(expr)

    return corrected_df

def GetPValue(data, conditions=None, contrast=None, batch_info=None):#计算p值，排序并返回结果
    """
    计算p值、log2FC和排序并返回结果
    
    Parameters:
    -----------
    data : DataFrame
        基因表达数据，行为基因，列为样本
    conditions : dict
        条件配置，格式为 {condition_name: [sample1, sample2, ...]}
    contrast : list
        对比设置，格式为 ['condition', test_group, control_group]
    batch_info : dict, optional
        批次信息，格式为 {batch_name: [sample1, sample2, ...]}，用于批次校正
    """
    # 如果没有提供条件，使用默认设置
    if conditions is None:
        # 默认设置（与原代码保持一致）
        conditions = {
            'h': ['H1', 'H2', 'H3', 'H4', 'H5'],
            'ad': ['AD1', 'AD2'],
            'group_s': ['S1', 'S2', 'S3', 'S4'],
            'group_p': ['P1', 'P2', 'P3', 'P4', 'P5', 'P6']
        }
    
    # 创建所有列的列表
    all_columns = []
    for cols in conditions.values():
        all_columns.extend(cols)
    
    # 验证所有需要的列都存在
    for col in all_columns:
        if col not in data.columns:
            raise ValueError(f"数据中缺少列: {col}")
    
    # 提取计数数据 - 不强制转换为 int，保留原始数据类型以保持精度
    counts_data = data[all_columns]
    
    # 过滤掉含有 -1 值的基因（缺失数据）
    # -1 表示该基因在某些样本中不存在，应该完全忽略
    if -1 in counts_data.values:
        mask = ~(counts_data == -1).any(axis=1)
        counts_data = counts_data[mask]
        filtered_count = (~mask).sum()
        print(f"GetPValue: Filtered out {filtered_count} genes with missing data (-1). Remaining: {len(counts_data)}")
    
    # 获取基因 ID 信息 - 优先使用 DataFrame 的 index 作为 geneid
    gene_ids = counts_data.index.values
    
    # 创建样本信息数据框
    samples = []
    sample_conditions = []
    
    for condition_name, sample_list in conditions.items():
        for sample in sample_list:
            samples.append(sample)
            sample_conditions.append(condition_name)
    
    sample_info = pd.DataFrame({
        'sample': samples,
        'condition': sample_conditions
    })
    sample_info = sample_info.set_index('sample')
    
    # 如果提供了批次信息，添加批次列到sample_info
    design_factors = "condition"
    if batch_info is not None:
        # 创建样本到批次的映射
        sample_to_batch = {}
        for batch_name, batch_samples in batch_info.items():
            for sample in batch_samples:
                sample_to_batch[sample] = batch_name
        
        # 为每个样本添加批次信息
        batch_column = []
        for sample in samples:
            if sample in sample_to_batch:
                batch_column.append(sample_to_batch[sample])
            else:
                raise ValueError(f"样本 {sample} 未在批次配置中找到")
        
        sample_info['batch'] = batch_column
        # 使用多因子设计：先校正批次效应，再比较条件
        design_factors = ["batch", "condition"]
    
    # 转置计数数据以符合DeseqDataSet的要求
    counts_data_t = counts_data.T
    
    # 如果没有提供对比组，使用默认的'ad'和'h'
    if contrast is None:
        # 检查是否存在'ad'和'h'条件
        if 'ad' in conditions and 'h' in conditions:
            contrast = ['condition', 'ad', 'h']
        else:
            # 如果没有，使用第一个和第二个条件
            condition_list = list(conditions.keys())
            if len(condition_list) >= 2:
                contrast = ['condition', condition_list[1], condition_list[0]]
            else:
                raise ValueError("至少需要两种条件来计算p值")
    
    # 创建参考水平
    ref_level = ['condition', contrast[2]]
    
    # 创建DeseqDataSet对象
    # 在PyInstaller打包的应用中禁用多进程以避免弹出多个窗口
    dds = DeseqDataSet(
        counts=counts_data_t,
        metadata=sample_info,
        design_factors=design_factors,
        ref_level=ref_level,
        n_cpus=1
    )
    
    # 执行DESeq2分析
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        dds.deseq2()
    
    # 执行统计分析
    stat_res = DeseqStats(dds, contrast=contrast, n_cpus=1)
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        stat_res.summary()
    
    # 获取结果
    results = stat_res.results_df
    
    # 确保results的索引与基因ID正确对应
    # 只有当results的长度与gene_ids匹配时才替换索引
    if len(results) == len(gene_ids):
        results.index = gene_ids
    else:
        # 如果长度不匹配，添加警告但继续处理
        import warnings
        warnings.warn(f"结果数量({len(results)})与基因ID数量({len(gene_ids)})不匹配")
    
    # 现在对结果进行排序，这样索引（基因ID）会与数据一起排序
    results_sorted = results.sort_values('padj', ascending=True)
    
    # 计算每组的标准化后的值（使用DESeq2的size factors）
    # 获取size factors - 尝试不同的属性名
    try:
        # 尝试使用size_factors属性
        size_factors = dds.size_factors
    except AttributeError:
        try:
            # 尝试使用sizeFactors方法
            size_factors = dds.sizeFactors()
        except AttributeError:
            # 如果都失败，使用默认值1（不进行标准化）
            size_factors = pd.Series([1.0] * len(all_columns), index=all_columns)
    
    # 计算标准化后的计数
    normalized_counts = counts_data.copy()
    for sample in all_columns:
        if sample in size_factors.index:
            normalized_counts[sample] = normalized_counts[sample] / size_factors[sample]
    
    # 计算log2FC值（基于标准化后的数据）
    # 从contrast中获取测试组和对照组
    test_condition = contrast[1]
    control_condition = contrast[2]
    
    # 获取测试组和对照组的样本列
    test_samples = conditions.get(test_condition, [])
    control_samples = conditions.get(control_condition, [])
    
    # 确保找到了对应的样本
    if not test_samples or not control_samples:
        raise ValueError(f"无法找到测试组({test_condition})或对照组({control_condition})的样本")
    
    # 使用标准化后的数据计算每组的平均值
    test_means = normalized_counts[test_samples].mean(axis=1)
    control_means = normalized_counts[control_samples].mean(axis=1)
    
    # 计算log2FC
    # 添加一个小的常数避免除0
    epsilon = 1e-10
    log2fc = np.log2((test_means + epsilon) / (control_means + epsilon))
    
    # 创建log2fc的Series，并确保索引与results_sorted匹配
    log2fc_series = pd.Series(log2fc, index=gene_ids)
    
    # 选择需要的列并添加geneid列和log2fc列
    AllendSel = results_sorted[[ 'pvalue', 'padj']].copy()
    AllendSel['geneid'] = AllendSel.index
    
    # 添加log2fc列
    # 确保log2fc_series与AllendSel的索引匹配
    if set(AllendSel.index).issubset(set(log2fc_series.index)):
        AllendSel['log2fc'] = AllendSel.index.map(log2fc_series)
    else:
        # 如果索引不匹配，使用位置索引
        AllendSel['log2fc'] = log2fc[:len(AllendSel)]
    
    # 计算每组的标准化后平均值
    for condition_name, sample_list in conditions.items():
        condition_samples = [s for s in sample_list if s in normalized_counts.columns]
        if condition_samples:
            condition_mean = normalized_counts[condition_samples].mean(axis=1)
            AllendSel[f'{condition_name}_normalized'] = condition_mean
    
    # 添加每个样本的标准化值
    for sample in all_columns:
        if sample in normalized_counts.columns:
            AllendSel[f'{sample}_normalized'] = normalized_counts[sample]
    
    # 将geneid移到第一列
    cols = ['geneid'] + [col for col in AllendSel.columns if col != 'geneid']
    AllendSel = AllendSel[cols]

    try:
        import gc
        del dds, stat_res, results, results_sorted, normalized_counts, counts_data_t
        gc.collect()
    except Exception:
        pass

    return AllendSel


def GetMultiGroupPValue(data, conditions, batch_info=None, is_log2=False,
                        omnibus_method='anova',        # 'anova' / 'welch_anova' / 'kruskal'
                        posthoc_method='tukey',         # 'tukey' / 'games_howell' / 'dunn' / 'bonferroni'
                        do_posthoc=True,                # 是否执行事后检验
                        progress_callback=None,
                        test_method=None,               # 旧参数向后兼容
                        batch_correction_method='design'):
    """
    多组比较 p 值计算（Omnibus + Post-hoc 分离模式）
    
    Parameters:
    -----------
    data : DataFrame
        基因表达数据，行为基因，列为样本。第一列可能是 GeneID
    conditions : dict
        条件配置，格式为 {condition_name: [sample1, sample2, ...]}
    batch_info : dict, optional
        批次信息 {batch_name: [sample1, sample2, ...]}
    is_log2 : bool
        数据是否已经是 log2 尺度
    omnibus_method : str
        总体检验方法: 'anova' / 'welch_anova' / 'kruskal'
    posthoc_method : str
        事后检验方法: 'tukey' / 'games_howell' / 'dunn' / 'bonferroni'
    do_posthoc : bool
        是否执行事后检验
    progress_callback : callable, optional
        进度回调函数 (message: str)
    test_method : str, optional
        旧参数向后兼容，自动映射到新参数
        
    Returns:
    --------
    results_df : DataFrame
        包含以下列：
        - geneid: 基因ID
        - omnibus_stat: 总体检验统计量
        - omnibus_pvalue: 总体检验 p 值
        - omnibus_padj: BH 校正后的 p 值
        - {groupA}_vs_{groupB}_log2fc: 两两 log2FC（仅当 do_posthoc=True）
        - {groupA}_vs_{groupB}_pvalue: 两两 p 值（仅当 do_posthoc=True）
        - {groupA}_vs_{groupB}_padj: 两两校正 p 值（仅当 do_posthoc=True）
        - {condition_name}_mean: 每个条件的平均表达值
    dds : DeseqDataSet or None
        DESeq2 数据集对象（仅 DESeq2 路径返回）
    """
    from scipy import stats
    from itertools import combinations
    from statsmodels.stats.multitest import multipletests
    
    # 向后兼容旧 test_method 参数
    if test_method is not None:
        if test_method == 'kruskal_mannwhitney':
            omnibus_method = 'kruskal'
            posthoc_method = 'dunn'
        elif test_method == 'anova_ttest':
            omnibus_method = 'anova'
            posthoc_method = 'bonferroni'
        elif test_method == 'deseq2_anova':
            omnibus_method = 'anova'
            posthoc_method = 'tukey'
    
    def _log(msg):
        if progress_callback:
            progress_callback(msg)
        else:
            print(msg)
    
    # 1. 提取所有样本列
    all_samples = []
    sample_to_condition = {}
    for cond_name, samples in conditions.items():
        for s in samples:
            all_samples.append(s)
            sample_to_condition[s] = cond_name
    
    # 2. 准备计数数据
    if 'GeneID' in data.columns or 'geneid' in data.columns:
        gene_col = 'GeneID' if 'GeneID' in data.columns else 'geneid'
        gene_ids = data[gene_col].values
        counts_df = data[all_samples].copy()
    else:
        gene_ids = data.index.values
        counts_df = data[all_samples].copy()
    
    counts_df.index = gene_ids
    
    # 过滤掉含有 -1 值的基因（缺失数据）
    if -1 in counts_df.values:
        mask = ~(counts_df == -1).any(axis=1)
        counts_df = counts_df[mask]
        gene_ids = counts_df.index.values
        filtered_count = (~mask).sum()
        _log(f"GetMultiGroupPValue: Filtered out {filtered_count} genes with missing data (-1). Remaining: {len(counts_df)}")
    
    # 3. 判断数据类型（原始计数 vs 已归一化）
    max_val = counts_df.max().max()
    is_raw_count = (not is_log2) and (max_val > 100) and (
        counts_df.dtypes.apply(lambda x: np.issubdtype(x, np.integer)).any() or
        (counts_df % 1 == 0).all().all()
    )
    
    condition_names = list(conditions.keys())
    comparison_pairs = list(combinations(condition_names, 2))
    dds = None
    
    use_pycombat = bool(batch_info) and batch_correction_method == 'pycombat'
    use_design_batch = bool(batch_info) and not use_pycombat

    if is_raw_count:
        # ========== DESeq2 路径（原始计数数据）==========
        _log('Running DESeq2 normalization...')
        
        # 创建元数据
        metadata = pd.DataFrame({
            'condition': [sample_to_condition[s] for s in all_samples]
        }, index=all_samples)
        
        if use_design_batch:
            sample_to_batch = {}
            for batch_name, batch_samples in batch_info.items():
                for s in batch_samples:
                    sample_to_batch[s] = batch_name
            metadata['batch'] = [sample_to_batch.get(s, 'batch1') for s in all_samples]
        
        # 转置数据（pydeseq2 需要 samples x genes）
        counts_t = counts_df.T.astype(int)
        counts_t.index = all_samples
        
        # 创建 DESeq2 数据集
        design_factors = ["batch", "condition"] if use_design_batch else "condition"
        dds = DeseqDataSet(
            counts=counts_t,
            metadata=metadata,
            design_factors=design_factors,
            refit_cooks=True,
            n_cpus=1
        )
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            dds.deseq2()
        
        # 获取归一化计数
        normalized_counts = pd.DataFrame(
            dds.layers['normed_counts'],
            index=all_samples,
            columns=gene_ids
        ).T  # genes x samples
        
        # 使用归一化数据进行后续分析
        analysis_df = normalized_counts
        if use_pycombat:
            _log('pyComBat selected for raw counts: applying it after DESeq2 size-factor normalization and log2 transform for downstream omnibus tests.')
            analysis_df = np.log2(analysis_df + 1)
            analysis_df = apply_pycombat_norm(
                analysis_df,
                batch_info,
                conditions,
                progress_callback=_log
            )
    else:
        # ========== 已归一化数据路径 ==========
        if not is_log2:
            counts_df = np.log2(counts_df + 1)
        analysis_df = counts_df
        if use_pycombat:
            analysis_df = apply_pycombat_norm(
                analysis_df,
                batch_info,
                conditions,
                progress_callback=_log
            )
    
    # ========== Omnibus Test ==========
    _log(f'Running omnibus test: {omnibus_method}...')
    omnibus_stats = []
    omnibus_pvalues = []
    
    for gene in gene_ids:
        groups = []
        for cond_name in condition_names:
            group_samples = conditions[cond_name]
            valid_samples = [s for s in group_samples if s in analysis_df.columns]
            if valid_samples:
                group_values = analysis_df.loc[gene, valid_samples].values.astype(float)
                group_values = group_values[~np.isnan(group_values)]
                if len(group_values) > 0:
                    groups.append(group_values)
        
        try:
            if len(groups) >= 2 and all(len(g) >= 2 for g in groups):
                if omnibus_method == 'anova':
                    stat_val, p_val = stats.f_oneway(*groups)
                elif omnibus_method == 'welch_anova':
                    try:
                        result = stats.alexandergovern(*groups)
                        stat_val, p_val = result.statistic, result.pvalue
                    except Exception:
                        # Fallback to regular ANOVA
                        stat_val, p_val = stats.f_oneway(*groups)
                elif omnibus_method == 'kruskal':
                    stat_val, p_val = stats.kruskal(*groups)
                else:
                    stat_val, p_val = stats.f_oneway(*groups)
                
                if np.isnan(stat_val):
                    stat_val, p_val = 0.0, 1.0
            else:
                stat_val, p_val = 0.0, 1.0
        except Exception:
            stat_val, p_val = 0.0, 1.0
        
        omnibus_stats.append(stat_val)
        omnibus_pvalues.append(p_val)
    
    # Omnibus FDR correction
    _, omnibus_padj, _, _ = multipletests(omnibus_pvalues, method='fdr_bh', is_sorted=False)
    
    # 构建结果 DataFrame
    results_df = pd.DataFrame({'geneid': gene_ids})
    # 保持向后兼容的列名
    results_df['anova_fstat'] = omnibus_stats
    results_df['anova_pvalue'] = omnibus_pvalues
    results_df['anova_padj'] = omnibus_padj
    # 同时添加新的标准列名
    results_df['omnibus_stat'] = omnibus_stats
    results_df['omnibus_pvalue'] = omnibus_pvalues
    results_df['omnibus_padj'] = omnibus_padj
    
    # ========== Post-hoc Test ==========
    if do_posthoc:
        _log(f'Running post-hoc test: {posthoc_method}...')
        
        if posthoc_method == 'tukey':
            _run_posthoc_tukey(results_df, analysis_df, gene_ids, conditions, condition_names, comparison_pairs)
        elif posthoc_method == 'games_howell':
            _run_posthoc_games_howell(results_df, analysis_df, gene_ids, conditions, condition_names, comparison_pairs)
        elif posthoc_method == 'dunn':
            _run_posthoc_dunn(results_df, analysis_df, gene_ids, conditions, condition_names, comparison_pairs)
        elif posthoc_method == 'bonferroni':
            _run_posthoc_bonferroni(results_df, analysis_df, gene_ids, conditions, condition_names, comparison_pairs)
        else:
            # Default: pairwise t-test with BH correction
            _run_posthoc_bonferroni(results_df, analysis_df, gene_ids, conditions, condition_names, comparison_pairs)
    
    # 添加每个条件的平均表达
    for cond_name in condition_names:
        group_samples = [s for s in conditions[cond_name] if s in analysis_df.columns]
        if group_samples:
            results_df[f'{cond_name}_mean'] = analysis_df[group_samples].mean(axis=1).values
    
    return results_df, dds


def _run_posthoc_tukey(results_df, analysis_df, gene_ids, conditions, condition_names, comparison_pairs):
    """Tukey HSD post-hoc test"""
    from statsmodels.stats.multicomp import pairwise_tukeyhsd
    from statsmodels.stats.multitest import multipletests
    import numpy as np
    
    all_pvalues = []
    pair_results = {pair_key: {'log2fc': [], 'pvalue': []} for pair_key in 
                    [f"{a}_vs_{b}" for a, b in comparison_pairs]}
    
    for gene in gene_ids:
        # Collect all values and labels for this gene
        all_values = []
        all_labels = []
        group_means = {}
        for cond_name in condition_names:
            valid_samples = [s for s in conditions[cond_name] if s in analysis_df.columns]
            if valid_samples:
                vals = analysis_df.loc[gene, valid_samples].values.astype(float)
                vals = vals[~np.isnan(vals)]
                all_values.extend(vals)
                all_labels.extend([cond_name] * len(vals))
                group_means[cond_name] = np.mean(vals) if len(vals) > 0 else 0.0
        
        # Run Tukey HSD
        gene_pvals = {}
        if len(set(all_labels)) >= 2 and len(all_values) >= 3:
            try:
                import numpy as _np
                result = pairwise_tukeyhsd(endog=_np.array(all_values), 
                                          groups=_np.array(all_labels), alpha=0.05)
                # Extract p-values for each pair
                for i, (g1, g2, _, pval) in enumerate(
                    zip(result._results_table.data[1:] if hasattr(result, '_results_table') else [],
                        [], [], [])):
                    pass  # fallback below
                # Use reject and pvalues attributes
                group_names_in_result = list(set(all_labels))
                from itertools import combinations as _comb
                result_pairs = list(_comb(sorted(group_names_in_result), 2))
                if hasattr(result, 'pvalues'):
                    for idx_p, (g1, g2) in enumerate(result_pairs):
                        if idx_p < len(result.pvalues):
                            gene_pvals[(g1, g2)] = result.pvalues[idx_p]
                            gene_pvals[(g2, g1)] = result.pvalues[idx_p]
            except Exception:
                pass
        
        for cond_a, cond_b in comparison_pairs:
            pair_key = f"{cond_a}_vs_{cond_b}"
            log2fc = group_means.get(cond_a, 0) - group_means.get(cond_b, 0)
            pair_results[pair_key]['log2fc'].append(log2fc)
            # Try to find the p-value from tukey result
            pval = gene_pvals.get((cond_a, cond_b), gene_pvals.get((cond_b, cond_a), 1.0))
            pair_results[pair_key]['pvalue'].append(pval)
            all_pvalues.append(pval)
    
    # FDR correction across all pairwise p-values
    if all_pvalues:
        valid_mask = np.array([not np.isnan(p) for p in all_pvalues])
        if valid_mask.sum() > 0:
            valid_pvals = np.array(all_pvalues)[valid_mask]
            _, padj_vals, _, _ = multipletests(valid_pvals, method='fdr_bh')
            all_padj = np.full(len(all_pvalues), np.nan)
            all_padj[valid_mask] = padj_vals
        else:
            all_padj = np.full(len(all_pvalues), np.nan)
    else:
        all_padj = np.array([])
    
    # Assign results
    idx = 0
    n_genes = len(gene_ids)
    for pair_key in pair_results:
        results_df[f'{pair_key}_log2fc'] = pair_results[pair_key]['log2fc']
        results_df[f'{pair_key}_pvalue'] = pair_results[pair_key]['pvalue']
        results_df[f'{pair_key}_padj'] = all_padj[idx:idx + n_genes].tolist() if len(all_padj) > 0 else [1.0] * n_genes
        idx += n_genes


def _run_posthoc_games_howell(results_df, analysis_df, gene_ids, conditions, condition_names, comparison_pairs):
    """Games-Howell post-hoc test"""
    import scikit_posthocs as sp
    from statsmodels.stats.multitest import multipletests
    import numpy as np
    import pandas as pd
    
    all_pvalues = []
    pair_results = {f"{a}_vs_{b}": {'log2fc': [], 'pvalue': []} for a, b in comparison_pairs}
    
    for gene in gene_ids:
        # Build dataframe for this gene
        vals_list = []
        groups_list = []
        group_means = {}
        for cond_name in condition_names:
            valid_samples = [s for s in conditions[cond_name] if s in analysis_df.columns]
            if valid_samples:
                vals = analysis_df.loc[gene, valid_samples].values.astype(float)
                vals = vals[~np.isnan(vals)]
                vals_list.extend(vals)
                groups_list.extend([cond_name] * len(vals))
                group_means[cond_name] = np.mean(vals) if len(vals) > 0 else 0.0
        
        gene_pvals = {}
        if len(set(groups_list)) >= 2 and len(vals_list) >= 3:
            try:
                df_gene = pd.DataFrame({'value': vals_list, 'group': groups_list})
                ph_result = sp.posthoc_gameshowell(df_gene, val_col='value', group_col='group')
                for cond_a, cond_b in comparison_pairs:
                    if cond_a in ph_result.index and cond_b in ph_result.columns:
                        gene_pvals[(cond_a, cond_b)] = ph_result.loc[cond_a, cond_b]
                    elif cond_b in ph_result.index and cond_a in ph_result.columns:
                        gene_pvals[(cond_a, cond_b)] = ph_result.loc[cond_b, cond_a]
            except Exception:
                pass
        
        for cond_a, cond_b in comparison_pairs:
            pair_key = f"{cond_a}_vs_{cond_b}"
            log2fc = group_means.get(cond_a, 0) - group_means.get(cond_b, 0)
            pair_results[pair_key]['log2fc'].append(log2fc)
            pval = gene_pvals.get((cond_a, cond_b), 1.0)
            pair_results[pair_key]['pvalue'].append(pval)
            all_pvalues.append(pval)
    
    # FDR correction
    if all_pvalues:
        valid_mask = np.array([not np.isnan(p) for p in all_pvalues])
        if valid_mask.sum() > 0:
            valid_pvals = np.array(all_pvalues)[valid_mask]
            _, padj_vals, _, _ = multipletests(valid_pvals, method='fdr_bh')
            all_padj = np.full(len(all_pvalues), np.nan)
            all_padj[valid_mask] = padj_vals
        else:
            all_padj = np.full(len(all_pvalues), np.nan)
    else:
        all_padj = np.array([])
    
    idx = 0
    n_genes = len(gene_ids)
    for pair_key in pair_results:
        results_df[f'{pair_key}_log2fc'] = pair_results[pair_key]['log2fc']
        results_df[f'{pair_key}_pvalue'] = pair_results[pair_key]['pvalue']
        results_df[f'{pair_key}_padj'] = all_padj[idx:idx + n_genes].tolist() if len(all_padj) > 0 else [1.0] * n_genes
        idx += n_genes


def _run_posthoc_dunn(results_df, analysis_df, gene_ids, conditions, condition_names, comparison_pairs):
    """Dunn's post-hoc test"""
    import scikit_posthocs as sp
    from statsmodels.stats.multitest import multipletests
    import numpy as np
    
    all_pvalues = []
    pair_results = {f"{a}_vs_{b}": {'log2fc': [], 'pvalue': []} for a, b in comparison_pairs}
    
    for gene in gene_ids:
        groups_data = []
        group_means = {}
        for cond_name in condition_names:
            valid_samples = [s for s in conditions[cond_name] if s in analysis_df.columns]
            if valid_samples:
                vals = analysis_df.loc[gene, valid_samples].values.astype(float)
                vals = vals[~np.isnan(vals)]
                groups_data.append(vals)
                group_means[cond_name] = np.mean(vals) if len(vals) > 0 else 0.0
            else:
                groups_data.append(np.array([]))
                group_means[cond_name] = 0.0
        
        gene_pvals = {}
        valid_groups = [g for g in groups_data if len(g) > 0]
        if len(valid_groups) >= 2:
            try:
                ph_result = sp.posthoc_dunn(groups_data, p_adjust='fdr_bh')
                for i, cond_a in enumerate(condition_names):
                    for j, cond_b in enumerate(condition_names):
                        if i < j:
                            gene_pvals[(cond_a, cond_b)] = ph_result.iloc[i, j]
            except Exception:
                pass
        
        for cond_a, cond_b in comparison_pairs:
            pair_key = f"{cond_a}_vs_{cond_b}"
            log2fc = group_means.get(cond_a, 0) - group_means.get(cond_b, 0)
            pair_results[pair_key]['log2fc'].append(log2fc)
            pval = gene_pvals.get((cond_a, cond_b), 1.0)
            pair_results[pair_key]['pvalue'].append(pval)
            all_pvalues.append(pval)
    
    # For Dunn's test, p-values are already adjusted within each gene
    # Apply global FDR across all genes
    if all_pvalues:
        valid_mask = np.array([not np.isnan(p) for p in all_pvalues])
        if valid_mask.sum() > 0:
            valid_pvals = np.array(all_pvalues)[valid_mask]
            _, padj_vals, _, _ = multipletests(valid_pvals, method='fdr_bh')
            all_padj = np.full(len(all_pvalues), np.nan)
            all_padj[valid_mask] = padj_vals
        else:
            all_padj = np.full(len(all_pvalues), np.nan)
    else:
        all_padj = np.array([])
    
    idx = 0
    n_genes = len(gene_ids)
    for pair_key in pair_results:
        results_df[f'{pair_key}_log2fc'] = pair_results[pair_key]['log2fc']
        results_df[f'{pair_key}_pvalue'] = pair_results[pair_key]['pvalue']
        results_df[f'{pair_key}_padj'] = all_padj[idx:idx + n_genes].tolist() if len(all_padj) > 0 else [1.0] * n_genes
        idx += n_genes


def _run_posthoc_bonferroni(results_df, analysis_df, gene_ids, conditions, condition_names, comparison_pairs):
    """Bonferroni-corrected pairwise t-test"""
    from scipy import stats
    import numpy as np
    
    n_comparisons = len(comparison_pairs)
    pair_results = {f"{a}_vs_{b}": {'log2fc': [], 'pvalue': [], 'padj': []} for a, b in comparison_pairs}
    
    for gene in gene_ids:
        group_means = {}
        group_vals = {}
        for cond_name in condition_names:
            valid_samples = [s for s in conditions[cond_name] if s in analysis_df.columns]
            if valid_samples:
                vals = analysis_df.loc[gene, valid_samples].values.astype(float)
                vals = vals[~np.isnan(vals)]
                group_vals[cond_name] = vals
                group_means[cond_name] = np.mean(vals) if len(vals) > 0 else 0.0
            else:
                group_vals[cond_name] = np.array([])
                group_means[cond_name] = 0.0
        
        for cond_a, cond_b in comparison_pairs:
            pair_key = f"{cond_a}_vs_{cond_b}"
            log2fc = group_means.get(cond_a, 0) - group_means.get(cond_b, 0)
            pair_results[pair_key]['log2fc'].append(log2fc)
            
            vals_a = group_vals.get(cond_a, np.array([]))
            vals_b = group_vals.get(cond_b, np.array([]))
            
            if len(vals_a) >= 2 and len(vals_b) >= 2:
                try:
                    _, pval = stats.ttest_ind(vals_a, vals_b)
                    if np.isnan(pval):
                        pval = 1.0
                except Exception:
                    pval = 1.0
            else:
                pval = 1.0
            
            pair_results[pair_key]['pvalue'].append(pval)
            # Bonferroni correction: multiply by number of comparisons
            padj = min(pval * n_comparisons, 1.0)
            pair_results[pair_key]['padj'].append(padj)
    
    for pair_key in pair_results:
        results_df[f'{pair_key}_log2fc'] = pair_results[pair_key]['log2fc']
        results_df[f'{pair_key}_pvalue'] = pair_results[pair_key]['pvalue']
        results_df[f'{pair_key}_padj'] = pair_results[pair_key]['padj']


def generate_condition_config(prefixes, counts, naming_rule='suffix'):#自动生成条件配置
    """
    根据前缀和计数自动生成条件配置
    """
    if len(prefixes) != len(counts):
        raise ValueError("前缀列表和计数列表长度必须相同")
    
    conditions = {}
    for i, prefix in enumerate(prefixes):
        sample_count = counts[i]
        samples = []
        
        for j in range(1, sample_count + 1):
            if naming_rule == 'suffix':
                samples.append(f"{prefix}{j}")
            elif naming_rule == 'prefix':
                samples.append(f"{j}{prefix}")
            else:
                raise ValueError("命名规则必须是'suffix'或'prefix'")
        
        # 使用前缀的小写或修改后的名称作为条件名称
        condition_name = prefix.lower() if len(prefix) <= 2 else f"group_{prefix.lower()}"
        conditions[condition_name] = samples
    
    return conditions




def _format_go_annotation_term(term):
    """Keep the GO ID plus its readable term name when the source provides one."""
    if not isinstance(term, dict):
        return ''
    go_id = str(term.get('id', '') or '').strip()
    go_name = str(term.get('term', term.get('name', '')) or '').strip()
    if go_id and go_name and go_name.lower() not in go_id.lower():
        return f"{go_id} {go_name}"
    return go_id or go_name


def get_gene_go_annotations(ensg_ids, species='human'):#获取基因的GO注释信息
    """
    获取基因的GO注释信息
    
    参数:
    ensg_ids: list - 包含Ensembl基因ID的列表
    species: str - 物种，默认为'human'
    
    返回:
    dict - 基因名与对应GO ID的映射，格式为{gene_symbol: {'CC': [go_ids], 'MF': [go_ids], 'BP': [go_ids]}}
    """
    # 参数验证
    if not isinstance(ensg_ids, list):
        print("错误: ensg_ids参数必须是一个列表")
        return {}
    
    if not ensg_ids:
        print("警告: 提供的基因ID列表为空")
        return {}
    
    try:
       
        
        
        # 初始化mygene
        mg = mygene.MyGeneInfo()
        
        # 查询基因信息，设置适当的参数处理大量基因
        results = mg.querymany(ensg_ids, 
                              scopes='ensembl.gene',
                              fields='go,symbol,name',
                              species=species, 
                              as_dataframe=False,  # 确保返回字典列表
                              max_retries=3,  # 增加重试次数
                              backoff=1,  # 增加退避时间
                              batch_size=50)  # 分批处理
        
        # 初始化返回结果字典
        gene_go_mapping = {}
        
        # 检查results类型
        if not isinstance(results, list):
            print(f"警告: querymany返回的不是列表，而是 {type(results)}")
            print(f"返回值: {results}")
            return gene_go_mapping
        
        # 处理查询结果
        for gene in results:
            # 检查gene类型
            if not isinstance(gene, dict):
                print(f"警告: 结果中的元素不是字典，而是 {type(gene)}")
                print(f"元素值: {gene}")
                continue
            
            # 获取基因symbol
            symbol = gene.get('symbol', gene.get('query', 'unknown'))
            
            # 初始化该基因的GO类别结构
            gene_go_mapping[symbol] = {'CC': [], 'MF': [], 'BP': []}

            if 'go' in gene:
                # 检查go字段类型
                go_info = gene['go']
                if not isinstance(go_info, dict):
                    print(f"警告: 基因 {symbol} 的go字段不是字典，而是 {type(go_info)}")
                    print(f"go字段值: {go_info}")
                    continue
                
                # 生物过程
                if 'BP' in go_info and isinstance(go_info['BP'], list):
                    # 使用集合去除重复的GO ID
                    unique_bp_ids = set()
                    for term in go_info['BP']:
                        if isinstance(term, dict) and 'id' in term:
                            unique_bp_ids.add(_format_go_annotation_term(term))
                    # 将去重后的结果转换回列表并添加到映射中
                    gene_go_mapping[symbol]['BP'] = list(unique_bp_ids)
                else:
                    gene_go_mapping[symbol]['BP'] = []
                
                # 分子功能
                if 'MF' in go_info and isinstance(go_info['MF'], list):
                    # 使用集合去除重复的GO ID
                    unique_mf_ids = set()
                    for term in go_info['MF']:
                        if isinstance(term, dict) and 'id' in term:
                            unique_mf_ids.add(_format_go_annotation_term(term))
                    # 将去重后的结果转换回列表并添加到映射中
                    gene_go_mapping[symbol]['MF'] = list(unique_mf_ids)
                else:
                    gene_go_mapping[symbol]['MF'] = []
                
                # 细胞组分
                if 'CC' in go_info and isinstance(go_info['CC'], list):
                    # 使用集合去除重复的GO ID
                    unique_cc_ids = set()
                    for term in go_info['CC']:
                        if isinstance(term, dict) and 'id' in term:
                            unique_cc_ids.add(_format_go_annotation_term(term))
                    # 将去重后的结果转换回列表并添加到映射中
                    gene_go_mapping[symbol]['CC'] = list(unique_cc_ids)
                else:
                    gene_go_mapping[symbol]['CC'] = []
            else:
                # 确保即使没有GO信息，也有完整的结构
                gene_go_mapping[symbol]['CC'] = []
                gene_go_mapping[symbol]['MF'] = []
                gene_go_mapping[symbol]['BP'] = []

        print(f"GO注释查询完成！总共处理了 {len(gene_go_mapping)} 个基因")
        return gene_go_mapping
        
    except Exception as e:
        print(f"获取基因GO注释信息时出错: {str(e)}")
        import traceback
        traceback.print_exc()
        return {}

# 示例用法

    
def read_kegg_parsed_file(file_path):#正确读取hsa00001_parsed.txt.gz文件并按cd分类
    """
    读取hsa00001_parsed.txt.gz文件，将数据分为C类和D类元素
    
    参数:
    ----------
    file_path : str
        文件路径
    
    返回:
    -------
    tuple of DataFrames and list
        返回c类表、d类表和c_d_counts列表
    """
    print(f"正在读取文件: {file_path}")
    
    # 初始化数据结构
    c_data = []  # 存储C类数据
    d_data = []  # 存储D类数据
    current_c_index = -1  # 当前C类的索引
    c_d_counts = []  # 记录每个C类包含的D数量
    
    try:
        with gzip.open(file_path, 'rt', encoding='utf-8') as f:
            for line_num, line in enumerate(f, start=1):
                # 去除行首尾空白字符
                line = line.strip()
                
                # 跳过空行和注释行
                if not line or line.startswith('#'):
                    continue
                
                # 分割行数据（使用制表符分隔）
                parts = line.split('\t')
                
                # 确保数据格式正确（至少包含3列）
                if len(parts) < 3:
                    print(f"警告: 第{line_num}行格式不正确，跳过该行: {line}")
                    continue
                
                # 提取id、name、type
                kegg_id = parts[0].strip()
                name = parts[1].strip()  # 完整的通路名/基因名
                entry_type = parts[2].strip().upper()  # 转换为大写以确保一致性
                
                # 根据type判断是C类还是D类
                if entry_type == 'C':
                    # 记录新的C类数据
                    c_data.append([kegg_id, name, entry_type])
                    current_c_index += 1
                    c_d_counts.append(0)  # 初始化当前C类的D数量为0
                    print(f"找到C类条目: {kegg_id} - {name}")
                elif entry_type == 'D':
                    # 添加到D类数据
                    d_data.append([kegg_id, name, entry_type])
                    # 更新当前C类的D数量（如果有对应的C类）
                    if current_c_index >= 0:
                        c_d_counts[current_c_index] += 1
                        print(f"  找到D类条目: {kegg_id} - {name} (属于C类: {c_data[current_c_index][0]})")
        
        print(f"文件读取完成！共读取 {len(c_data)} 个C类，{len(d_data)} 个D类元素")
        
        # 创建C类DataFrame
        if c_data:
            c_df = pd.DataFrame(c_data, columns=['id', 'name', 'type'])
            # 添加d_count列
            c_df['d_count'] = c_d_counts
        else:
            c_df = pd.DataFrame(columns=['id', 'name', 'type', 'd_count'])
        
        # 创建D类DataFrame
        if d_data:
            d_df = pd.DataFrame(d_data, columns=['id', 'name', 'type'])
        else:
            d_df = pd.DataFrame(columns=['id', 'name', 'type'])
        
        # 添加每个D类条目所属的C类索引
        if d_data and c_data:
            # 为每个D类条目标记它属于哪个C类（通过索引）
            d_class_indices = []
            current_c_idx = -1
            
            for i, (kegg_id, name, entry_type) in enumerate(c_data + d_data):
                if entry_type == 'C':
                    current_c_idx += 1
                else:  # D类
                    d_class_indices.append(current_c_idx)
            
            # 确保d_class_indices的长度与d_data相同
            if len(d_class_indices) == len(d_data):
                d_df['c_class_index'] = d_class_indices
        
        return c_df, d_df,c_d_counts
    
    except FileNotFoundError:
        print(f"错误: 找不到文件 '{file_path}'")
        return pd.DataFrame(), pd.DataFrame(), []
    except Exception as e:
        print(f"读取文件时发生错误: {e}")
        return pd.DataFrame(), pd.DataFrame(), []


def analyze_gene_pathways(ensg_ids, species='human'):
    """
    分析基因的通路信息，将相同通路的基因归类
    
    参数:
    ensg_ids: list - 包含Ensembl基因ID的列表
    species: str - 物种，默认为'human'
    
    返回:
    tuple - (pathway_genes_map, gene_pathways_map)
            pathway_genes_map: dict - 通路到基因的映射，格式为{pathway_id: [gene_symbols]}
            gene_pathways_map: dict - 基因到通路的映射，格式为{gene_symbol: [pathway_ids]}
    """
    try:
        # 参数验证
        if not isinstance(ensg_ids, list):
            print(f"错误: ensg_ids参数必须是列表，而不是 {type(ensg_ids)}")
            return {}, {}
        
        print(f"开始分析 {len(ensg_ids)} 个基因的通路信息...")
        print(f"输入的基因ID列表: {ensg_ids}")
        
        # 调用get_gene_go_annotations获取基因GO注释
        gene_go_annotations = get_gene_go_annotations(ensg_ids, species)
        
        # 检查返回值类型
        if not isinstance(gene_go_annotations, dict):
            print(f"警告: get_gene_go_annotations返回的不是字典，而是 {type(gene_go_annotations)}")
            return {}, {}
        
        print(f"get_gene_go_annotations返回结果类型: {type(gene_go_annotations)}")

        # 初始化通路到基因的映射和基因到通路的映射
        pathway_genes_map = {}
        gene_pathways_map = {}
        
        # 遍历所有基因的GO注释
        print("开始遍历基因GO注释...")
        for gene_symbol, go_categories in gene_go_annotations.items():
            # 检查go_categories类型
            if not isinstance(go_categories, dict):
                print(f"警告: 基因 {gene_symbol} 的go_categories不是字典，而是 {type(go_categories)}")
                continue
            
            gene_pathways = []
            
            # 遍历所有GO类别（CC、MF、BP）
            for category_name, go_ids in go_categories.items():
                # 检查go_ids类型
                if not isinstance(go_ids, list):
                    print(f"警告: 基因 {gene_symbol} 的 {category_name} 不是列表，而是 {type(go_ids)}")
                    continue
                
                # 处理每个GO ID
                for go_id in go_ids:
                    # 检查go_id类型
                    if not isinstance(go_id, str):
                        print(f"警告: GO ID不是字符串，而是 {type(go_id)}")
                        continue
                    
                    # 将GO ID作为通路ID，添加类别前缀（如 "BP:GO:0006281"）
                    pathway_id = f"{category_name}:{go_id}"
                    
                    # 更新通路到基因的映射
                    if pathway_id not in pathway_genes_map:
                        pathway_genes_map[pathway_id] = []
                    if gene_symbol not in pathway_genes_map[pathway_id]:
                        pathway_genes_map[pathway_id].append(gene_symbol)
                    
                    # 记录该基因参与的通路
                    if pathway_id not in gene_pathways:
                        gene_pathways.append(pathway_id)
                
                # 更新基因到通路的映射
                gene_pathways_map[gene_symbol] = gene_pathways
                
        print(f"通路分析完成！总共发现 {len(pathway_genes_map)} 个不同的通路")
        return pathway_genes_map, gene_pathways_map
        
    except Exception as e:
        print(f"基因通路分析出错: {str(e)}")
        print("请检查基因ID列表和网络连接")
        import traceback
        traceback.print_exc()
        return {}, {}

def read_kegg_txt_file(file_path):#读取KEGG.txt文件，按通路和基因分类
    """
    读取KEGG.txt文件，将数据按通路和基因分类
    
    参数:
    ----------
    file_path : str
        文件路径
    
    返回:
    -------
    tuple
        返回通路到基因的映射、基因到通路的映射和通路基因计数
        (pathway_genes_map, gene_pathways_map, pathway_counts)
    """
    print(f"正在读取文件: {file_path}")
    
    # 初始化数据结构
    pathway_genes_map = {}  # 通路到基因的映射
    gene_pathways_map = {}  # 基因到通路的映射
    pathway_counts = []      # 每个通路的基因计数
    
    try:
        with open(file_path, 'r', encoding='utf-8') as f:
            lines = f.readlines()
        
        print(f"文件读取完成！共读取 {len(lines)} 行数据")
        
        # 处理每一行数据
        current_pathway = None
        for i, line in enumerate(lines):
            line = line.strip()
            
            # 跳过空行
            if not line:
                continue
            
            # 奇数行是通路名
            if i % 2 == 0:
                current_pathway = line
                pathway_genes_map[current_pathway] = []
                print(f"找到通路: {current_pathway}")
            # 偶数行是基因名
            else:
                if current_pathway:
                    # 分割基因名
                    genes = line.split()
                    pathway_genes_map[current_pathway] = genes
                    pathway_counts.append(len(genes))
                    print(f"  找到 {len(genes)} 个基因")
                    
                    # 构建基因到通路的映射
                    for gene in genes:
                        if gene not in gene_pathways_map:
                            gene_pathways_map[gene] = []
                        if current_pathway not in gene_pathways_map[gene]:
                            gene_pathways_map[gene].append(current_pathway)
        
        print(f"文件解析完成！共找到 {len(pathway_genes_map)} 个通路")
        return pathway_genes_map, gene_pathways_map, pathway_counts
    
    except FileNotFoundError:
        print(f"错误: 找不到文件 '{file_path}'")
        return {}, {}, []
    except Exception as e:
        print(f"读取文件时发生错误: {e}")
        return {}, {}, []

def read_kegg_keg_file(file_path, output_txt_path=None):
    """
    解析 KEGG .keg 原始格式文件（如 mmu00001.keg），提取通路和基因信息。
    
    .keg 文件格式说明：
    - A 行：一级分类（如 Metabolism）
    - B 行：二级分类（如 Carbohydrate metabolism）
    - C 行：通路（如 00010 Glycolysis / Gluconeogenesis [PATH:mmu00010]）
    - D 行：基因（如 15275 Hk1; hexokinase-1 isoform HK1\tK00844 ...）
    - 以 #、%、!、+ 开头的行为注释/元数据行，跳过
    
    参数:
    ----------
    file_path : str
        .keg 文件路径
    output_txt_path : str, optional
        如果提供，将解析结果保存为 KEGG.txt 简化格式
    
    返回:
    -------
    tuple
        (pathway_genes_map, gene_pathways_map, pathway_counts)
        - pathway_genes_map: dict - {pathway_key: [gene_symbols]}
          pathway_key 格式为 "00010 Glycolysis / Gluconeogenesis"
        - gene_pathways_map: dict - {gene_symbol: [pathway_keys]}
        - pathway_counts: list - 每个通路的基因计数
    """
    import re
    
    print(f"正在解析 .keg 文件: {file_path}")
    
    # 初始化数据结构
    pathway_genes_map = {}  # 通路到基因的映射
    gene_pathways_map = {}  # 基因到通路的映射
    pathway_counts = []      # 每个通路的基因计数
    
    current_pathway_key = None  # 当前通路的 key（如 "00010 Glycolysis / Gluconeogenesis"）
    
    # 用于从C行提取通路ID和名称的正则
    # C行格式: "C    00010 Glycolysis / Gluconeogenesis [PATH:mmu00010]"
    # 需要提取: ID=00010, Name="Glycolysis / Gluconeogenesis"
    c_line_pattern = re.compile(r'^C\s+(\d{5})\s+(.+?)\s*(?:\[PATH:[^\]]+\])?\s*$')
    
    # 用于从D行提取基因符号的正则
    # D行格式: "D      15275 Hk1; hexokinase-1 isoform HK1\tK00844 ..."
    # 需要提取: Symbol="Hk1"
    d_line_pattern = re.compile(r'^D\s+\d+\s+(\S+);')
    
    try:
        with open(file_path, 'r', encoding='utf-8') as f:
            for line_num, line in enumerate(f, start=1):
                # 去除行尾换行符，但保留行内空格（重要！）
                line = line.rstrip('\n').rstrip('\r')
                
                # 跳过空行
                if not line.strip():
                    continue
                
                # 跳过注释/元数据行
                first_char = line.lstrip()[0] if line.strip() else ''
                if first_char in ('#', '%', '!', '+'):
                    continue
                
                # 判断行类型（A/B/C/D）
                if line.startswith('A'):
                    # A行：一级分类，不需要处理
                    continue
                elif line.startswith('B'):
                    # B行：二级分类或空的B行分隔符，不需要处理
                    continue
                elif line.startswith('C'):
                    # C行：通路
                    match = c_line_pattern.match(line)
                    if match:
                        pathway_id = match.group(1)  # 如 "00010"
                        pathway_name = match.group(2).strip()  # 如 "Glycolysis / Gluconeogenesis"（保留中间空格）
                        current_pathway_key = f"{pathway_id} {pathway_name}"
                        
                        # 初始化该通路的基因列表
                        if current_pathway_key not in pathway_genes_map:
                            pathway_genes_map[current_pathway_key] = []
                    else:
                        # C行格式不匹配，尝试更宽松的解析
                        # 去掉开头的 "C" 和空格
                        c_content = line[1:].strip()
                        # 尝试提取前5位数字作为ID
                        id_match = re.match(r'(\d{5})\s+(.+?)\s*(?:\[PATH:[^\]]+\])?\s*$', c_content)
                        if id_match:
                            pathway_id = id_match.group(1)
                            pathway_name = id_match.group(2).strip()
                            current_pathway_key = f"{pathway_id} {pathway_name}"
                            if current_pathway_key not in pathway_genes_map:
                                pathway_genes_map[current_pathway_key] = []
                        else:
                            current_pathway_key = None
                
                elif line.startswith('D'):
                    # D行：基因
                    if current_pathway_key is None:
                        continue
                    
                    match = d_line_pattern.match(line)
                    if match:
                        gene_symbol = match.group(1)  # 如 "Hk1"
                        
                        # 添加基因到当前通路
                        if gene_symbol not in pathway_genes_map[current_pathway_key]:
                            pathway_genes_map[current_pathway_key].append(gene_symbol)
                        
                        # 添加通路到基因的反向映射
                        if gene_symbol not in gene_pathways_map:
                            gene_pathways_map[gene_symbol] = []
                        if current_pathway_key not in gene_pathways_map[gene_symbol]:
                            gene_pathways_map[gene_symbol].append(current_pathway_key)
                    else:
                        # 尝试更宽松的D行解析（处理没有分号的情况）
                        d_content = line[1:].strip()
                        # 格式可能是 "15275 Hk1; description" 或 "15275 Hk1\tdescription"
                        parts = d_content.split()
                        if len(parts) >= 2:
                            # 第一个是数字ID，第二个可能包含分号
                            potential_symbol = parts[1].rstrip(';')
                            if potential_symbol and not potential_symbol.isdigit():
                                gene_symbol = potential_symbol
                                
                                if gene_symbol not in pathway_genes_map[current_pathway_key]:
                                    pathway_genes_map[current_pathway_key].append(gene_symbol)
                                
                                if gene_symbol not in gene_pathways_map:
                                    gene_pathways_map[gene_symbol] = []
                                if current_pathway_key not in gene_pathways_map[gene_symbol]:
                                    gene_pathways_map[gene_symbol].append(current_pathway_key)
        
        # 计算每个通路的基因数量
        pathway_counts = [len(genes) for genes in pathway_genes_map.values()]
        
        print(f".keg 文件解析完成！")
        print(f"  共找到 {len(pathway_genes_map)} 个通路")
        print(f"  共找到 {len(gene_pathways_map)} 个不同基因")
        print(f"  通路基因数范围: {min(pathway_counts) if pathway_counts else 0} - {max(pathway_counts) if pathway_counts else 0}")
        
        # 如果指定了输出路径，保存为 KEGG.txt 简化格式
        if output_txt_path:
            try:
                with open(output_txt_path, 'w', encoding='utf-8') as f_out:
                    for pathway_key, genes in pathway_genes_map.items():
                        if genes:  # 只保存有基因的通路
                            f_out.write(f"{pathway_key}\n")
                            f_out.write(' '.join(genes) + '\n')
                print(f"已保存简化格式文件: {output_txt_path}")
            except Exception as e:
                print(f"保存简化格式文件时出错: {e}")
        
        return pathway_genes_map, gene_pathways_map, pathway_counts
    
    except FileNotFoundError:
        print(f"错误: 找不到文件 '{file_path}'")
        return {}, {}, []
    except Exception as e:
        print(f"解析 .keg 文件时发生错误: {e}")
        import traceback
        traceback.print_exc()
        return {}, {}, []


if __name__ == '__main__':
    
    a,b=analyze_gene_pathways(['ENSG00000135541', 'ENSG00000132604','ENSG00000159261'])
    print(a,b)
        
