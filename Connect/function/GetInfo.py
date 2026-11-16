import pandas as pd

try:
    from Connect.agent.cache_policy import cache_reads_allowed, cache_writes_allowed
except ImportError:
    from agent.cache_policy import cache_reads_allowed, cache_writes_allowed

import numpy as np
import mygene
import gzip
import sys
import os
import tempfile
import contextlib
import io
import hashlib
from collections import OrderedDict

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

try:
    from agent.precision_inference import PrecisionDeseqDataSet as DeseqDataSet, PrecisionDeseqStats as DeseqStats
except ImportError:
    from Connect.agent.precision_inference import PrecisionDeseqDataSet as DeseqDataSet, PrecisionDeseqStats as DeseqStats
try:
    from function.matrix_io import validate_feature_identifiers
except ImportError:
    try:
        from Connect.function.matrix_io import validate_feature_identifiers
    except ImportError:
        from matrix_io import validate_feature_identifiers
try:
    from function.deseq2_shrinkage import (
        LFC_SHRINKAGE_NONE,
        apply_deseq2_lfc_shrinkage,
    )
except ImportError:
    try:
        from Connect.function.deseq2_shrinkage import (
            LFC_SHRINKAGE_NONE,
            apply_deseq2_lfc_shrinkage,
        )
    except ImportError:
        from deseq2_shrinkage import (
            LFC_SHRINKAGE_NONE,
            apply_deseq2_lfc_shrinkage,
        )
#成功版本
# 检查是否是PyInstaller打包的frozen应用
_IS_FROZEN = getattr(sys, 'frozen', False)

# Repeated contrasts from the same multi-level DESeq2 design should reuse the
# fitted dispersion/size-factor model.  Keep a small in-process LRU cache so a
# tissue-wide control/1w/2w/4w/8w fit is shared by its four contrast calls
# without retaining an unbounded number of large DeseqDataSet objects.
_DESEQ2_MODEL_CACHE = OrderedDict()
_DESEQ2_MODEL_CACHE_MAX = 4


def _deseq2_model_fingerprint(counts, metadata, design_formula):
    digest = hashlib.sha256()
    digest.update(str(design_formula).encode('utf-8'))
    digest.update(repr(list(counts.index)).encode('utf-8'))
    digest.update(repr(list(counts.columns)).encode('utf-8'))
    digest.update(pd.util.hash_pandas_object(counts, index=True).values.tobytes())
    metadata_for_hash = metadata.copy()
    for column in metadata_for_hash.columns:
        metadata_for_hash[column] = metadata_for_hash[column].astype(str)
    digest.update(repr(list(metadata_for_hash.columns)).encode('utf-8'))
    digest.update(pd.util.hash_pandas_object(metadata_for_hash, index=True).values.tobytes())
    return digest.hexdigest()


def _get_cached_deseq2_model(model_cache_key, fingerprint):
    if not cache_reads_allowed("gui_deseq_model") or not model_cache_key:
        return None
    key = (str(model_cache_key), str(fingerprint))
    cached = _DESEQ2_MODEL_CACHE.get(key)
    if cached is not None:
        _DESEQ2_MODEL_CACHE.move_to_end(key)
    return cached


def _put_cached_deseq2_model(model_cache_key, fingerprint, dds):
    if not cache_writes_allowed("gui_deseq_model") or not model_cache_key:
        return
    key = (str(model_cache_key), str(fingerprint))
    _DESEQ2_MODEL_CACHE[key] = dds
    _DESEQ2_MODEL_CACHE.move_to_end(key)
    while len(_DESEQ2_MODEL_CACHE) > _DESEQ2_MODEL_CACHE_MAX:
        _DESEQ2_MODEL_CACHE.popitem(last=False)


def _extract_deseq2_normalized_counts(dds, counts_data):
    """Return PyDESeq2 normalized counts aligned as features x samples."""
    sample_names = [str(value) for value in counts_data.columns]
    feature_names = [str(value) for value in counts_data.index]
    dds_sample_names = [str(value) for value in dds.obs_names]
    dds_feature_names = [str(value) for value in dds.var_names]

    layers = getattr(dds, 'layers', None)
    if layers is not None and 'normed_counts' in layers:
        normed_values = layers['normed_counts']
        if hasattr(normed_values, 'toarray'):
            normed_values = normed_values.toarray()
        normed_values = np.asarray(normed_values, dtype=float)
        expected_shape = (len(dds_sample_names), len(dds_feature_names))
        if normed_values.shape != expected_shape:
            raise RuntimeError(
                'PyDESeq2 normed_counts has an unexpected shape: '
                f'{normed_values.shape}, expected {expected_shape}.'
            )
        normalized_counts = pd.DataFrame(
            normed_values,
            index=dds_sample_names,
            columns=dds_feature_names,
        ).T
    else:
        # Compatibility path for PyDESeq2 releases that expose size factors
        # without retaining the normalized-count layer.
        obs = getattr(dds, 'obs', None)
        if obs is None or 'size_factors' not in obs:
            raise RuntimeError(
                'PyDESeq2 did not expose normed_counts or size_factors; '
                'normalized counts cannot be exported safely.'
            )
        size_factors = pd.Series(
            pd.to_numeric(obs['size_factors'], errors='coerce').to_numpy(dtype=float),
            index=dds_sample_names,
        )
        aligned_size_factors = size_factors.reindex(sample_names)
        if (
            aligned_size_factors.isna().any()
            or (~np.isfinite(aligned_size_factors.to_numpy(dtype=float))).any()
            or (aligned_size_factors <= 0).any()
        ):
            raise RuntimeError(
                'PyDESeq2 size_factors are missing, non-finite, or non-positive; '
                'normalized counts cannot be exported safely.'
            )
        numeric_counts = counts_data.apply(pd.to_numeric, errors='coerce').copy()
        numeric_counts.index = feature_names
        numeric_counts.columns = sample_names
        normalized_counts = numeric_counts.div(aligned_size_factors, axis='columns')

    missing_samples = sorted(set(sample_names) - set(normalized_counts.columns))
    missing_features = sorted(set(feature_names) - set(normalized_counts.index))
    if missing_samples or missing_features:
        raise RuntimeError(
            'PyDESeq2 normalized counts are not aligned with the analysis matrix '
            f'(missing samples={missing_samples[:5]}, '
            f'missing features={missing_features[:5]}).'
        )

    normalized_counts = normalized_counts.reindex(
        index=feature_names,
        columns=sample_names,
    )
    if not np.isfinite(normalized_counts.to_numpy(dtype=float)).all():
        raise RuntimeError(
            'PyDESeq2 normalized counts contain non-finite values and cannot be exported.'
        )
    normalized_counts.index = counts_data.index
    normalized_counts.columns = counts_data.columns
    return normalized_counts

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

def GetPValue(data, conditions=None, contrast=None, batch_info=None,
              p_adjust_method='BH', covariate_metadata=None,
              continuous_covariates=None, categorical_covariates=None,
              covariate_sample_column=None,
              standardize_covariates=True, min_total_count=10,
              min_nonzero_samples=None,
              model_cache_key=None,
              lfc_shrinkage=LFC_SHRINKAGE_NONE,
              lfc_shrinkage_adapt=True,
              lfc_shrinkage_coefficient=None,
              deseq2_engine='pydeseq2', rscript_path=None,
              deseq2_alpha=0.05):#计算p值，排序并返回结果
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
    lfc_shrinkage : str, optional
        ``none``（默认）或 ``pydeseq2_adaptive_map``。启用时仅收缩
        log2FC/lfcSE；Wald stat、pvalue 和 padj 始终保留未收缩结果。
    lfc_shrinkage_adapt : bool, optional
        是否由拟合的 LFC 自适应估计重尾先验尺度，默认 True。
    deseq2_engine : str, optional
        pydeseq2（默认）或 r。r 通过 Rscript 调用 Bioconductor DESeq2，
        保留原生独立过滤后的 BH/BY padj，目前仅支持未收缩 Wald 结果。
    rscript_path : str, optional
        Rscript 可执行文件；省略时按 G2D_RSCRIPT、R_HOME、PATH 自动查找。
    deseq2_alpha : float, optional
        R DESeq2 独立过滤使用的 alpha，默认 0.05。
    """
    deseq2_engine = str(deseq2_engine).strip().lower()
    if deseq2_engine not in ('pydeseq2', 'r'):
        raise ValueError('deseq2_engine must be pydeseq2 or r.')
    if deseq2_engine == 'r' and str(lfc_shrinkage or 'none').lower() != 'none':
        raise ValueError('R DESeq2 currently supports lfc_shrinkage="none"; PyDESeq2 shrinkage cannot be applied to an R fit.')
    engine_label = 'R DESeq2' if deseq2_engine == 'r' else 'PyDESeq2'
    r_result = None
    # 如果没有提供条件，使用默认设置
    validate_feature_identifiers(data.index, data.index.name or 'GeneID')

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
    missing_row_mask = (counts_data == -1).any(axis=1)
    if missing_row_mask.any():
        counts_data = counts_data.loc[~missing_row_mask]
        filtered_count = int(missing_row_mask.sum())
        print(f"GetPValue: Filtered out {filtered_count} genes with missing data (-1). Remaining: {len(counts_data)}")
    
    if deseq2_engine == 'r':
        values = counts_data.apply(pd.to_numeric, errors='coerce').to_numpy(dtype=float)
        if (not np.isfinite(values).all() or (values < 0).any()
                or not np.equal(values, np.floor(values)).all()):
            raise ValueError('R DESeq2 requires finite, non-negative integer raw counts; normalized/log2 data and missing values are not accepted.')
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
    
    try:
        from function.covariate_design import prepare_covariates, build_linear_design, covariate_formula
    except ImportError:
        from Connect.function.covariate_design import prepare_covariates, build_linear_design, covariate_formula
    prepared_covariates = prepare_covariates(
        covariate_metadata,
        samples,
        continuous_covariates=continuous_covariates,
        categorical_covariates=categorical_covariates,
        sample_column=covariate_sample_column,
        standardize=standardize_covariates,
        batch_info=batch_info,
    )
    for column in prepared_covariates.metadata.columns:
        sample_info[column] = prepared_covariates.metadata[column]
    design_formula = covariate_formula(prepared_covariates)
    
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

    design_diagnostics = build_linear_design(
        prepared_covariates,
        sample_conditions,
        reference_group=contrast[2],
    ).report

    # Sparse genes can make PyDESeq2's gene-wise weighted design singular,
    # especially when a stratified model contains several covariates. Require
    # enough observed counts to estimate every design coefficient and retain
    # a conventional minimum total count before dispersion fitting.
    requested_min_total = max(0, int(min_total_count or 0))
    if min_nonzero_samples in (None, ''):
        required_nonzero = max(2, int(design_diagnostics['design_rank']))
    else:
        required_nonzero = max(1, int(min_nonzero_samples))
    numeric_counts = counts_data.apply(pd.to_numeric, errors='coerce').fillna(0)
    prefilter_mask = (
        (numeric_counts.sum(axis=1) >= requested_min_total) &
        ((numeric_counts > 0).sum(axis=1) >= required_nonzero)
    )
    input_feature_count = len(counts_data)
    counts_data = counts_data.loc[prefilter_mask]
    if counts_data.empty:
        raise ValueError(
            'DESeq2 prefilter removed every feature; lower min_total_count or '
            'min_nonzero_samples after reviewing the count matrix.'
        )
    gene_ids = counts_data.index.values
    counts_data_t = counts_data.T
    print(
        'GetPValue: DESeq2 prefilter retained '
        f'{len(counts_data)}/{input_feature_count} features '
        f'(min_total_count={requested_min_total}, '
        f'min_nonzero_samples={required_nonzero}).'
    )
    
    # 创建参考水平
    sample_info['condition'] = pd.Categorical(
        sample_info['condition'],
        categories=[contrast[2]] + [
            value for value in pd.unique(sample_info['condition']) if value != contrast[2]
        ],
    )
    
    model_fingerprint = _deseq2_model_fingerprint(
        counts_data_t, sample_info, design_formula
    )
    if deseq2_engine == 'r':
        try:
            from function.r_deseq2 import run_r_deseq2
        except ImportError:
            from Connect.function.r_deseq2 import run_r_deseq2
        r_result = run_r_deseq2(
            counts_data, sample_info, design_formula, contrast,
            p_adjust_method=p_adjust_method, rscript_path=rscript_path,
            cache_key=(str(model_cache_key) + '|' + model_fingerprint) if model_cache_key else None,
            alpha=deseq2_alpha,
        )
        results = r_result['results'].copy()
        normalized_counts = r_result['normalized_counts']
        model_cache_status = r_result['runtime']['cache_status'] if model_cache_key else 'disabled'
        shrunk_results = None
        shrinkage = {'method': 'none', 'coefficient': '', 'adapt': False,
                     'converged': pd.Series(pd.NA, index=results.index, dtype='boolean')}
        adjustment_diagnostics = {'method': str(p_adjust_method).upper()}
    else:
        dds = _get_cached_deseq2_model(model_cache_key, model_fingerprint)
        if dds is None:
            # 创建DeseqDataSet对象。在PyInstaller打包的应用中禁用多进程，
            # 以避免弹出多个窗口。
            dds = DeseqDataSet(
                counts=counts_data_t,
                metadata=sample_info,
                design=design_formula,
                n_cpus=1
            )

            # 一个 model_cache_key 对应一次完整多水平拟合；后续 contrast
            # 只运行 DeseqStats，不重新估计 size factor 或 dispersion。
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                dds.deseq2()
            _put_cached_deseq2_model(model_cache_key, model_fingerprint, dds)
            model_cache_status = 'miss' if model_cache_key else 'disabled'
        else:
            model_cache_status = 'hit'

        # 执行统计分析
        stat_res = DeseqStats(dds, contrast=contrast, n_cpus=1)
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            stat_res.summary()

        # Preserve the unshrunk Wald result for inference, then optionally apply
        # PyDESeq2's heavy-tailed adaptive MAP prior to the requested coefficient.
        # lfc_shrink() leaves p-values unchanged by design; all exported p-values,
        # adjusted p-values, and Wald statistics below come from the raw fit.
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            shrinkage = apply_deseq2_lfc_shrinkage(
                stat_res,
                factor=str(contrast[0]),
                numerator=str(contrast[1]),
                denominator=str(contrast[2]),
                method=lfc_shrinkage,
                adapt=bool(lfc_shrinkage_adapt),
                requested_coefficient=lfc_shrinkage_coefficient,
            )
    
        # 获取结果。PyDESeq2 提供原始 p 值和默认 BH padj；这里保留 BH
        # 兼容性，并允许用户选择纯 Python 的 BY 校正。
        results = shrinkage['raw_results'].copy()
        shrunk_results = shrinkage['shrunk_results']
        try:
            from Connect.function.advanced_statistics import adjust_pvalues
        except ImportError:
            try:
                from function.advanced_statistics import adjust_pvalues
            except ImportError:
                from advanced_statistics import adjust_pvalues
        results['padj'], adjustment_diagnostics = adjust_pvalues(
            results['pvalue'].to_numpy(), method=p_adjust_method
        )
    
    # 确保results的索引与基因ID正确对应
    # 只有当results的长度与gene_ids匹配时才替换索引
    if len(results) == len(gene_ids):
        results.index = gene_ids
    else:
        # 如果长度不匹配，添加警告但继续处理
        import warnings
        warnings.warn(f"结果数量({len(results)})与基因ID数量({len(gene_ids)})不匹配")
    if shrunk_results is not None:
        shrunk_results = shrunk_results.copy()
        if len(shrunk_results) == len(gene_ids):
            shrunk_results.index = gene_ids
        else:
            raise RuntimeError(
                'Shrunk DESeq2 result count does not match the raw Wald result: '
                f'{len(shrunk_results)} vs {len(gene_ids)}.'
            )
    shrink_converged = shrinkage['converged'].copy()
    if len(shrink_converged) == len(gene_ids):
        shrink_converged.index = gene_ids
    
    # 现在对结果进行排序，这样索引（基因ID）会与数据一起排序
    results_sorted = results.sort_values('padj', ascending=True)
    
    # Export the exact normalized-count matrix produced by the fitted PyDESeq2
    # model. PyDESeq2 0.5 stores it in ``layers['normed_counts']`` and stores
    # size factors in ``obs['size_factors']``; it does not expose the legacy
    # ``dds.size_factors``/``dds.sizeFactors()`` attributes.
    if deseq2_engine != 'r':
        normalized_counts = _extract_deseq2_normalized_counts(dds, counts_data)
    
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
    
    # PyDESeq2's canonical effect size is the negative-binomial GLM/Wald
    # coefficient named ``log2FoldChange``.  Never replace or backfill it with
    # a ratio of normalized group means: those quantities differ whenever the
    # fitted model includes dispersion, covariates, or unbalanced samples.
    if 'log2FoldChange' not in results_sorted.columns:
        raise RuntimeError(
            f'{engine_label} did not return log2FoldChange; the standard model log2FC '
            'cannot be produced safely.'
        )
    model_columns = [
        column for column in ('baseMean', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj')
        if column in results_sorted.columns
    ]
    AllendSel = results_sorted[model_columns].copy()
    AllendSel['geneid'] = AllendSel.index
    AllendSel['p_adjust_method'] = adjustment_diagnostics['method']
    engine_name = 'r_deseq2' if deseq2_engine == 'r' else 'pydeseq2'
    AllendSel['analysis_method'] = engine_name + ('_covariate' if prepared_covariates.terms else '')
    AllendSel['analysis_engine'] = engine_name
    if r_result is not None:
        for key in ('engine_version', 'r_version', 'rscript_path', 'independent_filtering', 'alpha'):
            AllendSel['deseq2_' + key] = r_result['runtime'][key]
        for key in ('fit_policy', 'dispersion_fit_type', 'locfit_maxk_used', 'locfit_capacity_retries'):
            AllendSel['deseq2_' + key] = r_result['runtime'].get(key)
        AllendSel.attrs['r_deseq2_runtime'] = r_result['runtime']
    AllendSel['model_formula'] = design_formula
    AllendSel['design_rank'] = design_diagnostics['design_rank']
    AllendSel['residual_df'] = design_diagnostics['residual_df']
    AllendSel['prefilter_min_total_count'] = requested_min_total
    AllendSel['prefilter_min_nonzero_samples'] = required_nonzero
    AllendSel['prefilter_input_features'] = input_feature_count
    AllendSel['prefilter_tested_features'] = len(counts_data)
    AllendSel['deseq2_fit_group_count'] = len(conditions)
    AllendSel['deseq2_fit_groups'] = '|'.join(map(str, conditions.keys()))
    AllendSel['deseq2_joint_model'] = bool(len(conditions) > 2)
    AllendSel['deseq2_model_cache_status'] = model_cache_status
    AllendSel['deseq2_model_cache_key'] = str(model_cache_key or '')
    AllendSel['deseq2_model_fingerprint'] = model_fingerprint
    
    # 添加log2fc列
    # 确保log2fc_series与AllendSel的索引匹配
    if set(AllendSel.index).issubset(set(log2fc_series.index)):
        AllendSel['descriptive_log2_mean_ratio'] = AllendSel.index.map(log2fc_series)
    else:
        # 如果索引不匹配，使用位置索引
        AllendSel['descriptive_log2_mean_ratio'] = log2fc[:len(AllendSel)]
    model_log2fc = pd.to_numeric(AllendSel['log2FoldChange'], errors='coerce')
    AllendSel['model_log2fc'] = model_log2fc
    AllendSel['log2fc_raw'] = model_log2fc
    AllendSel['lfcSE_raw'] = pd.to_numeric(AllendSel.get('lfcSE'), errors='coerce')
    AllendSel['wald_stat'] = pd.to_numeric(AllendSel.get('stat'), errors='coerce')
    AllendSel['pvalue_source'] = f'unshrunk {engine_label} Wald test'
    AllendSel['lfc_shrinkage_method'] = shrinkage['method']
    AllendSel['lfc_shrinkage_coefficient'] = shrinkage['coefficient']
    AllendSel['lfc_shrinkage_adapt'] = bool(
        shrinkage['method'] != LFC_SHRINKAGE_NONE and shrinkage['adapt']
    )
    if shrunk_results is not None:
        shrunk_sorted = shrunk_results.reindex(AllendSel.index)
        AllendSel['log2fc_shrunk'] = pd.to_numeric(
            shrunk_sorted.get('log2FoldChange'), errors='coerce'
        )
        AllendSel['lfcSE_shrunk'] = pd.to_numeric(
            shrunk_sorted.get('lfcSE'), errors='coerce'
        )
        AllendSel['lfc_shrink_converged'] = shrink_converged.reindex(AllendSel.index)
        AllendSel['lfc_shrinkage_status'] = 'not_estimable'
        AllendSel.loc[
            AllendSel['lfc_shrink_converged'].eq(True).fillna(False),
            'lfc_shrinkage_status',
        ] = 'converged'
        AllendSel.loc[
            AllendSel['lfc_shrink_converged'].eq(False).fillna(False),
            'lfc_shrinkage_status',
        ] = 'not_converged'
        AllendSel['log2fc'] = AllendSel['log2fc_shrunk']
        AllendSel['log2fc_source'] = (
            'PyDESeq2 adaptive MAP heavy-tailed Cauchy-prior log2FoldChange'
        )
    else:
        AllendSel['log2fc_shrunk'] = np.nan
        AllendSel['lfcSE_shrunk'] = np.nan
        AllendSel['lfc_shrink_converged'] = pd.Series(
            pd.NA, index=AllendSel.index, dtype='boolean'
        )
        AllendSel['lfc_shrinkage_status'] = 'not_requested'
        AllendSel['log2fc'] = model_log2fc
        AllendSel['log2fc_source'] = (
            f'{engine_label} log2FoldChange (Wald GLM coefficient)'
        )
    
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
        # A cached dds must remain alive for later contrasts in the same joint
        # model.  Non-cached models can be released immediately.
        if deseq2_engine != 'r':
            if not model_cache_key:
                del dds
            del stat_res
        del results, results_sorted, normalized_counts, counts_data_t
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
                        batch_correction_method='design',
                        p_adjust_method='BH',
                        reference_group=None,
                        covariate_metadata=None,
                        continuous_covariates=None,
                        categorical_covariates=None,
                        covariate_sample_column=None,
                        standardize_covariates=True,
                        deseq2_engine='pydeseq2', rscript_path=None):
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
        - omnibus_padj: 指定方法校正后的 p 值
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
    identifier_values = data['GeneID'] if 'GeneID' in data.columns else (
        data['geneid'] if 'geneid' in data.columns else data.index
    )
    validate_feature_identifiers(identifier_values, 'GeneID')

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
    missing_row_mask = (counts_df == -1).any(axis=1)
    if missing_row_mask.any():
        counts_df = counts_df.loc[~missing_row_mask]
        gene_ids = counts_df.index.values
        filtered_count = int(missing_row_mask.sum())
        _log(f"GetMultiGroupPValue: Filtered out {filtered_count} genes with missing data (-1). Remaining: {len(counts_df)}")
    
    # 3. 判断数据类型（原始计数 vs 已归一化）
    max_val = counts_df.max().max()
    is_raw_count = (not is_log2) and (max_val > 100) and (
        counts_df.dtypes.apply(pd.api.types.is_integer_dtype).any() or
        (counts_df % 1 == 0).all().all()
    )
    
    condition_names = list(conditions.keys())
    comparison_pairs = list(combinations(condition_names, 2))
    dds = None
    
    use_pycombat = bool(batch_info) and batch_correction_method == 'pycombat'
    use_design_batch = bool(batch_info) and not use_pycombat

    try:
        from function.covariate_design import prepare_covariates, build_linear_design, covariate_formula
    except ImportError:
        from Connect.function.covariate_design import prepare_covariates, build_linear_design, covariate_formula
    prepared_covariates = prepare_covariates(
        covariate_metadata,
        all_samples,
        continuous_covariates=continuous_covariates,
        categorical_covariates=categorical_covariates,
        sample_column=covariate_sample_column,
        standardize=standardize_covariates,
        batch_info=batch_info if use_design_batch else None,
    )
    selected_reference = str(reference_group or condition_names[0])
    linear_design = build_linear_design(
        prepared_covariates,
        [sample_to_condition[sample] for sample in all_samples],
        reference_group=selected_reference,
    )
    has_covariates = bool(prepared_covariates.terms)
    if has_covariates and omnibus_method == 'kruskal':
        raise ValueError(
            'Kruskal-Wallis does not support covariates. Use ANOVA/ANCOVA or '
            "Welch's ANOVA/robust ANCOVA, or disable optional covariates."
        )

    if is_raw_count:
        # ========== DESeq2 路径（原始计数数据）==========
        _log('Running DESeq2 normalization...')
        
        # 创建元数据
        metadata = pd.DataFrame({
            'condition': [sample_to_condition[s] for s in all_samples]
        }, index=all_samples)
        metadata['condition'] = pd.Categorical(
            metadata['condition'],
            categories=[selected_reference] + [
                value for value in condition_names if value != selected_reference
            ],
        )
        for column in prepared_covariates.metadata.columns:
            metadata[column] = prepared_covariates.metadata[column]
        
        # 转置数据（pydeseq2 需要 samples x genes）
        counts_t = counts_df.T.astype(int)
        counts_t.index = all_samples
        
        if deseq2_engine == 'r':
            try:
                from function.r_deseq2 import run_r_deseq2
            except ImportError:
                from Connect.function.r_deseq2 import run_r_deseq2
            target = next(group for group in condition_names if group != selected_reference)
            fitted = run_r_deseq2(counts_df, metadata, covariate_formula(prepared_covariates),
                                  ['condition', target, selected_reference], rscript_path=rscript_path)
            normalized_counts = fitted['normalized_counts']
            _log('R DESeq2 normalization completed; downstream omnibus/post-hoc methods are unchanged.')
        elif deseq2_engine == 'pydeseq2':
            # 创建 DESeq2 数据集
            dds = DeseqDataSet(
                counts=counts_t,
                metadata=metadata,
                design=covariate_formula(prepared_covariates),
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
        
        else:
            raise ValueError('deseq2_engine must be r or pydeseq2.')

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
        elif has_covariates:
            analysis_df = np.log2(analysis_df + 1.0)
            _log('Covariate-adjusted omnibus testing uses log2(normalized count + 1).')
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
    
    full_x = linear_design.matrix
    reduced_x = linear_design.reduced_matrix
    full_xtx_inv = np.linalg.inv(full_x.T @ full_x)
    group_indices = list(linear_design.group_columns.values())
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
            if has_covariates:
                y = analysis_df.loc[gene, all_samples].to_numpy(dtype=float)
                if not np.isfinite(y).all():
                    raise ValueError('Per-gene missing values are incompatible with the covariate design.')
                beta = full_xtx_inv @ full_x.T @ y
                residuals = y - full_x @ beta
                df_res = full_x.shape[0] - full_x.shape[1]
                if omnibus_method == 'welch_anova':
                    leverage = np.sum((full_x @ full_xtx_inv) * full_x, axis=1)
                    adjusted = residuals / np.maximum(1.0 - leverage, np.finfo(float).eps)
                    meat = full_x.T @ ((adjusted ** 2)[:, None] * full_x)
                    covariance = full_xtx_inv @ meat @ full_xtx_inv
                    group_beta = beta[group_indices]
                    group_covariance = covariance[np.ix_(group_indices, group_indices)]
                    stat_val = float(group_beta.T @ np.linalg.pinv(group_covariance) @ group_beta / len(group_indices))
                    p_val = float(stats.f.sf(stat_val, len(group_indices), df_res))
                else:
                    reduced_beta = np.linalg.lstsq(reduced_x, y, rcond=None)[0]
                    reduced_residuals = y - reduced_x @ reduced_beta
                    rss_full = float(residuals @ residuals)
                    rss_reduced = float(reduced_residuals @ reduced_residuals)
                    numerator_df = full_x.shape[1] - reduced_x.shape[1]
                    stat_val = max(0.0, ((rss_reduced - rss_full) / numerator_df) / (rss_full / df_res)) if rss_full > 0 else 0.0
                    p_val = float(stats.f.sf(stat_val, numerator_df, df_res))
            elif len(groups) >= 2 and all(len(g) >= 2 for g in groups):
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
    
    # Omnibus multiple-testing correction. BH remains the backward-compatible
    # default; BY is an additive pure-Python option.
    try:
        from Connect.function.advanced_statistics import adjust_pvalues
    except ImportError:
        try:
            from function.advanced_statistics import adjust_pvalues
        except ImportError:
            from advanced_statistics import adjust_pvalues
    omnibus_padj, adjustment_diagnostics = adjust_pvalues(
        omnibus_pvalues,
        method=p_adjust_method,
    )
    
    # 构建结果 DataFrame
    results_df = pd.DataFrame({'geneid': gene_ids})
    results_df['count_normalization_engine'] = ('r_deseq2' if deseq2_engine == 'r' else 'pydeseq2') if is_raw_count else 'none'
    if is_raw_count and deseq2_engine == 'r':
        results_df['deseq2_engine_version'] = fitted['runtime']['engine_version']
        results_df['deseq2_r_version'] = fitted['runtime']['r_version']
    # 保持向后兼容的列名
    results_df['anova_fstat'] = omnibus_stats
    results_df['anova_pvalue'] = omnibus_pvalues
    results_df['anova_padj'] = omnibus_padj
    # 同时添加新的标准列名
    results_df['omnibus_stat'] = omnibus_stats
    results_df['omnibus_pvalue'] = omnibus_pvalues
    results_df['omnibus_padj'] = omnibus_padj
    results_df['p_adjust_method'] = adjustment_diagnostics['method']
    results_df['analysis_method'] = (
        ('robust_ancova_hc3' if omnibus_method == 'welch_anova' else 'ancova')
        if has_covariates else omnibus_method
    )
    results_df['model_formula'] = '~ ' + ' + '.join(linear_design.column_names[1:])
    results_df['design_rank'] = linear_design.report['design_rank']
    results_df['residual_df'] = linear_design.report['residual_df']
    
    # ========== Post-hoc Test ==========
    if do_posthoc:
        _log(f'Running post-hoc test: {posthoc_method}...')
        if has_covariates:
            _run_posthoc_covariate_ols(
                results_df, analysis_df, gene_ids, all_samples,
                comparison_pairs, linear_design,
                robust=(omnibus_method == 'welch_anova'),
                p_adjust_method=p_adjust_method,
            )
        elif posthoc_method == 'tukey':
            _run_posthoc_tukey(
                results_df, analysis_df, gene_ids, conditions,
                condition_names, comparison_pairs,
                p_adjust_method=p_adjust_method,
            )
        elif posthoc_method == 'games_howell':
            _run_posthoc_games_howell(
                results_df, analysis_df, gene_ids, conditions,
                condition_names, comparison_pairs,
                p_adjust_method=p_adjust_method,
            )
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


def _run_posthoc_covariate_ols(results_df, analysis_df, gene_ids, sample_order,
                               comparison_pairs, linear_design, robust=False,
                               p_adjust_method='BH'):
    """Model-based adjusted pairwise contrasts for ANCOVA designs."""
    from scipy import stats
    import numpy as np

    full_x = linear_design.matrix
    xtx_inv = np.linalg.inv(full_x.T @ full_x)
    df_res = full_x.shape[0] - full_x.shape[1]
    pair_results = {
        f'{group_a}_vs_{group_b}': {'log2fc': [], 'pvalue': []}
        for group_a, group_b in comparison_pairs
    }

    def contrast_vector(group_a, group_b):
        vector = np.zeros(full_x.shape[1], dtype=float)
        if group_a != linear_design.reference_group:
            vector[linear_design.group_columns[group_a]] += 1.0
        if group_b != linear_design.reference_group:
            vector[linear_design.group_columns[group_b]] -= 1.0
        return vector

    contrasts = {
        pair: contrast_vector(*pair) for pair in comparison_pairs
    }
    for gene in gene_ids:
        y = analysis_df.loc[gene, sample_order].to_numpy(dtype=float)
        beta = xtx_inv @ full_x.T @ y
        residuals = y - full_x @ beta
        if robust:
            leverage = np.sum((full_x @ xtx_inv) * full_x, axis=1)
            adjusted = residuals / np.maximum(1.0 - leverage, np.finfo(float).eps)
            meat = full_x.T @ ((adjusted ** 2)[:, None] * full_x)
            covariance = xtx_inv @ meat @ xtx_inv
        else:
            s2 = float(residuals @ residuals) / df_res
            covariance = s2 * xtx_inv
        for pair, contrast in contrasts.items():
            estimate = float(contrast @ beta)
            variance = float(contrast @ covariance @ contrast)
            se = np.sqrt(max(variance, 0.0))
            statistic = estimate / se if se > 0 else 0.0
            pvalue = float(2 * stats.t.sf(abs(statistic), df_res)) if se > 0 else 1.0
            key = f'{pair[0]}_vs_{pair[1]}'
            pair_results[key]['log2fc'].append(estimate)
            pair_results[key]['pvalue'].append(pvalue)

    try:
        from function.advanced_statistics import adjust_pvalues
    except ImportError:
        from Connect.function.advanced_statistics import adjust_pvalues
    for key, values in pair_results.items():
        pvalues = np.asarray(values['pvalue'], dtype=float)
        padj, _ = adjust_pvalues(pvalues, method=p_adjust_method)
        results_df[f'{key}_log2fc'] = values['log2fc']
        results_df[f'{key}_pvalue'] = values['pvalue']
        results_df[f'{key}_padj'] = padj


def _run_posthoc_tukey(results_df, analysis_df, gene_ids, conditions,
                       condition_names, comparison_pairs,
                       p_adjust_method='BH'):
    """Vectorized Tukey HSD with feature-wise missing-value support."""
    from scipy.stats import studentized_range

    gene_ids = list(gene_ids)
    n_genes = len(gene_ids)
    means = {}
    counts = {}
    residual_ss = np.zeros(n_genes, dtype=float)
    total_counts = np.zeros(n_genes, dtype=int)
    present_groups = np.zeros(n_genes, dtype=int)

    for condition in condition_names:
        samples = [sample for sample in conditions[condition] if sample in analysis_df.columns]
        if samples:
            values = analysis_df.loc[gene_ids, samples].to_numpy(
                dtype=float, copy=True, na_value=np.nan
            )
            if values.ndim == 1:
                values = values.reshape(n_genes, 1)
        else:
            values = np.empty((n_genes, 0), dtype=float)
        finite = np.isfinite(values)
        group_counts = finite.sum(axis=1).astype(int)
        group_sums = np.where(finite, values, 0.0).sum(axis=1)
        group_means = np.divide(
            group_sums,
            group_counts,
            out=np.zeros(n_genes, dtype=float),
            where=group_counts > 0,
        )
        centered = np.where(finite, values - group_means[:, None], 0.0)
        residual_ss += np.square(centered).sum(axis=1)
        total_counts += group_counts
        present_groups += (group_counts > 0).astype(int)
        means[condition] = group_means
        counts[condition] = group_counts

    residual_df = total_counts - present_groups
    mse = np.divide(
        residual_ss,
        residual_df,
        out=np.full(n_genes, np.nan, dtype=float),
        where=residual_df > 0,
    )

    pair_results = {}
    for condition_a, condition_b in comparison_pairs:
        pair_key = f'{condition_a}_vs_{condition_b}'
        mean_difference = means[condition_a] - means[condition_b]
        n_a = counts[condition_a]
        n_b = counts[condition_b]
        valid = (
            (n_a > 0) & (n_b > 0) & (present_groups >= 2) &
            (residual_df > 0) & np.isfinite(mse)
        )
        standard_error = np.full(n_genes, np.nan, dtype=float)
        standard_error[valid] = np.sqrt(
            mse[valid] * 0.5 * (1.0 / n_a[valid] + 1.0 / n_b[valid])
        )
        pvalues = np.ones(n_genes, dtype=float)
        positive_se = valid & (standard_error > np.finfo(float).eps)
        if positive_se.any():
            q_statistic = np.abs(mean_difference[positive_se]) / standard_error[positive_se]
            pvalues[positive_se] = studentized_range.sf(
                q_statistic,
                present_groups[positive_se],
                residual_df[positive_se],
            )
        zero_se = valid & ~positive_se
        pvalues[zero_se & (np.abs(mean_difference) > np.finfo(float).eps)] = 0.0
        pair_results[pair_key] = {
            'log2fc': mean_difference,
            'pvalue': np.clip(pvalues, 0.0, 1.0),
        }

    if pair_results:
        try:
            from function.advanced_statistics import adjust_pvalues
        except ImportError:
            from Connect.function.advanced_statistics import adjust_pvalues
        pair_keys = list(pair_results)
        all_pvalues = np.concatenate([
            pair_results[key]['pvalue'] for key in pair_keys
        ])
        all_padj, _ = adjust_pvalues(all_pvalues, method=p_adjust_method)
        all_padj = np.asarray(all_padj, dtype=float)
    else:
        pair_keys = []
        all_padj = np.array([], dtype=float)

    for pair_index, pair_key in enumerate(pair_keys):
        start = pair_index * n_genes
        stop = start + n_genes
        results_df[f'{pair_key}_log2fc'] = pair_results[pair_key]['log2fc']
        results_df[f'{pair_key}_pvalue'] = pair_results[pair_key]['pvalue']
        results_df[f'{pair_key}_padj'] = all_padj[start:stop]


def _run_posthoc_games_howell(results_df, analysis_df, gene_ids, conditions,
                            condition_names, comparison_pairs,
                            p_adjust_method='BH'):
    """Games-Howell using pairwise variances and Welch-Satterthwaite df.

    The pvalue column already accounts for within-feature group comparisons
    via the studentized range distribution. The padj column additionally
    applies the selected BH/BY correction across all valid feature/pair tests.
    Non-finite observations are omitted per feature. A pair needs two finite
    observations per group and positive combined variance; undefined tests
    remain NaN instead of being reported as nonsignificant.
    """
    from scipy.stats import studentized_range
    try:
        from function.advanced_statistics import adjust_pvalues
    except ImportError:
        from Connect.function.advanced_statistics import adjust_pvalues

    gene_ids = list(gene_ids)
    n_genes = len(gene_ids)
    means, counts, variance_of_mean = {}, {}, {}
    # Include every observed group in the family, even if a particular pair
    # cannot estimate a variance because one group has only one observation.
    present_groups = np.zeros(n_genes, dtype=int)
    for condition in condition_names:
        columns = [s for s in conditions[condition] if s in analysis_df.columns]
        values = analysis_df.loc[gene_ids, columns].to_numpy(dtype=float)
        finite = np.isfinite(values)
        n = finite.sum(axis=1)
        mean = np.divide(
            np.where(finite, values, 0.0).sum(axis=1), n,
            out=np.full(n_genes, np.nan), where=n > 0,
        )
        centered = np.where(finite, values - mean[:, None], 0.0)
        sample_variance = np.divide(
            np.square(centered).sum(axis=1), n - 1,
            out=np.full(n_genes, np.nan), where=n > 1,
        )
        means[condition], counts[condition] = mean, n
        variance_of_mean[condition] = np.divide(
            sample_variance, n, out=np.full(n_genes, np.nan), where=n > 1,
        )
        present_groups += n > 0

    pair_results = {}
    for a, b in comparison_pairs:
        difference = means[a] - means[b]
        v_a, v_b = variance_of_mean[a], variance_of_mean[b]
        combined = v_a + v_b
        valid = (
            (counts[a] > 1) & (counts[b] > 1) & (present_groups > 1)
            & np.isfinite(difference) & np.isfinite(combined) & (combined > 0)
        )
        pvalues = np.full(n_genes, np.nan)
        if valid.any():
            # Normalized weights avoid squaring very small or large variances.
            weight_a = v_a[valid] / combined[valid]
            weight_b = v_b[valid] / combined[valid]
            df = 1.0 / (
                weight_a ** 2 / (counts[a][valid] - 1)
                + weight_b ** 2 / (counts[b][valid] - 1)
            )
            q = np.abs(difference[valid]) / np.sqrt(combined[valid] / 2.0)
            pvalues[valid] = np.clip(
                studentized_range.sf(q, present_groups[valid], df), 0.0, 1.0,
            )
        pair_results[f'{a}_vs_{b}'] = {'log2fc': difference, 'pvalue': pvalues}

    if not pair_results:
        return
    # Flatten and restore in the same pair-major order. The previous code
    # collected gene-major values and assigned them to pair-major columns.
    all_pvalues = np.concatenate([item['pvalue'] for item in pair_results.values()])
    all_padj, _ = adjust_pvalues(all_pvalues, method=p_adjust_method)
    for pair_index, (key, item) in enumerate(pair_results.items()):
        start = pair_index * n_genes
        results_df[f'{key}_log2fc'] = item['log2fc']
        results_df[f'{key}_pvalue'] = item['pvalue']
        results_df[f'{key}_padj'] = all_padj[start:start + n_genes]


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
        
