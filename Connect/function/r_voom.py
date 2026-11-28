"""Native limma-voom bridge. User values are CSV data, never R/shell source."""

from __future__ import annotations

from pathlib import Path
import tempfile

import numpy as np
import pandas as pd

from .r_deseq2 import _run_r, resolve_rscript


_R_SCRIPT = r'''
args <- commandArgs(trailingOnly=TRUE)
work <- args[1]
if (.Platform$OS.type == "windows") suppressWarnings(try(Sys.setlocale("LC_CTYPE", ".UTF-8"), silent=TRUE))
for (p in c("limma", "edgeR")) {
  if (!requireNamespace(p, quietly=TRUE))
    stop("limma-voom requires the R package ", p, ". Install it with BiocManager::install(\"", p, "\").")
}
options(warn=1)
read_table <- function(name) read.csv(file.path(work, name), check.names=FALSE,
  colClasses="character", na.strings=NULL, fileEncoding="UTF-8")
settings <- read_table("settings.csv")
raw <- read_table("counts.csv")
counts <- as.matrix(raw[-1])
storage.mode(counts) <- "double"
rownames(counts) <- raw[[1]]
design_raw <- read_table("design.csv")
design <- as.matrix(design_raw[-1])
storage.mode(design) <- "double"
rownames(design) <- design_raw[[1]]
if (!identical(colnames(counts), rownames(design))) stop("Count/design sample order differs.")
if (qr(design)$rank != ncol(design) || nrow(design) <= ncol(design))
  stop("voom requires a full-rank design with positive residual degrees of freedom.")
coefficient <- as.integer(settings$coefficient[1])
y <- edgeR::DGEList(counts=counts)
keep <- rowSums(counts) > 0
if (as.logical(settings$filter_by_expr[1])) {
  keep <- keep & edgeR::filterByExpr(y, design=design,
    min.count=as.numeric(settings$min_count[1]),
    min.total.count=as.numeric(settings$min_total_count[1]),
    large.n=as.numeric(settings$large_n[1]), min.prop=as.numeric(settings$min_prop[1]))
}
if (sum(keep) < 2L) stop("voom needs at least two expressed features after filtering. Review filter settings.")
# Recompute library sizes after filtering, matching the edgeR/limma workflow.
y <- y[keep, , keep.lib.sizes=FALSE]
if (any(y$samples$lib.size <= 0)) stop("A sample has zero library size after voom filtering.")
y <- edgeR::calcNormFactors(y, method=settings$normalization[1])
voom_args <- list(counts=y, design=design, normalize.method=settings$normalize_method[1],
  span=as.numeric(settings$span[1]), plot=FALSE, save.plot=TRUE)
if ("adaptive.span" %in% names(formals(limma::voom))) {
  voom_args$adaptive.span <- as.logical(settings$adaptive_span[1])
} else if (as.logical(settings$adaptive_span[1])) {
  stop("This limma lacks adaptive.span; update limma or set voom_adaptive_span=false.")
}
v <- do.call(limma::voom, voom_args)
if (any(!is.finite(v$weights)) || any(v$weights <= 0))
  stop("voom returned invalid observation weights.")
# Passing the EList retains the observation-level weights in the actual fit.
dimnames(v$weights) <- dimnames(v$E)
fit <- limma::lmFit(v, design)
fit <- limma::eBayes(fit, robust=as.logical(settings$robust[1]),
  trend=as.logical(settings$trend[1]))
tt <- limma::topTable(fit, coef=coefficient, number=Inf, sort.by="none",
  adjust.method=settings$adjustment[1])
se <- fit$stdev.unscaled[, coefficient] * sqrt(fit$s2.post)
result <- data.frame(log2fc=fit$coefficients[, coefficient],
  AveExpr=tt$AveExpr, stat=fit$t[, coefficient],
  pvalue=fit$p.value[, coefficient], padj=tt$adj.P.Val,
  se=se, residual_df=fit$df.residual, df=fit$df.total,
  residual_variance=fit$sigma^2, posterior_variance=fit$s2.post,
  B=tt$B, row.names=rownames(v$E), check.names=FALSE)
write.csv(result, file.path(work, "results.csv"), na="NA", fileEncoding="UTF-8")
write.csv(v$E, file.path(work, "log_cpm.csv"), fileEncoding="UTF-8")
write.csv(v$weights, file.path(work, "weights.csv"), fileEncoding="UTF-8")
write.csv(data.frame(keep=keep), file.path(work, "filter.csv"), fileEncoding="UTF-8")
write.csv(y$samples, file.path(work, "samples.csv"), fileEncoding="UTF-8")
write.csv(data.frame(x=v$voom.xy$x, y=v$voom.xy$y), file.path(work, "trend_points.csv"), row.names=FALSE)
write.csv(data.frame(x=v$voom.line$x, y=v$voom.line$y), file.path(work, "trend_line.csv"), row.names=FALSE)
write.csv(data.frame(engine="r_limma_voom",
  limma_version=as.character(packageVersion("limma")),
  edgeR_version=as.character(packageVersion("edgeR")), r_version=R.version.string,
  span_used=if (is.null(v$span)) as.numeric(settings$span[1]) else v$span,
  tested_features=sum(keep), filtered_features=sum(!keep)),
  file.path(work, "runtime.csv"), row.names=FALSE, fileEncoding="UTF-8")
'''


def _finite_number(value, name, *, minimum=0, maximum=None, strict=False):
    if isinstance(value, (bool, np.bool_)):
        raise ValueError(f'{name} must be a finite number.')
    number = float(value)
    if (not np.isfinite(number) or number < minimum
            or (strict and number == minimum)
            or (maximum is not None and number > maximum)):
        raise ValueError(f'{name} is outside its allowed range.')
    return number


def run_r_voom(counts, design, coefficient, *, normalization='TMM',
               normalize_method='none', span=0.5, adaptive_span=True,
               filter_by_expr=True, min_count=10, min_total_count=15,
               large_n=10, min_prop=0.7, robust=False, trend=False,
               p_adjust_method='BH', rscript_path=None, timeout=1800):
    """Fit features x samples raw counts using a numeric samples x terms design.

    coefficient is a zero-based column index. Expression filtering is performed
    before TMM and voom, with filtered rows returned as NA (never significant).
    Observation weights and log2-CPM are returned for the retained features.
    """
    if not isinstance(counts, pd.DataFrame) or not isinstance(design, pd.DataFrame):
        raise ValueError('voom counts and design must be pandas DataFrames.')
    if counts.empty or design.empty:
        raise ValueError('voom counts and design cannot be empty.')
    if (counts.index.has_duplicates or counts.columns.has_duplicates
            or design.index.has_duplicates or design.columns.has_duplicates):
        raise ValueError('voom requires unique feature, sample, and design identifiers.')
    if not counts.columns.equals(design.index):
        raise ValueError('voom design must match count sample order exactly.')
    numeric = counts.apply(pd.to_numeric, errors='coerce').to_numpy(dtype=float)
    matrix = design.apply(pd.to_numeric, errors='coerce').to_numpy(dtype=float)
    if not np.isfinite(numeric).all() or (numeric < 0).any():
        raise ValueError('voom requires finite, non-negative raw counts without missing values.')
    if not np.isfinite(matrix).all():
        raise ValueError('voom design must contain finite numeric values.')
    if (numeric.sum(axis=0) <= 0).any():
        raise ValueError('voom requires positive library sizes for every sample.')
    if (np.linalg.matrix_rank(matrix) != matrix.shape[1]
            or matrix.shape[0] <= matrix.shape[1]):
        raise ValueError('voom requires a full-rank design with positive residual degrees of freedom.')
    if (isinstance(coefficient, (bool, np.bool_)) or not isinstance(coefficient, (int, np.integer))
            or not 0 <= coefficient < matrix.shape[1]):
        raise ValueError('voom coefficient must be a valid zero-based design column index.')
    normalization = str(normalization)
    normalize_method = str(normalize_method)
    if normalization not in {'TMM', 'TMMwsp', 'RLE', 'upperquartile', 'none'}:
        raise ValueError('Unsupported voom count normalization method.')
    if normalize_method not in {'none', 'scale', 'quantile', 'cyclicloess'}:
        raise ValueError('Unsupported voom between-sample normalization method.')
    adjustment = str(p_adjust_method).upper()
    if adjustment not in {'BH', 'BY'}:
        raise ValueError('voom p_adjust_method must be BH or BY.')
    settings = {
        'coefficient': int(coefficient) + 1, 'normalization': normalization,
        'normalize_method': normalize_method,
        'span': _finite_number(span, 'voom_span', maximum=1, strict=True),
        'min_count': _finite_number(min_count, 'voom_min_count'),
        'min_total_count': _finite_number(min_total_count, 'voom_min_total_count'),
        'large_n': _finite_number(large_n, 'voom_large_n', strict=True),
        'min_prop': _finite_number(min_prop, 'voom_min_prop', maximum=1, strict=True),
        'adjustment': adjustment,
    }
    for key, value in dict(adaptive_span=adaptive_span, filter_by_expr=filter_by_expr,
                           robust=robust, trend=trend).items():
        if not isinstance(value, (bool, np.bool_)):
            raise ValueError(f'voom {key} must be a boolean.')
        settings[key] = bool(value)
    timeout = _finite_number(timeout, 'voom_timeout', strict=True)
    executable = resolve_rscript(rscript_path, requirement=(
        'limma-voom requires Rscript and the R packages limma and edgeR. '
        'Install R and BiocManager::install(c("limma", "edgeR"))'))
    gene_ids = [f'g{i}' for i in range(len(counts))]
    sample_ids = [f's{i}' for i in range(len(counts.columns))]
    with tempfile.TemporaryDirectory(prefix='amora_voom_') as folder:
        work = Path(folder)
        pd.DataFrame(numeric, index=gene_ids, columns=sample_ids).to_csv(work / 'counts.csv', index_label='feature')
        pd.DataFrame(matrix, index=sample_ids, columns=[f'x{i}' for i in range(matrix.shape[1])]).to_csv(
            work / 'design.csv', index_label='sample')
        pd.DataFrame([settings]).to_csv(work / 'settings.csv', index=False)
        script = work / 'run.R'
        script.write_text(_R_SCRIPT, encoding='utf-8')
        process = _run_r(executable, [script, work], timeout, label='R limma-voom')
        keep_table = pd.read_csv(work / 'filter.csv', index_col=0)
        if list(keep_table.index) != gene_ids:
            raise RuntimeError('voom returned misaligned filter identifiers.')
        keep = keep_table['keep'].astype(str).str.upper().map({'TRUE': True, 'FALSE': False})
        if keep.isna().any():
            raise RuntimeError('voom returned invalid filter flags.')
        retained = list(np.asarray(gene_ids)[keep.to_numpy(dtype=bool)])
        frames = {}
        for name, filename in [('results', 'results.csv'), ('log_cpm', 'log_cpm.csv'), ('weights', 'weights.csv')]:
            frame = pd.read_csv(work / filename, index_col=0)
            if list(frame.index) != retained:
                raise RuntimeError(f'voom returned misaligned {name} feature identifiers.')
            if name != 'results':
                if list(frame.columns) != sample_ids:
                    raise RuntimeError(f'voom returned misaligned {name} sample identifiers.')
                frame.columns = counts.columns.copy()
            frame.index = counts.index[keep.to_numpy(dtype=bool)].copy()
            frames[name] = frame
        weights = frames['weights'].to_numpy(dtype=float)
        if not np.isfinite(weights).all() or (weights <= 0).any():
            raise RuntimeError('voom returned invalid observation weights.')
        samples = pd.read_csv(work / 'samples.csv', index_col=0)
        if list(samples.index) != sample_ids:
            raise RuntimeError('voom returned misaligned library-size identifiers.')
        samples.index = counts.columns.copy()
        samples['effective_library_size'] = samples['lib.size'] * samples['norm.factors']
        runtime = pd.read_csv(work / 'runtime.csv').iloc[0].to_dict()
        runtime.update({key: value for key, value in settings.items() if key != 'coefficient'})
        runtime.update({
            'coefficient_index': int(coefficient), 'coefficient_name': str(design.columns[coefficient]),
            'rscript_path': executable, 'timeout_seconds': timeout, 'cache_status': 'not_cached',
            'sample_count': len(counts.columns), 'input_features': len(counts),
            'r_messages': process.stderr.decode('utf-8', errors='replace')[-6000:],
        })
        frames['results'] = frames['results'].reindex(counts.index)
        frames['results']['fit_status'] = np.where(keep.to_numpy(dtype=bool), 'ok', 'filtered_low_expression')
        return {
            **frames, 'sample_normalization': samples,
            'filter_status': pd.DataFrame({'keep': keep.to_numpy(dtype=bool)}, index=counts.index),
            'trend_points': pd.read_csv(work / 'trend_points.csv'),
            'trend_line': pd.read_csv(work / 'trend_line.csv'),
            'runtime': runtime,
        }
