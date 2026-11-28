"""R/Bioconductor DESeq2 bridge shared by the desktop and Agent entry points.

R code is bundled as a string so frozen builds need no external script file.
Only internally prepared design terms are accepted; user values travel as CSV
data or subprocess arguments, never as interpolated R or shell code.
"""

from __future__ import annotations

import os
import hashlib
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import threading
from collections import OrderedDict

import numpy as np
import pandas as pd

try:
    from Connect.agent.cache_policy import cache_controlled, cache_reads_allowed, cache_writes_allowed, cache_policy_record
except ImportError:
    from agent.cache_policy import cache_controlled, cache_reads_allowed, cache_writes_allowed, cache_policy_record



_FIT_CACHE = OrderedDict()
_FIT_LOCK = threading.RLock()


def requests_r_deseq2(question):
    """Recognize an explicit R package request without confusing PyDESeq2."""
    text = str(question).lower()
    pattern = (
        r'(?<![a-z0-9_])deseq2_r(?![a-z0-9_])|'
        r'(?<![a-z0-9_])r[\s:_-]*(?:包(?:的)?[\s:_-]*|版[\s:_-]*)?deseq2(?![a-z0-9_])|'
        r'(?<![a-z0-9_])r\s+(?:package\s+)?deseq2(?![a-z0-9_])|'
        r'(?<![a-z0-9_])deseq2\s*(?:\(\s*r\s*\)|（\s*r\s*）|r版|r包)|'
        r'\bbioconductor\b[^。\n]{0,30}(?<![a-z0-9_])deseq2(?![a-z0-9_])')
    for match in re.finditer(pattern, text):
        prefix = text[max(0, match.start() - 30):match.start()]
        if not re.search(r"(?:不要(?:使用|用)?|不用|不使用|不选|无需|\bnot|\bwithout|\bdon't use|\bdo not use)\s*$", prefix):
            return True
    return False


def _bundled_r_home():
    override = os.environ.get('AMORA_BUNDLED_R_HOME') or os.environ.get('G2D_BUNDLED_R_HOME')
    if override:
        return Path(override).resolve()
    try:
        from .resource_paths import resource_root
    except ImportError:
        from resource_paths import resource_root
    candidate = resource_root() / 'resources' / 'r-runtime'
    return candidate if (candidate / 'bin' / 'Rscript.exe').is_file() else None


def resolve_rscript(path=None, *, requirement='R DESeq2 requires Rscript and the R package DESeq2. Install R and BiocManager::install("DESeq2")'):
    """Explicit override, bundled R, R_HOME, PATH, then Windows installations."""
    explicit = path or os.environ.get('AMORA_RSCRIPT') or os.environ.get('G2D_RSCRIPT')
    if explicit:
        resolved = shutil.which(str(explicit))
        if not resolved:
            raise RuntimeError(f'Rscript was not found at {explicit!r}. Set AMORA_RSCRIPT to Rscript.exe.')
        return str(Path(resolved).resolve())
    candidates = []
    bundled = _bundled_r_home()
    if bundled is not None:
        candidates.append(bundled / 'bin' / 'Rscript.exe')
    if os.environ.get('R_HOME'):
        candidates.append(Path(os.environ['R_HOME']) / 'bin' / 'Rscript.exe')
        candidates.append(Path(os.environ['R_HOME']) / 'bin' / 'Rscript')
    found = shutil.which('Rscript')
    if found:
        candidates.append(Path(found))
    if os.name == 'nt':
        root = Path(os.environ.get('ProgramFiles', 'C:/Program Files')) / 'R'
        candidates.extend(sorted(root.glob('R-*/bin/Rscript.exe'), reverse=True))
    for candidate in candidates:
        if candidate.is_file():
            return str(candidate.resolve())
    raise RuntimeError(requirement + ', or set AMORA_RSCRIPT to Rscript.exe.')


def _run_r(executable, args, timeout, *, label='R DESeq2'):
    # Hide console windows when launched from the packaged desktop app.
    options = {'creationflags': subprocess.CREATE_NO_WINDOW} if os.name == 'nt' else {}
    bundled = _bundled_r_home()
    if bundled is not None and Path(executable).resolve().is_relative_to(bundled.resolve()):
        environment = os.environ.copy()
        environment['R_HOME'] = str(bundled)
        for variable in ('R_LIBS', 'R_LIBS_USER', 'R_LIBS_SITE'):
            environment[variable] = str(bundled / 'library')
        environment['PATH'] = os.pathsep.join((str(bundled / 'bin' / 'x64'), str(bundled / 'bin'), environment.get('PATH', '')))
        options['env'] = environment
    try:
        result = subprocess.run([executable, '--vanilla', *map(str, args)],
                                capture_output=True, timeout=timeout, **options)
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f'{label} exceeded its {timeout}-second timeout.') from exc
    if result.returncode:
        detail = (result.stderr + b'\n' + result.stdout).decode('utf-8', errors='replace')[-6000:]
        raise RuntimeError(f'{label} failed:\n{detail}')
    return result


_R_LOCFIT_CAPACITY_SCRIPT = r'''
# Keep DESeq2's native local trend; retry only locfit's vertex-capacity error.
# The namespace binding is restored even on failure, within this R child process.
g2d_fit_policy <- "native-locfit-adaptive-capacity-v2"
fit_with_capacity <- function(dds) {
  ns <- asNamespace("DESeq2")
  native <- get("localDispersionFit", envir=ns)
  native_locfit <- get("locfit", envir=environment(native), inherits=TRUE)
  audit <- new.env(parent=emptyenv())
  audit$attempts <- integer(); audit$errors <- character(); audit$used <- NA_integer_
  guarded_locfit <- function(...) {
    original_args <- list(...)
    if (!is.null(original_args$maxk)) return(do.call(native_locfit, original_args))
    capacity <- 100L
    repeat {
      audit$attempts <- c(audit$attempts, capacity)
      call_args <- original_args
      if (capacity != 100L) call_args$maxk <- capacity
      fitted <- tryCatch(do.call(native_locfit, call_args), error=function(e) e)
      if (!inherits(fitted, "error")) {
        audit$used <- capacity
        return(fitted)
      }
      if (!grepl("out of vertex space", conditionMessage(fitted), ignore.case=TRUE)) stop(fitted)
      audit$errors <- c(audit$errors, conditionMessage(fitted))
      message("AMORA: locfit vertex capacity exhausted at maxk=", capacity,
              "; retrying the native local fit with more vertex space.")
      next_capacity <- as.double(capacity) * 10
      if (next_capacity > .Machine$integer.max) {
        stop("locfit exhausted the vertex capacity representable by this R engine: ", conditionMessage(fitted))
      }
      capacity <- as.integer(next_capacity)
    }
  }
  guarded <- native
  env <- new.env(parent=environment(native))
  env$locfit <- guarded_locfit
  environment(guarded) <- env
  replace_binding <- function(value) {
    locked <- bindingIsLocked("localDispersionFit", ns)
    if (locked) unlockBinding("localDispersionFit", ns)
    on.exit(if (locked) lockBinding("localDispersionFit", ns))
    assign("localDispersionFit", value, envir=ns)
  }
  replace_binding(guarded)
  on.exit(replace_binding(native), add=TRUE)
  fitted <- DESeq(dds, quiet=TRUE, parallel=FALSE)
  attr(fitted, "g2d_fit_audit") <- list(
    fit_policy=g2d_fit_policy,
    dispersion_fit_type=attr(dispersionFunction(fitted), "fitType"),
    locfit_maxk_attempts=paste(audit$attempts, collapse=","),
    locfit_maxk_used=audit$used,
    locfit_capacity_retries=length(audit$errors),
    locfit_capacity_errors=paste(audit$errors, collapse=" | "))
  fitted
}
'''


_R_SCRIPT = r'''
args <- commandArgs(trailingOnly=TRUE)
work <- args[1]
if (.Platform$OS.type == "windows") suppressWarnings(try(Sys.setlocale("LC_CTYPE", ".UTF-8"), silent=TRUE))
if (!requireNamespace("DESeq2", quietly=TRUE)) {
  stop('The R package DESeq2 is missing in this R installation. Run install.packages("BiocManager"); BiocManager::install("DESeq2") in R. Set R_LIBS_USER for a custom library, or AMORA_RSCRIPT for another R installation.')
}
suppressPackageStartupMessages(library(DESeq2))
options(warn=1)
''' + _R_LOCFIT_CAPACITY_SCRIPT + r'''
read_table <- function(name) read.csv(file.path(work, name), check.names=FALSE,
                                     colClasses="character", na.strings=NULL,
                                     fileEncoding="UTF-8")
settings <- read_table("settings.csv")
cache_path <- file.path(work, "model.rds")
cache_status <- "miss"
if (file.exists(cache_path)) {
  dds <- readRDS(cache_path)
  if (!identical(attr(dds, "g2d_deseq2_version"), as.character(packageVersion("DESeq2")))) {
    stop("Cached DESeq2 package version changed; restart the analysis.")
  }
  if (!identical(attr(dds, "g2d_fit_audit")$fit_policy, g2d_fit_policy)) stop("Cached DESeq2 fit policy changed.")
  cache_status <- "hit"
} else {
  raw <- read_table("counts.csv")
  count_matrix <- as.matrix(raw[-1])
  storage.mode(count_matrix) <- "integer"
  rownames(count_matrix) <- raw[[1]]
  meta <- read_table("metadata.csv")
  rownames(meta) <- meta[[1]]
  meta <- meta[-1]
  types <- read_table("types.csv")
  levels_table <- read_table("levels.csv")
  for (i in seq_len(nrow(types))) {
    column <- types$column[i]
    if (types$kind[i] == "factor") {
      meta[[column]] <- factor(meta[[column]], levels=levels_table$value[levels_table$column == column])
    } else {
      meta[[column]] <- as.numeric(meta[[column]])
    }
  }
  dds <- DESeqDataSetFromMatrix(countData=count_matrix, colData=meta,
                               design=as.formula(settings$design[1]))
  dds <- fit_with_capacity(dds)
  attr(dds, "g2d_deseq2_version") <- as.character(packageVersion("DESeq2"))
  saveRDS(dds, cache_path)
}
res <- results(dds, contrast=c(settings$factor[1], settings$numerator[1], settings$denominator[1]),
               pAdjustMethod=settings$adjustment[1], alpha=as.numeric(settings$alpha[1]),
               independentFiltering=TRUE, parallel=FALSE)
write.csv(as.data.frame(res), file.path(work, "results.csv"), na="NA", fileEncoding="UTF-8")
if (settings$shrinkage[1] == "apeglm") {
  if (!requireNamespace("apeglm", quietly=TRUE)) stop('R LFC shrinkage requires apeglm. Run BiocManager::install("apeglm").')
  if (levels(colData(dds)[[settings$factor[1]]])[1] != settings$denominator[1]) {
    stop("R apeglm shrinkage requires the contrast denominator as the fitted reference level.")
  }
  mm <- model.matrix(design(dds), as.data.frame(colData(dds)))
  indicator <- as.numeric(colData(dds)[[settings$factor[1]]] == settings$numerator[1])
  coefficient <- which(vapply(seq_len(ncol(mm)), function(i) identical(as.numeric(mm[,i]), indicator), logical(1)))
  if (length(coefficient) != 1) stop("Cannot resolve the requested apeglm coefficient safely.")
  shrunk <- lfcShrink(dds, coef=coefficient, res=res, type="apeglm", quiet=TRUE)
  write.csv(as.data.frame(shrunk), file.path(work, "shrunk.csv"), na="NA", fileEncoding="UTF-8")
}
dispersions <- as.data.frame(mcols(dds)[, intersect(c("dispGeneEst", "dispFit", "dispersion"), names(mcols(dds))), drop=FALSE])
write.csv(dispersions, file.path(work, "dispersions.csv"), na="NA", fileEncoding="UTF-8")
write.csv(counts(dds, normalized=TRUE), file.path(work, "normalized.csv"), fileEncoding="UTF-8")
write.csv(cbind(data.frame(engine="r_deseq2", engine_version=as.character(packageVersion("DESeq2")),
                     r_version=R.version.string, cache_status=cache_status),
                as.data.frame(attr(dds, "g2d_fit_audit"))),
          file.path(work, "runtime.csv"), row.names=FALSE, fileEncoding="UTF-8")
'''


@cache_controlled
def run_r_deseq2(counts, metadata, design, contrast, *, p_adjust_method='BH',
                 rscript_path=None, cache_key=None, alpha=0.05, timeout=1800,
                 shrinkage='none', force_recompute=False, use_cache=True):
    """Fit features x samples raw counts; preserve native R pvalues and padj.

    Cache entries are process-owned temporary directories containing RDS fits.
    They are bounded and never loaded from caller-supplied RDS files.
    """
    executable = resolve_rscript(rscript_path)
    numeric = counts.apply(pd.to_numeric, errors='coerce').to_numpy(dtype=float)
    if (not np.isfinite(numeric).all() or (numeric < 0).any()
            or not np.equal(numeric, np.floor(numeric)).all()):
        raise ValueError('R DESeq2 requires finite, non-negative integer raw counts; '
                         'TPM/FPKM, normalized, log2, and missing values are not accepted.')
    if numeric.size == 0 or numeric.max() > np.iinfo(np.int32).max:
        raise ValueError('R DESeq2 counts are empty or exceed the R integer range.')
    if counts.index.has_duplicates or counts.columns.has_duplicates or metadata.index.has_duplicates:
        raise ValueError('R DESeq2 requires unique feature and sample identifiers.')
    if not counts.columns.equals(metadata.index):
        raise ValueError('R DESeq2 metadata must match count sample order exactly.')
    terms = [part.strip() for part in str(design).lstrip('~').split('+')]
    if not terms or any(not re.fullmatch(r'[A-Za-z][A-Za-z0-9_]*', term) for term in terms):
        raise ValueError('R DESeq2 design must contain prepared additive metadata terms.')
    if any(term not in metadata for term in terms):
        raise ValueError('R DESeq2 design refers to missing metadata columns.')
    if len(contrast) != 3 or contrast[0] not in terms or contrast[1] == contrast[2]:
        raise ValueError('R DESeq2 requires a factor, test group, and distinct control group.')
    if not 0 < float(alpha) < 1:
        raise ValueError('DESeq2 alpha must be between 0 and 1.')
    adjustment = str(p_adjust_method).upper()
    if shrinkage not in ('none', 'apeglm'):
        raise ValueError('R DESeq2 shrinkage must be none or apeglm.')
    if adjustment not in {'BH', 'BY'}:
        raise ValueError('R DESeq2 supports BH or BY p-value adjustment.')
    # Content fingerprint is supplied by GetPValue; include the R executable
    # and library environment so Python and different R installations cannot collide.
    digest = hashlib.sha256()
    digest.update(numeric.tobytes())
    digest.update(repr((list(counts.index), list(counts.columns), str(design))).encode('utf-8'))
    digest.update(metadata[terms].to_csv().encode('utf-8'))
    digest.update(repr([(column, str(metadata[column].dtype),
                         list(metadata[column].cat.categories) if isinstance(metadata[column].dtype, pd.CategoricalDtype) else [])
                        for column in terms]).encode('utf-8'))
    key = (str(cache_key), digest.hexdigest(), hashlib.sha256(_R_SCRIPT.encode()).hexdigest(),
           executable, os.environ.get('R_LIBS_USER'), os.environ.get('R_LIBS'))
    with _FIT_LOCK:
        cached = _FIT_CACHE.get(key) if cache_key and cache_reads_allowed("r_deseq_fit") else None
        folder = cached or tempfile.TemporaryDirectory(prefix='amora_r_deseq2_')
        if cached:
            _FIT_CACHE.move_to_end(key)
        retained_in_cache = bool(cached)
        work = Path(folder.name)
        try:
            gene_ids = [f'g{i}' for i in range(len(counts))]
            sample_ids = [f's{i}' for i in range(len(counts.columns))]
            table = pd.DataFrame(numeric.astype(np.int32), index=gene_ids, columns=sample_ids)
            table.to_csv(work / 'counts.csv', index_label='feature')
            meta = metadata[terms].copy()
            meta.index = sample_ids
            meta.to_csv(work / 'metadata.csv', index_label='sample')
            types, levels = [], []
            for column in terms:
                values = meta[column]
                categorical = isinstance(values.dtype, pd.CategoricalDtype) or not pd.api.types.is_numeric_dtype(values)
                types.append({'column': column, 'kind': 'factor' if categorical else 'numeric'})
                if values.isna().any():
                    raise ValueError(f'R DESeq2 metadata contains missing values in {column}.')
                if categorical:
                    ordered = list(values.cat.categories) if isinstance(values.dtype, pd.CategoricalDtype) else list(pd.unique(values))
                    levels.extend({'column': column, 'value': str(value)} for value in ordered)
            for group in contrast[1:]:
                if str(group) not in set(meta[contrast[0]].astype(str)):
                    raise ValueError(f'R DESeq2 contrast group is absent: {group}')
            pd.DataFrame(types).to_csv(work / 'types.csv', index=False)
            pd.DataFrame(levels, columns=['column', 'value']).to_csv(work / 'levels.csv', index=False)
            pd.DataFrame([{'design': design, 'factor': contrast[0], 'numerator': str(contrast[1]),
                           'denominator': str(contrast[2]), 'adjustment': adjustment,
                           'alpha': float(alpha), 'shrinkage': shrinkage}]).to_csv(work / 'settings.csv', index=False)
            script = work / 'run.R'
            script.write_text(_R_SCRIPT, encoding='utf-8')
            process = _run_r(executable, [script, work], timeout)
            result = pd.read_csv(work / 'results.csv', index_col=0)
            normalized = pd.read_csv(work / 'normalized.csv', index_col=0)
            if list(result.index) != gene_ids or list(normalized.index) != gene_ids or list(normalized.columns) != sample_ids:
                raise RuntimeError('R DESeq2 returned misaligned feature/sample identifiers.')
            result.index = counts.index.copy()
            normalized.index, normalized.columns = counts.index.copy(), counts.columns.copy()
            dispersions = pd.read_csv(work / 'dispersions.csv', index_col=0)
            if list(dispersions.index) != gene_ids:
                raise RuntimeError('R DESeq2 returned misaligned dispersion identifiers.')
            dispersions.index = counts.index.copy()
            dispersions = dispersions.rename(columns={'dispGeneEst': 'genewise_dispersions', 'dispFit': 'fitted_dispersions', 'dispersion': 'dispersions'})
            shrunk = None
            if shrinkage == 'apeglm':
                shrunk = pd.read_csv(work / 'shrunk.csv', index_col=0)
                if list(shrunk.index) != gene_ids:
                    raise RuntimeError('R DESeq2 returned misaligned shrunken identifiers.')
                shrunk.index = counts.index.copy()
            runtime = pd.read_csv(work / 'runtime.csv').iloc[0].to_dict()
            runtime.update({'rscript_path': executable, 'independent_filtering': True,
                            'alpha': float(alpha), 'p_adjust_method': adjustment,
                            'r_messages': process.stderr.decode('utf-8', errors='replace')[-6000:]})
            runtime["cache_policy"] = cache_policy_record()
            if cache_key and not cached and cache_writes_allowed("r_deseq_fit"):
                previous = _FIT_CACHE.get(key)
                _FIT_CACHE[key] = folder
                _FIT_CACHE.move_to_end(key)
                retained_in_cache = True
                if previous is not None and previous is not folder:
                    previous.cleanup()
                while len(_FIT_CACHE) > 4:
                    _, old = _FIT_CACHE.popitem(last=False)
                    old.cleanup()
            return {'results': result, 'shrunk_results': shrunk, 'dispersion_table': dispersions,
                    'normalized_counts': normalized, 'runtime': runtime}
        except Exception:
            if cached:
                _FIT_CACHE.pop(key, None)
            folder.cleanup()
            raise
        finally:
            if not retained_in_cache:
                folder.cleanup()
