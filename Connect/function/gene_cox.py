"""Gene-wise Cox proportional-hazards analysis for Gene2DiseaseTools.

The implementation uses statsmodels' unpenalized ``PHReg`` model so the
desktop application does not acquire a second survival-analysis dependency.
It supports one-gene-at-a-time univariable and covariate-adjusted models,
reports hazard ratios per within-cohort expression SD by default, and applies
multiple-testing correction separately within each fitted model family.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy.stats import norm
from statsmodels.duration.hazard_regression import PHReg
from statsmodels.stats.multitest import multipletests


def _float_array(values: pd.Series | pd.DataFrame) -> np.ndarray:
    """Convert pandas nullable numerics to NumPy, mapping ``pd.NA`` to NaN."""
    return values.to_numpy(dtype=float, na_value=np.nan)


def _bool_array(values: pd.Series | pd.DataFrame) -> np.ndarray:
    """Convert pandas nullable booleans to NumPy, mapping ``pd.NA`` to False."""
    return values.to_numpy(dtype=bool, na_value=False)


def _normalise_adjustment(method: str) -> tuple[str, str]:
    value = str(method or "BH").strip().upper().replace("_", "-")
    if value in {"BH", "FDR-BH", "BENJAMINI-HOCHBERG"}:
        return "BH", "fdr_bh"
    if value in {"BY", "FDR-BY", "BENJAMINI-YEKUTIEL"}:
        return "BY", "fdr_by"
    raise ValueError("p_adjust_method must be BH or BY.")


def _adjust_pvalues(values: pd.Series, method: str) -> pd.Series:
    _, statsmodels_method = _normalise_adjustment(method)
    numeric = pd.to_numeric(values, errors="coerce")
    adjusted = pd.Series(np.nan, index=numeric.index, dtype=float)
    valid = numeric.notna() & numeric.between(0.0, 1.0)
    if valid.any():
        adjusted.loc[valid] = multipletests(
            _float_array(numeric.loc[valid]), method=statsmodels_method
        )[1]
    return adjusted


def _normalise_models(models: str | Sequence[str]) -> list[str]:
    if isinstance(models, str):
        raw = [part for part in models.replace(";", ",").split(",") if part.strip()]
    else:
        raw = list(models)
    aliases = {
        "univariate": "univariable",
        "single": "univariable",
        "unadjusted": "univariable",
        "adjusted": "multivariable",
        "multivariate": "multivariable",
    }
    result: list[str] = []
    for item in raw or ["univariable", "multivariable"]:
        value = aliases.get(str(item).strip().casefold(), str(item).strip().casefold())
        if value not in {"univariable", "multivariable"}:
            raise ValueError("models may contain only univariable and multivariable.")
        if value not in result:
            result.append(value)
    return result


def _clean_sample_ids(values: pd.Series | pd.Index) -> pd.Index:
    return pd.Index(pd.Series(values, dtype="string").str.strip().astype(str))


def _prepare_covariates(
    clinical: pd.DataFrame,
    *,
    continuous_covariates: Sequence[str],
    categorical_covariates: Sequence[str],
) -> tuple[pd.DataFrame, pd.Series, dict[str, str]]:
    covariates = pd.DataFrame(index=clinical.index)
    complete = pd.Series(True, index=clinical.index, dtype=bool)
    references: dict[str, str] = {}

    for column in continuous_covariates:
        values = pd.to_numeric(clinical[column], errors="coerce")
        covariates[str(column)] = values
        complete &= values.notna() & np.isfinite(values)

    for column in categorical_covariates:
        raw = clinical[column].astype("string").str.strip()
        valid = raw.notna() & raw.ne("") & ~raw.str.casefold().isin(
            {"nan", "none", "null", "na"}
        )
        complete &= valid
        levels = sorted(raw.loc[valid].astype(str).unique(), key=str.casefold)
        if not levels:
            continue
        references[str(column)] = levels[0]
        categorical = pd.Categorical(raw, categories=levels)
        dummies = pd.get_dummies(
            categorical,
            prefix=str(column),
            prefix_sep="=",
            drop_first=True,
            dtype=float,
        )
        dummies.index = clinical.index
        covariates = pd.concat([covariates, dummies], axis=1)
    return covariates, complete, references


def analyze_gene_cox(
    expression: pd.DataFrame,
    clinical: pd.DataFrame,
    *,
    sample_col: str,
    time_col: str,
    event_col: str,
    models: str | Sequence[str] = ("univariable", "multivariable"),
    continuous_covariates: Sequence[str] = (),
    categorical_covariates: Sequence[str] = (),
    standardize_expression: bool = True,
    standardize_continuous: bool = True,
    min_samples: int = 20,
    min_events: int = 5,
    ties: str = "efron",
    p_adjust_method: str = "BH",
) -> tuple[pd.DataFrame, dict]:
    """Fit gene-wise Cox PH models to an aligned gene-by-sample matrix.

    Parameters
    ----------
    expression:
        Gene-by-sample numeric matrix with unique gene identifiers as its index.
    clinical:
        Sample-level metadata containing survival time, event status, and any
        requested covariates.

    Returns
    -------
    results, audit
        One result row per gene/model and a serialisable analysis audit.
    """

    expression = pd.DataFrame(expression).copy()
    clinical = pd.DataFrame(clinical).copy()
    if expression.empty:
        raise ValueError("Cox analysis requires a non-empty expression matrix.")
    if expression.index.has_duplicates:
        raise ValueError("Cox analysis requires unique gene identifiers.")
    required = [sample_col, time_col, event_col, *continuous_covariates, *categorical_covariates]
    missing = [column for column in required if column not in clinical.columns]
    if missing:
        raise ValueError(f"Clinical metadata columns are missing: {missing}")
    if clinical[sample_col].astype("string").str.strip().duplicated().any():
        raise ValueError("Clinical metadata contains duplicate sample identifiers.")
    if int(min_samples) < 3:
        raise ValueError("min_samples must be at least 3.")
    if int(min_events) < 1:
        raise ValueError("min_events must be at least 1.")
    ties = str(ties or "efron").strip().casefold()
    if ties not in {"efron", "breslow"}:
        raise ValueError("ties must be efron or breslow.")
    adjustment_label, _ = _normalise_adjustment(p_adjust_method)
    model_names = _normalise_models(models)
    if "multivariable" in model_names and not (
        continuous_covariates or categorical_covariates
    ):
        raise ValueError(
            "multivariable Cox requires at least one continuous or categorical covariate."
        )

    expression.columns = _clean_sample_ids(expression.columns)
    expression.index = expression.index.astype("string").str.strip().astype(str)
    if expression.columns.duplicated().any():
        raise ValueError("Expression matrix contains duplicate sample columns.")
    clinical[sample_col] = clinical[sample_col].astype("string").str.strip().astype(str)
    clinical = clinical.set_index(sample_col, drop=False)
    matched_samples = [sample for sample in clinical.index if sample in expression.columns]
    if not matched_samples:
        raise ValueError("No clinical sample identifiers matched expression columns.")
    clinical = clinical.loc[matched_samples].copy()
    expression = expression.loc[:, matched_samples]

    survival_time = pd.to_numeric(clinical[time_col], errors="coerce")
    survival_event = pd.to_numeric(clinical[event_col], errors="coerce")
    survival_complete = (
        survival_time.notna()
        & np.isfinite(survival_time)
        & survival_time.gt(0)
        & survival_event.isin([0, 1])
    )
    covariate_frame, covariate_complete, reference_levels = _prepare_covariates(
        clinical,
        continuous_covariates=[str(value) for value in continuous_covariates],
        categorical_covariates=[str(value) for value in categorical_covariates],
    )
    if "multivariable" in model_names and covariate_frame.shape[1] == 0:
        raise ValueError(
            "The requested multivariable Cox model has no estimable covariate "
            "columns after categorical reference coding."
        )

    records: list[dict] = []
    normal_critical = float(norm.ppf(0.975))
    numeric_expression = expression.apply(pd.to_numeric, errors="coerce")
    survival_time_values = _float_array(survival_time)
    survival_event_values = _float_array(survival_event)
    survival_complete_values = _bool_array(survival_complete)
    covariate_complete_values = _bool_array(covariate_complete)

    for gene, row in numeric_expression.iterrows():
        gene_values = _float_array(row)
        gene_finite = np.isfinite(gene_values)
        for model_name in model_names:
            adjusted = model_name == "multivariable"
            valid = survival_complete_values & gene_finite
            if adjusted:
                valid &= covariate_complete_values
            n = int(valid.sum())
            events = int(survival_event_values[valid].sum()) if n else 0
            base_record = {
                "geneid": str(gene),
                "model": model_name,
                "beta_logHR": math.nan,
                "SE": math.nan,
                "z": math.nan,
                "pvalue": math.nan,
                "HR": math.nan,
                "HR_CI95_lower": math.nan,
                "HR_CI95_upper": math.nan,
                "risk_direction": "undetermined",
                "n": n,
                "events": events,
                "parameter_count": 1,
                "events_per_parameter": math.nan,
                "fit_status": "not_fitted",
                "fit_warning": "",
            }
            if n < int(min_samples):
                base_record["fit_status"] = "insufficient_samples"
                records.append(base_record)
                continue
            if events < int(min_events):
                base_record["fit_status"] = "insufficient_events"
                records.append(base_record)
                continue

            gene_used = gene_values[valid]
            expression_sd = float(np.std(gene_used, ddof=1))
            if not np.isfinite(expression_sd) or expression_sd <= 0:
                base_record["fit_status"] = "constant_expression"
                records.append(base_record)
                continue
            expression_used = (
                (gene_used - float(np.mean(gene_used))) / expression_sd
                if standardize_expression
                else gene_used
            )
            design = pd.DataFrame({"expression": expression_used})
            if adjusted:
                covariates_used = covariate_frame.loc[valid].reset_index(drop=True).copy()
                for column in continuous_covariates:
                    column = str(column)
                    values = _float_array(
                        pd.to_numeric(covariates_used[column], errors="coerce")
                    )
                    if standardize_continuous:
                        scale = float(np.std(values, ddof=1))
                        if not np.isfinite(scale) or scale <= 0:
                            base_record["fit_status"] = f"constant_covariate:{column}"
                            records.append(base_record)
                            design = None
                            break
                        values = (values - float(np.mean(values))) / scale
                    covariates_used[column] = values
                if design is None:
                    continue
                design = pd.concat([design, covariates_used], axis=1)

            x = _float_array(design)
            parameter_count = int(x.shape[1])
            base_record["parameter_count"] = parameter_count
            base_record["events_per_parameter"] = events / parameter_count
            if parameter_count < 1 or np.linalg.matrix_rank(x) < parameter_count:
                base_record["fit_status"] = "singular_design"
                records.append(base_record)
                continue

            try:
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter("always")
                    fitted = PHReg(
                        survival_time_values[valid],
                        x,
                        status=survival_event_values[valid],
                        ties=ties,
                        missing="raise",
                    ).fit(disp=0)
                beta = float(fitted.params[0])
                se = float(fitted.bse[0])
                if not np.isfinite(beta) or not np.isfinite(se) or se <= 0:
                    raise ValueError("non-finite Cox coefficient or standard error")
                z_value = beta / se
                pvalue = float(2.0 * norm.sf(abs(z_value)))
                ci_low = beta - normal_critical * se
                ci_high = beta + normal_critical * se
                warning_text = "; ".join(
                    dict.fromkeys(str(item.message) for item in caught)
                )
                base_record.update({
                    "beta_logHR": beta,
                    "SE": se,
                    "z": z_value,
                    "pvalue": pvalue,
                    "HR": float(np.exp(np.clip(beta, -700, 700))),
                    "HR_CI95_lower": float(np.exp(np.clip(ci_low, -700, 700))),
                    "HR_CI95_upper": float(np.exp(np.clip(ci_high, -700, 700))),
                    "risk_direction": (
                        "higher_expression_higher_risk"
                        if beta > 0 else "higher_expression_lower_risk"
                        if beta < 0 else "neutral"
                    ),
                    "fit_status": "ok_with_warning" if warning_text else "ok",
                    "fit_warning": warning_text,
                })
            except Exception as exc:
                base_record["fit_status"] = f"fit_failed:{type(exc).__name__}"
                base_record["fit_warning"] = str(exc)
            records.append(base_record)

    results = pd.DataFrame(records)
    results["padj"] = np.nan
    for model_name in model_names:
        mask = results["model"].eq(model_name)
        results.loc[mask, "padj"] = _adjust_pvalues(
            results.loc[mask, "pvalue"], adjustment_label
        )
    results["p_adjust_method"] = adjustment_label
    results["ties"] = ties
    results["expression_effect_scale"] = (
        "per_1_within_cohort_SD" if standardize_expression else "per_1_input_unit"
    )
    results = results.sort_values(
        ["model", "pvalue", "geneid"],
        ascending=[True, True, True],
        na_position="last",
        kind="mergesort",
    ).reset_index(drop=True)

    audit = {
        "engine": "statsmodels.duration.PHReg",
        "models": model_names,
        "ties": ties,
        "p_adjust_method": adjustment_label,
        "standardize_expression": bool(standardize_expression),
        "standardize_continuous_covariates": bool(standardize_continuous),
        "continuous_covariates": [str(value) for value in continuous_covariates],
        "categorical_covariates": [str(value) for value in categorical_covariates],
        "categorical_reference_levels": reference_levels,
        "min_samples": int(min_samples),
        "min_events": int(min_events),
        "matched_sample_count": int(len(matched_samples)),
        "valid_survival_sample_count": int(survival_complete.sum()),
        "gene_count": int(len(expression)),
        "fit_status_counts": {
            str(key): int(value)
            for key, value in results["fit_status"].value_counts(dropna=False).items()
        },
        "event_encoding": "0=censored; 1=event",
        "time_filter": "> 0",
    }
    return results, audit


def meta_analyze_gene_cox(
    cohort_results: Mapping[str, pd.DataFrame],
    *,
    min_studies: int = 2,
    method_re: str = "PM",
    p_adjust_method: str = "BH",
) -> pd.DataFrame:
    """Meta-analyze aligned Cox log-HR estimates across independent cohorts."""

    if len(cohort_results) < int(min_studies):
        raise ValueError("Cox meta-analysis requires at least min_studies cohorts.")
    try:
        from function.advanced_statistics import effect_size_meta_analysis
    except ImportError:
        from Connect.function.advanced_statistics import effect_size_meta_analysis

    prepared: dict[str, pd.DataFrame] = {}
    for label, table in cohort_results.items():
        frame = pd.DataFrame(table).copy()
        required = {"geneid", "model", "beta_logHR", "SE"}
        missing = required.difference(frame.columns)
        if missing:
            raise ValueError(f"Cox result {label} is missing columns: {sorted(missing)}")
        frame["geneid"] = frame["geneid"].astype("string").str.strip().astype(str)
        frame["beta_logHR"] = pd.to_numeric(frame["beta_logHR"], errors="coerce")
        frame["SE"] = pd.to_numeric(frame["SE"], errors="coerce")
        if frame.duplicated(["geneid", "model"]).any():
            raise ValueError(f"Cox result {label} contains duplicate gene/model rows.")
        prepared[str(label)] = frame

    lookups: dict[str, dict[tuple[str, str], tuple[object, object]]] = {}
    for label, frame in prepared.items():
        lookups[label] = {
            (str(gene), str(model)): (beta, se)
            for gene, model, beta, se in frame[
                ["geneid", "model", "beta_logHR", "SE"]
            ].itertuples(index=False, name=None)
        }
    keys = sorted(set().union(*[set(lookup) for lookup in lookups.values()]))
    records: list[dict] = []
    for gene, model in keys:
        effects: list[float] = []
        standard_errors: list[float] = []
        labels: list[str] = []
        for label, lookup in lookups.items():
            values = lookup.get((gene, model))
            if values is None:
                continue
            beta_value, se_value = values
            if pd.isna(beta_value) or pd.isna(se_value):
                continue
            beta = float(beta_value)
            se = float(se_value)
            if np.isfinite(beta) and np.isfinite(se) and se > 0:
                effects.append(beta)
                standard_errors.append(se)
                labels.append(label)
        if len(effects) < int(min_studies):
            continue
        summary = effect_size_meta_analysis(
            effects,
            standard_errors,
            method_re=method_re,
            study_names=labels,
        )
        direction = (
            "concordant_higher_risk"
            if all(value > 0 for value in effects)
            else "concordant_lower_risk"
            if all(value < 0 for value in effects)
            else "discordant"
        )
        records.append({
            "geneid": gene,
            "model": model,
            "k_studies": len(effects),
            "studies": ";".join(labels),
            "direction_consistency": direction,
            "fixed_beta_logHR": summary.fixed_effect,
            "fixed_SE": summary.fixed_se,
            "fixed_pvalue": summary.fixed_pvalue,
            "fixed_HR": float(np.exp(np.clip(summary.fixed_effect, -700, 700))),
            "random_beta_logHR": summary.random_effect,
            "random_SE": summary.random_se,
            "random_pvalue": summary.random_pvalue,
            "random_HR": float(np.exp(np.clip(summary.random_effect, -700, 700))),
            "random_HR_CI95_lower": float(np.exp(np.clip(summary.random_ci_low, -700, 700))),
            "random_HR_CI95_upper": float(np.exp(np.clip(summary.random_ci_high, -700, 700))),
            "HKSJ_pvalue": summary.random_hksj_pvalue,
            "Q": summary.q_statistic,
            "Q_pvalue": summary.q_pvalue,
            "I2": summary.i2,
            "tau2": summary.tau2,
            "method_re": summary.method_re,
            "cohort_beta_logHR": ";".join(
                f"{label}={value:.12g}" for label, value in zip(labels, effects)
            ),
        })
    result = pd.DataFrame(records)
    if result.empty:
        return result
    result["random_padj"] = np.nan
    result["HKSJ_padj"] = np.nan
    for model in result["model"].unique():
        mask = result["model"].eq(model)
        result.loc[mask, "random_padj"] = _adjust_pvalues(
            result.loc[mask, "random_pvalue"], p_adjust_method
        )
        result.loc[mask, "HKSJ_padj"] = _adjust_pvalues(
            result.loc[mask, "HKSJ_pvalue"], p_adjust_method
        )
    result["p_adjust_method"] = _normalise_adjustment(p_adjust_method)[0]
    return result.sort_values(
        ["model", "random_pvalue", "geneid"],
        na_position="last",
        kind="mergesort",
    ).reset_index(drop=True)


__all__ = ["analyze_gene_cox", "meta_analyze_gene_cox"]
