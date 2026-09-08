"""Create merged common-gene heatmaps with thin Dataset/Group/Sex tracks."""

from __future__ import annotations

import argparse
import json
import os
from collections import OrderedDict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Patch
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage
from scipy.spatial.distance import pdist


DATASET_COLORS = {
    # Keep the three annotation vocabularies visually independent: dataset
    # colors must not be reused for Group or Sex categories.
    "CPTAC": "#6A3D9A",
    "CPTAC_trans": "#6A3D9A",
    "GSE50081": "#1F78B4",
    "GSE31210": "#E6AB02",
    "GSE31210_count": "#E6AB02",
    "Shared Control": "#7F7F7F",
}
GROUP_COLORS = {
    "normal": "#009E73",
    "tumor": "#D55E00",
    "adenocarcinoma": "#A6761D",
    "squamous": "#E7298A",
}
SEX_COLORS = {"Male": "#56B4E9", "Female": "#CC79A7", "Unknown": "#BDBDBD"}
SEX_ORDER = ("Male", "Female", "Unknown")
GROUP_ORDER = ("tumor", "normal")
DATASET_GROUP_ORDER = ("normal", "tumor")
SHARED_CONTROL_LABEL = "Shared Control"
COLUMN_ORDER_SEX_FIRST = "sex_group_dataset"
COLUMN_ORDER_DATASET_FIRST = "dataset_group"


def parse_pairs(values, name):
    result = OrderedDict()
    for value in values or []:
        if "=" not in value:
            raise ValueError(f"{name} must use LABEL=PATH: {value}")
        label, path = value.split("=", 1)
        label = label.strip()
        path = os.path.abspath(path.strip().strip('"'))
        if not label or not os.path.isfile(path):
            raise ValueError(f"Invalid or missing {name}: {value}")
        result[label] = path
    return result


def find_column(frame, names):
    lookup = {str(column).strip().casefold(): column for column in frame.columns}
    return next((lookup[name.casefold()] for name in names if name.casefold() in lookup), None)


def significant_gene_set(path, threshold):
    frame = pd.read_csv(path, low_memory=False)
    gene_col = find_column(frame, ("gene_name", "gene", "feature_name", "feature_id"))
    fdr_col = find_column(frame, ("fdr", "padj", "qvalue", "q_value", "adjusted_pvalue"))
    pvalue_col = find_column(frame, ("pvalue", "p_value", "p-value"))
    if gene_col is None or fdr_col is None:
        raise ValueError(f"{path} needs gene_name and FDR/padj columns.")
    work = frame[[gene_col, fdr_col] + ([pvalue_col] if pvalue_col else [])].copy()
    work[gene_col] = work[gene_col].astype(str).str.strip()
    work[fdr_col] = pd.to_numeric(work[fdr_col], errors="coerce")
    if pvalue_col:
        work[pvalue_col] = pd.to_numeric(work[pvalue_col], errors="coerce")
        work = work.sort_values([gene_col, pvalue_col], na_position="last")
    work = work.drop_duplicates(gene_col, keep="first")
    genes = work.loc[(work[fdr_col] < threshold) & work[gene_col].ne(""), gene_col]
    return set(genes)


def read_expression(path, sample_names=None):
    frame = pd.read_csv(path, low_memory=False)
    gene_col = find_column(frame, ("gene_name", "gene", "feature_name", "feature_id"))
    if gene_col is None:
        gene_col = frame.columns[0]
    if sample_names is not None:
        sample_names = [str(sample).strip() for sample in sample_names]
        missing_samples = [sample for sample in sample_names if sample not in frame.columns]
        if missing_samples:
            raise ValueError(
                f"Expression matrix {path} is missing metadata samples: {missing_samples[:5]}"
            )
        frame = frame[[gene_col] + sample_names].copy()
    genes = frame[gene_col].astype(str).str.strip()
    matrix = frame.drop(columns=[gene_col]).apply(pd.to_numeric, errors="coerce")
    matrix.index = genes
    matrix = matrix.loc[~matrix.index.isin(("", "nan", "None"))]
    if matrix.index.duplicated().any():
        matrix = matrix.groupby(level=0, sort=False).mean()
    return matrix


def read_metadata(path):
    frame = pd.read_csv(path, low_memory=False)
    sample_col = find_column(frame, ("sample", "sample_id", "expression_sample", "agent_sample"))
    group_col = find_column(frame, ("group", "condition", "status", "comparison_group"))
    sex_col = find_column(frame, ("sex", "gender"))
    if sample_col is None or group_col is None or sex_col is None:
        raise ValueError(f"{path} needs sample, group/condition, and sex columns.")
    metadata = frame[[sample_col, group_col, sex_col]].copy()
    metadata.columns = ["sample", "group", "sex"]
    metadata["sample"] = metadata["sample"].astype(str).str.strip()
    metadata["group"] = metadata["group"].astype(str).str.strip().str.casefold()
    sex = metadata["sex"].astype(str).str.strip().str.casefold()
    metadata["sex"] = np.where(sex.eq("male"), "Male", np.where(sex.eq("female"), "Female", "Unknown"))
    if metadata["sample"].duplicated().any():
        raise ValueError(f"Duplicate sample identifiers in metadata: {path}")
    return metadata


def safe_linkage(values, axis=0):
    array = np.asarray(values, dtype=float)
    if axis == 1:
        array = array.T
    if array.shape[0] < 2:
        return None
    distances = pdist(np.nan_to_num(array, nan=0.0), metric="euclidean")
    if not distances.size or not np.all(np.isfinite(distances)):
        return None
    return linkage(distances, method="average", optimal_ordering=array.shape[0] <= 300)


def prepare_merged(
    result_files,
    expression_files,
    metadata_files,
    threshold,
    column_order_mode=COLUMN_ORDER_SEX_FIRST,
    deduplicate_shared_controls=True,
    selected_genes=None,
    sex_order_within_group=False,
):
    labels = list(result_files)
    if set(labels) != set(expression_files) or set(labels) != set(metadata_files):
        raise ValueError("Result, expression, and metadata labels must match exactly.")
    if column_order_mode not in (COLUMN_ORDER_SEX_FIRST, COLUMN_ORDER_DATASET_FIRST):
        raise ValueError(
            "column_order_mode must be sex_group_dataset or dataset_group."
        )
    strict_common = sorted(set.intersection(*(
        significant_gene_set(result_files[label], threshold) for label in labels
    )))
    if selected_genes:
        requested = []
        seen = set()
        for value in selected_genes:
            gene = str(value).strip()
            key = gene.casefold()
            if gene and key not in seen:
                requested.append(gene)
                seen.add(key)
        common = requested
    else:
        common = strict_common
    if not common:
        raise ValueError("No genes are FDR-significant in every dataset.")

    source_blocks = OrderedDict()
    presence_rows = []
    for label in labels:
        metadata = read_metadata(metadata_files[label])
        samples = metadata["sample"].tolist()
        expression = read_expression(expression_files[label], sample_names=samples)
        present_genes = [gene for gene in common if gene in expression.index]
        missing_genes = sorted(set(common) - set(present_genes))
        presence_rows.append({
            "dataset": label,
            "selection_mode": "selected_genes" if selected_genes else "strict_common_fdr",
            "requested_common_genes": len(common),
            "present_common_genes": len(present_genes),
            "missing_common_genes": len(missing_genes),
            "missing_gene_examples": ";".join(missing_genes[:20]),
        })
        expression = expression.loc[present_genes, samples].apply(pd.to_numeric, errors="coerce")
        meta = metadata.set_index("sample").loc[samples].reset_index()
        source_blocks[label] = (expression, meta)

    genes_present_everywhere = set.intersection(*(
        set(expression.index) for expression, _ in source_blocks.values()
    ))
    # Preserve the requested key-gene ranking until the optional row
    # clustering step determines the displayed order.
    display_genes = [gene for gene in common if gene in genes_present_everywhere]
    if not display_genes:
        raise ValueError("None of the requested genes are present in every expression matrix.")
    normal_occurrences = {}
    for _, meta in source_blocks.values():
        for sample in meta.loc[meta["group"].eq("normal"), "sample"]:
            normal_occurrences[sample] = normal_occurrences.get(sample, 0) + 1

    unique_profiles = OrderedDict()
    unique_metadata = OrderedDict()
    for label, (expression, meta) in source_blocks.items():
        meta_by_sample = meta.set_index("sample")
        for sample in expression.columns:
            group = str(meta_by_sample.at[sample, "group"])
            sex = str(meta_by_sample.at[sample, "sex"])
            is_shared_control = (
                bool(deduplicate_shared_controls)
                and group == "normal"
                and normal_occurrences.get(sample, 0) == len(labels)
            )
            display_dataset = SHARED_CONTROL_LABEL if is_shared_control else label
            merged_sample = f"{display_dataset}::{sample}"
            profile = expression.loc[display_genes, sample].astype(float)
            if merged_sample in unique_profiles:
                existing = unique_profiles[merged_sample].to_numpy(dtype=float)
                incoming = profile.to_numpy(dtype=float)
                if not np.allclose(existing, incoming, rtol=1e-8, atol=1e-10, equal_nan=True):
                    max_difference = float(np.nanmax(np.abs(existing - incoming)))
                    raise ValueError(
                        f"Shared control {sample} has inconsistent expression values across "
                        f"datasets (maximum absolute difference={max_difference:g})."
                    )
                existing_meta = unique_metadata[merged_sample]
                if existing_meta["sex"] != sex or existing_meta["group"] != group:
                    raise ValueError(
                        f"Shared control {sample} has inconsistent sex/group metadata."
                    )
                existing_meta["source_dataset"] += f";{label}"
                continue
            unique_profiles[merged_sample] = profile
            unique_metadata[merged_sample] = {
                "merged_sample": merged_sample,
                "dataset": display_dataset,
                "source_dataset": label,
                "sample": sample,
                "group": group,
                "sex": sex,
                "is_shared_control": bool(is_shared_control),
            }

    metadata = pd.DataFrame(unique_metadata.values())
    raw_merged = pd.DataFrame(unique_profiles, index=display_genes)
    if column_order_mode == COLUMN_ORDER_DATASET_FIRST:
        merged = pd.DataFrame(index=raw_merged.index, columns=raw_merged.columns, dtype=float)
        for dataset in dict.fromkeys(metadata["dataset"].astype(str)):
            columns = metadata.loc[
                metadata["dataset"].eq(dataset), "merged_sample"
            ].tolist()
            block = raw_merged.loc[:, columns]
            row_mean = block.mean(axis=1)
            row_sd = block.std(axis=1, ddof=0).replace(0, 1.0)
            merged.loc[:, columns] = block.sub(row_mean, axis=0).div(row_sd, axis=0)
        merged = merged.fillna(0.0)
    else:
        row_mean = raw_merged.mean(axis=1)
        row_sd = raw_merged.std(axis=1, ddof=0).replace(0, 1.0)
        merged = raw_merged.sub(row_mean, axis=0).div(row_sd, axis=0).fillna(0.0)
    shared_control_count = int(metadata["is_shared_control"].sum())
    for row in presence_rows:
        row["shared_control_pool_size"] = shared_control_count
        row["normal_controls_deduplicated"] = shared_control_count * (len(labels) - 1)

    ordered_columns = []
    column_linkages = []
    cursor = 0

    def _append_block(block_meta, block_label):
        nonlocal cursor
        block_samples = block_meta["merged_sample"].tolist()
        if not block_samples:
            return
        group_block = merged.loc[:, block_samples]
        group_link = safe_linkage(group_block.to_numpy(), axis=1)
        if group_link is not None:
            block_samples = [block_samples[index] for index in leaves_list(group_link)]
        ordered_columns.extend(block_samples)
        column_linkages.append((block_label, cursor, len(block_samples), group_link))
        cursor += len(block_samples)

    if column_order_mode == COLUMN_ORDER_DATASET_FIRST:
        dataset_order = labels + [SHARED_CONTROL_LABEL]
        for dataset in dataset_order:
            dataset_meta = metadata.loc[metadata["dataset"].eq(dataset)]
            if dataset_meta.empty:
                continue
            observed_groups = list(dict.fromkeys(dataset_meta["group"].astype(str)))
            ordered_groups = [
                group for group in DATASET_GROUP_ORDER if group in observed_groups
            ]
            ordered_groups.extend(
                group for group in observed_groups if group not in ordered_groups
            )
            for group in ordered_groups:
                group_meta = dataset_meta.loc[dataset_meta["group"].eq(group)]
                if sex_order_within_group:
                    observed_sexes = list(dict.fromkeys(group_meta["sex"].astype(str)))
                    ordered_sexes = [sex for sex in SEX_ORDER if sex in observed_sexes]
                    ordered_sexes.extend(
                        sex for sex in observed_sexes if sex not in ordered_sexes
                    )
                    for sex in ordered_sexes:
                        _append_block(
                            group_meta.loc[group_meta["sex"].eq(sex)],
                            f"{dataset}::{group}::{sex}",
                        )
                else:
                    _append_block(group_meta, f"{dataset}::{group}")
    else:
        observed_sexes = list(dict.fromkeys(metadata["sex"].astype(str)))
        ordered_sexes = [sex for sex in SEX_ORDER if sex in observed_sexes]
        ordered_sexes.extend(sex for sex in observed_sexes if sex not in ordered_sexes)
        dataset_order = labels + [SHARED_CONTROL_LABEL]
        for sex in ordered_sexes:
            sex_meta = metadata.loc[metadata["sex"].eq(sex)]
            observed_groups = list(dict.fromkeys(sex_meta["group"].astype(str)))
            ordered_groups = [group for group in GROUP_ORDER if group in observed_groups]
            ordered_groups.extend(group for group in observed_groups if group not in ordered_groups)
            for group in ordered_groups:
                group_meta = sex_meta.loc[sex_meta["group"].eq(group)]
                observed_datasets = list(dict.fromkeys(group_meta["dataset"].astype(str)))
                ordered_datasets = [
                    dataset for dataset in dataset_order if dataset in observed_datasets
                ]
                ordered_datasets.extend(
                    dataset for dataset in observed_datasets if dataset not in ordered_datasets
                )
                for dataset in ordered_datasets:
                    _append_block(
                        group_meta.loc[group_meta["dataset"].eq(dataset)],
                        f"{sex}::{group}::{dataset}",
                    )
    merged = merged.loc[:, ordered_columns]
    metadata = metadata.set_index("merged_sample").loc[ordered_columns].reset_index()
    return merged, metadata, pd.DataFrame(presence_rows), common, column_linkages


def _control_source_cohort(sample):
    sample = str(sample)
    if sample.startswith("GSE31210_"):
        return "GSE31210"
    if sample.startswith("GSE10799_"):
        return "GSE10799"
    if sample.startswith("LUADN_"):
        return "CPTAC_LUADN"
    return "Unknown"


def build_shared_control_qc(matrix, metadata):
    """Rank plotted shared controls against the median control profile."""
    controls = metadata.loc[metadata["group"].eq("normal")].copy()
    columns = controls["merged_sample"].tolist()
    if not columns:
        return pd.DataFrame(), pd.DataFrame()
    values = matrix[columns].to_numpy(dtype=float)
    centroid = np.nanmedian(values, axis=1)
    rows = []
    for column, sample, sex in controls[["merged_sample", "sample", "sex"]].itertuples(index=False):
        profile = matrix[column].to_numpy(dtype=float)
        valid = np.isfinite(profile) & np.isfinite(centroid)
        correlation = np.nan
        if valid.sum() >= 3 and np.std(profile[valid]) > 0 and np.std(centroid[valid]) > 0:
            correlation = float(np.corrcoef(profile[valid], centroid[valid])[0, 1])
        opposite = (
            valid & (np.sign(profile) != 0) & (np.sign(centroid) != 0)
            & (np.sign(profile) != np.sign(centroid))
        )
        rows.append({
            "sample": sample,
            "source_cohort": _control_source_cohort(sample),
            "sex": sex,
            "mean_row_zscore": float(np.nanmean(profile)),
            "median_row_zscore": float(np.nanmedian(profile)),
            "correlation_with_control_median": correlation,
            "rmse_from_control_median": float(np.sqrt(np.nanmean((profile - centroid) ** 2))),
            "opposite_sign_gene_fraction": float(np.mean(opposite)),
        })
    qc = pd.DataFrame(rows).sort_values(
        ["mean_row_zscore", "rmse_from_control_median"], ascending=[False, False]
    )
    cohort_summary = qc.groupby("source_cohort", sort=False).agg(
        sample_count=("sample", "size"),
        mean_row_zscore=("mean_row_zscore", "mean"),
        mean_correlation_with_control_median=("correlation_with_control_median", "mean"),
        mean_rmse_from_control_median=("rmse_from_control_median", "mean"),
    ).reset_index()
    return qc, cohort_summary


def select_readable_genes(matrix, metadata, top_n):
    if not top_n or len(matrix) <= top_n:
        return list(matrix.index)
    group_key = metadata["dataset"].astype(str) + "::" + metadata["group"].astype(str)
    means = []
    for key in dict.fromkeys(group_key):
        columns = metadata.loc[group_key.eq(key), "merged_sample"].tolist()
        means.append(matrix[columns].mean(axis=1).rename(key))
    score = pd.concat(means, axis=1).var(axis=1, ddof=0)
    return score.sort_values(ascending=False).head(int(top_n)).index.tolist()


def draw_track(ax, values, palette, label):
    categories = list(dict.fromkeys(values))
    colors = dict(palette)
    fallback = plt.get_cmap("tab20")
    for index, value in enumerate(categories):
        colors.setdefault(value, fallback(index % 20))
    ids = [categories.index(value) for value in values]
    ax.imshow(
        [ids], aspect="auto", interpolation="nearest",
        cmap=ListedColormap([colors[value] for value in categories]),
        vmin=-0.5, vmax=len(categories) - 0.5,
    )
    ax.set_xticks([])
    ax.set_yticks([0])
    ax.set_yticklabels([label], fontsize=7)
    ax.tick_params(axis="y", length=0, pad=3)
    for spine in ax.spines.values():
        spine.set_visible(False)
    return colors


def plot_heatmap(
    matrix,
    metadata,
    column_linkages,
    genes,
    title,
    show_row_labels,
    show_dendrograms=False,
    column_order_mode=COLUMN_ORDER_SEX_FIRST,
    show_row_dendrogram=None,
    show_column_dendrogram=None,
):
    if show_row_dendrogram is None:
        show_row_dendrogram = bool(show_dendrograms)
    if show_column_dendrogram is None:
        show_column_dendrogram = bool(show_dendrograms)
    data = matrix.loc[genes]
    row_link = safe_linkage(data.to_numpy(), axis=0)
    row_order = leaves_list(row_link).tolist() if row_link is not None else list(range(len(data)))
    data = data.iloc[row_order]
    n_genes, n_samples = data.shape

    fig_width = max(15.0, min(24.0, 12.0 + n_samples * 0.012))
    fig_height = 13.0 if show_row_labels else 17.0
    fig = plt.figure(figsize=(fig_width, fig_height))
    grid = GridSpec(
        5, 4, figure=fig,
        width_ratios=[0.11 if show_row_dendrogram else 0.001, 0.80, 0.025, 0.065],
        height_ratios=[0.75 if show_column_dendrogram else 0.001, 0.075, 0.075, 0.075, 10.0],
        wspace=0.025, hspace=0.012,
    )
    ax_row = fig.add_subplot(grid[4, 0])
    ax_top = fig.add_subplot(grid[0, 1])
    ax_dataset = fig.add_subplot(grid[1, 1])
    ax_group = fig.add_subplot(grid[2, 1])
    ax_sex = fig.add_subplot(grid[3, 1])
    ax_heat = fig.add_subplot(grid[4, 1])
    ax_cbar = fig.add_subplot(grid[4, 3])

    if show_row_dendrogram and row_link is not None:
        dendrogram(
            row_link, orientation="left", no_labels=True, color_threshold=0,
            above_threshold_color="#333333", ax=ax_row,
        )
        ax_row.invert_yaxis()
    ax_row.axis("off")
    ax_top.axis("off")
    top_box = ax_top.get_position()
    if show_column_dendrogram:
        for _, start, width, link in column_linkages:
            if link is None or width < 2:
                continue
            left = top_box.x0 + top_box.width * start / n_samples
            span = top_box.width * width / n_samples
            sub_ax = fig.add_axes([left, top_box.y0, span, top_box.height])
            dendrogram(
                link, orientation="top", no_labels=True, color_threshold=0,
                above_threshold_color="#333333", ax=sub_ax,
            )
            sub_ax.axis("off")

    dataset_values = metadata["dataset"].astype(str).tolist()
    group_values = metadata["group"].astype(str).tolist()
    sex_values = metadata["sex"].astype(str).tolist()
    dataset_colors = draw_track(ax_dataset, dataset_values, DATASET_COLORS, "Dataset")
    group_colors = draw_track(ax_group, group_values, GROUP_COLORS, "Group")
    sex_colors = draw_track(ax_sex, sex_values, SEX_COLORS, "Sex")

    cmap = LinearSegmentedColormap.from_list(
        "merged_expression", ["#2166AC", "#D1E5F0", "#FFFFFF", "#FDDBC7", "#B2182B"]
    )
    image = ax_heat.imshow(
        data.to_numpy(), aspect="auto", cmap=cmap, vmin=-2.5, vmax=2.5,
        interpolation="nearest", rasterized=(n_genes * n_samples > 30000),
    )
    ax_heat.set_xticks([])
    if show_row_labels:
        ax_heat.set_yticks(np.arange(n_genes))
        ax_heat.set_yticklabels(data.index, fontsize=max(5.2, min(8.0, 300 / n_genes)))
        ax_heat.yaxis.tick_right()
        ax_heat.tick_params(axis="y", length=0, pad=3)
    else:
        ax_heat.set_yticks([])
    if column_order_mode == COLUMN_ORDER_DATASET_FIRST:
        ax_heat.set_xlabel(
            "Dataset blocks; within each dataset: Control/normal then Tumor; "
            "Sex is annotation only",
            fontsize=8,
        )
        dataset_boundaries = [
            index for index in range(1, n_samples)
            if dataset_values[index] != dataset_values[index - 1]
        ]
        group_boundaries = [
            index for index in range(1, n_samples)
            if dataset_values[index] == dataset_values[index - 1]
            and group_values[index] != group_values[index - 1]
        ]
        sex_boundaries = [
            index for index in range(1, n_samples)
            if dataset_values[index] == dataset_values[index - 1]
            and group_values[index] == group_values[index - 1]
            and sex_values[index] != sex_values[index - 1]
        ]
        for boundary in dataset_boundaries:
            for ax in (ax_dataset, ax_group, ax_sex, ax_heat):
                ax.axvline(boundary - 0.5, color="#111111", linewidth=1.0)
        for boundary in group_boundaries:
            ax_group.axvline(boundary - 0.5, color="white", linewidth=0.6)
            ax_heat.axvline(boundary - 0.5, color="#666666", linewidth=0.45)
        for boundary in sex_boundaries:
            ax_sex.axvline(boundary - 0.5, color="white", linewidth=0.6)
            ax_heat.axvline(boundary - 0.5, color="#AAAAAA", linewidth=0.25)
    else:
        ax_heat.set_xlabel(
            "Male then Female; within each sex: tumor datasets then one shared "
            "normal-control block",
            fontsize=8,
        )
        sex_boundaries = [
            index for index in range(1, n_samples)
            if sex_values[index] != sex_values[index - 1]
        ]
        group_boundaries = [
            index for index in range(1, n_samples)
            if sex_values[index] == sex_values[index - 1]
            and group_values[index] != group_values[index - 1]
        ]
        dataset_boundaries = [
            index for index in range(1, n_samples)
            if sex_values[index] == sex_values[index - 1]
            and group_values[index] == group_values[index - 1]
            and dataset_values[index] != dataset_values[index - 1]
        ]
        for boundary in sex_boundaries:
            for ax in (ax_dataset, ax_group, ax_sex, ax_heat):
                ax.axvline(boundary - 0.5, color="#111111", linewidth=1.0)
        for boundary in group_boundaries:
            ax_group.axvline(boundary - 0.5, color="white", linewidth=0.6)
            ax_heat.axvline(boundary - 0.5, color="#666666", linewidth=0.45)
        for boundary in dataset_boundaries:
            ax_dataset.axvline(boundary - 0.5, color="white", linewidth=0.55)
            ax_heat.axvline(boundary - 0.5, color="#AAAAAA", linewidth=0.25)

    colorbar = fig.colorbar(image, cax=ax_cbar)
    colorbar.set_label(
        (
            "Within-dataset gene row Z-score"
            if column_order_mode == COLUMN_ORDER_DATASET_FIRST else
            "Unique-sample gene row Z-score"
        ),
        fontsize=8,
    )
    colorbar.ax.tick_params(labelsize=7)

    legend_groups = [
        ("Dataset", dataset_values, dataset_colors),
        ("Group", group_values, group_colors),
        ("Sex", sex_values, sex_colors),
    ]
    handles = []
    for heading, values, colors in legend_groups:
        handles.append(Patch(facecolor="none", edgecolor="none", label=heading))
        handles.extend(
            Patch(facecolor=colors[value], edgecolor="none", label=str(value))
            for value in dict.fromkeys(values)
        )
    fig.legend(
        handles=handles, loc="upper center", bbox_to_anchor=(0.55, 0.995),
        ncol=min(12, len(handles)), frameon=False, fontsize=7,
        handlelength=1.0, columnspacing=0.8,
    )
    fig.suptitle(title, y=0.972, fontsize=13, fontweight="bold")
    fig.subplots_adjust(left=0.03, right=0.94, bottom=0.045, top=0.92)

    row_order_table = pd.DataFrame({
        "order": np.arange(1, n_genes + 1), "gene_name": data.index.astype(str),
    })
    displayed = data.reset_index().rename(columns={data.index.name or "index": "gene_name"})
    return fig, row_order_table, displayed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--result-file", action="append", required=True, help="LABEL=FDR result CSV")
    parser.add_argument("--expression-file", action="append", required=True, help="LABEL=gene-by-sample CSV")
    parser.add_argument("--metadata-file", action="append", required=True, help="LABEL=sample metadata CSV")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--fdr-threshold", type=float, default=0.05)
    parser.add_argument("--readable-top-n", type=int, default=80)
    parser.add_argument(
        "--column-order-mode",
        choices=(COLUMN_ORDER_SEX_FIRST, COLUMN_ORDER_DATASET_FIRST),
        default=COLUMN_ORDER_SEX_FIRST,
    )
    parser.add_argument(
        "--keep-comparison-controls",
        action="store_true",
        help="Retain each comparison's controls in its own dataset block.",
    )
    args = parser.parse_args()

    result_files = parse_pairs(args.result_file, "--result-file")
    expression_files = parse_pairs(args.expression_file, "--expression-file")
    metadata_files = parse_pairs(args.metadata_file, "--metadata-file")
    output = Path(args.output_dir).resolve()
    figures_dir = output / "03_figures"
    tables_dir = output / "02_tables"
    parameters_dir = output / "04_parameters"
    for folder in (figures_dir, tables_dir, parameters_dir):
        folder.mkdir(parents=True, exist_ok=True)

    matrix, metadata, presence, common, column_linkages = prepare_merged(
        result_files,
        expression_files,
        metadata_files,
        args.fdr_threshold,
        column_order_mode=args.column_order_mode,
        deduplicate_shared_controls=not args.keep_comparison_controls,
    )
    readable_genes = select_readable_genes(matrix, metadata, args.readable_top_n)

    metadata.to_csv(tables_dir / "merged_sample_annotation_and_order.csv", index=False, encoding="utf-8-sig")
    presence.to_csv(tables_dir / "common_gene_expression_presence_audit.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame({"gene_name": common}).to_csv(
        tables_dir / "strict_three_dataset_common_fdr_genes.csv", index=False, encoding="utf-8-sig"
    )
    matrix.reset_index().rename(columns={matrix.index.name or "index": "gene_name"}).to_csv(
        tables_dir / "merged_within_dataset_zscore_matrix.csv", index=False, encoding="utf-8-sig"
    )
    shared_control_qc, shared_control_cohort_qc = build_shared_control_qc(matrix, metadata)
    shared_control_qc.to_csv(
        tables_dir / "merged_shared_control_qc.csv", index=False, encoding="utf-8-sig"
    )
    shared_control_cohort_qc.to_csv(
        tables_dir / "merged_shared_control_cohort_qc.csv", index=False, encoding="utf-8-sig"
    )

    plot_specs = [
        (
            "merged_common_gene_heatmap_all",
            list(matrix.index),
            f"Three-Dataset Common Significant Gene Expression Heatmap (FDR < {args.fdr_threshold}; all genes, n={len(matrix)})",
            False,
        ),
        (
            f"merged_common_gene_heatmap_readable_top{len(readable_genes)}",
            readable_genes,
            f"Three-Dataset Common Significant Gene Expression Heatmap (top {len(readable_genes)} informative genes)",
            True,
        ),
    ]
    output_files = []
    for prefix, genes, title, show_labels in plot_specs:
        fig, row_order, displayed = plot_heatmap(
            matrix,
            metadata,
            column_linkages,
            genes,
            title,
            show_labels,
            column_order_mode=args.column_order_mode,
        )
        for extension in ("png", "pdf", "svg"):
            path = figures_dir / f"{prefix}.{extension}"
            fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
            output_files.append(str(path))
        row_order.to_csv(tables_dir / f"{prefix}_gene_row_order.csv", index=False, encoding="utf-8-sig")
        displayed.to_csv(tables_dir / f"{prefix}_displayed_matrix.csv", index=False, encoding="utf-8-sig")
        plt.close(fig)

    parameters = {
        "result_files": result_files,
        "expression_files": expression_files,
        "metadata_files": metadata_files,
        "significance_rule": f"FDR < {args.fdr_threshold}",
        "strict_common_gene_count": len(common),
        "displayed_all_gene_count": len(matrix),
        "readable_gene_count": len(readable_genes),
        "dataset_order": list(result_files),
        "normalization": (
            "per gene row Z-score independently within each dataset"
            if args.column_order_mode == COLUMN_ORDER_DATASET_FIRST else
            "per gene row Z-score across all unique tumor and shared-control samples"
        ),
        "row_clustering": {"method": "average", "metric": "euclidean"},
        "column_order": (
            "dataset, then group (normal/control, tumor); sex is annotation only"
            if args.column_order_mode == COLUMN_ORDER_DATASET_FIRST else
            "sex (Male, Female, Unknown), then group (tumor, normal), then dataset"
        ),
        "column_clustering": (
            "within each dataset-by-group block"
            if args.column_order_mode == COLUMN_ORDER_DATASET_FIRST else
            "within each sex-by-group-by-dataset block"
        ),
        "sex_order": list(SEX_ORDER),
        "group_order": (
            list(DATASET_GROUP_ORDER)
            if args.column_order_mode == COLUMN_ORDER_DATASET_FIRST else list(GROUP_ORDER)
        ),
        "shared_control_policy": (
            "comparison-specific controls remain in each dataset block"
            if args.keep_comparison_controls else
            "controls present in every dataset are displayed once"
        ),
        "shared_control_count": int(metadata["is_shared_control"].sum()),
        "annotation_tracks": ["Dataset", "Group", "Sex"],
        "annotation_track_style": "three equal thin color strips above heatmap",
        "show_all_gene_labels": False,
        "output_files": output_files,
    }
    with open(parameters_dir / "analysis_and_plot_parameters.json", "w", encoding="utf-8") as handle:
        json.dump(parameters, handle, ensure_ascii=False, indent=2)
    print(json.dumps(parameters, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
