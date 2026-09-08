import pandas as pd
import numpy as np
import matplotlib
# No longer force Agg backend, let the system choose automatically
# matplotlib.use('Agg')  # Commented out to support interactive display
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
import networkx as nx
from matplotlib import font_manager
import warnings
import requests
import os
import re
from contextlib import contextmanager
from adjustText import adjust_text

try:
    from .ppi import (
        PPIQueryError,
        DEFAULT_MAX_NETWORK_EDGES,
        DEFAULT_MAX_NETWORK_NODES,
        STRING_DEFAULT_API_BASE,
        STRING_MAPPING_COLUMNS,
        normalize_protein_identifiers,
        query_string_ppi_network,
        validate_ppi_network_size,
    )
except ImportError:  # Support the application's standalone function-path import.
    from ppi import (
        PPIQueryError,
        DEFAULT_MAX_NETWORK_EDGES,
        DEFAULT_MAX_NETWORK_NODES,
        STRING_DEFAULT_API_BASE,
        STRING_MAPPING_COLUMNS,
        normalize_protein_identifiers,
        query_string_ppi_network,
        validate_ppi_network_size,
    )


_EDITABLE_TEXT_VECTOR_RCPARAMS = {
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
    'svg.fonttype': 'none',
}


def apply_editable_text_export_settings():
    """Keep vector-exported text editable in Illustrator and similar editors."""
    for key, value in _EDITABLE_TEXT_VECTOR_RCPARAMS.items():
        try:
            plt.rcParams[key] = value
        except Exception:
            pass


def _is_vector_output_path(output_path):
    ext = os.path.splitext(str(output_path or '').lower())[1]
    return ext in {'.pdf', '.svg', '.eps'}


@contextmanager
def editable_text_export_context(fig=None, output_path=None):
    """Temporarily protect Matplotlib text from being outlined during vector export."""
    if not _is_vector_output_path(output_path):
        yield
        return

    text_states = []
    proxy_states = []
    image_states = []
    try:
        import matplotlib.text as mpl_text

        with plt.rc_context(_EDITABLE_TEXT_VECTOR_RCPARAMS):
            if fig is not None:
                for text in fig.findobj(match=mpl_text.Text):
                    try:
                        text_states.append((text, list(text.get_path_effects())))
                        text.set_path_effects([])
                    except Exception:
                        pass
                    if (
                        getattr(text, '_vis_pdf_text_proxy', False)
                        and not getattr(text, '_vis_pdf_stable_overlay_proxy', False)
                    ):
                        try:
                            proxy_states.append((text, text.get_alpha(), text.get_visible()))
                            text.set_alpha(1.0)
                            text.set_visible(True)
                        except Exception:
                            pass

                for ax in getattr(fig, 'axes', []):
                    for image in getattr(ax, 'images', []):
                        if getattr(image, '_vis_pdf_text_visual_component', False):
                            try:
                                image_states.append((image, image.get_visible()))
                                image.set_visible(False)
                            except Exception:
                                pass
            yield
    finally:
        for image, visible in image_states:
            try:
                image.set_visible(visible)
            except Exception:
                pass
        for text, alpha, visible in proxy_states:
            try:
                text.set_alpha(alpha)
                text.set_visible(visible)
            except Exception:
                pass
        for text, effects in text_states:
            try:
                text.set_path_effects(effects)
            except Exception:
                pass


def save_figure_with_editable_text(fig, output_path, **savefig_kwargs):
    """Save a figure while keeping vector text as editable text objects."""
    with editable_text_export_context(fig, output_path):
        fig.savefig(output_path, **savefig_kwargs)


def _composer_artist_visibility_state(artists):
    """Return unique artists and their current visibility for later restore."""
    states = []
    seen = set()
    for artist in artists:
        if artist is None or id(artist) in seen:
            continue
        seen.add(id(artist))
        try:
            states.append((artist, artist.get_visible()))
        except Exception:
            pass
    return states


def _set_composer_artist_visibility(states, visible):
    for artist, _old_visible in states:
        try:
            artist.set_visible(bool(visible))
        except Exception:
            pass


def _restore_composer_artist_visibility(states):
    for artist, visible in states:
        try:
            artist.set_visible(visible)
        except Exception:
            pass


def _composer_pdf_panel_axis(fig, panel_index):
    for ax in getattr(fig, '_vis_composer_axes', []):
        if getattr(ax, '_vis_composer_index', None) == panel_index:
            return ax
    return None


def _composer_pdf_panel_artists(fig, panel_index):
    """Collect preview artists that must be replaced by the original PDF page."""
    children = getattr(fig, '_vis_composer_panel_children', {}).get(panel_index, {})
    artists = []
    artists.extend(ax for ax, _rect in children.get('axes', []))
    artists.extend(text for text, _pos in children.get('texts', []))
    artists.extend(legend for legend, _bbox in children.get('legends', []))
    panel_ax = _composer_pdf_panel_axis(fig, panel_index)
    if panel_ax is not None:
        artists.append(panel_ax)
    return artists


def save_composer_vector_pdf(fig, output_path, pdf_sources=None, **savefig_kwargs):
    """Export a Figure Composer page without rasterizing grouped PDF panels.

    Matplotlib cannot place a PDF page on another PDF canvas as a native vector
    object, so the interactive preview uses a rendered proxy.  During export we
    hide that proxy, write the remaining Matplotlib artists as vectors, and use
    PyMuPDF ``show_pdf_page`` to copy each source page into its panel rectangle.
    Panel labels and titles are then added as a transparent vector overlay.

    ``pdf_sources`` is a sequence of mappings with ``index``, ``path`` and an
    optional zero-based ``page_number``.  Native Matplotlib panels and raster
    image panels are left untouched.
    """
    output_path = str(output_path or '')
    if os.path.splitext(output_path)[1].lower() != '.pdf':
        save_figure_with_editable_text(fig, output_path, **savefig_kwargs)
        return

    raw_sources = pdf_sources
    if raw_sources is None:
        raw_sources = getattr(fig, '_vis_composer_vector_pdf_sources', ())
    valid_sources = []
    for source in raw_sources or ():
        try:
            panel_index = int(source.get('index'))
            source_path = os.path.abspath(str(source.get('path') or ''))
            page_number = int(source.get('page_number', 0) or 0)
        except Exception:
            continue
        if panel_index < 0 or not os.path.isfile(source_path):
            continue
        if os.path.splitext(source_path)[1].lower() != '.pdf':
            continue
        panel_ax = _composer_pdf_panel_axis(fig, panel_index)
        if panel_ax is None:
            continue
        valid_sources.append({
            'index': panel_index,
            'path': source_path,
            'page_number': page_number,
            'panel_ax': panel_ax,
        })

    if not valid_sources:
        save_figure_with_editable_text(fig, output_path, **savefig_kwargs)
        return

    try:
        import pymupdf as fitz
    except Exception as exc:
        try:
            import fitz
        except Exception:
            raise RuntimeError(
                'Vector-preserving Figure Composer PDF export requires PyMuPDF.'
            ) from exc

    import io

    # A full, fixed canvas keeps Matplotlib figure fractions identical to PDF
    # page coordinates.  Tight cropping would shift every injected source page.
    layer_kwargs = dict(savefig_kwargs)
    layer_kwargs.pop('bbox_inches', None)
    layer_kwargs.pop('bbox_extra_artists', None)
    layer_kwargs.pop('pad_inches', None)
    layer_kwargs.pop('dpi', None)
    layer_kwargs['format'] = 'pdf'
    layer_kwargs['bbox_inches'] = None

    replaced_artists = []
    annotation_axes = []
    for source in valid_sources:
        replaced_artists.extend(_composer_pdf_panel_artists(fig, source['index']))
        annotation_axes.append(source['panel_ax'])
    for ax in getattr(fig, 'axes', []):
        if getattr(ax, '_vis_composer_helper_axis', False):
            replaced_artists.append(ax)
            annotation_axes.append(ax)

    replaced_states = _composer_artist_visibility_state(replaced_artists)
    base_buffer = io.BytesIO()
    annotation_buffer = io.BytesIO()
    try:
        _set_composer_artist_visibility(replaced_states, False)
        with editable_text_export_context(fig, output_path):
            fig.savefig(base_buffer, **layer_kwargs)
    finally:
        _restore_composer_artist_visibility(replaced_states)

    # Build a transparent top layer containing only PDF-panel labels/titles and
    # optional composer guides/borders.  This keeps annotations above the
    # copied source pages without flattening either layer.
    all_axes_states = _composer_artist_visibility_state(getattr(fig, 'axes', []))
    figure_text_states = _composer_artist_visibility_state(getattr(fig, 'texts', []))
    figure_legend_states = _composer_artist_visibility_state(getattr(fig, 'legends', []))
    annotation_content = []
    for source in valid_sources:
        panel_ax = source['panel_ax']
        annotation_content.append(getattr(panel_ax, 'patch', None))
        annotation_content.extend(getattr(panel_ax, 'images', []))
        annotation_content.extend(getattr(panel_ax, 'lines', []))
        annotation_content.extend(getattr(panel_ax, 'collections', []))
        annotation_content.extend(getattr(panel_ax, 'patches', []))
    annotation_content_states = _composer_artist_visibility_state(annotation_content)
    try:
        _set_composer_artist_visibility(all_axes_states, False)
        _set_composer_artist_visibility(figure_text_states, False)
        _set_composer_artist_visibility(figure_legend_states, False)
        for ax in annotation_axes:
            try:
                ax.set_visible(True)
            except Exception:
                pass
        _set_composer_artist_visibility(annotation_content_states, False)
        annotation_kwargs = dict(layer_kwargs)
        annotation_kwargs.update({
            'transparent': True,
            'facecolor': 'none',
            'edgecolor': 'none',
        })
        with editable_text_export_context(fig, output_path):
            fig.savefig(annotation_buffer, **annotation_kwargs)
    finally:
        _restore_composer_artist_visibility(all_axes_states)
        _restore_composer_artist_visibility(figure_text_states)
        _restore_composer_artist_visibility(figure_legend_states)
        _restore_composer_artist_visibility(annotation_content_states)

    base_doc = None
    annotation_doc = None
    source_docs = []
    try:
        base_doc = fitz.open(stream=base_buffer.getvalue(), filetype='pdf')
        if base_doc.page_count < 1:
            raise RuntimeError('Figure Composer produced an empty PDF canvas.')
        output_page = base_doc.load_page(0)
        page_width = float(output_page.rect.width)
        page_height = float(output_page.rect.height)

        for source in valid_sources:
            source_doc = fitz.open(source['path'])
            source_docs.append(source_doc)
            if source_doc.page_count < 1:
                continue
            page_number = max(0, min(source['page_number'], source_doc.page_count - 1))
            source_page = source_doc.load_page(page_number)
            source_width = float(source_page.rect.width)
            source_height = float(source_page.rect.height)
            if source_width <= 0 or source_height <= 0:
                continue

            panel_rect = tuple(float(value) for value in source['panel_ax'].get_position().bounds)
            content_rect = _fit_composer_content_rect(
                fig,
                panel_rect,
                source_width / source_height,
            )
            left, bottom, width, height = content_rect
            dest_rect = fitz.Rect(
                left * page_width,
                (1.0 - bottom - height) * page_height,
                (left + width) * page_width,
                (1.0 - bottom) * page_height,
            )
            output_page.show_pdf_page(
                dest_rect,
                source_doc,
                page_number,
                keep_proportion=True,
                overlay=True,
            )

        annotation_doc = fitz.open(stream=annotation_buffer.getvalue(), filetype='pdf')
        if annotation_doc.page_count:
            output_page.show_pdf_page(
                output_page.rect,
                annotation_doc,
                0,
                keep_proportion=False,
                overlay=True,
            )

        # Source PDFs and Matplotlib streams are already compressed.  A full
        # garbage=4 rewrite plus deflation can dominate export time for large
        # multi-panel figures while providing little size benefit.
        output_bytes = base_doc.tobytes(garbage=1, deflate=False)
    finally:
        for source_doc in source_docs:
            try:
                source_doc.close()
            except Exception:
                pass
        if annotation_doc is not None:
            try:
                annotation_doc.close()
            except Exception:
                pass
        if base_doc is not None:
            try:
                base_doc.close()
            except Exception:
                pass

    with open(output_path, 'wb') as output_file:
        output_file.write(output_bytes)


def _apply_label_halo(label_artists, linewidth=2.2, foreground='white'):
    """Add a subtle readable background without converting text to vector paths."""
    try:
        texts = label_artists.values() if isinstance(label_artists, dict) else label_artists
        for text in texts:
            text.set_bbox(dict(
                boxstyle='round,pad=0.12',
                facecolor=foreground,
                edgecolor='none',
                alpha=0.78,
            ))
    except Exception:
        pass


def _shorten_plot_text(value, max_chars=28):
    """Keep panel titles and node labels compact without hiding their identity."""
    text = str(value or '').strip()
    max_chars = int(max(max_chars or 0, 8))
    if len(text) <= max_chars:
        return text
    return text[:max_chars - 3].rstrip() + '...'


def _wrap_plot_text(value, width=24, max_lines=2):
    """Wrap long scientific labels so neighboring panels do not collide."""
    import textwrap
    text = str(value or '').strip()
    if not text:
        return text
    wrapped = textwrap.wrap(text, width=max(8, int(width or 24)), break_long_words=False)
    if not wrapped:
        return text
    max_lines = max(1, int(max_lines or 1))
    if len(wrapped) > max_lines:
        wrapped = wrapped[:max_lines]
        wrapped[-1] = _shorten_plot_text(wrapped[-1], max(8, int(width or 24) - 3))
    return '\n'.join(wrapped)


def _draw_label_connector_lines(ax, texts, anchor_x, anchor_y,
                                color='#8C98A4', linewidth=0.55, alpha=0.78):
    """Draw explicit leader lines from labels back to their source nodes/points."""
    connectors = []
    for text, x0, y0 in zip(texts, anchor_x, anchor_y):
        try:
            x1, y1 = text.get_position()
            connector = ax.plot(
                [x0, x1],
                [y0, y1],
                color=color,
                linewidth=linewidth,
                alpha=alpha,
                zorder=max(1, text.get_zorder() - 1),
                solid_capstyle='round',
            )[0]
            connectors.append(connector)
        except Exception:
            continue
    return connectors


def _draw_readable_network_labels(ax, pos, labels, font_size=8, font_family='Arial',
                                  font_weight='bold', color='#263238',
                                  max_chars=26, offset_fraction=0.060,
                                  bbox=True, arrows=True, adjust=True,
                                  avoid_positions=None, connector_lines=True,
                                  connector_color='#8C98A4'):
    """Draw offset network labels with optional leader lines and collision reduction."""
    if not labels or not pos:
        return {}
    xs = np.array([float(xy[0]) for xy in pos.values()], dtype=float)
    ys = np.array([float(xy[1]) for xy in pos.values()], dtype=float)
    x_span = max(float(xs.max() - xs.min()), 1.0) if xs.size else 1.0
    y_span = max(float(ys.max() - ys.min()), 1.0) if ys.size else 1.0
    span = max(x_span, y_span, 1.0)
    center = np.array([float(xs.mean()) if xs.size else 0.0, float(ys.mean()) if ys.size else 0.0])
    offset = max(span * float(offset_fraction or 0.060), 0.08)
    label_artists = {}
    texts = []
    anchor_x = []
    anchor_y = []
    for idx, (node, raw_label) in enumerate(labels.items()):
        if node not in pos:
            continue
        xy = np.array(pos[node], dtype=float)
        direction = xy - center
        norm = float(np.linalg.norm(direction))
        if norm < 1e-8:
            angle = ((idx + 1) * 2.399963229728653) % (2 * np.pi)
            direction = np.array([np.cos(angle), np.sin(angle)], dtype=float)
            norm = 1.0
        direction = direction / norm
        label_xy = xy + direction * offset
        ha = 'left' if direction[0] >= 0 else 'right'
        va = 'bottom' if direction[1] >= 0 else 'top'
        label = _shorten_plot_text(raw_label, max_chars=max_chars)
        text_kwargs = dict(
            fontsize=font_size,
            fontfamily=font_family,
            fontweight=font_weight,
            color=color,
            ha=ha,
            va=va,
            zorder=9,
            clip_on=False,
        )
        if bbox:
            text_kwargs['bbox'] = dict(
                boxstyle='round,pad=0.16',
                facecolor='white',
                edgecolor='#D8E1EA',
                linewidth=0.55,
                alpha=0.86,
            )
        text = ax.text(label_xy[0], label_xy[1], label, **text_kwargs)
        label_artists[node] = text
        texts.append(text)
        anchor_x.append(float(xy[0]))
        anchor_y.append(float(xy[1]))

    avoid_xy = list(avoid_positions) if avoid_positions is not None else list(pos.values())
    avoid_x = []
    avoid_y = []
    for xy in avoid_xy:
        try:
            x_value, y_value = xy
            x_value = float(x_value)
            y_value = float(y_value)
        except Exception:
            continue
        if np.isfinite(x_value) and np.isfinite(y_value):
            avoid_x.append(x_value)
            avoid_y.append(y_value)
    if not avoid_x:
        avoid_x = anchor_x
        avoid_y = anchor_y

    if adjust and len(texts) > 1:
        try:
            adjust_text(
                texts,
                x=avoid_x,
                y=avoid_y,
                ax=ax,
                expand_text=(1.22, 1.42),
                expand_points=(1.80, 2.05),
                force_text=(0.28, 0.44),
                force_points=(0.34, 0.48),
            )
        except Exception:
            pass
    connectors = []
    if arrows and connector_lines:
        connectors = _draw_label_connector_lines(ax, texts, anchor_x, anchor_y, color=connector_color)
    ax._vis_label_connectors = connectors
    ax._vis_label_avoid_points = len(avoid_x)
    ax._vis_label_offset_fraction = offset_fraction
    return label_artists


def _save_publication_figure(fig, output_path, preferred_dpi=1200, max_pixels=80_000_000, min_dpi=450, **savefig_kwargs):
    """Save high-resolution raster figures without creating impractically huge PNG/TIFF files."""
    if not output_path:
        return
    ext = os.path.splitext(str(output_path).lower())[1]
    vector_exts = {'.pdf', '.svg', '.eps'}
    if ext in vector_exts:
        save_figure_with_editable_text(fig, output_path, **savefig_kwargs)
        fig._saved_dpi = 'vector'
        return
    dpi = int(preferred_dpi or 1200)
    try:
        width, height = fig.get_size_inches()
        area = max(float(width) * float(height), 1.0)
        estimated_pixels = area * dpi * dpi
        if estimated_pixels > max_pixels:
            dpi = max(int(min_dpi), int((float(max_pixels) / area) ** 0.5))
    except Exception:
        dpi = int(preferred_dpi or 1200)
    save_figure_with_editable_text(fig, output_path, dpi=dpi, **savefig_kwargs)
    fig._saved_dpi = dpi
warnings.filterwarnings('ignore')

# Set high resolution to reduce text aliasing
apply_editable_text_export_settings()
plt.rcParams['figure.dpi'] = 150  # Increase display DPI for better effect on high-DPI screens
plt.rcParams['savefig.dpi'] = 1200  # High DPI for saving to ensure clarity
plt.rcParams['text.antialiased'] = True  # Text antialiasing
plt.rcParams['lines.antialiased'] = True  # Line antialiasing
plt.rcParams['patch.antialiased'] = True  # Patch antialiasing

# Set font support
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['font.family'] = 'Arial'
plt.rcParams['font.size'] = 10
plt.rcParams['axes.titlesize'] = 14
plt.rcParams['axes.labelsize'] = 12
plt.rcParams['xtick.labelsize'] = 10
plt.rcParams['ytick.labelsize'] = 10
plt.rcParams['legend.fontsize'] = 10


HEATMAP_OPTIMAL_ORDERING_MAX_ROWS = 240
HEATMAP_FAST_RENDER_CELL_LIMIT = 30000


def _normalize_heatmap_col_cluster_mode(col_cluster_mode=None, col_cluster=False):
    """Normalize UI/API column clustering choices to stable internal values."""
    if col_cluster_mode is None:
        return 'within_group' if col_cluster else 'none'

    mode = str(col_cluster_mode).strip().lower().replace('-', '_').replace(' ', '_')
    aliases = {
        'none': 'none',
        'off': 'none',
        'false': 'none',
        'no': 'none',
        'disabled': 'none',
        'all': 'all',
        'all_samples': 'all',
        'global': 'all',
        'full': 'all',
        'together': 'all',
        'within_group': 'within_group',
        'within_groups': 'within_group',
        'group': 'within_group',
        'grouped': 'within_group',
        'groupwise': 'within_group',
        'by_group': 'within_group',
        'in_group': 'within_group',
    }
    return aliases.get(mode, 'within_group')


def _is_pvalue_metric_column_name(column):
    """Return True for p-value/statistic columns that are not expression samples."""
    lower = str(column).strip().lower()
    exact_metric_cols = {
        'gene_name', 'geneid', 'gene_id', 'gene', 'gene symbol', 'genesymbol',
        'feature_id', 'feature_name', 'omics_type', 'id_type', 'comparison',
        'test_group', 'control_group', 'method', 'data_scale', 'change_status',
        'matrix_kind', 'priority_tier', 'recommended_next_plot',
        'sample', 'group', 'batch', 'feature_count', 'feature_count_used',
        'valid_feature_count', 'missing_count', 'missing_rate', 'zero_count',
        'zero_rate', 'mean', 'median', 'std', 'min', 'max', 'rank_score',
        'mean_difference',
        'pvalue', 'p_value', 'p-value', 'p.val', 'p.val.', 'padj',
        'fdr', 'qvalue', 'q_value', 'base_mean', 'basemean', 'lfcse',
        'stat', 'statistic', 'score', 'log2fc', 'log2_fold_change',
        'anova_fstat', 'anova_pvalue', 'anova_padj',
        'omnibus_stat', 'omnibus_pvalue', 'omnibus_padj'
    }
    if lower in exact_metric_cols:
        return True
    metric_suffixes = (
        '_pvalue', '_p_value', '_padj', '_fdr', '_qvalue', '_q_value',
        '_log2fc', '_log2_fold_change', '_stat', '_fstat', '_lfcse',
        '_mean', '_median', '_sd', '_std', '_rate', '_count',
        '_variance_percent'
    )
    metric_prefixes = ('mean__', 'median__', 'sd__', 'n__', 'missing_rate__')
    if lower.startswith(metric_prefixes):
        return True
    return lower.endswith(metric_suffixes)


def _looks_like_pvalue_result(df):
    """Return True when a DataFrame looks like a p-value result export."""
    lower_cols = {str(col).strip().lower() for col in df.columns}
    pvalue_markers = {
        'pvalue', 'p_value', 'p-value', 'padj', 'fdr', 'qvalue', 'q_value',
        'anova_pvalue', 'anova_padj', 'omnibus_pvalue', 'omnibus_padj'
    }
    return bool(lower_cols & pvalue_markers)


def _select_heatmap_expression_columns(df):
    """Select expression columns from either raw matrices or p-value exports."""
    expr_cols = [col for col in df.columns if str(col).startswith('expr__')]
    if expr_cols:
        return expr_cols

    normalized_cols = [col for col in df.columns if '_normalized' in str(col)]
    if normalized_cols:
        return normalized_cols

    processed_cols = [col for col in df.columns if '_processed' in str(col)]
    if processed_cols:
        return processed_cols

    numeric_cols = [
        col for col in df.columns
        if pd.to_numeric(df[col], errors='coerce').notna().any()
        and not _is_pvalue_metric_column_name(col)
    ]
    if _looks_like_pvalue_result(df):
        expression_cols = [
            col for col in numeric_cols
            if not _is_pvalue_metric_column_name(col)
            and '_original' not in str(col)
            and '_normalized' not in str(col)
            and '_processed' not in str(col)
        ]
        if expression_cols:
            return expression_cols
        return []

    return numeric_cols


def _heatmap_gene_label_column(df, selected_cols=None):
    """Find the best row-label column for heatmap gene names."""
    if df is None or getattr(df, 'empty', True):
        return None

    if selected_cols is None:
        selected_iter = []
    elif isinstance(selected_cols, (str, bytes)):
        selected_iter = [selected_cols]
    else:
        selected_iter = list(selected_cols)
    selected = {str(col) for col in selected_iter}
    preferred_names = [
        'gene_name', 'gene symbol', 'gene_symbol', 'genesymbol', 'symbol',
        'GeneName', 'Gene Name', 'GeneID', 'geneid', 'gene_id', 'gene',
        'feature_name', 'feature_label', 'feature_id', 'protein', 'metabolite',
    ]
    column_by_lower = {str(col).strip().lower(): col for col in df.columns}

    def usable(col):
        if col is None or str(col) in selected:
            return False
        values = df[col].astype(str).str.strip()
        values = values[~values.str.lower().isin(['', 'nan', 'none', 'null'])]
        return not values.empty

    for name in preferred_names:
        col = column_by_lower.get(name.lower())
        if usable(col):
            return col

    for col in df.columns:
        if str(col) in selected or _is_pvalue_metric_column_name(col):
            continue
        if pd.api.types.is_numeric_dtype(df[col]):
            continue
        if usable(col):
            return col
    return None


def _volcano_gene_label_column(df):
    """Find the best label column for volcano point annotations."""
    if df is None or getattr(df, 'empty', True):
        return None

    preferred_names = [
        'gene_name', 'feature_name', 'feature_label', 'gene symbol',
        'gene_symbol', 'genesymbol', 'symbol', 'GeneName', 'Gene Name',
        'GeneSymbol', 'Gene_Symbol', 'GeneID', 'geneid', 'gene_id',
        'gene', 'feature_key', 'feature_id', 'protein', 'protein_name',
        'metabolite', 'metabolite_name', 'id',
    ]
    excluded_names = {
        'source_row', 'row', 'row_id', 'rowid', 'index', 'idx', 'number',
        'rank', 'source_index', 'source row', 'unnamed: 0',
    }
    excluded_prefixes = ('expr__', 'raw__', 'normalized__', 'processed__')
    column_by_lower = {str(col).strip().lower(): col for col in df.columns}

    def usable(col, allow_metric_name=False):
        if col is None:
            return False
        lower = str(col).strip().lower()
        if lower in excluded_names or lower.startswith(excluded_prefixes):
            return False
        if not allow_metric_name and _is_pvalue_metric_column_name(col):
            return False
        values = df[col].astype(str).str.strip()
        values = values[~values.str.lower().isin(['', 'nan', 'none', 'null', '<na>'])]
        return not values.empty

    for name in preferred_names:
        col = column_by_lower.get(name.lower())
        if usable(col, allow_metric_name=True):
            return col

    for col in df.columns:
        lower = str(col).strip().lower()
        if lower in excluded_names or lower.startswith(excluded_prefixes):
            continue
        if _is_pvalue_metric_column_name(col):
            continue
        if pd.api.types.is_numeric_dtype(df[col]):
            continue
        if usable(col):
            return col
    return None


def _ensure_volcano_gene_name_column(df):
    """Populate gene_name with readable feature names rather than row numbers."""
    if df is None or getattr(df, 'empty', True):
        return df

    label_col = _volcano_gene_label_column(df)
    if label_col is not None and label_col in df.columns:
        labels = df[label_col].astype(str).str.strip()
    elif df.index.dtype == 'object' or df.index.dtype.name == 'string':
        labels = pd.Series(df.index, index=df.index).astype(str).str.strip()
    else:
        labels = pd.Series([f'Feature_{i + 1}' for i in range(len(df))], index=df.index)

    invalid = {'', 'nan', 'none', 'null', '<na>'}
    cleaned = []
    for i, value in enumerate(labels.tolist()):
        text = str(value).strip()
        if not text or text.lower() in invalid:
            text = f'Feature_{i + 1}'
        cleaned.append(text)
    df['gene_name'] = cleaned
    return df


def _volcano_display_label(row, fallback=''):
    """Return a display-safe volcano annotation label."""
    value = row.get('gene_name', '') if hasattr(row, 'get') else ''
    text = str(value).strip()
    if not text or text.lower() in {'nan', 'none', 'null', '<na>'}:
        return str(fallback).strip() or 'Feature'
    return text


def _normalize_top_rank_metric(rank_by):
    """Return the canonical metric used for Top N feature ranking."""
    value = str(rank_by or 'log2fc').strip().lower().replace(' ', '').replace('_', '')
    if value in {'padj', 'adjustedp', 'adjustedpvalue', 'fdr', 'qvalue'}:
        return 'padj'
    if value in {'p', 'pval', 'pvalue', 'rawp', 'rawpvalue', 'nominalp', 'nominalpvalue'}:
        return 'pvalue'
    return 'log2fc'


def _normalize_volcano_significance_column(significance_col):
    """Return the canonical raw or adjusted p-value column for volcano plots."""
    value = str(significance_col or 'padj').strip().lower().replace(' ', '').replace('_', '')
    if value in {'p', 'pval', 'pvalue', 'rawp', 'rawpvalue', 'nominalp', 'nominalpvalue'}:
        return 'pvalue'
    return 'padj'


def _normalize_both_top_mode(both_top_mode):
    """Return the canonical selection mode used when regulation_type is Both."""
    value = str(both_top_mode or 'overall').strip().lower().replace('-', '_').replace(' ', '_')
    if value in {
        'per_direction', 'each_direction', 'by_direction', 'separate',
        'up_down_separate', 'top_n_per_direction',
    }:
        return 'per_direction'
    return 'overall'


def _select_top_ranked_rows(
        df, top_n, regulation_type='Both', rank_by='log2fc',
        both_top_mode='overall'):
    """Select Top N rows by effect size, adjusted p-value, or raw p-value.

    ``overall`` keeps the historical Both behavior: N rows total across both
    directions. ``per_direction`` returns up to N positive and N negative rows.
    """
    if df is None or getattr(df, 'empty', True) or top_n is None:
        return df.copy() if df is not None else pd.DataFrame()

    try:
        top_n = max(0, int(top_n))
    except (TypeError, ValueError):
        top_n = 0
    if top_n == 0 or 'log2fc' not in df.columns:
        return df.iloc[0:0].copy()

    metric = _normalize_top_rank_metric(rank_by)
    if metric in {'padj', 'pvalue'} and metric not in df.columns:
        metric = 'log2fc'

    work = df.copy()
    work['_top_position'] = np.arange(len(work))
    work['_top_log2fc'] = pd.to_numeric(work['log2fc'], errors='coerce')
    work['_top_effect'] = work['_top_log2fc'].abs()
    work['_top_padj'] = (
        pd.to_numeric(work['padj'], errors='coerce')
        if 'padj' in work.columns else np.nan
    )
    work['_top_pvalue'] = (
        pd.to_numeric(work['pvalue'], errors='coerce')
        if 'pvalue' in work.columns else np.nan
    )
    work = work[np.isfinite(work['_top_log2fc'])]
    if metric == 'padj':
        work = work[np.isfinite(work['_top_padj'])]
    elif metric == 'pvalue':
        work = work[np.isfinite(work['_top_pvalue'])]
    if work.empty:
        return df.iloc[0:0].copy()

    def ranked_positions(subset):
        if subset.empty:
            return []
        if metric == 'padj':
            ranked = subset.sort_values(
                ['_top_padj', '_top_effect', '_top_position'],
                ascending=[True, False, True],
                kind='mergesort',
            )
        elif metric == 'pvalue':
            ranked = subset.sort_values(
                ['_top_pvalue', '_top_effect', '_top_position'],
                ascending=[True, False, True],
                kind='mergesort',
            )
        else:
            ranked = subset.sort_values(
                ['_top_effect', '_top_padj', '_top_position'],
                ascending=[False, True, True],
                na_position='last',
                kind='mergesort',
            )
        return ranked.head(top_n)['_top_position'].astype(int).tolist()

    regulation = str(regulation_type or 'Both')
    if regulation == 'Up-regulated':
        positions = ranked_positions(work[work['_top_log2fc'] > 0])
    elif regulation == 'Down-regulated':
        positions = ranked_positions(work[work['_top_log2fc'] < 0])
    elif _normalize_both_top_mode(both_top_mode) == 'per_direction':
        positions = (
            ranked_positions(work[work['_top_log2fc'] > 0])
            + ranked_positions(work[work['_top_log2fc'] < 0])
        )
    else:
        positions = ranked_positions(work)

    return df.iloc[positions].copy()


def _benjamini_hochberg_adjust(pvalues):
    """Adjust p-values with the Benjamini-Hochberg procedure."""
    values = np.asarray(pvalues, dtype=float)
    adjusted = np.ones(values.shape, dtype=float)
    finite_mask = np.isfinite(values)
    if not finite_mask.any():
        return adjusted

    finite_values = np.clip(values[finite_mask], 0.0, 1.0)
    order = np.argsort(finite_values, kind='mergesort')
    ranked = finite_values[order]
    count = len(ranked)
    ranked_adjusted = ranked * count / np.arange(1, count + 1, dtype=float)
    ranked_adjusted = np.minimum.accumulate(ranked_adjusted[::-1])[::-1]
    ranked_adjusted = np.clip(ranked_adjusted, 0.0, 1.0)
    restored = np.empty(count, dtype=float)
    restored[order] = ranked_adjusted
    adjusted[finite_mask] = restored
    return adjusted


def _normalized_plot_column_name(value):
    return re.sub(r'[^a-z0-9]+', '', str(value or '').strip().lower())


def _resolve_gene_padj(
        dataframe, gene_name, conditions=None, gene_identifier=None,
        gene_column=None, calculate_if_missing=True):
    """Resolve a selected gene's adjusted p-value from metadata or expression.

    Existing adjusted-p/FDR columns take precedence. When they are unavailable,
    two groups use a Welch t-test and three or more groups use one-way ANOVA,
    followed by BH correction across all rows in the supplied matrix.
    """
    if dataframe is None or getattr(dataframe, 'empty', True):
        return None

    frame = dataframe
    targets = {
        str(value).strip().casefold()
        for value in (gene_name, gene_identifier)
        if value is not None and str(value).strip()
    }

    label_aliases = {
        'genename', 'gene', 'genesymbol', 'symbol', 'geneid', 'feature',
        'featurename', 'featureid', 'id',
    }
    label_columns = []
    if gene_column in frame.columns:
        label_columns.append(gene_column)
    for column in frame.columns:
        if column not in label_columns and _normalized_plot_column_name(column) in label_aliases:
            label_columns.append(column)

    row_mask = np.zeros(len(frame), dtype=bool)
    if targets:
        for column in label_columns:
            values = frame[column].astype(str).str.strip().str.casefold()
            row_mask |= values.isin(targets).to_numpy()
        index_values = pd.Series(frame.index, index=frame.index).astype(str).str.strip().str.casefold()
        row_mask |= index_values.isin(targets).to_numpy()
    if not row_mask.any() and len(frame) == 1:
        row_mask[0] = True
    if not row_mask.any():
        return None
    row_position = int(np.flatnonzero(row_mask)[0])

    adjusted_aliases = {
        'padj', 'adjustedp', 'adjustedpvalue', 'adjp', 'adjpval',
        'adjpvalue', 'fdr', 'fdrqval', 'fdrqvalue', 'qvalue', 'qval',
        'anovapadj', 'omnibuspadj',
    }
    adjusted_columns = [
        column for column in frame.columns
        if _normalized_plot_column_name(column) in adjusted_aliases
    ]
    for column in adjusted_columns:
        value = pd.to_numeric(pd.Series([frame.iloc[row_position][column]]), errors='coerce').iloc[0]
        if pd.notna(value) and np.isfinite(float(value)):
            return float(np.clip(value, 0.0, 1.0))

    if not calculate_if_missing:
        return None

    if conditions:
        grouped_columns = []
        for columns in conditions.values():
            valid_columns = [column for column in columns if column in frame.columns]
            if valid_columns:
                grouped_columns.append(valid_columns)
    else:
        sample_columns = _select_heatmap_expression_columns(frame)
        inferred_groups = {}
        for column in sample_columns:
            text = str(column)
            group_name = text.split('_', 1)[0] if '_' in text else 'Sample'
            inferred_groups.setdefault(group_name, []).append(column)
        grouped_columns = list(inferred_groups.values())

    if len(grouped_columns) < 2:
        return None

    from scipy import stats

    pvalues = np.full(len(frame), np.nan, dtype=float)
    for row_index in range(len(frame)):
        group_values = []
        for columns in grouped_columns:
            values = pd.to_numeric(frame.iloc[row_index][columns], errors='coerce').to_numpy(dtype=float)
            values = values[np.isfinite(values)]
            group_values.append(values)
        if any(len(values) < 2 for values in group_values):
            continue
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            if len(group_values) == 2:
                _, pvalue = stats.ttest_ind(
                    group_values[1],
                    group_values[0],
                    equal_var=False,
                    nan_policy='omit',
                )
            else:
                _, pvalue = stats.f_oneway(*group_values)
        if np.isfinite(pvalue):
            pvalues[row_index] = float(pvalue)

    if not np.isfinite(pvalues[row_position]):
        return None
    adjusted = _benjamini_hochberg_adjust(pvalues)
    return float(adjusted[row_position])


def _format_gene_padj(padj):
    try:
        value = float(padj)
    except (TypeError, ValueError):
        return 'padj = N/A'
    if not np.isfinite(value):
        return 'padj = N/A'
    if value <= 0:
        return 'padj < 1e-300'
    if value < 0.001:
        return f'padj = {value:.2e}'
    return f'padj = {value:.4g}'


def _annotate_gene_padj(ax, padj, fontsize=10):
    """Write a gene-level adjusted p-value inside a Box/Violin Plot."""
    label = _format_gene_padj(padj)
    text = ax.text(
        0.02,
        0.98,
        label,
        transform=ax.transAxes,
        ha='left',
        va='top',
        fontsize=fontsize,
        fontfamily='Arial',
        fontweight='bold',
        color='#333333',
        bbox=dict(
            boxstyle='round,pad=0.28',
            facecolor='white',
            edgecolor='#B8B8B8',
            alpha=0.9,
        ),
        zorder=20,
    )
    text._vis_gene_padj_label = True
    ax._vis_gene_padj_value = padj
    return text


def _volcano_category_for_row(
        row, pvalue_threshold, log2fc_threshold, significance_col='padj'):
    """Classify one volcano point by the selected significance metric and log2FC."""
    try:
        significance = float(row.get(significance_col, np.nan))
        log2fc = float(row.get('log2fc', np.nan))
    except Exception:
        return 'not_significant'
    if not (np.isfinite(significance) and np.isfinite(log2fc)):
        return 'not_significant'
    if significance < pvalue_threshold and log2fc > log2fc_threshold:
        return 'up_regulated'
    if significance < pvalue_threshold and log2fc < -log2fc_threshold:
        return 'down_regulated'
    return 'not_significant'


def _assign_volcano_categories(
        df, pvalue_threshold, log2fc_threshold, significance_col='padj'):
    """Assign volcano regulation categories in place and return the DataFrame."""
    df['category'] = 'not_significant'
    up_mask = (
        (df[significance_col] < pvalue_threshold)
        & (df['log2fc'] > log2fc_threshold)
    )
    df.loc[up_mask, 'category'] = 'up_regulated'
    down_mask = (
        (df[significance_col] < pvalue_threshold)
        & (df['log2fc'] < -log2fc_threshold)
    )
    df.loc[down_mask, 'category'] = 'down_regulated'
    return df


def _volcano_base_colors(up_color, down_color, ns_color='#CCCCCC'):
    return {
        'not_significant': ns_color,
        'up_regulated': up_color,
        'down_regulated': down_color,
    }


def _volcano_selected_color(color):
    """Use a richer same-hue shade for selected volcano points."""
    try:
        import colorsys
        rgb = matplotlib.colors.to_rgb(color)
        hue, lightness, saturation = colorsys.rgb_to_hls(*rgb)

        selected_saturation = min(0.76, max(0.58, saturation * 1.08))
        selected_lightness = 0.56 if lightness > 0.70 else max(0.40, lightness * 0.90)

        # Pastel red/blue defaults should become clear deep red/deep blue, not gray-black.
        if 0.50 <= hue <= 0.72:
            selected_lightness = min(selected_lightness, 0.45)
            selected_saturation = max(selected_saturation, 0.62)
        elif hue <= 0.05 or hue >= 0.92:
            selected_lightness = min(selected_lightness, 0.54)
            selected_saturation = max(selected_saturation, 0.64)

        selected_rgb = colorsys.hls_to_rgb(hue, selected_lightness, selected_saturation)
        return matplotlib.colors.to_hex(selected_rgb)
    except Exception:
        return color


def _volcano_color_for_category(category, up_color, down_color, ns_color='#666666', selected=False):
    colors = _volcano_base_colors(up_color, down_color, ns_color)
    color = colors.get(category, ns_color)
    return _volcano_selected_color(color) if selected else color


def _volcano_color_for_row(row, pvalue_threshold, log2fc_threshold, up_color, down_color,
                           ns_color='#666666', selected=False, significance_col='padj'):
    category = _volcano_category_for_row(
        row, pvalue_threshold, log2fc_threshold, significance_col=significance_col
    )
    return _volcano_color_for_category(category, up_color, down_color, ns_color, selected=selected)


def _scatter_volcano_categories(ax, df, pvalue_threshold, log2fc_threshold,
                                up_color, down_color, ns_color='#CCCCCC',
                                point_size=30, alpha=0.62, label_counts=True,
                                significance_col='padj', y_col='-log10_padj'):
    """Draw not-significant, down-regulated, and up-regulated points as separate layers."""
    if df is None or getattr(df, 'empty', True):
        return
    _assign_volcano_categories(
        df, pvalue_threshold, log2fc_threshold, significance_col=significance_col
    )
    colors = _volcano_base_colors(up_color, down_color, ns_color)
    labels = {
        'not_significant': 'Not Significant',
        'down_regulated': 'Down-regulated',
        'up_regulated': 'Up-regulated',
    }
    plot_order = ['not_significant', 'down_regulated', 'up_regulated']
    for category in plot_order:
        subset = df[df['category'] == category]
        if subset.empty:
            continue
        label = labels[category]
        if label_counts:
            label = f'{label} (n={len(subset)})'
        zorder = 1 if category == 'not_significant' else 2
        point_alpha = min(float(alpha or 0.62), 0.50) if category == 'not_significant' else alpha
        ax.scatter(
            subset['log2fc'],
            subset[y_col],
            c=colors[category],
            alpha=point_alpha,
            s=point_size,
            label=label,
            edgecolors='none',
            zorder=zorder,
        )


def _heatmap_gene_labels(df, numeric_df):
    """Return display labels for heatmap rows, preferring real gene/feature names."""
    fallback = pd.Series(numeric_df.index, index=numeric_df.index).astype(str)
    gene_col = _heatmap_gene_label_column(df, numeric_df.columns)
    if gene_col is None or gene_col not in df.columns:
        return fallback.tolist()

    try:
        if numeric_df.index.isin(df.index).all():
            labels = df.loc[numeric_df.index, gene_col]
        else:
            labels = df[gene_col].iloc[:len(numeric_df)]
    except Exception:
        labels = df[gene_col].iloc[:len(numeric_df)]

    labels = pd.Series(labels).reset_index(drop=True).astype(str).str.strip()
    fallback_values = fallback.reset_index(drop=True).tolist()
    cleaned = []
    for idx, label in enumerate(labels.tolist()):
        if not label or label.lower() in {'nan', 'none', 'null'}:
            cleaned.append(str(fallback_values[idx]) if idx < len(fallback_values) else '')
        else:
            cleaned.append(label)
    if len(cleaned) < len(numeric_df):
        cleaned.extend(str(value) for value in fallback_values[len(cleaned):])
    return cleaned[:len(numeric_df)]


def _build_heatmap_linkage(values, method='ward', metric='euclidean',
                           max_observations=None,
                           optimal_ordering_limit=HEATMAP_OPTIMAL_ORDERING_MAX_ROWS):
    """Build a robust hierarchical linkage matrix for heatmap ordering."""
    from scipy.cluster.hierarchy import linkage
    from scipy.spatial.distance import pdist

    values = np.asarray(values, dtype=float)
    if values.ndim != 2 or values.shape[0] < 2:
        return None
    if max_observations is not None and values.shape[0] > max_observations:
        return None

    values = np.nan_to_num(values, nan=0.0, posinf=0.0, neginf=0.0)
    distances = pdist(values, metric=metric)
    if distances.size == 0 or not np.all(np.isfinite(distances)):
        return None

    try:
        return linkage(
            distances,
            method=method,
            optimal_ordering=values.shape[0] <= optimal_ordering_limit
        )
    except TypeError:
        return linkage(distances, method=method)
    except Exception:
        return None


def _heatmap_groups_from_config(config, fallback_cols):
    """Return ordered sample groups from a heatmap group config."""
    fallback_cols = [col for col in fallback_cols]
    if not config:
        return [fallback_cols]

    groups = []
    group_samples = config.get('group_samples') if isinstance(config, dict) else None
    if group_samples:
        group_names = config.get('all_groups') or list(group_samples.keys())
        for group_name in group_names:
            cols = [col for col in group_samples.get(str(group_name), []) if col in fallback_cols]
            if cols:
                groups.append(cols)
    else:
        for key in ('group1_cols', 'group2_cols'):
            cols = [col for col in config.get(key, []) if col in fallback_cols]
            if cols:
                groups.append(cols)

    return groups or [fallback_cols]


def _order_heatmap_columns(dataframe, groups, col_cluster_mode=None, col_cluster=False):
    """Order heatmap columns globally or within each group while preserving group blocks."""
    from scipy.cluster.hierarchy import leaves_list

    columns = list(dataframe.columns)
    mode = _normalize_heatmap_col_cluster_mode(col_cluster_mode, col_cluster)
    if mode == 'none' or len(columns) < 2:
        return list(range(len(columns))), None, []

    if mode == 'all':
        linkage_matrix = _build_heatmap_linkage(dataframe.values.T)
        if linkage_matrix is None:
            return list(range(len(columns))), None, []
        return list(leaves_list(linkage_matrix)), linkage_matrix, []

    ordered_cols = []
    used_cols = set()
    group_linkages = []
    cursor = 0

    for group_cols in groups or [columns]:
        valid_cols = [col for col in group_cols if col in dataframe.columns and col not in used_cols]
        if not valid_cols:
            continue

        linkage_matrix = None
        if len(valid_cols) > 1:
            linkage_matrix = _build_heatmap_linkage(dataframe[valid_cols].values.T)
            if linkage_matrix is not None:
                valid_cols = [valid_cols[i] for i in leaves_list(linkage_matrix)]

        ordered_cols.extend(valid_cols)
        used_cols.update(valid_cols)
        if linkage_matrix is not None:
            group_linkages.append((cursor, len(valid_cols), linkage_matrix))
        cursor += len(valid_cols)

    remaining_cols = [col for col in columns if col not in used_cols]
    ordered_cols.extend(remaining_cols)

    col_order = [columns.index(col) for col in ordered_cols]
    return col_order, None, group_linkages


def _find_fdr_column(dataframe):
    """Return the first supported FDR/p-value column name in a dataframe."""
    if dataframe is None:
        return None
    for col_name in ['FDR q-val', 'FDR', 'fdr', 'FDR q-value', 'padj', 'pvalue', 'pval']:
        if col_name in dataframe.columns:
            return col_name
    return None


def _finite_float_values(values):
    """Convert an iterable to finite floats, dropping blanks and NaN/inf values."""
    finite_values = []
    for value in values:
        try:
            numeric_value = float(value)
        except (TypeError, ValueError):
            continue
        if np.isfinite(numeric_value):
            finite_values.append(numeric_value)
    return finite_values


def _format_colorbar_tick(value):
    """Format colorbar ticks without treating negative values as near zero."""
    try:
        numeric_value = float(value)
    except (TypeError, ValueError):
        return str(value)

    abs_value = abs(numeric_value)
    if abs_value != 0 and abs_value < 0.001:
        return f'{numeric_value:.2e}'
    if abs_value < 0.1:
        return f'{numeric_value:.4f}'
    if abs_value < 10:
        return f'{numeric_value:.3f}'
    return f'{numeric_value:.2f}'


def _create_centered_contrast_norm(values, center=0.0, percentile=80):
    """Create a centered norm with robust limits so outliers do not wash out colors."""
    from matplotlib.colors import TwoSlopeNorm

    finite_values = _finite_float_values(values)
    distances = [abs(value - center) for value in finite_values if abs(value - center) > 1e-12]
    if not distances:
        abs_limit = 1.0
    else:
        robust_limit = float(np.percentile(distances, percentile))
        median_limit = float(np.median(distances))
        abs_limit = max(robust_limit, median_limit, min(distances), 1e-6)
        abs_limit = min(abs_limit, max(distances))

    if abs_limit <= 0 or not np.isfinite(abs_limit):
        abs_limit = 1.0

    return TwoSlopeNorm(vmin=center - abs_limit, vcenter=center, vmax=center + abs_limit), abs_limit


def _create_signed_zero_white_norm(values, center=0.0, percentile=80, zero_gap=0.028):
    """Create a diverging norm where only the center is white.

    Standard TwoSlopeNorm makes small positive/negative values very close to
    white.  For pathway rings this can be visually misleading, so values just
    above or below the center are pushed into the red or blue side immediately.
    """
    from matplotlib.colors import Normalize

    finite_values = _finite_float_values(values)
    distances = [abs(value - center) for value in finite_values if abs(value - center) > 1e-12]
    if not distances:
        abs_limit = 1.0
    else:
        robust_limit = float(np.percentile(distances, percentile))
        median_limit = float(np.median(distances))
        abs_limit = max(robust_limit, median_limit, min(distances), 1e-6)
        abs_limit = min(abs_limit, max(distances))
    if abs_limit <= 0 or not np.isfinite(abs_limit):
        abs_limit = 1.0

    class SignedZeroWhiteNorm(Normalize):
        def __init__(self, vmin, vcenter, vmax, gap):
            super().__init__(vmin=vmin, vmax=vmax, clip=True)
            self.vcenter = float(vcenter)
            self.gap = max(0.0, min(float(gap), 0.12))
            self.zero_epsilon = 1e-12

        def __call__(self, value, clip=None):
            result, is_scalar = self.process_value(value)
            data = np.asarray(result.data, dtype=float)
            clipped = np.clip(data, self.vmin, self.vmax)
            mapped = np.full_like(clipped, 0.5, dtype=float)

            low_edge = 0.5 - self.gap
            high_edge = 0.5 + self.gap
            neg = clipped < self.vcenter - self.zero_epsilon
            pos = clipped > self.vcenter + self.zero_epsilon

            neg_den = max(self.vcenter - self.vmin, self.zero_epsilon)
            pos_den = max(self.vmax - self.vcenter, self.zero_epsilon)
            mapped[neg] = low_edge - ((self.vcenter - clipped[neg]) / neg_den) * low_edge
            mapped[pos] = high_edge + ((clipped[pos] - self.vcenter) / pos_den) * (1.0 - high_edge)
            mapped = np.clip(mapped, 0.0, 1.0)

            masked = np.ma.array(mapped, mask=np.ma.getmask(result), copy=False)
            if is_scalar:
                masked = masked[0]
            return masked

        def inverse(self, value):
            data = np.asarray(value, dtype=float)
            result = np.full_like(data, self.vcenter, dtype=float)
            low_edge = 0.5 - self.gap
            high_edge = 0.5 + self.gap
            neg = data <= low_edge
            pos = data >= high_edge
            result[neg] = self.vcenter - ((low_edge - data[neg]) / max(low_edge, self.zero_epsilon)) * (self.vcenter - self.vmin)
            result[pos] = self.vcenter + ((data[pos] - high_edge) / max(1.0 - high_edge, self.zero_epsilon)) * (self.vmax - self.vcenter)
            result = np.clip(result, self.vmin, self.vmax)
            if np.isscalar(value):
                return float(result)
            return result

    return SignedZeroWhiteNorm(center - abs_limit, center, center + abs_limit, zero_gap), abs_limit


def _set_diverging_axis_extent(ax, values, center=0.0, padding_fraction=0.08,
                               minimum_padding=0.0, center_line_kwargs=None):
    """Use a one-sided x-axis when values are only above or below the center."""
    finite_values = _finite_float_values(values)
    if not finite_values:
        return {'has_positive': False, 'has_negative': False}

    positives = [value for value in finite_values if value > center]
    negatives = [value for value in finite_values if value < center]
    has_positive = bool(positives)
    has_negative = bool(negatives)

    if has_positive and has_negative:
        max_abs = max(max(positives) - center, center - min(negatives), 1e-9)
        padding = max(max_abs * padding_fraction, minimum_padding)
        ax.set_xlim(center - max_abs - padding, center + max_abs + padding)
        if center_line_kwargs is not None:
            ax.axvline(x=center, **center_line_kwargs)
    elif has_positive:
        upper = max(positives)
        span = max(upper - center, 1e-9)
        padding = max(span * padding_fraction, minimum_padding)
        ax.set_xlim(center, upper + padding)
    elif has_negative:
        lower = min(negatives)
        span = max(center - lower, 1e-9)
        padding = max(span * padding_fraction, minimum_padding)
        ax.set_xlim(lower - padding, center)
    else:
        padding = max(minimum_padding, 1.0)
        ax.set_xlim(center - padding, center + padding)
        if center_line_kwargs is not None:
            ax.axvline(x=center, **center_line_kwargs)

    return {'has_positive': has_positive, 'has_negative': has_negative}


def _apply_integer_count_axis(ax, axis='x'):
    """Force gene-count axes to render only integer tick labels."""
    from matplotlib.ticker import FuncFormatter, MaxNLocator

    def _format_integer_tick(value, _pos):
        try:
            value = float(value)
        except (TypeError, ValueError):
            return ''
        if not np.isfinite(value):
            return ''
        nearest = int(round(value))
        if abs(value - nearest) < 1e-7:
            return str(nearest)
        return ''

    target_axis = ax.yaxis if str(axis).lower() == 'y' else ax.xaxis
    target_axis.set_major_locator(MaxNLocator(integer=True, min_n_ticks=1))
    target_axis.set_major_formatter(FuncFormatter(_format_integer_tick))
    return ax


def _create_pvalue_cmap(pv_min_color, pv_max_color, name='pv_cmap'):
    """Create the shared low-FDR to high-FDR colormap."""
    from matplotlib.colors import LinearSegmentedColormap, to_rgb
    return LinearSegmentedColormap.from_list(
        name,
        [to_rgb(pv_min_color), (1.0, 1.0, 1.0), to_rgb(pv_max_color)]
    )


def _create_threshold_norm(values, threshold=0.05, default_vmin=0.0, default_vmax=0.25):
    """Create a norm matching the value range while keeping the threshold as center when possible."""
    from matplotlib.colors import Normalize, TwoSlopeNorm

    finite_values = _finite_float_values(values)
    vmin = min(finite_values) if finite_values else default_vmin
    vmax = max(finite_values) if finite_values else default_vmax
    if not np.isfinite(vmin):
        vmin = default_vmin
    if not np.isfinite(vmax):
        vmax = default_vmax
    if vmax <= vmin:
        return Normalize(vmin=vmin, vmax=vmin + 0.001)

    try:
        vcenter = float(threshold)
    except (TypeError, ValueError):
        vcenter = vmin + (vmax - vmin) * 0.5
    if not np.isfinite(vcenter):
        vcenter = vmin + (vmax - vmin) * 0.5
    if vcenter <= vmin:
        vcenter = vmin + (vmax - vmin) * 0.01
    if vcenter >= vmax:
        vcenter = vmax - (vmax - vmin) * 0.01

    return TwoSlopeNorm(vmin=vmin, vcenter=vcenter, vmax=vmax)


def _lookup_by_pathway_name(pathway_name, value_map):
    """Case-insensitive exact/fuzzy lookup for pathway keyed data."""
    pathway_key = str(pathway_name).strip().lower()
    if pathway_key in value_map:
        return value_map[pathway_key]
    pathway_norm = _normalize_pathway_name(pathway_name)
    normalized_map = {_normalize_pathway_name(key): value for key, value in value_map.items()}
    if pathway_norm in normalized_map:
        return normalized_map[pathway_norm]
    pathway_ids = _extract_pathway_ids(pathway_name)
    for key, value in value_map.items():
        key_norm = _normalize_pathway_name(key)
        if pathway_norm and key_norm and (pathway_norm in key_norm or key_norm in pathway_norm):
            return value
        if pathway_ids and pathway_ids.intersection(_extract_pathway_ids(key)):
            return value
    return None


def _normalize_pathway_name(value):
    """Normalize pathway names so spaces/underscores/punctuation do not break matches."""
    import re
    text = str(value).strip().lower()
    text = re.sub(r'[^a-z0-9]+', ' ', text)
    return re.sub(r'\s+', ' ', text).strip()


def _extract_pathway_ids(value):
    """Extract stable KEGG/GO-like numeric identifiers for fuzzy matching."""
    import re
    text = str(value).lower()
    return set(re.findall(r'\d{4,8}', text))


def _create_draggable_colorbar(fig, cmap, norm, label='FDR', label_fontsize=9, tick_fontsize=8, anchor=(1.05, 0.8)):
    """创建可拖动的色条图例 - 渲染为单一图片确保拖动时完全同步"""
    import numpy as np
    import matplotlib.pyplot as plt
    from matplotlib.offsetbox import OffsetImage, AnnotationBbox
    from io import BytesIO

    # 1. 创建临时 figure 渲染色条
    tmp_fig, tmp_ax = plt.subplots(figsize=(0.5, 2.5), dpi=100)

    # 渲染渐变色条 - 小值(显著)在上，大值(不显著)在下
    gradient_normed = np.linspace(1, 0, 256).reshape(-1, 1)  # 反转：顶部=0(红/小值)，底部=1(蓝/大值)
    tmp_ax.imshow(gradient_normed, aspect='auto', cmap=cmap, origin='lower',
                  extent=[0, 1, 0, 1], vmin=0, vmax=1)
    if tmp_ax.images:
        tmp_ax.images[-1].remove()
    vmin = float(getattr(norm, 'vmin', 0.0))
    vmax = float(getattr(norm, 'vmax', 1.0))
    if not np.isfinite(vmin):
        vmin = 0.0
    if not np.isfinite(vmax) or vmax <= vmin:
        vmax = vmin + 1.0
    gradient_values = np.linspace(vmax, vmin, 256).reshape(-1, 1)
    tmp_ax.imshow(gradient_values, aspect='auto', cmap=cmap, norm=norm,
                  origin='lower', extent=[0, 1, 0, 1])
    tmp_ax.set_xlim(0, 1)
    tmp_ax.set_ylim(0, 1)
    tmp_ax.set_xticks([])
    tmp_ax.yaxis.tick_right()
    tmp_ax.yaxis.set_label_position('right')
    tmp_ax.set_ylabel(label, fontsize=label_fontsize)
    tmp_ax.tick_params(labelsize=tick_fontsize)

    # 刻度：顶部=最小值(显著)，中间=阈值，底部=最大值
    if hasattr(norm, 'vcenter'):
        display_values = [norm.vmax, norm.vcenter, norm.vmin]  # 底部、中间、顶部
    else:
        display_values = [norm.vmax, (norm.vmin + norm.vmax) / 2, norm.vmin]
    tmp_ax.set_yticks([0, 0.5, 1])
    if hasattr(norm, 'vcenter'):
        center_value = float(norm.vcenter)
    else:
        center_value = vmin + (vmax - vmin) * 0.5
    center_pos = (vmax - center_value) / (vmax - vmin) if vmax > vmin else 0.5
    display_values = [vmax, center_value, vmin]
    tmp_ax.set_yticks([0, max(0, min(1, center_pos)), 1])
    tick_labels = []
    for v in display_values:
        tick_labels.append(_format_colorbar_tick(v))
    tmp_ax.set_yticklabels(tick_labels)

    # 2. 渲染为图片数组
    tmp_fig.tight_layout(pad=0.5)
    buf = BytesIO()
    tmp_fig.savefig(buf, format='png', dpi=100, bbox_inches='tight',
                    transparent=True, pad_inches=0.05)
    buf.seek(0)
    plt.close(tmp_fig)

    # 读取图片数据
    from matplotlib.image import imread
    img_array = imread(buf)
    buf.close()

    # 3. 在主 figure 中作为 AnnotationBbox 添加
    main_ax = fig.axes[0] if fig.axes else fig.add_subplot(111)

    # 创建 OffsetImage（zoom 控制大小）
    imagebox = OffsetImage(img_array, zoom=0.7)
    imagebox.image.axes = main_ax

    # 使用 AnnotationBbox 放置在 axes 右上角外侧
    ab = AnnotationBbox(imagebox, anchor,
                        xycoords='axes fraction',
                        box_alignment=(0, 0.5),
                        frameon=False,
                        annotation_clip=False)
    main_ax.add_artist(ab)
    ab._vis_legend_like = True
    ab._vis_legend_title = f'{label} Colorbar'

    # 4. 自定义拖动（不使用 ab.draggable(True) 避免与 tight_layout 冲突）
    _drag_data = {'press': None, 'orig_xy': None}

    def on_press(event):
        if event.button != 1:
            return
        # 检查点击是否在 AnnotationBbox 内
        if ab.contains(event)[0]:
            _drag_data['press'] = (event.x, event.y)
            _drag_data['orig_xy'] = getattr(ab, 'xybox', None) or getattr(ab, 'xyann', None) or ab.xy
            # 设置标志防止 tight_layout 干扰
            fig._colorbar_dragging = True

    def on_motion(event):
        if _drag_data['press'] is None:
            return
        if event.x is None or event.y is None:
            return

        # 计算像素偏移转换为 axes fraction 偏移
        ax_bbox = main_ax.get_window_extent()
        dx_frac = (event.x - _drag_data['press'][0]) / ax_bbox.width
        dy_frac = (event.y - _drag_data['press'][1]) / ax_bbox.height

        orig_xy = _drag_data['orig_xy']
        new_x = orig_xy[0] + dx_frac
        new_y = orig_xy[1] + dy_frac

        # 更新 AnnotationBbox 位置
        ab.xy = (new_x, new_y)
        if hasattr(ab, 'xybox'):
            ab.xybox = (new_x, new_y)
        if hasattr(ab, 'xyann'):
            ab.xyann = (new_x, new_y)

        # 直接用 draw_idle 更新（不触发 tight_layout）
        fig.canvas.draw_idle()

    def on_release(event):
        if _drag_data['press'] is not None:
            _drag_data['press'] = None
            fig._colorbar_dragging = False
            fig.canvas.draw()

    fig.canvas.mpl_connect('button_press_event', on_press)
    fig.canvas.mpl_connect('motion_notify_event', on_motion)
    fig.canvas.mpl_connect('button_release_event', on_release)

    return ab


def _add_colorbar_legend_axis(fig, cmap, norm, label='FDR', label_fontsize=9,
                              tick_fontsize=8, rect=(0.86, 0.56, 0.025, 0.24),
                              small_values_on_top=True):
    """Add a figure-level colorbar axis that can be toggled and dragged in the UI."""
    from matplotlib.cm import ScalarMappable

    cbar_ax = fig.add_axes(rect)
    cbar_ax.set_in_layout(False)
    cbar_ax._vis_auxiliary_legend_axis = True
    cbar_ax._vis_legend_title = f'{label} Colorbar'

    sm = ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    cbar = fig.colorbar(sm, cax=cbar_ax)
    cbar.set_label(label, fontsize=label_fontsize)
    cbar.ax.tick_params(labelsize=tick_fontsize)

    vmin = float(getattr(norm, 'vmin', 0.0))
    vmax = float(getattr(norm, 'vmax', 1.0))
    if hasattr(norm, 'vcenter'):
        ticks = [vmin, float(norm.vcenter), vmax]
    else:
        ticks = [vmin, vmin + (vmax - vmin) * 0.5, vmax]
    cbar.set_ticks(ticks)

    tick_labels = []
    for value in ticks:
        tick_labels.append(_format_colorbar_tick(value))
    cbar.set_ticklabels(tick_labels)

    if small_values_on_top:
        cbar.ax.invert_yaxis()

    return cbar


def plot_volcano(pvalue_results, output_path=None, pvalue_threshold=0.05, log2fc_threshold=1.0, up_color='#F4B8C1', down_color='#A8D0E6', ax=None,
                 point_size=30, highlight_point_size=50, threshold_line_width=1, gene_label_fontsize=9, title_fontsize=14, label_fontsize=12, tick_fontsize=10, legend_fontsize=10, legend_marker_size=1.0, legend_width=None):
    """
    Plot Volcano Plot
    
    Parameters:
    pvalue_results: DataFrame - DataFrame containing pvalue, padj, log2fc columns
    output_path: str - Output image path, if None, display image
    pvalue_threshold: float - p-value threshold, default 0.05
    log2fc_threshold: float - log2FC threshold, default 1.0
    up_color: str - Up-regulated gene color, default red
    down_color: str - Down-regulated gene color, default blue
    
    Returns:
    matplotlib.figure.Figure - Volcano plot object
    """
    if pvalue_results is None or pvalue_results.empty:
        return None
    
    # Check if required columns exist
    required_columns = ['padj', 'log2fc']
    for col in required_columns:
        if col not in pvalue_results.columns:
            
            return None
    
    # Create copy to avoid modifying original data
    df = pvalue_results.copy()
    
    # Create figure - A4 paper size
    if ax is None:
        fig, ax = plt.subplots(figsize=(8.27, 11.69))
    else:
        fig = ax.get_figure()
    
    # Font settings use global configuration
    
    # Handle invalid values
    df = df.dropna(subset=['padj', 'log2fc'])
    # Replace padj=0 with a very small value (padj=0 means extremely significant, not invalid)
    df.loc[df['padj'] == 0, 'padj'] = 1e-17
    df = df[np.isfinite(df['log2fc'])]  # Remove rows with infinite log2fc
    
    if df.empty:
        
        return None
    
    # Calculate -log10(padj)
    df['-log10_padj'] = -np.log10(df['padj'].clip(lower=1e-300))
    
    # Categorize genes (using original log2fc values, not clipped)
    df['category'] = 'not_significant'
    
    # Up-regulated genes: padj < threshold and log2fc > threshold
    up_mask = (df['padj'] < pvalue_threshold) & (df['log2fc'] > log2fc_threshold)
    df.loc[up_mask, 'category'] = 'up_regulated'
    
    # Down-regulated genes: padj < threshold and log2fc < -threshold
    down_mask = (df['padj'] < pvalue_threshold) & (df['log2fc'] < -log2fc_threshold)
    df.loc[down_mask, 'category'] = 'down_regulated'
    
    # Count genes in each category
    up_count = (df['category'] == 'up_regulated').sum()
    down_count = (df['category'] == 'down_regulated').sum()
    not_sig_count = (df['category'] == 'not_significant').sum()
    
    # Define colors and labels
    colors = {'not_significant': '#CCCCCC', 'up_regulated': up_color, 'down_regulated': down_color}
    labels = {
        'not_significant': f'Not Significant ({not_sig_count})', 
        'up_regulated': f'Up-regulated ({up_count})', 
        'down_regulated': f'Down-regulated ({down_count})'
    }
    
    # Plot order: non-significant first, then significant (so significant points are on top)
    plot_order = ['not_significant', 'down_regulated', 'up_regulated']
    
    for category in plot_order:
        subset = df[df['category'] == category]
        if len(subset) > 0:
            ax.scatter(subset['log2fc'], subset['-log10_padj'], 
                      c=colors[category], alpha=0.6, s=point_size, label=labels[category], edgecolors='none')
    
    # Add threshold lines
    ax.axhline(y=-np.log10(pvalue_threshold), color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    ax.axvline(x=log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    ax.axvline(x=-log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    
    # Set axis range - Based on actual data range, not forced symmetry
    x_min = df['log2fc'].min()
    x_max = df['log2fc'].max()
    x_margin = (x_max - x_min) * 0.1  # 10% margin
    ax.set_xlim(x_min - x_margin, x_max + x_margin)
    
    y_max = df['-log10_padj'].max() * 1.1
    if y_max < -np.log10(pvalue_threshold) * 1.5:
        y_max = -np.log10(pvalue_threshold) * 2
    ax.set_ylim(0, y_max)
    
    # Set labels and title
    ax.set_xlabel('log2(Fold Change)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel('-log10(adjusted p-value)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_title('Volcano Plot', fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    
    # Add threshold text annotations
    # Place FC labels on both sides of 0, separated to avoid overlap
    
    # Place p-value text outside the right side of the plot, away from boundaries and data points
    x_pos = df['log2fc'].max() * 1.25
    y_pos = -np.log10(pvalue_threshold)
    ax.text(x_pos, y_pos, f'p={pvalue_threshold}', 
            fontsize=gene_label_fontsize, color='#666666', ha='left', va='center')
    
    # Place legend outside the image to prevent blocking gene points
    legend = ax.legend(loc='upper left', bbox_to_anchor=(1, 1), fontsize=legend_fontsize, framealpha=0.9)
    legend.set_draggable(True)
    
    # Add grid and set below points
    ax.grid(True, alpha=0.3, linestyle='-', linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)  # Ensure grid lines are below points
    
    # Set background color
    ax.set_facecolor('#fafafa')
    
    # Use looser layout to ensure all information is fully displayed
    plt.tight_layout(rect=[0.05, 0.05, 0.95, 0.92])
    
    # Save or return
    if output_path:
        fig.savefig(output_path, dpi=300, bbox_inches='tight', pad_inches=0.3)
    
    return fig


def plot_volcano_with_methods(pvalue_results, output_path=None, pvalue_threshold=0.05, log2fc_threshold=1.0, mark_method='Default', top_n=20, selected_genes=None, up_color='#F4B8C1', down_color='#A8D0E6',
                             point_size=30, highlight_point_size=50, threshold_line_width=1, gene_label_fontsize=9, title_fontsize=14, label_fontsize=12, tick_fontsize=10, legend_fontsize=10, legend_marker_size=1.0, legend_width=None):
    """
    Plot Volcano Plot with Three Marking Methods
    
    Parameters:
    pvalue_results: DataFrame - DataFrame containing pvalue, padj, log2fc, gene_name columns
    output_path: str - Output image path, if None, display image
    pvalue_threshold: float - p-value threshold, default 0.05
    log2fc_threshold: float - log2FC threshold, default 1.0
    mark_method: str - Marking method: 'Default', 'Mark TOPN', 'Custom Genes'
    top_n: int - Number of TOPN genes to mark, default 20
    selected_genes: list - List of user-selected genes
    up_color: str - Up-regulated gene color, default red
    down_color: str - Down-regulated gene color, default blue
    
    Returns:
    matplotlib.figure.Figure - Volcano plot object
    """
    if pvalue_results is None or pvalue_results.empty:
        return None
    
    # Check if required columns exist
    required_columns = ['padj', 'log2fc']
    for col in required_columns:
        if col not in pvalue_results.columns:
            
            return None
    
    # Create copy to avoid modifying original data
    df = pvalue_results.copy()
    
    df = _ensure_volcano_gene_name_column(df)
    
    # Create figure - A4 paper size
    fig, ax = plt.subplots(figsize=(8.27, 11.69))
    
    # Font settings use global configuration
    
    # Handle invalid values
    df = df.dropna(subset=['padj', 'log2fc'])
    # Replace padj=0 with a very small value (padj=0 means extremely significant, not invalid)
    df.loc[df['padj'] == 0, 'padj'] = 1e-17
    df = df[np.isfinite(df['log2fc'])]  # Remove rows with infinite log2fc
    
    if df.empty:
        
        return None
    
    # Calculate -log10(padj)
    df['-log10_padj'] = -np.log10(df['padj'].clip(lower=1e-300))
    
    # Handle different marking methods
    if mark_method == 'Default':
        # Default method: Show genes meeting threshold, use blue and red for up/down regulation
        _plot_volcano_default(ax, df, pvalue_threshold, log2fc_threshold, up_color, down_color)
        
        # Add threshold lines
        ax.axhline(y=-np.log10(pvalue_threshold), color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
        ax.axvline(x=log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
        ax.axvline(x=-log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
        
    elif mark_method == 'Mark TOPN':
        # First plot default up/down regulated genes
        _plot_volcano_default(ax, df, pvalue_threshold, log2fc_threshold, up_color, down_color)
        
        # Then mark top N genes with special highlighting
        _mark_top_n_genes(ax, df, pvalue_threshold, log2fc_threshold, top_n, up_color, down_color)
        
    elif mark_method == 'Custom Genes':
        # First plot default up/down regulated genes
        _plot_volcano_default(ax, df, pvalue_threshold, log2fc_threshold, up_color, down_color)
        
        # Then mark custom selected genes with special highlighting
        if selected_genes is not None and len(selected_genes) > 0:
            _mark_custom_genes(ax, df, selected_genes, pvalue_threshold, log2fc_threshold, up_color, down_color)
    
    # Set axis range - Based on actual data range, not forced symmetry
    x_min = df['log2fc'].min()
    x_max = df['log2fc'].max()
    x_margin = (x_max - x_min) * 0.1  # 10% margin
    ax.set_xlim(x_min - x_margin, x_max + x_margin)
    
    y_max = df['-log10_padj'].max() * 1.1
    threshold_y = -np.log10(pvalue_threshold)
    if y_max < threshold_y * 1.5:
        y_max = threshold_y * 2
    ax.set_ylim(0, y_max)
    
    # Set labels and title
    ax.set_xlabel('log2(Fold Change)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel('-log10(adjusted p-value)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_title(f'Volcano Plot - {mark_method}', fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    
    # Add threshold lines (only in non-Custom Genes mode or when no genes are selected)
    if mark_method != 'Custom Genes' or (mark_method == 'Custom Genes' and (selected_genes is None or len(selected_genes) == 0)):
        ax.axhline(y=-np.log10(pvalue_threshold), color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
        ax.axvline(x=log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
        ax.axvline(x=-log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
        
        # Add threshold text annotations
        # Place p-value text outside the right side of the plot, away from boundaries and data points
        x_pos = df['log2fc'].max() * 1.25
        y_pos = -np.log10(pvalue_threshold)
        ax.text(x_pos, y_pos, f'p={pvalue_threshold}', 
                fontsize=gene_label_fontsize, color='#666666', ha='left', va='center')
    
    # Place legend outside the image to prevent blocking gene points
    legend = ax.legend(loc='upper left', bbox_to_anchor=(1, 1), fontsize=legend_fontsize, framealpha=0.9)
    legend.set_draggable(True)
    
    # Add grid and set below points
    ax.grid(True, alpha=0.3, linestyle='-', linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)  # Ensure grid lines are below data points
    
    # Set background color
    ax.set_facecolor('#fafafa')
    
    # Use looser layout to ensure all information is fully displayed
    plt.tight_layout(rect=[0.05, 0.05, 0.95, 0.92])
    
    # Save or return
    if output_path:
        fig.savefig(output_path, dpi=300, bbox_inches='tight', pad_inches=0.3)
    
    return fig

def plot_two_group_comparison_heatmap(
        df, group1_cols, group2_cols, output_path=None, zscore_range=2.0, top_n=None,
        use_seaborn_clustering=True, regulation_type=None, row_cluster=True,
        col_cluster=False, col_cluster_mode=None, custom_cmap=None,
        cell_border_width=0.5, colorbar_width=0.03, title_fontsize=14,
        xtick_fontsize=10, ytick_fontsize=10, colorbar_label_fontsize=10,
        colorbar_tick_fontsize=8, group1_name='Control', group2_name='Treatment',
        group_colors=None, show_group_bar=True,
        fast_render_cell_limit=HEATMAP_FAST_RENDER_CELL_LIMIT,
        rank_by='log2fc', both_top_mode='overall'):
    """
    Plot Two-Group Comparison Heatmap - Z-score Normalized (R script equivalent)
    
    参考 R 脚本 pheatmap 的逻辑实现：
    1. 按行（基因）在所有样本上进行 Z-score 标准化
    2. 使用 Ward.D2 聚类方法对基因聚类
    3. 样本列保持用户选择的顺序，不进行聚类重排
    4. 支持筛选 top N 个差异基因
    5. 支持调控类型筛选（上调/下调/上下调）
    
    Parameters:
    df: DataFrame - Expression data, rows are genes, columns are samples
    group1_cols: list - Column names list for group 1 (e.g., tumor)
    group2_cols: list - Column names list for group 2 (e.g., normal)
    output_path: str - Output image path, if None, display image
    zscore_range: float - Z-score range limit for colorbar (default 2.0 for enhanced color contrast)
    top_n: int - Number of top differential genes to display
    use_seaborn_clustering: bool - Whether to use seaborn's built-in clustering
    regulation_type: str - Regulation type filter: 'Up-regulated', 'Down-regulated', 'Both', or None
    rank_by: str - Top N ranking metric: 'log2fc', 'padj', or 'pvalue'
    both_top_mode: str - Both selection: 'overall' or 'per_direction'
    col_cluster_mode: str - Column clustering mode: 'none', 'all', or 'within_group'
    
    Returns:
    matplotlib.figure.Figure - Heatmap object
    """
    if df is None or df.empty:
        
        return None
    
    # Extract specified columns from DataFrame
    all_selected_cols = group1_cols + group2_cols
    selected_df = df[all_selected_cols]
    
    # Keep only numeric columns
    numeric_df = selected_df.select_dtypes(include=[np.number])
    if numeric_df.empty:
        
        return None

    numeric_group1_cols = [col for col in group1_cols if col in numeric_df.columns]
    numeric_group2_cols = [col for col in group2_cols if col in numeric_df.columns]
    if not numeric_group1_cols or not numeric_group2_cols:
        return None
    all_selected_cols = numeric_group1_cols + numeric_group2_cols
    numeric_df = numeric_df[all_selected_cols]
    
    # Import required libraries
    from scipy import stats
    import seaborn as sns
    from matplotlib.colors import LinearSegmentedColormap, ListedColormap
    from scipy.cluster.hierarchy import linkage, leaves_list, dendrogram
    from scipy.spatial.distance import pdist
    from matplotlib.gridspec import GridSpec
    
    # =========================================================
    # 核心逻辑：按行（基因）在所有样本上进行 Z-score 标准化
    # 参考 R 脚本：expr_scaled <- t(scale(t(expr_top)))
    # =========================================================
    data_values = numeric_df.values.astype(float)
    
    # 按行计算均值和标准差（所有样本一起，不分组）
    row_means = np.nanmean(data_values, axis=1, keepdims=True)
    row_stds = np.nanstd(data_values, axis=1, keepdims=True)
    
    # 避免除以 0
    row_stds = np.where(row_stds == 0, 1e-10, row_stds)
    
    # 计算 Z-score：(value - mean) / std
    z_scores_all = (data_values - row_means) / row_stds
    z_scores_all = np.nan_to_num(z_scores_all, nan=0.0, posinf=0.0, neginf=0.0)
    
    # Get gene names
    all_gene_names = _heatmap_gene_labels(df, numeric_df)
    
    # =========================================================
    # 筛选 top N 差异基因（基于组间平均表达差异或 Welch 检验 padj）
    # =========================================================
    n_group1 = len(numeric_group1_cols)

    # 排名使用原始输入尺度的组均值差；输入为 log2 表达时即为 log2FC。
    group1_mean_values = np.nanmean(data_values[:, :n_group1], axis=1)
    group2_mean_values = np.nanmean(data_values[:, n_group1:], axis=1)
    diff_direction = group2_mean_values - group1_mean_values
    diff_scores = np.abs(diff_direction)

    # Welch t-test + BH correction supplies padj ranking for expression matrices.
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        _, raw_pvalues = stats.ttest_ind(
            data_values[:, n_group1:],
            data_values[:, :n_group1],
            axis=1,
            equal_var=False,
            nan_policy='omit',
        )
    adjusted_pvalues = _benjamini_hochberg_adjust(raw_pvalues)

    ranking_df = pd.DataFrame({
        'log2fc': diff_direction,
        'pvalue': raw_pvalues,
        'padj': adjusted_pvalues,
    })
    regulation = regulation_type or 'Both'
    if regulation == 'Up-regulated':
        original_row_count = int((ranking_df['log2fc'] > 0).sum())
    elif regulation == 'Down-regulated':
        original_row_count = int((ranking_df['log2fc'] < 0).sum())
    else:
        original_row_count = len(ranking_df)
    if top_n is not None:
        ranked_df = _select_top_ranked_rows(
            ranking_df,
            top_n=top_n,
            regulation_type=regulation,
            rank_by=rank_by,
            both_top_mode=both_top_mode,
        )
        sort_order = ranked_df.index.to_numpy(dtype=int)
    else:
        sort_order = np.argsort(-diff_scores)
        original_row_count = len(sort_order)
    
    auto_limited_rows = False

    # Reorder data based on differential scores
    data_zscore_sorted = z_scores_all[sort_order, :]
    gene_names_sorted = [all_gene_names[i] for i in sort_order]
    
    try:
        n_genes = len(gene_names_sorted)
        n_samples = len(all_selected_cols)
        group1_name = str(group1_name or 'Control').strip() or 'Control'
        group2_name = str(group2_name or 'Treatment').strip() or 'Treatment'
        if isinstance(group_colors, dict):
            group_color_values = [
                group_colors.get(group1_name) or group_colors.get('group1') or group_colors.get('control') or '#4E79A7',
                group_colors.get(group2_name) or group_colors.get('group2') or group_colors.get('treatment') or '#E15759',
            ]
        elif isinstance(group_colors, (list, tuple)) and len(group_colors) >= 2:
            group_color_values = [group_colors[0], group_colors[1]]
        else:
            group_color_values = ['#4E79A7', '#E15759']
        
        # Set antialiasing
        plt.rcParams['text.antialiased'] = True
        plt.rcParams['lines.antialiased'] = True
        plt.rcParams['patch.antialiased'] = True
        
        # Set global font to Arial
        plt.rcParams['font.family'] = 'Arial'
        plt.rcParams['font.size'] = 7
        
        # Create custom colormap with 8 user-specified color points (blue=low, red=high)
        if custom_cmap is not None:
            enhanced_cmap = custom_cmap
        else:
            custom_colors = ['#A8D0E6', '#B5D8EC', '#D4E8F2', '#EDF4F8', '#FDF0E8', '#F9D4BF', '#F0B8A8', '#F4B8C1']
            enhanced_cmap = LinearSegmentedColormap.from_list('custom_heatmap', custom_colors)
        
        # Create DataFrame for heatmap
        heatmap_df = pd.DataFrame(
            data_zscore_sorted,
            index=gene_names_sorted,
            columns=all_selected_cols
        )
        
        # Plot heatmap with clustering and enhanced color difference
        # Calculate actual data range - use nanmin/nanmax to handle NaN values
        data_values = heatmap_df.values
        data_min = float(np.nanmin(data_values))
        data_max = float(np.nanmax(data_values))
        
        # Use zscore_range to limit the colorbar range for better color contrast
        # Colors will be mapped based on zscore_range, not the actual data extremes
        abs_max = zscore_range  # Use user-defined zscore_range as the color mapping limit
        
        # Determine whether to show gene names based on gene count
        n_genes = len(gene_names_sorted)
        show_gene_labels = (n_genes <= 50)  # Show gene names when ≤ 50 genes
        
        # =========================================================
        # 行聚类计算
        # =========================================================
        effective_row_cluster = bool(row_cluster)
        if effective_row_cluster:
            row_linkage = _build_heatmap_linkage(heatmap_df.values)
            row_order = leaves_list(row_linkage) if row_linkage is not None else list(range(len(heatmap_df)))
        else:
            row_linkage = None
            row_order = list(range(len(heatmap_df)))
        
        # =========================================================
        # 列聚类计算
        # =========================================================
        effective_col_cluster_mode = _normalize_heatmap_col_cluster_mode(col_cluster_mode, col_cluster)
        col_order, col_linkage, col_group_linkages = _order_heatmap_columns(
            heatmap_df,
            [group1_cols, group2_cols],
            col_cluster_mode=effective_col_cluster_mode,
            col_cluster=col_cluster
        )
        show_col_dendrogram = col_linkage is not None or bool(col_group_linkages)
        
        # 重排数据
        clustered_df = heatmap_df.iloc[row_order, col_order]
        col_group_boundaries = []
        if effective_col_cluster_mode == 'within_group':
            cursor = 0
            used_cols = set()
            for group_cols in [group1_cols, group2_cols]:
                valid_cols = [col for col in group_cols if col in heatmap_df.columns and col not in used_cols]
                used_cols.update(valid_cols)
                cursor += len(valid_cols)
                if 0 < cursor < len(col_order):
                    col_group_boundaries.append(cursor)
        
        # =========================================================
        # 使用 GridSpec 创建灵活布局（容纳树状图）
        # =========================================================
        fig = plt.figure(figsize=(10, 11.69))
        
        left_dendro_ratio = 0.10 if effective_row_cluster else 0
        top_dendro_ratio = 0.08 if show_col_dendrogram else 0
        cbar_ratio = 0.03
        gene_label_ratio = 0.15 if show_gene_labels else 0.01
        
        if effective_row_cluster and show_col_dendrogram:
            heatmap_ratio = 1 - left_dendro_ratio - cbar_ratio - gene_label_ratio
            gs = GridSpec(2, 4, figure=fig,
                          width_ratios=[left_dendro_ratio, heatmap_ratio, gene_label_ratio, cbar_ratio],
                          height_ratios=[top_dendro_ratio, 1 - top_dendro_ratio],
                          wspace=0.02, hspace=0.02)
            ax_row_dendro = fig.add_subplot(gs[1, 0])
            ax_col_dendro = fig.add_subplot(gs[0, 1])
            ax_heatmap = fig.add_subplot(gs[1, 1])
            ax_cbar = fig.add_subplot(gs[1, 3])
        elif effective_row_cluster:
            heatmap_ratio = 1 - left_dendro_ratio - cbar_ratio - gene_label_ratio
            gs = GridSpec(1, 4, figure=fig,
                          width_ratios=[left_dendro_ratio, heatmap_ratio, gene_label_ratio, cbar_ratio],
                          wspace=0.02)
            ax_row_dendro = fig.add_subplot(gs[0, 0])
            ax_heatmap = fig.add_subplot(gs[0, 1])
            ax_cbar = fig.add_subplot(gs[0, 3])
        elif show_col_dendrogram:
            heatmap_ratio = 1 - cbar_ratio - gene_label_ratio
            gs = GridSpec(2, 3, figure=fig,
                          height_ratios=[top_dendro_ratio, 1 - top_dendro_ratio],
                          width_ratios=[heatmap_ratio, gene_label_ratio, cbar_ratio],
                          wspace=0.02, hspace=0.02)
            ax_col_dendro = fig.add_subplot(gs[0, 0])
            ax_heatmap = fig.add_subplot(gs[1, 0])
            ax_cbar = fig.add_subplot(gs[1, 2])
        else:
            heatmap_ratio = 1 - cbar_ratio - gene_label_ratio
            gs = GridSpec(1, 3, figure=fig,
                          width_ratios=[heatmap_ratio, gene_label_ratio, cbar_ratio],
                          wspace=0.02)
            ax_heatmap = fig.add_subplot(gs[0, 0])
            ax_cbar = fig.add_subplot(gs[0, 2])

        fig.subplots_adjust(
            left=0.02,
            right=0.78,
            top=0.90,
            bottom=0.15,
            wspace=0.08,
            hspace=0.08
        )
        ax_group_bar = None
        if show_group_bar:
            heatmap_pos = ax_heatmap.get_position()
            group_bar_height = min(0.026, max(0.016, heatmap_pos.height * 0.035))
            group_bar_gap = 0.004
            group_label_clearance = max(0.020, group_bar_height * 0.90)
            new_heatmap_height = max(
                heatmap_pos.height - group_bar_height - group_bar_gap - group_label_clearance,
                heatmap_pos.height * 0.78
            )
            ax_heatmap.set_position([heatmap_pos.x0, heatmap_pos.y0, heatmap_pos.width, new_heatmap_height])
            if effective_row_cluster:
                row_pos = ax_row_dendro.get_position()
                ax_row_dendro.set_position([row_pos.x0, heatmap_pos.y0, row_pos.width, new_heatmap_height])
            cbar_pos = ax_cbar.get_position()
            ax_cbar.set_position([cbar_pos.x0, heatmap_pos.y0, cbar_pos.width, new_heatmap_height])
            ax_group_bar = fig.add_axes([
                heatmap_pos.x0,
                heatmap_pos.y0 + new_heatmap_height + group_bar_gap,
                heatmap_pos.width,
                group_bar_height,
            ])
        
        # =========================================================
        # 绘制行树状图
        # =========================================================
        if effective_row_cluster and row_linkage is not None:
            dendrogram(row_linkage, orientation='left', ax=ax_row_dendro,
                       no_labels=True, color_threshold=0, above_threshold_color='#333333')
            ax_row_dendro.set_xticks([])
            ax_row_dendro.set_yticks([])
            for spine in ax_row_dendro.spines.values():
                spine.set_visible(False)
            ax_row_dendro.invert_yaxis()  # 确保与热图方向一致
        elif effective_row_cluster:
            ax_row_dendro.axis('off')
        
        # =========================================================
        # 绘制列树状图
        # =========================================================
        if show_col_dendrogram and col_linkage is not None:
            dendrogram(col_linkage, orientation='top', ax=ax_col_dendro,
                       no_labels=True, color_threshold=0, above_threshold_color='#333333')
            ax_col_dendro.set_xticks([])
            ax_col_dendro.set_yticks([])
            for spine in ax_col_dendro.spines.values():
                spine.set_visible(False)
        elif show_col_dendrogram:
            ax_col_dendro.axis('off')
            dendro_bbox = ax_col_dendro.get_position()
            total_cols = max(len(col_order), 1)
            for start, width, group_linkage in col_group_linkages:
                if group_linkage is None or width < 2:
                    continue
                left = dendro_bbox.x0 + dendro_bbox.width * (start / total_cols)
                sub_width = dendro_bbox.width * (width / total_cols)
                if sub_width <= 0:
                    continue
                group_ax = fig.add_axes([left, dendro_bbox.y0, sub_width, dendro_bbox.height])
                dendrogram(group_linkage, orientation='top', ax=group_ax,
                           no_labels=True, color_threshold=0, above_threshold_color='#333333')
                group_ax.set_xticks([])
                group_ax.set_yticks([])
                for spine in group_ax.spines.values():
                    spine.set_visible(False)
        
        # 移除热图边框和坐标轴
        for spine in ax_heatmap.spines.values():
            spine.set_visible(False)
        ax_heatmap.set_xticks([])
        ax_heatmap.set_yticks([])
        
        # 确定 x 轴标签（列聚类时按重排顺序）
        x_labels = [all_selected_cols[i] for i in col_order]
        group1_set = {str(col) for col in group1_cols}
        ordered_group_ids = [0 if str(col) in group1_set else 1 for col in clustered_df.columns]
        
        # Hide x-axis labels when too many columns (>20) to avoid crowding
        show_x_labels = x_labels if n_samples <= 20 else False
        
        # Plot heatmap. Large matrices use imshow to avoid seaborn's slow
        # per-cell artist work on the GUI thread.
        fast_render = clustered_df.size > fast_render_cell_limit
        if fast_render:
            heatmap_image = ax_heatmap.imshow(
                clustered_df.values,
                aspect='auto',
                cmap=enhanced_cmap,
                vmin=-abs_max,
                vmax=abs_max,
                interpolation='nearest',
                rasterized=True,
            )
            cbar = fig.colorbar(heatmap_image, cax=ax_cbar)
            cbar.set_label('Z-score', fontsize=colorbar_label_fontsize)
            cbar.ax.tick_params(labelsize=colorbar_tick_fontsize)
            if show_x_labels:
                ax_heatmap.set_xticks(np.arange(len(show_x_labels)))
                ax_heatmap.set_xticklabels(show_x_labels)
            if show_gene_labels:
                ax_heatmap.set_yticks(np.arange(len(clustered_df.index)))
                ax_heatmap.set_yticklabels(clustered_df.index)
        else:
            heatmap = sns.heatmap(clustered_df,
                      cmap=enhanced_cmap,
                      center=0,
                      vmin=-abs_max, vmax=abs_max,
                      cbar=True,
                      cbar_kws={'label': 'Z-score'},
                      ax=ax_heatmap,
                      cbar_ax=ax_cbar,
                      yticklabels=show_gene_labels,
                      xticklabels=show_x_labels)

        for boundary in col_group_boundaries:
            ax_heatmap.axvline(boundary, color='#222222', linewidth=1.1)

        # 将 y 轴标签移到热图右侧，避免被行树状图遮挡
        # 必须在 sns.heatmap() 之后调用，否则会被 seaborn 重置
        if ax_group_bar is not None and ordered_group_ids:
            ax_group_bar.imshow(
                [ordered_group_ids],
                aspect='auto',
                cmap=ListedColormap(group_color_values),
                vmin=-0.5,
                vmax=1.5,
                interpolation='nearest',
            )
            ax_group_bar.set_xlim(-0.5, len(ordered_group_ids) - 0.5)
            ax_group_bar.set_xticks([])
            ax_group_bar.set_yticks([])
            ax_group_bar.set_ylabel('')
            for spine in ax_group_bar.spines.values():
                spine.set_visible(False)
            group_labels = [group1_name, group2_name]
            label_fontsize = max(6, min(9, xtick_fontsize))
            start = 0
            while start < len(ordered_group_ids):
                group_id = ordered_group_ids[start]
                end = start + 1
                while end < len(ordered_group_ids) and ordered_group_ids[end] == group_id:
                    end += 1
                if start > 0:
                    ax_group_bar.axvline(start - 0.5, color='white', linewidth=1.2)
                center = (start + end - 1) / 2
                ax_group_bar.text(
                    center,
                    1.12,
                    group_labels[group_id],
                    transform=ax_group_bar.get_xaxis_transform(),
                    ha='center',
                    va='bottom',
                    fontsize=label_fontsize,
                    fontweight='bold',
                    color='#111827',
                    clip_on=False,
                    zorder=8,
                )
                start = end
            fig._heatmap_group_bar_axis = ax_group_bar
            fig._heatmap_group_names = group_labels
            fig._heatmap_group_colors = group_color_values

        ax_heatmap.yaxis.tick_right()
        ax_heatmap.yaxis.set_label_position('right')
        
        # Adjust font size and rotation for gene labels if shown
        if show_gene_labels:
            plt.setp(ax_heatmap.get_yticklabels(), fontsize=7, rotation=0, ha='left')
        
        # Set title using fig.suptitle to avoid being obscured by column dendrogram
        row_mode_label = 'Ward.D2 row clustering' if row_linkage is not None else 'rows in selected order'
        col_mode_labels = {
            'none': 'samples in selected order',
            'all': 'all samples clustered',
            'within_group': 'samples clustered within groups'
        }
        col_mode_label = col_mode_labels.get(effective_col_cluster_mode, 'samples clustered within groups')
        fig.suptitle(f'Gene Expression Z-score Heatmap - Two Group Comparison\n({row_mode_label}; {col_mode_label})',
                     fontsize=14, fontweight='bold', fontfamily='Arial', y=0.98)
        ax_heatmap.set_xlabel('Samples', fontsize=12, fontfamily='Arial')
        
        # Rotate x-axis labels (only when labels are shown)
        if n_samples <= 20:
            plt.setp(ax_heatmap.get_xticklabels(), rotation=45, ha='right', fontsize=9)
        
        # 使用 subplots_adjust 确保各元素不重叠
        fig.subplots_adjust(
            left=0.02,      # 行树状图左侧留白
            right=0.78,     # 右侧给基因名和 colorbar 留空间
            top=0.90,       # 顶部给标题留空间
            bottom=0.15,    # 底部给样本名留空间
            wspace=0.08,    # 列间距（增大避免遮挡）
            hspace=0.08     # 行间距（增大避免遮挡）
        )
        
        if ax_group_bar is not None:
            heatmap_pos = ax_heatmap.get_position()
            group_bar_height = min(0.026, max(0.016, heatmap_pos.height * 0.035))
            group_bar_gap = 0.004
            group_label_clearance = max(0.020, group_bar_height * 0.90)
            new_heatmap_height = max(
                heatmap_pos.height - group_bar_height - group_bar_gap - group_label_clearance,
                heatmap_pos.height * 0.78
            )
            ax_heatmap.set_position([heatmap_pos.x0, heatmap_pos.y0, heatmap_pos.width, new_heatmap_height])
            if effective_row_cluster:
                row_pos = ax_row_dendro.get_position()
                ax_row_dendro.set_position([row_pos.x0, heatmap_pos.y0, row_pos.width, new_heatmap_height])
            cbar_pos = ax_cbar.get_position()
            ax_cbar.set_position([cbar_pos.x0, heatmap_pos.y0, cbar_pos.width, new_heatmap_height])
            ax_group_bar.set_position([
                heatmap_pos.x0,
                heatmap_pos.y0 + new_heatmap_height + group_bar_gap,
                heatmap_pos.width,
                group_bar_height,
            ])

        fig._heatmap_original_rows = int(original_row_count)
        fig._heatmap_rendered_rows = int(len(clustered_df))
        fig._heatmap_auto_limited_rows = auto_limited_rows
        fig._heatmap_row_clustering_applied = bool(row_linkage is not None)
        fig._heatmap_fast_render = bool(fast_render)

        # Save or return
        if output_path:
            _save_publication_figure(fig, output_path, preferred_dpi=1200,
                                     bbox_inches='tight', pad_inches=0.3)
            
        
        return fig
    except Exception as e:
        
        return None

def plot_heatmap(search_result_data, output_path=None, top_n=200, score_threshold=0.5, show_labels=True, show_disease_names=True, ax=None,
                 cell_border_width=0.5, colorbar_width=0.03, title_fontsize=14, xtick_fontsize=10, ytick_fontsize=10, colorbar_label_fontsize=10, colorbar_tick_fontsize=8):
    """
    Plot Gene-Disease Association Heatmap
    
    Parameters:
    search_result_data: list - List of dictionaries containing gene-disease association data
    output_path: str - Output image path, if None, display image
    top_n: int - Number of top N genes and diseases to display
    score_threshold: float - Association score threshold
    show_labels: bool - Whether to show value labels on the heatmap
    show_disease_names: bool - Whether to show disease names
    
    Returns:
    matplotlib.figure.Figure - Heatmap object
    """
    if not search_result_data:
        
        return None
    
    # Convert to DataFrame
    df = pd.DataFrame(search_result_data)
    
    # Filter out records with type 'related_gene', keep only gene-disease associations
    df = df[df['type'] != 'related_gene'] if 'type' in df.columns else df
    
    # Check required columns
    if 'gene_name' not in df.columns or 'disease' not in df.columns:
        return None
    
    # Check if there's a log2fc column, if not use score column
    if 'log2fc' in df.columns:
        df['value'] = df['log2fc']
    elif 'score' in df.columns:
        df['value'] = df['score']
    else:
        df['value'] = 0.5
    
    # Create gene-disease score matrix
    pivot_df = df.pivot_table(index='gene_name', columns='disease', values='value', fill_value=np.nan)
    
    # Check if matrix is empty
    if pivot_df.empty:
        
        return None
    
    # Remove rows and columns that are all NaN
    pivot_df = pivot_df.dropna(how='all')  # Delete rows that are all NaN
    pivot_df = pivot_df.dropna(axis=1, how='all')  # Delete columns that are all NaN
    
    if pivot_df.empty:
        print("Error: Pivot table is empty after removing empty rows/columns")
        return None
    
    # If the number of data rows or columns is less than top_n, use the actual number
    actual_genes = min(top_n, len(pivot_df.index))
    actual_diseases = min(top_n, len(pivot_df.columns))
    
    # Prioritize genes and diseases that contain non-zero values
    gene_sums = pivot_df.fillna(0).abs().sum(axis=1).sort_values(ascending=False)
    disease_sums = pivot_df.fillna(0).abs().sum(axis=0).sort_values(ascending=False)
    
    top_genes = gene_sums.head(actual_genes).index
    top_diseases = disease_sums.head(actual_diseases).index
    
    # Filter matrix
    pivot_df = pivot_df.loc[top_genes, top_diseases]
    
    # Check if the filtered matrix still makes sense
    if pivot_df.empty or pivot_df.shape[0] == 0 or pivot_df.shape[1] == 0:
        print("Error: Filtered matrix is empty")
        return None
    
    # Limit matrix size to avoid performance issues
    if pivot_df.shape[0] > 100 or pivot_df.shape[1] > 100:
        # If matrix is too large, further reduce the number of rows and columns displayed
        actual_genes = min(50, len(pivot_df.index))
        actual_diseases = min(50, len(pivot_df.columns))
        gene_sums = pivot_df.fillna(0).abs().sum(axis=1).sort_values(ascending=False)
        disease_sums = pivot_df.fillna(0).abs().sum(axis=0).sort_values(ascending=False)
        top_genes = gene_sums.head(actual_genes).index
        top_diseases = disease_sums.head(actual_diseases).index
        pivot_df = pivot_df.loc[top_genes, top_diseases]
    
    # Create figure - A4 paper size
    if ax is None:
        fig, ax = plt.subplots(figsize=(8.27, 11.69))
    else:
        fig = ax.get_figure()
    
    # Font settings use global configuration
    
    # Use custom color map, blue-white-red
    import matplotlib.colors as mcolors
    
    # Safe computation of vmax/vmin - use nanmax/nanmin to avoid NaN propagation
    clean_values = pivot_df.fillna(0).values
    vmax = float(np.nanmax(np.abs(clean_values)))
    if np.isnan(vmax) or vmax == 0:
        vmax = 1.0
    vmin = -vmax
    
    # Create symmetric colormap norm centered at 0 (blue=negative, white=0, red=positive)
    norm = mcolors.TwoSlopeNorm(vmin=vmin, vcenter=0, vmax=vmax)
    
    # Plot heatmap
    mask = pivot_df.isnull()  # Create mask to hide NaN values
    # Create custom colormap with 8 user-specified color points (blue=low, red=high)
    custom_colors = ['#A8D0E6', '#B5D8EC', '#D4E8F2', '#EDF4F8', '#FDF0E8', '#F9D4BF', '#F0B8A8', '#F4B8C1']
    custom_cmap = mcolors.LinearSegmentedColormap.from_list('custom_heatmap', custom_colors)
    sns.heatmap(pivot_df, annot=show_labels, fmt='.2f', cmap=custom_cmap, 
                cbar_kws={'label': 'Log2FC/Score'}, ax=ax, square=False, 
                mask=mask, norm=norm)
    
    # Set title
    ax.set_title('Gene-Disease Association Heatmap', fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    
    # Determine whether to show disease names based on parameter
    if show_disease_names:
        ax.set_xlabel('Diseases', fontsize=12, fontfamily='Arial')
        ax.set_ylabel('Genes', fontsize=12, fontfamily='Arial')
        # Rotate labels to improve readability
        if show_labels:
            plt.xticks(rotation=45, ha='right')
            plt.yticks(rotation=0)
        else:
            # When not showing labels, can display more densely, reducing label interference
            plt.xticks(rotation=90, ha='right', fontsize=4)
            plt.yticks(rotation=0, fontsize=4)
    else:
        # Do not show disease names
        ax.set_xlabel('')
        ax.set_ylabel('Genes', fontsize=12, fontfamily='Arial')
        # Only show gene names, do not show disease names
        ax.set_xticklabels([])
        plt.yticks(rotation=0, fontsize=4)
    
    # Use more relaxed layout to ensure all information is fully displayed
    plt.tight_layout(rect=[0.05, 0.05, 0.95, 0.92])
    
    # Save or return
    if output_path:
        plt.savefig(output_path, dpi=300, bbox_inches='tight', pad_inches=0.3)
        
    
    return fig


def get_string_interactions(gene_list, species=9606, score_threshold=150):
    """
    Get gene interactions using STRING API
    
    Parameters:
    gene_list: list - List of gene names
    species: int - Species code, default 9606 (human)
    score_threshold: int - Interaction score threshold, default 150 (low confidence)
    
    Returns:
    list - List of gene interaction pairs [(gene1, gene2), ...]
    """
    interactions = []
    
    if len(gene_list) < 2:
        return interactions
    
    try:
        # STRING API URL - Use network endpoint to get interaction relationships
        string_api_url = "https://string-db.org/api/json/network"
        
        # Separate gene list with newlines
        genes_str = "\n".join(gene_list)
        
        # Build request parameters
        params = {
            "identifiers": genes_str,
            "species": species,
            "required_score": score_threshold,
            "caller_identity": "Gene2Disease_Tool",
            "network_type": "functional"  # Functional association network
        }
        
        print(f"STRING API querying interaction relationships for {len(gene_list)} genes...")
        
        # Send request
        response = requests.get(string_api_url, params=params, timeout=60)
        
        if response.status_code == 200:
            data = response.json()
            print(f"STRING API returned {len(data)} interaction records")
            
            # Parse interaction relationships
            seen_pairs = set()  # Avoid duplicates
            for item in data:
                gene1 = item.get('preferredName_A', '')
                gene2 = item.get('preferredName_B', '')
                score = item.get('score', 0)
                
                if gene1 and gene2 and gene1 != gene2:
                    # Create ordered pairs to avoid duplicates
                    pair = tuple(sorted([gene1, gene2]))
                    if pair not in seen_pairs:
                        seen_pairs.add(pair)
                        interactions.append((gene1, gene2))
            
            print(f"Found {len(interactions)} pairs of gene interactions")
        else:
            print(f"STRING API request failed: {response.status_code}")
            print(f"Response content: {response.text[:500]}")
            
    except requests.exceptions.Timeout:
        print("STRING API request timed out, please check network connection")
    except Exception as e:
        print(f"STRING API request exception: {str(e)}")
        import traceback
        traceback.print_exc()
    
    return interactions


def _safe_text_linespacing(spacing):
    """Matplotlib Text linespacing is a font-size multiplier; values below 1 overlap."""
    try:
        spacing = float(spacing)
    except (TypeError, ValueError):
        spacing = 1.15
    return max(1.15, spacing)


def _format_disease_mapping_text(sorted_diseases, disease_id_map, max_rows_per_col=14):
    import textwrap

    n_diseases = len(sorted_diseases)
    if n_diseases <= max_rows_per_col:
        n_cols = 1
        wrap_width = 58
    elif n_diseases <= max_rows_per_col * 2:
        n_cols = 2
        wrap_width = 36
    else:
        n_cols = 3
        wrap_width = 30

    item_blocks = []
    for disease in sorted_diseases:
        disease_id = disease_id_map[disease]
        prefix = f"{disease_id}. "
        wrapped = textwrap.wrap(
            str(disease),
            width=max(12, wrap_width - len(prefix)),
            break_long_words=False,
            break_on_hyphens=False
        ) or ['']
        lines = [prefix + wrapped[0]]
        lines.extend(' ' * len(prefix) + line for line in wrapped[1:])
        item_blocks.append(lines)

    if not item_blocks:
        return "Disease ID Mapping:"

    rows_per_col = int(np.ceil(len(item_blocks) / n_cols))
    columns = []
    for i in range(n_cols):
        blocks = item_blocks[i * rows_per_col:(i + 1) * rows_per_col]
        col_lines = []
        for block in blocks:
            col_lines.extend(block)
        columns.append(col_lines)
    col_width = max(len(line) for col in columns for line in col) + 3

    lines = ["Disease ID Mapping:"]
    max_col_lines = max(len(col) for col in columns)
    for row_idx in range(max_col_lines):
        row_parts = []
        for col in columns:
            if row_idx < len(col):
                row_parts.append(col[row_idx].ljust(col_width))
            else:
                row_parts.append(' ' * col_width)
        lines.append("".join(row_parts).rstrip())
    return "\n".join(lines)


def plot_network(search_result_data, output_path=None, top_n=30, score_threshold=0.5, 
                 min_degree=1, layout='spring',
                  gene_color='#C74343', disease_color='#2F6DAE',
                  dg_edge_color='#2F6DAE', gg_edge_color='#C74343',
                  gene_node_size=800, disease_node_size=800, edge_width=0.8,
                  node_label_fontsize=8, title_fontsize=14, legend_fontsize=9,
                  legend_marker_size=1.0, side_text_fontsize=9,
                  disease_label_fontsize=None, legend_spacing=1.0, string_interactions=None):
    """
    Plot Gene-Disease Association Network
    
    Parameters:
    search_result_data: list - List of dictionaries containing gene-disease association data
    output_path: str - Output image path, if None, display image
    top_n: int - Number of top N nodes to display
    score_threshold: float - Association score threshold
    min_degree: int - Minimum node degree
    layout: str - Layout algorithm
    
    Returns:
    matplotlib.figure.Figure - Network plot object
    """
    if not search_result_data:
        
        return None
    
    # Convert to DataFrame
    df = pd.DataFrame(search_result_data)
    
    # Filter out records with type 'related_gene'
    df = df[df['type'] != 'related_gene'] if 'type' in df.columns else df
    
    # Check required columns
    if 'gene_name' not in df.columns or 'disease' not in df.columns or 'score' not in df.columns:
        return None
    
    # Filter by score
    df = df[df['score'] >= score_threshold]
    
    if df.empty:
        return None
    
    # Select top_n genes
    gene_counts = df['gene_name'].value_counts()
    top_genes = list(gene_counts.head(top_n).index)
    
    # Keep only data for top_n genes
    df_filtered = df[df['gene_name'].isin(top_genes)].copy()
    
    if df_filtered.empty:
        return None
    
    # Create network graph
    G = nx.Graph()
    
    # Count connections for each gene
    gene_connection_count = {}
    disease_set = set()
    
    # Add nodes and edges
    for _, row in df_filtered.iterrows():
        gene = row['gene_name']
        disease = row['disease']
        score = row['score']
        
        disease_set.add(disease)
        
        # Count gene connections
        gene_connection_count[gene] = gene_connection_count.get(gene, 0) + 1
        
        # Add nodes
        G.add_node(gene, node_type='gene')
        G.add_node(disease, node_type='disease')
        
        # Add gene-disease edges
        if G.has_edge(gene, disease):
            G[gene][disease]['weight'] += score
        else:
            G.add_edge(gene, disease, weight=score, edge_type='gene_disease')
    
    # Get STRING database gene interaction relationships
    gene_list = list(gene_connection_count.keys())
    if string_interactions is None:
        string_interactions = get_string_interactions(gene_list)
    
    # Create figure - A4 paper size
    fig, ax = plt.subplots(figsize=(8.27, 11.69))
    
    # Font settings use global configuration
    
    # Get all nodes
    gene_nodes = [n for n in G.nodes() if G.nodes[n]['node_type'] == 'gene']
    disease_nodes = [n for n in G.nodes() if G.nodes[n]['node_type'] == 'disease']
    
    # Create disease ID mapping
    disease_id_map = {disease: i+1 for i, disease in enumerate(sorted(disease_nodes))}
    
    # Custom layout: diseases on the periphery, genes with more connections in the center
    pos = {}
    
    # Sort genes by connection count, genes with more connections in the center
    sorted_genes = sorted(gene_nodes, key=lambda g: gene_connection_count.get(g, 0), reverse=True)
    
    # Gene layout: multi-ring layout to avoid overlap
    n_genes = len(sorted_genes)
    if n_genes > 0:
        # Calculate how many rings are needed, maximum number of genes per ring
        genes_per_ring = max(6, n_genes // 3)  # At least 6 genes per ring
        n_rings = (n_genes + genes_per_ring - 1) // genes_per_ring  # Round up
        
        gene_idx = 0
        for ring in range(n_rings):
            # Calculate radius for current ring, from center outward
            radius = 0.15 + 0.2 * ring  # Radius starts at 0.15, increases by 0.2 per ring
            
            # Calculate number of genes in current ring
            start_idx = ring * genes_per_ring
            end_idx = min(start_idx + genes_per_ring, n_genes)
            genes_in_ring = end_idx - start_idx
            
            for i in range(genes_in_ring):
                gene = sorted_genes[gene_idx]
                # Uniform angle distribution, each ring staggered by an offset angle
                angle_offset = ring * 0.3  # Each ring staggered by about 30 degrees
                angle = 2 * np.pi * i / genes_in_ring + angle_offset
                pos[gene] = (radius * np.cos(angle), radius * np.sin(angle))
                gene_idx += 1
    
    # Disease layout: on the periphery
    n_diseases = len(disease_nodes)
    for i, disease in enumerate(disease_nodes):
        angle = 2 * np.pi * i / n_diseases
        radius = 0.85  # Diseases on the periphery
        pos[disease] = (radius * np.cos(angle), radius * np.sin(angle))
    
    # Uniform node size
    node_size_gene = gene_node_size
    node_size_disease = disease_node_size
    
    # First draw all edges (below nodes)
    # Draw gene-disease edges (solid blue lines)
    gene_disease_edges = [(u, v) for u, v in G.edges() if G[u][v].get('edge_type') == 'gene_disease']
    if gene_disease_edges:
        nx.draw_networkx_edges(G, pos, edgelist=gene_disease_edges, width=edge_width, 
                              style='solid', alpha=0.62, edge_color=dg_edge_color, ax=ax)
    
    # Draw STRING interaction edges (dashed red lines)
    valid_interactions = [(g1, g2) for g1, g2 in string_interactions 
                          if g1 in gene_nodes and g2 in gene_nodes]
    if valid_interactions:
        # Temporarily add edges for drawing
        for g1, g2 in valid_interactions:
            if not G.has_edge(g1, g2):
                G.add_edge(g1, g2, edge_type='string_interaction')
        nx.draw_networkx_edges(G, pos, edgelist=valid_interactions, width=max(1.6, edge_width * 1.8), 
                              style='dashed', alpha=0.78, edge_color=gg_edge_color, ax=ax)
    
    # Then draw nodes (on edges)
    # Draw gene nodes (circles)
    nx.draw_networkx_nodes(G, pos, nodelist=gene_nodes, node_color=gene_color,
                          node_size=node_size_gene, node_shape='o', alpha=0.96,
                          edgecolors='white', linewidths=1.0, ax=ax)
    
    # Finally draw labels (on top)
    # Draw gene labels
    gene_labels = {gene: gene for gene in gene_nodes}
    nx.draw_networkx_labels(G, pos, labels=gene_labels, font_size=node_label_fontsize, 
                           font_family='Arial', font_weight='bold', font_color='white', ax=ax)
    
    # Draw disease labels based on disease count
    if len(disease_nodes) < 10:
        # Scenario 1: fewer than 10 diseases - draw names inside filled rectangles.
        disease_labels = {}
        for d in disease_nodes:
            name = str(d)
            # Wrap long names at spaces instead of truncating
            if len(name) > 25:
                words = name.split(' ')
                lines = []
                current_line = ''
                for w in words:
                    if current_line and len(current_line + ' ' + w) > 20:
                        lines.append(current_line)
                        current_line = w
                    else:
                        current_line = (current_line + ' ' + w).strip()
                if current_line:
                    lines.append(current_line)
                disease_labels[d] = '\n'.join(lines)
            else:
                disease_labels[d] = name
        if disease_label_fontsize is None:
            # Dynamic font size based on longest disease name
            max_len = max(len(str(d)) for d in disease_nodes) if disease_nodes else 0
            if max_len <= 15:
                d_fontsize = 7
            elif max_len <= 25:
                d_fontsize = 6
            elif max_len <= 35:
                d_fontsize = 5
            else:
                d_fontsize = 4
        else:
            d_fontsize = disease_label_fontsize
        for disease, label in disease_labels.items():
            x, y = pos[disease]
            text = ax.text(
                x, y, label,
                ha='center', va='center',
                fontsize=d_fontsize,
                fontweight='bold',
                fontfamily='Arial',
                color='white',
                zorder=6,
                clip_on=False,
                bbox=dict(
                    boxstyle='square,pad=0.32',
                    facecolor=disease_color,
                    edgecolor='#173A5E',
                    linewidth=1.1,
                    alpha=0.96,
                ),
            )
            text._vis_disease_label_box = True
    else:
        # Draw compact disease nodes with numeric IDs when there are too many full names.
        nx.draw_networkx_nodes(G, pos, nodelist=disease_nodes, node_color=disease_color,
                              node_size=node_size_disease, node_shape='s', alpha=0.96,
                              edgecolors='white', linewidths=1.0, ax=ax)
        # Scenario 2: 10+ diseases - use numbered labels
        disease_labels = {disease: str(disease_id_map[disease]) for disease in disease_nodes}
        d_fontsize = disease_label_fontsize if disease_label_fontsize is not None else 9
        nx.draw_networkx_labels(G, pos, labels=disease_labels, font_size=d_fontsize, 
                               font_weight='bold', font_family='Arial', font_color='white', ax=ax)
    
    # Add legend
    legend_node_size = 150 * (legend_marker_size ** 2)
    ax.scatter([], [], c=gene_color, s=legend_node_size, marker='o', label='Gene', alpha=0.9)
    ax.scatter([], [], c=disease_color, s=legend_node_size, marker='s', label='Disease', alpha=0.9)
    ax.plot([], [], color=dg_edge_color, linestyle='-', linewidth=1.6, label='Gene-Disease Association', alpha=0.9)
    if valid_interactions:
        ax.plot([], [], color=gg_edge_color, linestyle='--', linewidth=1.6, label='STRING Interaction', alpha=0.9)
    
    # Place legend in upper right corner
    legend = ax.legend(loc='upper left', bbox_to_anchor=(1.02, 1), fontsize=legend_fontsize,
                       markerscale=legend_marker_size, labelspacing=max(legend_spacing, 1.0),
                       handlelength=2.4, handletextpad=0.9, borderpad=0.8)
    legend.set_draggable(True)
    
    # Disease ID mapping table: only for 10+ diseases
    if len(disease_nodes) >= 10:
        sorted_diseases = sorted(disease_nodes)
        disease_text = _format_disease_mapping_text(sorted_diseases, disease_id_map)
        
        mapping_text = ax.text(1.02, 0.5, disease_text, transform=ax.transAxes, fontsize=side_text_fontsize,
                               verticalalignment='top', fontfamily='monospace', clip_on=False,
                               linespacing=_safe_text_linespacing(legend_spacing),
                               bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
        mapping_text._vis_legend_like = True
        mapping_text._vis_legend_title = 'Disease ID Mapping'
    
    # Set title
    ax.set_title('Gene-Disease Association Network', fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    ax.axis('off')
    
    # Adjust layout based on disease count
    if len(disease_nodes) < 10:
        plt.tight_layout(rect=[0.02, 0.02, 0.95, 0.98])
    else:
        plt.tight_layout(rect=[0.02, 0.02, 0.75, 0.98])
    
    # Save or return
    if output_path:
        plt.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
        print(f"Network graph saved to: {output_path}")
    
    return fig


def _first_matching_column(df, candidates):
    """Find the first matching column by common aliases."""
    if df is None or df.empty:
        return None
    normalized = {
        str(col).strip().lower().replace(' ', '_').replace('-', '_'): col
        for col in df.columns
    }
    for candidate in candidates:
        key = str(candidate).strip().lower().replace(' ', '_').replace('-', '_')
        if key in normalized:
            return normalized[key]
    return None


def _detect_edge_columns(df, source_col=None, target_col=None):
    """Detect source/target columns for generic gene network edge tables."""
    if df is None or df.empty:
        return None, None
    if source_col in df.columns and target_col in df.columns:
        return source_col, target_col
    source = _first_matching_column(df, [
        source_col, 'source', 'from', 'node1', 'protein1', 'gene1',
        'gene_a', 'query_gene', 'gene', 'gene_name', 'feature_name'
    ])
    target = _first_matching_column(df, [
        target_col, 'target', 'to', 'node2', 'protein2', 'gene2',
        'gene_b', 'interactor', 'pathway', 'term', 'disease', 'function'
    ])
    if source == target:
        target = None
    return source, target


def _build_graph_from_edge_table(edge_data, source_col=None, target_col=None, weight_col=None):
    """Build an undirected graph from a generic edge table."""
    df = pd.DataFrame(edge_data).copy()
    if df.empty:
        raise ValueError('Functional network requires a non-empty edge table.')
    source_col, target_col = _detect_edge_columns(df, source_col, target_col)
    if source_col is None or target_col is None:
        raise ValueError('Functional network requires source/target columns, or aliases such as gene/pathway.')
    if weight_col is None:
        weight_col = _first_matching_column(df, ['weight', 'score', 'combined_score', 'correlation', 'rho'])

    graph = nx.Graph()
    kept_rows = []
    for _, row in df.iterrows():
        source = str(row.get(source_col, '')).strip()
        target = str(row.get(target_col, '')).strip()
        if not source or not target or source.lower() == 'nan' or target.lower() == 'nan':
            continue
        weight = row.get(weight_col, 1.0) if weight_col else 1.0
        try:
            weight = float(weight)
        except Exception:
            weight = 1.0
        graph.add_edge(source, target, weight=weight)
        kept_rows.append(row)
    if graph.number_of_edges() == 0:
        raise ValueError('Functional network edge table did not contain any valid edges.')
    edge_df = pd.DataFrame(kept_rows) if kept_rows else df.iloc[0:0].copy()
    return graph, edge_df, source_col, target_col, weight_col


FOUR_METHOD_HUB_MCC_EXACT_NODE_LIMIT = 180
FOUR_METHOD_HUB_MCC_EXACT_EDGE_LIMIT = 2500
FOUR_METHOD_HUB_MCC_CLIQUE_LIMIT = 20000


def _calculate_bounded_mcc_scores(graph, clique_limit=FOUR_METHOD_HUB_MCC_CLIQUE_LIMIT):
    """Calculate MCC without allowing clique enumeration to freeze large networks."""
    import math

    if (
        graph.number_of_nodes() > FOUR_METHOD_HUB_MCC_EXACT_NODE_LIMIT
        or graph.number_of_edges() > FOUR_METHOD_HUB_MCC_EXACT_EDGE_LIMIT
    ):
        return _approximate_four_method_mcc_scores(
            graph,
            'bounded_degree_triangle_mcc_approximation',
        )

    mcc_scores = {node: 0.0 for node in graph.nodes()}
    clique_count = 0
    for clique in nx.find_cliques(graph):
        if len(clique) < 2:
            continue
        clique_count += 1
        if clique_count > int(clique_limit or FOUR_METHOD_HUB_MCC_CLIQUE_LIMIT):
            return _approximate_four_method_mcc_scores(
                graph,
                f'bounded_after_{int(clique_limit or FOUR_METHOD_HUB_MCC_CLIQUE_LIMIT)}_cliques_degree_triangle_mcc_approximation',
            )
        factorial_order = max(1, min(len(clique) - 1, 18))
        value = float(math.factorial(factorial_order))
        for node in clique:
            mcc_scores[node] = mcc_scores.get(node, 0.0) + value
    return mcc_scores, 'exact_clique_mcc'


def _approximate_four_method_mcc_scores(graph, note):
    nodes = list(graph.nodes())
    triangles = nx.triangles(graph)
    clustering = nx.clustering(graph)
    scores = {}
    for node in nodes:
        degree = float(graph.degree(node))
        triangle_count = float(triangles.get(node, 0.0))
        local_clustering = float(clustering.get(node, 0.0))
        scores[node] = degree + 2.0 * triangle_count + degree * local_clustering
    return scores, note


def calculate_four_method_hub_scores(edge_data, source_col=None, target_col=None, weight_col=None, top_n=10):
    """
    Rank genes/nodes with four Cytoscape-style topology methods.

    Degree, MCC, and MNC follow common cytoHubba definitions. EPC is implemented as
    a deterministic local approximation: the node's component size is averaged after
    retaining edges across several weight thresholds.
    """
    graph, _, source_col, target_col, weight_col = _prepare_four_method_hub_gene_edges(
        edge_data, source_col=source_col, target_col=target_col, weight_col=weight_col
    )
    nodes = list(graph.nodes())
    top_n = max(1, int(top_n or 10))

    degree_scores = {node: float(graph.degree(node)) for node in nodes}

    mnc_scores = {}
    for node in nodes:
        neighbors = list(graph.neighbors(node))
        if not neighbors:
            mnc_scores[node] = 0.0
            continue
        subgraph = graph.subgraph(neighbors)
        if subgraph.number_of_nodes() == 0:
            mnc_scores[node] = 0.0
        else:
            mnc_scores[node] = float(max((len(c) for c in nx.connected_components(subgraph)), default=0))

    mcc_scores, mcc_note = _calculate_bounded_mcc_scores(graph)

    edge_weights = [abs(float(data.get('weight', 1.0))) for _, _, data in graph.edges(data=True)]
    if edge_weights:
        quantiles = np.quantile(edge_weights, [0.0, 0.25, 0.5, 0.75]).tolist()
    else:
        quantiles = [0.0]
    epc_accumulator = {node: [] for node in nodes}
    for threshold in sorted(set(float(q) for q in quantiles)):
        kept_edges = [
            (u, v)
            for u, v, data in graph.edges(data=True)
            if abs(float(data.get('weight', 1.0))) >= threshold
        ]
        subgraph = nx.Graph()
        subgraph.add_nodes_from(nodes)
        subgraph.add_edges_from(kept_edges)
        components = {}
        for component in nx.connected_components(subgraph):
            size = float(len(component))
            for node in component:
                components[node] = size
        for node in nodes:
            epc_accumulator[node].append(components.get(node, 1.0))
    epc_scores = {node: float(np.mean(values)) if values else 0.0 for node, values in epc_accumulator.items()}

    method_scores = {
        'Degree': degree_scores,
        'EPC': epc_scores,
        'MCC': mcc_scores,
        'MNC': mnc_scores,
    }

    long_rows = []
    summary = {node: {'gene': node} for node in nodes}
    for method, scores in method_scores.items():
        sorted_nodes = sorted(nodes, key=lambda n: (-scores.get(n, 0.0), str(n)))
        top_set = set(sorted_nodes[:top_n])
        for rank, node in enumerate(sorted_nodes, start=1):
            score = float(scores.get(node, 0.0))
            in_top = node in top_set
            method_note = ''
            if method == 'EPC':
                method_note = 'EPC is a deterministic edge-percolated component approximation.'
            elif method == 'MCC' and mcc_note != 'exact_clique_mcc':
                method_note = f'MCC used {mcc_note} to avoid exhaustive clique enumeration on large/dense networks.'
            long_rows.append({
                'gene': node,
                'method': method,
                'score': score,
                'rank': rank,
                'in_top_n': in_top,
                'top_n': top_n,
                'method_note': method_note,
            })
            summary[node][f'{method}_score'] = score
            summary[node][f'{method}_rank'] = rank
            summary[node][f'{method}_top{top_n}'] = in_top

    class_rows = []
    for node in nodes:
        row = summary[node]
        supporting = [method for method in method_scores if row.get(f'{method}_top{top_n}', False)]
        count = len(supporting)
        if count == 4:
            hub_class = 'consensus_4_methods'
        elif count == 3:
            hub_class = 'consensus_3_methods'
        elif count == 2:
            hub_class = 'consensus_2_methods'
        elif count == 1:
            hub_class = 'single_method_top'
        else:
            hub_class = 'not_top'
        best_rank = min([row.get(f'{method}_rank', np.inf) for method in method_scores])
        combined_rank_score = sum(1.0 / max(1.0, float(row.get(f'{method}_rank', np.inf))) for method in method_scores)
        row.update({
            'supporting_method_count': count,
            'supporting_methods': ';'.join(supporting),
            'hub_class': hub_class,
            'best_rank': best_rank,
            'combined_topology_rank_score': combined_rank_score,
            'recommended_next_plot': 'functional_gene_network/box/violin/correlation' if count >= 2 else 'network_review',
        })
        class_rows.append(row)

    scores_df = pd.DataFrame(long_rows).sort_values(['method', 'rank'])
    classes_df = pd.DataFrame(class_rows).sort_values(
        ['supporting_method_count', 'combined_topology_rank_score', 'best_rank'],
        ascending=[False, False, True],
        na_position='last'
    )
    scores_df.attrs['mcc_mode'] = mcc_note
    classes_df.attrs['mcc_mode'] = mcc_note
    return scores_df, classes_df


def _node_category_from_edge_rows(edge_df, node, source_col, target_col):
    """Infer a node category from edge-table annotation columns."""
    source_function_col = _first_matching_column(edge_df, ['source_function', 'source_category', 'from_function', 'from_category'])
    target_function_col = _first_matching_column(edge_df, ['target_function', 'target_category', 'to_function', 'to_category'])
    source_type_col = _first_matching_column(edge_df, ['source_type', 'from_type'])
    target_type_col = _first_matching_column(edge_df, ['target_type', 'to_type'])

    values = []
    if source_function_col:
        values.extend(edge_df.loc[edge_df[source_col].astype(str) == str(node), source_function_col].dropna().astype(str).tolist())
    if target_function_col:
        values.extend(edge_df.loc[edge_df[target_col].astype(str) == str(node), target_function_col].dropna().astype(str).tolist())
    if not values and source_type_col:
        values.extend(edge_df.loc[edge_df[source_col].astype(str) == str(node), source_type_col].dropna().astype(str).tolist())
    if not values and target_type_col:
        values.extend(edge_df.loc[edge_df[target_col].astype(str) == str(node), target_type_col].dropna().astype(str).tolist())
    values = [v.strip() for v in values if v and str(v).strip().lower() not in ('nan', 'none')]
    return values[0] if values else ''


def _is_generic_network_node_function(value):
    return str(value or '').strip().lower() in {
        '', 'gene', 'genes', 'gene/target', 'target', 'feature',
        'candidate_feature', 'protein', 'proteins', 'node'
    }


def _function_label_from_pathway_text(pathway, source_database=''):
    """Return a compact functional category label from pathway/GO provenance."""
    text = str(pathway or '').strip()
    if ';' in text:
        text = next((part.strip() for part in text.split(';') if part.strip()), text)
    db = str(source_database or '').strip().upper()
    lower = text.lower()
    if lower.startswith('bp:go:') or lower.startswith('bp_go_') or db == 'BP':
        return 'GO Biological Process'
    if lower.startswith('cc:go:') or lower.startswith('cc_go_') or db == 'CC':
        return 'GO Cellular Component'
    if lower.startswith('mf:go:') or lower.startswith('mf_go_') or db == 'MF':
        return 'GO Molecular Function'
    if lower.startswith('go:') or lower.startswith('go_') or db == 'GO':
        return 'GO Function'
    if lower.startswith('kegg:') or db == 'KEGG':
        return 'KEGG Pathway'
    if lower.startswith('reactome:') or db == 'REACTOME':
        return 'Reactome Pathway'
    if len(lower) >= 8 and lower[:3] in ('hsa', 'mmu', 'rno') and lower[3:8].isdigit():
        return 'KEGG Pathway'
    if not text:
        return ''
    return _shorten_plot_text(text, 40)


def _node_function_from_pathway_edges(edge_df, node, source_col, target_col):
    """Infer a node function from pathway provenance columns when function columns are generic."""
    if edge_df is None or edge_df.empty:
        return ''
    pathway_col = _first_matching_column(edge_df, ['pathway', 'pathways', 'term', 'function_detail'])
    if not pathway_col:
        return ''
    source_db_col = _first_matching_column(edge_df, ['source_database', 'database', 'db'])
    weight_col = _first_matching_column(edge_df, ['weight', 'score', 'shared_pathway_count'])
    node_text = str(node)
    score_by_function = {}
    rows = edge_df[
        (edge_df[source_col].astype(str) == node_text) |
        (edge_df[target_col].astype(str) == node_text)
    ]
    for _, row in rows.iterrows():
        source_database = row.get(source_db_col, '') if source_db_col else ''
        pathway_value = str(row.get(pathway_col, '')).strip()
        if not pathway_value:
            continue
        for pathway in [part.strip() for part in pathway_value.split(';') if part.strip()][:8]:
            label = _function_label_from_pathway_text(pathway, source_database)
            if not label:
                continue
            weight = row.get(weight_col, 1.0) if weight_col else 1.0
            try:
                weight = float(weight)
            except Exception:
                weight = 1.0
            score_by_function[label] = score_by_function.get(label, 0.0) + max(0.1, abs(weight))
    if not score_by_function:
        return ''
    return sorted(score_by_function.items(), key=lambda item: (item[1], item[0]), reverse=True)[0][0]


def _xml_escape(value):
    import html
    return html.escape(str(value), quote=True)


def _write_cytoscape_xgmml(graph, edge_df, node_categories, class_map, method_count_map,
                           key_set, color_map, output_path, title='Functional Gene Network'):
    """Write an XGMML network file with visual attributes for Cytoscape import."""
    if not output_path:
        return None
    pos = nx.spring_layout(graph, seed=42, k=max(0.30, 1.6 / np.sqrt(max(1, graph.number_of_nodes()))))
    lines = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        '<graph label="{}" directed="0" xmlns:cy="http://www.cytoscape.org" xmlns="http://www.cs.rpi.edu/XGMML">'.format(_xml_escape(title)),
    ]
    for node in graph.nodes():
        category = node_categories.get(node, 'Gene/target')
        fill = color_map.get(category, '#4E79A7')
        outline = '#111111' if node in key_set or class_map.get(str(node)) == 'consensus_4_methods' else '#FFFFFF'
        outline_width = 5 if node in key_set or class_map.get(str(node)) == 'consensus_4_methods' else 1
        size = 42 + 5 * graph.degree(node) + 6 * method_count_map.get(str(node), 0.0)
        x, y = pos.get(node, (0.0, 0.0))
        lines.extend([
            '  <node id="{0}" label="{0}">'.format(_xml_escape(node)),
            '    <att name="functional_category" type="string" value="{}" />'.format(_xml_escape(category)),
            '    <att name="hub_class" type="string" value="{}" />'.format(_xml_escape(class_map.get(str(node), 'not_top'))),
            '    <att name="supporting_method_count" type="real" value="{}" />'.format(float(method_count_map.get(str(node), 0.0))),
            '    <att name="degree" type="integer" value="{}" />'.format(int(graph.degree(node))),
            '    <att name="is_key_gene" type="boolean" value="{}" />'.format(str(node in key_set).lower()),
            '    <graphics type="ELLIPSE" x="{:.3f}" y="{:.3f}" w="{:.3f}" h="{:.3f}" fill="{}" outline="{}" outline_width="{}" />'.format(
                float(x) * 800.0, float(y) * 800.0, float(size), float(size), fill, outline, outline_width
            ),
            '  </node>',
        ])
    for idx, (source, target, data) in enumerate(graph.edges(data=True), start=1):
        weight = data.get('weight', 1.0)
        try:
            weight = float(weight)
        except Exception:
            weight = 1.0
        lines.extend([
            '  <edge id="e{}" label="{} (interacts with) {}" source="{}" target="{}">'.format(
                idx, _xml_escape(source), _xml_escape(target), _xml_escape(source), _xml_escape(target)
            ),
            '    <att name="interaction" type="string" value="interacts with" />',
            '    <att name="weight" type="real" value="{}" />'.format(weight),
            '    <graphics width="{:.3f}" fill="#7A869A" />'.format(max(1.0, 1.0 + abs(weight) * 2.0)),
            '  </edge>',
        ])
    lines.append('</graph>')
    with open(output_path, 'w', encoding='utf-8') as handle:
        handle.write('\n'.join(lines))
    return output_path


def _cytoscape_base_url(base_url=None):
    base_url = (base_url or 'http://127.0.0.1:1234/v1').rstrip('/')
    if not base_url.endswith('/v1'):
        base_url = base_url + '/v1'
    return base_url


def _cytoscape_is_available(base_url=None, timeout=2.0):
    base_url = _cytoscape_base_url(base_url)
    try:
        response = requests.get(f'{base_url}/version', timeout=timeout)
        return response.status_code < 400
    except Exception:
        return False


def _cytoscape_post_command(namespace, command, params=None, base_url=None, timeout=20.0):
    from urllib.parse import quote
    base_url = _cytoscape_base_url(base_url)
    url = f'{base_url}/commands/{quote(str(namespace), safe="")}/{quote(str(command), safe="")}'
    params = params or {}
    errors = []
    for mode in ('json', 'params'):
        try:
            if mode == 'json':
                response = requests.post(url, json=params, timeout=timeout)
            else:
                response = requests.post(url, params=params, timeout=timeout)
            if response.status_code < 400:
                try:
                    return response.json()
                except Exception:
                    return {'status_code': response.status_code, 'text': response.text}
            errors.append(f'{mode}: {response.status_code} {response.text[:200]}')
        except Exception as exc:
            errors.append(f'{mode}: {exc}')
    raise RuntimeError('; '.join(errors))


def _cytoscape_try_import_and_export(xgmml_path, output_path=None, base_url=None):
    """Try direct Cytoscape/CyREST import and optional image export."""
    if not _cytoscape_is_available(base_url):
        return {'used_cytoscape': False, 'reason': 'Cytoscape CyREST is not reachable at http://127.0.0.1:1234/v1.'}

    import_result = None
    import_errors = []
    for params in (
        {'filePath': xgmml_path},
        {'file': xgmml_path},
        {'file': 'file:///' + str(xgmml_path).replace('\\', '/')},
    ):
        try:
            import_result = _cytoscape_post_command('network', 'import file', params=params, base_url=base_url, timeout=60.0)
            break
        except Exception as exc:
            import_errors.append(str(exc))
    if import_result is None:
        return {'used_cytoscape': False, 'reason': 'Cytoscape import failed: ' + ' | '.join(import_errors)}

    for namespace, command, params in (
        ('layout', 'force-directed', {}),
        ('view', 'fit content', {}),
    ):
        try:
            _cytoscape_post_command(namespace, command, params=params, base_url=base_url, timeout=30.0)
        except Exception:
            pass

    export_result = None
    export_errors = []
    if output_path:
        ext = str(output_path).split('.')[-1].upper()
        if ext == 'JPG':
            ext = 'JPEG'
        for params in (
            {'outputFile': output_path, 'type': ext, 'overwriteFile': 'true'},
            {'file': output_path, 'type': ext, 'overwriteFile': 'true'},
            {'fileName': output_path, 'type': ext, 'overwriteFile': 'true'},
            {'filename': output_path, 'type': ext, 'overwriteFile': 'true'},
        ):
            try:
                export_result = _cytoscape_post_command('view', 'export', params=params, base_url=base_url, timeout=60.0)
                break
            except Exception as exc:
                export_errors.append(str(exc))
    return {
        'used_cytoscape': True,
        'import_result': import_result,
        'export_result': export_result,
        'export_errors': export_errors,
    }


def plot_functional_gene_network(edge_data, node_data=None, output_path=None,
                                 source_col=None, target_col=None, weight_col=None,
                                 node_col=None, function_col=None, key_genes=None,
                                 top_n=60, hub_top_n=10, colors=None,
                                 custom_title=None, show_legend=True,
                                 node_label_fontsize=8, title_fontsize=14,
                                 legend_fontsize=9, edge_width=1.0,
                                 prefer_cytoscape=True, cytoscape_base_url=None):
    """Draw a functional gene network with node colors mapped to functional categories."""
    graph, edge_df, source_col, target_col, weight_col = _build_graph_from_edge_table(
        edge_data, source_col=source_col, target_col=target_col, weight_col=weight_col
    )
    scores_df, classes_df = calculate_four_method_hub_scores(
        edge_df, source_col=source_col, target_col=target_col, weight_col=weight_col, top_n=hub_top_n
    )
    class_map = dict(zip(classes_df['gene'].astype(str), classes_df['hub_class'].astype(str)))
    method_count_map = dict(zip(classes_df['gene'].astype(str), classes_df['supporting_method_count'].astype(float)))

    key_set = set()
    if key_genes is not None:
        if isinstance(key_genes, str):
            key_genes = [part.strip() for part in key_genes.replace(';', ',').split(',') if part.strip()]
        key_set.update(str(g).strip() for g in key_genes if str(g).strip())
    key_set.update(classes_df.loc[classes_df['supporting_method_count'] >= 4, 'gene'].astype(str).tolist())

    if graph.number_of_nodes() > int(top_n or 60):
        ranked_nodes = classes_df['gene'].astype(str).tolist()
        keep_nodes = set(ranked_nodes[:int(top_n or 60)])
        keep_nodes.update(key_set)
        graph = graph.subgraph([n for n in graph.nodes() if n in keep_nodes]).copy()
        edge_df = edge_df[
            edge_df[source_col].astype(str).isin(graph.nodes()) &
            edge_df[target_col].astype(str).isin(graph.nodes())
        ].copy()

    node_categories = {}
    if node_data is not None:
        node_df = pd.DataFrame(node_data).copy()
        if not node_df.empty:
            node_col = node_col if node_col in node_df.columns else _first_matching_column(node_df, ['gene', 'gene_name', 'node', 'id', 'feature_name'])
            function_col = function_col if function_col in node_df.columns else _first_matching_column(node_df, ['function', 'functional_category', 'category', 'pathway_class', 'role'])
            if node_col and function_col:
                for _, row in node_df.iterrows():
                    node = str(row.get(node_col, '')).strip()
                    category = str(row.get(function_col, '')).strip()
                    if node and category and category.lower() not in ('nan', 'none'):
                        node_categories[node] = category
    for node in graph.nodes():
        if node not in node_categories:
            inferred = _node_category_from_edge_rows(edge_df, node, source_col, target_col)
            node_categories[node] = inferred or ('Core hub gene' if node in key_set else 'Gene/target')

    categories = sorted(set(node_categories.values()))
    default_palette = [
        '#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#76B7B2',
        '#EDC948', '#B07AA1', '#FF9DA7', '#9C755F', '#BAB0AC'
    ]
    if isinstance(colors, str):
        colors = [part.strip() for part in colors.replace(';', ',').split(',') if part.strip()]
    palette = colors if colors else default_palette
    color_map = {cat: palette[i % len(palette)] for i, cat in enumerate(categories)}

    fig, ax = plt.subplots(figsize=(9.5, 7.5))
    fig.patch.set_facecolor('white')
    pos = nx.spring_layout(graph, seed=42, k=max(0.30, 1.6 / np.sqrt(max(1, graph.number_of_nodes()))))

    weights = [abs(float(data.get('weight', 1.0))) for _, _, data in graph.edges(data=True)]
    max_weight = max(weights) if weights else 1.0
    edge_widths = [
        max(0.4, edge_width * (0.6 + 2.0 * abs(float(data.get('weight', 1.0))) / max_weight))
        for _, _, data in graph.edges(data=True)
    ]
    nx.draw_networkx_edges(graph, pos, width=edge_widths, alpha=0.32, edge_color='#7A869A', ax=ax)

    for category in categories:
        nodes = [node for node in graph.nodes() if node_categories.get(node) == category]
        if not nodes:
            continue
        sizes = [
            520 + 120 * graph.degree(node) + 180 * method_count_map.get(str(node), 0.0)
            for node in nodes
        ]
        edgecolors = ['#111111' if node in key_set or class_map.get(str(node)) == 'consensus_4_methods' else 'white' for node in nodes]
        linewidths = [2.4 if node in key_set or class_map.get(str(node)) == 'consensus_4_methods' else 1.0 for node in nodes]
        nx.draw_networkx_nodes(
            graph, pos, nodelist=nodes, node_color=color_map[category], node_size=sizes,
            edgecolors=edgecolors, linewidths=linewidths, alpha=0.92, label=category, ax=ax
        )

    if graph.number_of_nodes() <= 50:
        label_nodes = list(graph.nodes())
    else:
        high_degree = sorted(graph.nodes(), key=lambda n: graph.degree(n), reverse=True)[:25]
        label_nodes = sorted(set(high_degree).union(key_set).intersection(graph.nodes()))
    labels = {node: node for node in label_nodes}
    nx.draw_networkx_labels(
        graph, pos, labels=labels, font_size=node_label_fontsize,
        font_family='Arial', font_weight='bold', ax=ax
    )

    ax.set_title(custom_title or 'Functional Gene Network', fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    ax.axis('off')

    if show_legend:
        handles = [
            mpatches.Patch(facecolor=color_map[category], edgecolor='white', label=category)
            for category in categories
        ]
        handles.append(mpatches.Patch(facecolor='white', edgecolor='#111111', linewidth=2.0, label='Consensus/key gene outline'))
        legend = ax.legend(handles=handles, loc='center left', bbox_to_anchor=(1.02, 0.5), frameon=False, fontsize=legend_fontsize)
        if legend:
            legend.set_draggable(True)

    nodes_df = pd.DataFrame([
        {
            'gene': node,
            'functional_category': node_categories.get(node, ''),
            'degree': graph.degree(node),
            'hub_class': class_map.get(str(node), 'not_top'),
            'supporting_method_count': method_count_map.get(str(node), 0.0),
            'is_key_gene': node in key_set,
        }
        for node in graph.nodes()
    ]).sort_values(['supporting_method_count', 'degree'], ascending=[False, False])
    fig._functional_network_nodes = nodes_df
    fig._functional_network_edges = edge_df
    fig._four_method_hub_scores = scores_df
    fig._four_method_hub_classes = classes_df

    plt.tight_layout(rect=[0.02, 0.02, 0.82, 0.96])

    xgmml_path = None
    cytoscape_status = {'used_cytoscape': False, 'reason': 'No output path was provided.'}
    if output_path:
        output_dir = os.path.dirname(os.path.abspath(output_path))
        if output_dir:
            os.makedirs(output_dir, exist_ok=True)
        root, _ = os.path.splitext(os.path.abspath(output_path))
        xgmml_path = root + '_cytoscape_input.xgmml'
        try:
            _write_cytoscape_xgmml(
                graph,
                edge_df,
                node_categories,
                class_map,
                method_count_map,
                key_set,
                color_map,
                xgmml_path,
                title=custom_title or 'Functional Gene Network',
            )
            cytoscape_status = {'used_cytoscape': False, 'reason': 'Cytoscape CyREST was not requested.'}
        except Exception as exc:
            cytoscape_status = {'used_cytoscape': False, 'reason': f'Cytoscape XGMML export failed: {exc}'}

        if prefer_cytoscape and xgmml_path and os.path.exists(xgmml_path):
            try:
                cytoscape_status = _cytoscape_try_import_and_export(
                    xgmml_path,
                    output_path=os.path.abspath(output_path),
                    base_url=cytoscape_base_url,
                )
            except Exception as exc:
                cytoscape_status = {'used_cytoscape': False, 'reason': f'Cytoscape CyREST call failed: {exc}'}

    saved_by_cytoscape = (
        bool(output_path)
        and bool(cytoscape_status.get('used_cytoscape'))
        and bool(cytoscape_status.get('export_result'))
        and os.path.exists(os.path.abspath(output_path))
    )
    fig._cytoscape_xgmml_path = xgmml_path
    fig._cytoscape_status = cytoscape_status
    fig._cytoscape_used = saved_by_cytoscape

    if output_path and not saved_by_cytoscape:
        _save_publication_figure(fig, output_path, preferred_dpi=1200, bbox_inches='tight', pad_inches=0.3)
    return fig


def _detect_edge_annotation_column(edge_df, preferred_col=None):
    if preferred_col and preferred_col in edge_df.columns:
        return preferred_col
    return _first_matching_column(edge_df, [
        'network', 'network_type', 'evidence', 'evidence_type', 'interaction',
        'interaction_type', 'relation', 'relationship', 'edge_type',
        'function', 'functional_relation', 'association_type', 'category'
    ])


def _pad_network_axis(ax, pos, pad_fraction=0.16):
    if not pos:
        return
    xs = [float(xy[0]) for xy in pos.values()]
    ys = [float(xy[1]) for xy in pos.values()]
    x_span = max(xs) - min(xs) if len(xs) > 1 else 1.0
    y_span = max(ys) - min(ys) if len(ys) > 1 else 1.0
    x_pad = max(0.12, x_span * pad_fraction)
    y_pad = max(0.12, y_span * pad_fraction)
    ax.set_xlim(min(xs) - x_pad, max(xs) + x_pad)
    ax.set_ylim(min(ys) - y_pad, max(ys) + y_pad)


def _spread_network_positions(pos, min_distance=0.36, iterations=70, anchor_strength=0.018):
    """Gently separate nearby nodes while keeping the overall layout recognizable."""
    if not pos or len(pos) < 2:
        return pos
    nodes = list(pos.keys())
    current = {node: np.array(pos[node], dtype=float).copy() for node in nodes}
    anchors = {node: xy.copy() for node, xy in current.items()}
    min_distance = float(max(min_distance or 0.0, 0.01))

    for _ in range(int(iterations or 0)):
        moved = False
        for i, node_a in enumerate(nodes):
            for node_b in nodes[i + 1:]:
                delta = current[node_a] - current[node_b]
                dist = float(np.linalg.norm(delta))
                if dist >= min_distance:
                    continue
                if dist < 1e-8:
                    angle = ((i + 1) * 2.399963229728653) % (2 * np.pi)
                    direction = np.array([np.cos(angle), np.sin(angle)], dtype=float)
                    dist = 1e-8
                else:
                    direction = delta / dist
                push = (min_distance - dist) * 0.50
                current[node_a] += direction * push
                current[node_b] -= direction * push
                moved = True
        for node in nodes:
            current[node] += (anchors[node] - current[node]) * float(anchor_strength)
        if not moved:
            break
    return current


def _select_spaced_network_labels(nodes, pos, rank_key, max_labels=None, min_distance=0.62):
    """Choose high-priority node labels while avoiding visually crowded label clusters."""
    ordered = sorted(list(nodes), key=rank_key, reverse=True)
    selected = []
    max_labels = int(max_labels) if max_labels else len(ordered)
    min_distance = float(max(min_distance or 0.0, 0.01))
    for node in ordered:
        if len(selected) >= max_labels:
            break
        xy = pos.get(node)
        if xy is None:
            continue
        xy = np.array(xy, dtype=float)
        too_close = False
        for chosen in selected:
            chosen_xy = pos.get(chosen)
            if chosen_xy is None:
                continue
            if float(np.linalg.norm(xy - np.array(chosen_xy, dtype=float))) < min_distance:
                too_close = True
                break
        if not too_close:
            selected.append(node)
    return selected


def _component_aware_network_layout(graph, seed=42, small=False):
    """Lay out components and modular communities separately so dense networks stay readable."""
    if graph is None or graph.number_of_nodes() == 0:
        return {}
    if graph.number_of_nodes() == 1:
        return {next(iter(graph.nodes())): np.array([0.0, 0.0])}
    blocks = sorted(nx.connected_components(graph), key=lambda comp: (len(comp), sorted(map(str, comp))[0]), reverse=True)
    split_by_community = False
    if len(blocks) <= 1 and graph.number_of_nodes() >= (11 if small else 15):
        try:
            communities = [
                set(comm) for comm in nx.algorithms.community.greedy_modularity_communities(graph, weight='weight')
                if len(comm) > 0
            ]
            if len(communities) > 1:
                largest_fraction = max(len(comm) for comm in communities) / float(max(1, graph.number_of_nodes()))
                informative_blocks = sum(1 for comm in communities if len(comm) >= 3)
                if largest_fraction <= 0.82 and informative_blocks >= 2:
                    blocks = sorted(communities, key=lambda comp: (len(comp), sorted(map(str, comp))[0]), reverse=True)
                    split_by_community = True
        except Exception:
            pass

    if len(blocks) <= 1:
        base_k = max(0.56 if small else 0.72, (2.8 if small else 3.7) / np.sqrt(max(1, graph.number_of_nodes())))
        pos = nx.spring_layout(graph, seed=seed, k=base_k, iterations=140, weight='weight')
        return _spread_network_positions(pos, min_distance=0.32 if small else 0.52, iterations=100)

    n_blocks = len(blocks)
    cols = int(np.ceil(np.sqrt(n_blocks)))
    rows = int(np.ceil(n_blocks / float(cols)))
    cell_gap = 2.10 if small else (2.45 if split_by_community else 2.65)
    positions = {}
    for comp_index, nodes in enumerate(blocks):
        subgraph = graph.subgraph(nodes).copy()
        node_count = subgraph.number_of_nodes()
        if node_count == 1:
            local_pos = {next(iter(subgraph.nodes())): np.array([0.0, 0.0])}
        else:
            local_k = max(0.58 if small else 0.72, (2.7 if small else 3.4) / np.sqrt(max(1, node_count)))
            local_pos = nx.spring_layout(subgraph, seed=seed + comp_index, k=local_k, iterations=140, weight='weight')
            local_pos = _spread_network_positions(local_pos, min_distance=0.34 if small else 0.54, iterations=90)
            xs = np.array([float(xy[0]) for xy in local_pos.values()])
            ys = np.array([float(xy[1]) for xy in local_pos.values()])
            cx = float(xs.mean())
            cy = float(ys.mean())
            span = max(float(xs.max() - xs.min()), float(ys.max() - ys.min()), 1e-6)
            scale = max(1.00 if small else 1.30, min(2.15 if small else 2.75, np.sqrt(node_count) * (0.38 if small else 0.46)))
            local_pos = {
                node: np.array([(float(xy[0]) - cx) / span * scale, (float(xy[1]) - cy) / span * scale])
                for node, xy in local_pos.items()
            }
        row = comp_index // cols
        col = comp_index % cols
        offset = np.array([
            (col - (cols - 1) / 2.0) * cell_gap,
            ((rows - 1) / 2.0 - row) * cell_gap,
        ])
        for node, xy in local_pos.items():
            positions[node] = np.array(xy) + offset
    return _spread_network_positions(positions, min_distance=0.30 if small else 0.48, iterations=55, anchor_strength=0.010)


def _project_gene_pathway_memberships_to_gene_edges(edge_df, source_col, target_col, weight_col=None,
                                                    key_set=None, max_genes_per_pathway=70):
    """Convert gene-pathway membership rows into gene-gene shared-pathway edges."""
    if edge_df is None or edge_df.empty:
        return pd.DataFrame()
    gene_col = _first_matching_column(edge_df, ['gene_name', 'gene', 'source_gene'])
    pathway_col = _first_matching_column(edge_df, ['pathway', 'term', 'pathway_name'])
    relation_col = _first_matching_column(edge_df, ['relation', 'edge_type', 'interaction'])
    source_type_col = _first_matching_column(edge_df, ['source_type', 'from_type'])
    target_type_col = _first_matching_column(edge_df, ['target_type', 'to_type'])
    source_db_col = _first_matching_column(edge_df, ['source_database', 'database', 'db'])
    evidence_col = _detect_edge_annotation_column(edge_df, None)

    relation_values = set()
    if relation_col:
        relation_values = {
            str(value).strip().lower()
            for value in edge_df[relation_col].dropna().astype(str).tolist()
            if str(value).strip()
        }
    source_types = set()
    target_types = set()
    if source_type_col:
        source_types = {str(value).strip().lower() for value in edge_df[source_type_col].dropna().astype(str).tolist()}
    if target_type_col:
        target_types = {str(value).strip().lower() for value in edge_df[target_type_col].dropna().astype(str).tolist()}
    looks_like_membership = (
        'gene_pathway_membership' in relation_values
        or 'pathway' in source_types
        or 'pathway' in target_types
        or (gene_col is not None and pathway_col is not None and source_col == gene_col and target_col == pathway_col)
    )
    if not looks_like_membership:
        return pd.DataFrame()

    membership_rows = []
    for _, row in edge_df.iterrows():
        gene = ''
        pathway = ''
        if gene_col and pathway_col:
            gene = str(row.get(gene_col, '')).strip()
            pathway = str(row.get(pathway_col, '')).strip()
        elif source_type_col and target_type_col:
            source_type = str(row.get(source_type_col, '')).strip().lower()
            target_type = str(row.get(target_type_col, '')).strip().lower()
            source = str(row.get(source_col, '')).strip()
            target = str(row.get(target_col, '')).strip()
            if source_type == 'gene' and target_type == 'pathway':
                gene, pathway = source, target
            elif source_type == 'pathway' and target_type == 'gene':
                gene, pathway = target, source
        if not gene or not pathway or gene.lower() in ('nan', 'none') or pathway.lower() in ('nan', 'none'):
            continue
        weight = row.get(weight_col, 1.0) if weight_col else row.get('weight', 1.0)
        try:
            weight = float(weight)
        except Exception:
            weight = 1.0
        evidence = ''
        if source_db_col:
            evidence = str(row.get(source_db_col, '')).strip()
        if not evidence and evidence_col:
            evidence = str(row.get(evidence_col, '')).strip()
        if not evidence or evidence.lower() in ('nan', 'none'):
            evidence = 'shared_pathway'
        membership_rows.append({
            'gene': gene,
            'pathway': pathway,
            'weight': weight if weight > 0 else 1.0,
            'evidence': evidence,
        })
    if not membership_rows:
        return pd.DataFrame()

    membership_df = pd.DataFrame(membership_rows).drop_duplicates(['gene', 'pathway', 'evidence'])
    pair_map = {}
    key_set = set(key_set or [])
    for (pathway, evidence), sub in membership_df.groupby(['pathway', 'evidence'], dropna=False):
        genes = []
        seen = set()
        for gene in sub['gene'].astype(str).tolist():
            if gene and gene not in seen:
                seen.add(gene)
                genes.append(gene)
        if len(genes) < 2:
            continue
        if key_set and any(gene in key_set for gene in genes):
            key_genes = [gene for gene in genes if gene in key_set]
            other_genes = [gene for gene in genes if gene not in key_set]
            genes = key_genes + other_genes
        genes = genes[:max(2, int(max_genes_per_pathway or 70))]
        pathway_weight = float(pd.to_numeric(sub['weight'], errors='coerce').dropna().max()) if 'weight' in sub else 1.0
        if not np.isfinite(pathway_weight) or pathway_weight <= 0:
            pathway_weight = 1.0
        for i, left in enumerate(genes):
            for right in genes[i + 1:]:
                ordered = tuple(sorted((left, right)))
                key = (ordered[0], ordered[1], str(evidence))
                if key not in pair_map:
                    pair_map[key] = {
                        'source': ordered[0],
                        'target': ordered[1],
                        'weight': 0.0,
                        'relation': 'shared_pathway_membership',
                        'evidence_type': str(evidence),
                        'source_type': 'gene',
                        'target_type': 'gene',
                        'source_function': 'Gene',
                        'target_function': 'Gene',
                        'pathways': [],
                        'shared_pathway_count': 0,
                    }
                pair_map[key]['weight'] += pathway_weight
                pair_map[key]['shared_pathway_count'] += 1
                if str(pathway) not in pair_map[key]['pathways']:
                    pair_map[key]['pathways'].append(str(pathway))

    rows = []
    for row in pair_map.values():
        pathways = row.pop('pathways', [])
        row['pathway'] = ';'.join(pathways[:12])
        rows.append(row)
    if not rows:
        return pd.DataFrame()
    return pd.DataFrame(rows)


def _filter_dense_functional_evidence_graph(graph, edge_df, source_col, target_col, key_set=None, top_n=80):
    """Keep dense functional neighborhoods and remove unrequested singleton display nodes."""
    if graph is None or graph.number_of_edges() == 0:
        return graph, edge_df
    key_set = {str(g).strip() for g in (key_set or []) if str(g).strip()}
    max_nodes = max(1, int(top_n or 80))
    original_graph = graph.copy()
    display_graph = graph.copy()

    if not key_set and display_graph.number_of_nodes() > 8:
        try:
            core_graph = nx.k_core(display_graph, k=2)
            if core_graph.number_of_nodes() >= 4 and core_graph.number_of_edges() > 0:
                display_graph = core_graph.copy()
        except Exception:
            pass

    def rank_node(node):
        weighted_degree = 0.0
        for _, _, data in original_graph.edges(node, data=True):
            try:
                weighted_degree += abs(float(data.get('weight', 1.0)))
            except Exception:
                weighted_degree += 1.0
        return (
            1 if node in key_set else 0,
            display_graph.degree(node) if node in display_graph else original_graph.degree(node),
            weighted_degree,
            str(node),
        )

    if display_graph.number_of_nodes() > max_nodes:
        ranked_nodes = sorted(display_graph.nodes(), key=rank_node, reverse=True)
        keep_nodes = set(ranked_nodes[:max_nodes])
        for gene in key_set:
            if gene in original_graph:
                keep_nodes.add(gene)
                keep_nodes.update(original_graph.neighbors(gene))
        display_graph = original_graph.subgraph([node for node in original_graph.nodes() if node in keep_nodes]).copy()

    isolates = [node for node in nx.isolates(display_graph) if node not in key_set]
    if isolates:
        display_graph.remove_nodes_from(isolates)

    if display_graph.number_of_edges() == 0 and original_graph.number_of_edges() > 0:
        components = [comp for comp in nx.connected_components(original_graph) if len(comp) > 1]
        if components:
            largest = sorted(components, key=lambda comp: (len(comp), sorted(map(str, comp))[0]), reverse=True)[0]
            display_graph = original_graph.subgraph(largest).copy()
            if display_graph.number_of_nodes() > max_nodes:
                ranked_nodes = sorted(display_graph.nodes(), key=rank_node, reverse=True)
                display_graph = display_graph.subgraph(ranked_nodes[:max_nodes]).copy()
            display_graph.remove_nodes_from([node for node in nx.isolates(display_graph) if node not in key_set])

    if edge_df is not None and not edge_df.empty and display_graph.number_of_nodes() > 0:
        nodes = set(display_graph.nodes())
        filtered_edges = edge_df[
            edge_df[source_col].astype(str).isin(nodes) &
            edge_df[target_col].astype(str).isin(nodes)
        ].copy()
    else:
        filtered_edges = edge_df
    return display_graph, filtered_edges


def _node_name_looks_like_pathway_or_term(node):
    text = str(node or '').strip()
    lower = text.lower()
    if not lower:
        return False
    if lower.startswith(('go:', 'bp:go:', 'cc:go:', 'mf:go:', 'kegg:', 'reactome:', 'wp:')):
        return True
    if ':go:' in lower:
        return True
    if len(lower) >= 8 and lower[:3] in ('hsa', 'mmu', 'rno') and lower[3:8].isdigit():
        return True
    if ' pathway' in lower or lower.endswith(' pathway'):
        return True
    return False


def _normalize_four_method_ppi_query_mode(value):
    """Normalize boolean/string controls without silently enabling network access."""
    if isinstance(value, bool):
        return 'always' if value else 'never'
    mode = str(value or 'never').strip().lower().replace('-', '_').replace(' ', '_')
    if mode in {'true', 'yes', 'on', 'query', 'string', 'always'}:
        return 'always'
    if mode in {'auto', 'automatic', 'when_needed'}:
        return 'auto'
    if mode in {'false', 'no', 'off', 'never', 'provided_edges'}:
        return 'never'
    raise ValueError("ppi_query must be false/never, true/always, or 'auto'.")


def _four_method_input_semantics(edge_data, source_col=None, target_col=None, gene_col=None):
    """Classify whether input already contains usable protein-protein edges."""
    df = pd.DataFrame(edge_data).copy()
    if df.empty:
        return 'empty'
    detected_source, detected_target = _detect_edge_columns(df, source_col, target_col)
    detected_gene = _first_matching_column(df, [
        gene_col, 'gene_name', 'gene', 'symbol', 'gene_symbol', 'protein',
        'protein_name', 'uniprot', 'preferred_name', 'representative_feature',
        'feature_name', 'feature_id', 'feature_key',
    ])
    pathway_col = _first_matching_column(df, ['pathway', 'pathways', 'term', 'pathway_name'])
    if detected_gene and pathway_col and detected_gene != pathway_col:
        return 'gene_pathway_membership'
    if detected_source is None or detected_target is None:
        return 'gene_or_protein_list'

    semantic_cols = [
        _first_matching_column(df, ['relation', 'interaction']),
        _first_matching_column(df, ['evidence_type', 'edge_type', 'network_type']),
    ]
    semantic_values = set()
    for col in [value for value in semantic_cols if value]:
        semantic_values.update(
            df[col].fillna('').astype(str).str.strip().str.lower().tolist()
        )
    non_ppi_relations = {
        'shared_pathway_membership', 'gene_gene_shared_pathway',
        'multiomics_support', 'raw_matrix_multiomics_support',
        'feature_status', 'candidate_support',
    }
    if semantic_values & non_ppi_relations:
        return 'annotated_non_ppi_edges'

    source_type_col = _first_matching_column(df, ['source_type', 'from_type'])
    target_type_col = _first_matching_column(df, ['target_type', 'to_type'])
    if source_type_col or target_type_col:
        endpoint_types = set()
        for col in [value for value in (source_type_col, target_type_col) if value]:
            endpoint_types.update(
                df[col].fillna('').astype(str).str.strip().str.lower().tolist()
            )
        endpoint_types.discard('')
        allowed_types = {'gene', 'protein', 'gene/target'}
        if endpoint_types and not endpoint_types.issubset(allowed_types):
            return 'annotated_non_ppi_edges'
    return 'provided_gene_protein_edges'


def _extract_four_method_ppi_query_identifiers(
        edge_data, source_col=None, target_col=None, gene_col=None,
        pathway_filter=None, pathway_match='contains', gene_filter=None):
    """Extract query proteins while applying selectors before remote PPI retrieval."""
    df = pd.DataFrame(edge_data).copy()
    if df.empty:
        raise ValueError('Four-Method Hub Network requires a non-empty input table.')

    detected_source, detected_target = _detect_edge_columns(df, source_col, target_col)
    detected_gene = _first_matching_column(df, [
        gene_col, 'gene_name', 'gene', 'symbol', 'gene_symbol', 'protein',
        'protein_name', 'uniprot', 'preferred_name', 'representative_feature',
        'feature_name', 'feature_id', 'feature_key',
    ])
    pathway_col = _first_matching_column(df, ['pathway', 'pathways', 'term', 'pathway_name'])
    pathway_queries = _parse_pathway_filter_queries(pathway_filter)
    if pathway_queries:
        if pathway_col is None:
            raise ValueError(
                'Target pathways require a pathway/term column before STRING PPI querying.'
            )
        pathway_mask = df[pathway_col].map(
            lambda value: pathway_value_matches(value, pathway_queries, match_mode=pathway_match)
        )
        df = df.loc[pathway_mask].copy()
        if df.empty:
            raise ValueError('No input rows matched the requested pathway selector before STRING PPI querying.')

    source_type_col = _first_matching_column(df, ['source_type', 'from_type'])
    target_type_col = _first_matching_column(df, ['target_type', 'to_type'])
    gene_types = {'gene', 'protein', 'feature', 'candidate_feature', 'gene/target'}
    values = []
    if detected_gene and (detected_target is None or pathway_col is not None):
        values.extend(df[detected_gene].tolist())
    elif detected_source and detected_target:
        if source_type_col or target_type_col:
            for _, row in df.iterrows():
                source_type = str(row.get(source_type_col, '') if source_type_col else '').strip().lower()
                target_type = str(row.get(target_type_col, '') if target_type_col else '').strip().lower()
                if not source_type or source_type in gene_types:
                    values.append(row.get(detected_source, ''))
                if not target_type or target_type in gene_types:
                    values.append(row.get(detected_target, ''))
        else:
            values.extend(df[detected_source].tolist())
            values.extend(df[detected_target].tolist())
    elif detected_gene:
        values.extend(df[detected_gene].tolist())
    elif len(df.columns) == 1:
        values.extend(df.iloc[:, 0].tolist())
    else:
        raise ValueError(
            'Could not detect a gene/protein column for STRING PPI querying. Set gene_col explicitly.'
        )

    identifiers = normalize_protein_identifiers(values)
    gene_queries = _parse_gene_filter_queries(gene_filter)
    if gene_queries:
        allowed = {str(value).strip().casefold() for value in gene_queries}
        identifiers = [value for value in identifiers if value.casefold() in allowed]
    if len(identifiers) < 2:
        raise ValueError(
            'At least two unique gene/protein identifiers must remain after Four-Method selectors.'
        )

    matched_pathways = []
    if pathway_col:
        for value in df[pathway_col].dropna().astype(str):
            for part in re.split(r'[;|\r\n]+', value):
                part = part.strip()
                if part and part.lower() not in ('nan', 'none') and part not in matched_pathways:
                    matched_pathways.append(part)
    audit = {
        'pathway_filter_queries': pathway_queries,
        'pathway_match_mode': str(pathway_match or 'contains').strip().lower(),
        'gene_filter_queries': gene_queries,
        'gene_match_mode': 'exact_case_insensitive',
        'matched_pathways': matched_pathways,
        'matched_genes': identifiers,
        'filtered_input_rows': int(len(df)),
        'input_kind': _four_method_input_semantics(
            df, source_col=source_col, target_col=target_col, gene_col=gene_col
        ),
    }
    return identifiers, audit


def _prepare_four_method_hub_gene_edges(edge_data, source_col=None, target_col=None, weight_col=None):
    """Prepare a gene-gene edge table for hub-gene ranking, excluding pathway/term nodes."""
    graph, edge_df, source_col, target_col, weight_col = _build_graph_from_edge_table(
        edge_data, source_col=source_col, target_col=target_col, weight_col=weight_col
    )
    projected_edges = _project_gene_pathway_memberships_to_gene_edges(
        edge_df,
        source_col,
        target_col,
        weight_col=weight_col,
    )
    if not projected_edges.empty:
        graph, edge_df, source_col, target_col, weight_col = _build_graph_from_edge_table(
            projected_edges,
            source_col='source',
            target_col='target',
            weight_col='weight',
        )

    source_type_col = _first_matching_column(edge_df, ['source_type', 'from_type'])
    target_type_col = _first_matching_column(edge_df, ['target_type', 'to_type'])
    source_function_col = _first_matching_column(edge_df, ['source_function', 'source_category', 'from_function', 'from_category'])
    target_function_col = _first_matching_column(edge_df, ['target_function', 'target_category', 'to_function', 'to_category'])
    gene_types = {'gene', 'protein', 'gene/target'}
    non_gene_types = {
        'pathway', 'term', 'go', 'disease', 'function', 'change_status',
        'multiomics_priority', 'omics', 'omics_layer', 'dataset', 'group',
        'condition', 'state', 'sample', 'feature_status', 'feature',
        'candidate_feature', 'metabolite', 'compound',
    }
    node_type_votes = {}

    def remember_type(node, value):
        node = str(node or '').strip()
        value = str(value or '').strip().lower()
        if not node or not value or value in ('nan', 'none'):
            return
        node_type_votes.setdefault(node, set()).add(value)

    for _, row in edge_df.iterrows():
        source = str(row.get(source_col, '')).strip()
        target = str(row.get(target_col, '')).strip()
        if source_type_col:
            remember_type(source, row.get(source_type_col))
        if target_type_col:
            remember_type(target, row.get(target_type_col))
        if source_function_col:
            source_function = str(row.get(source_function_col, '')).strip().lower()
            if source_function in gene_types or source_function in non_gene_types:
                remember_type(source, source_function)
        if target_function_col:
            target_function = str(row.get(target_function_col, '')).strip().lower()
            if target_function in gene_types or target_function in non_gene_types:
                remember_type(target, target_function)

    excluded_nodes = set()
    for node in graph.nodes():
        votes = node_type_votes.get(str(node), set())
        if _node_name_looks_like_pathway_or_term(node):
            excluded_nodes.add(node)
            continue
        if votes and not (votes & gene_types) and (votes & non_gene_types or any('pathway' in vote for vote in votes)):
            excluded_nodes.add(node)

    if excluded_nodes:
        filtered_edges = edge_df[
            ~edge_df[source_col].astype(str).isin(excluded_nodes) &
            ~edge_df[target_col].astype(str).isin(excluded_nodes)
        ].copy()
        if filtered_edges.empty:
            raise ValueError('Four-Method Hub Network requires gene-gene edges; pathway-only or single-gene memberships were ignored.')
        graph, edge_df, source_col, target_col, weight_col = _build_graph_from_edge_table(
            filtered_edges,
            source_col=source_col,
            target_col=target_col,
            weight_col=weight_col,
        )

    if graph.number_of_nodes() < 2 or graph.number_of_edges() == 0:
        raise ValueError('Four-Method Hub Network requires at least two connected gene nodes after filtering pathway/singleton nodes.')
    return graph, edge_df, source_col, target_col, weight_col


def _filter_four_method_hub_input(edge_data, source_col=None, target_col=None,
                                  pathway_filter=None, pathway_match='contains',
                                  gene_filter=None):
    """Apply strict pathway/gene selectors before four-method hub scoring.

    Gene-pathway membership tables are filtered before they are projected to
    gene-gene edges. For an existing gene-gene edge table, both endpoints must
    be selected. A pathway selector therefore requires a pathway/term column,
    or explicit source/target node-type columns describing membership rows.
    """
    edge_df = pd.DataFrame(edge_data).copy()
    if edge_df.empty:
        raise ValueError('Four-Method Hub Network requires a non-empty edge table.')

    pathway_queries = _parse_pathway_filter_queries(pathway_filter)
    gene_queries = _parse_gene_filter_queries(gene_filter)
    detected_source, detected_target = _detect_edge_columns(
        edge_df, source_col=source_col, target_col=target_col
    )
    gene_col = _first_matching_column(edge_df, ['gene_name', 'gene', 'source_gene'])
    pathway_col = _first_matching_column(edge_df, ['pathway', 'pathways', 'term', 'pathway_name'])
    source_type_col = _first_matching_column(edge_df, ['source_type', 'from_type'])
    target_type_col = _first_matching_column(edge_df, ['target_type', 'to_type'])

    typed_membership = False
    if detected_source and detected_target and source_type_col and target_type_col:
        source_types = set(edge_df[source_type_col].fillna('').astype(str).str.strip().str.lower())
        target_types = set(edge_df[target_type_col].fillna('').astype(str).str.strip().str.lower())
        typed_membership = (
            ('pathway' in source_types and bool(target_types & {'gene', 'protein', 'feature', 'candidate_feature'}))
            or ('pathway' in target_types and bool(source_types & {'gene', 'protein', 'feature', 'candidate_feature'}))
        )

    def _row_pathway_value(row):
        if pathway_col:
            return row.get(pathway_col, '')
        if not typed_membership:
            return ''
        if str(row.get(source_type_col, '')).strip().lower() == 'pathway':
            return row.get(detected_source, '')
        if str(row.get(target_type_col, '')).strip().lower() == 'pathway':
            return row.get(detected_target, '')
        return ''

    def _row_gene_values(row):
        if gene_col and pathway_col:
            return [row.get(gene_col, '')]
        if typed_membership:
            values = []
            if str(row.get(source_type_col, '')).strip().lower() in {'gene', 'protein', 'feature', 'candidate_feature'}:
                values.append(row.get(detected_source, ''))
            if str(row.get(target_type_col, '')).strip().lower() in {'gene', 'protein', 'feature', 'candidate_feature'}:
                values.append(row.get(detected_target, ''))
            return values
        if detected_source and detected_target:
            return [row.get(detected_source, ''), row.get(detected_target, '')]
        return []

    if pathway_queries:
        if pathway_col is None and not typed_membership:
            raise ValueError(
                'Target pathways require a pathway/term column or typed gene-pathway membership rows. '
                'A pathway selector cannot be applied to an unannotated PPI-only edge table.'
            )
        pathway_mask = edge_df.apply(
            lambda row: pathway_value_matches(
                _row_pathway_value(row), pathway_queries, match_mode=pathway_match
            ),
            axis=1,
        )
        edge_df = edge_df.loc[pathway_mask].copy()

    if gene_queries and not edge_df.empty:
        gene_query_keys = {str(query).strip().casefold() for query in gene_queries}

        def _gene_selected(value):
            return str(value or '').strip().casefold() in gene_query_keys

        if (gene_col and pathway_col) or typed_membership:
            gene_mask = edge_df.apply(
                lambda row: any(_gene_selected(value) for value in _row_gene_values(row)),
                axis=1,
            )
        else:
            if detected_source is None or detected_target is None:
                raise ValueError('Target genes require detectable source and target columns.')
            gene_mask = (
                edge_df[detected_source].map(_gene_selected)
                & edge_df[detected_target].map(_gene_selected)
            )
        edge_df = edge_df.loc[gene_mask].copy()

    if edge_df.empty:
        requested = []
        if pathway_queries:
            requested.append('pathways=' + ', '.join(pathway_queries))
        if gene_queries:
            requested.append('genes=' + ', '.join(gene_queries))
        raise ValueError(
            'No Four-Method Hub Network rows matched the requested selectors'
            + (f" ({'; '.join(requested)})" if requested else '')
            + '.'
        )

    matched_pathways = []
    matched_genes = []
    for _, row in edge_df.iterrows():
        pathway_value = str(_row_pathway_value(row) or '').strip()
        if pathway_value and pathway_value.lower() not in ('nan', 'none'):
            for value in re.split(r'[;|\r\n]+', pathway_value):
                value = value.strip()
                if value and value not in matched_pathways:
                    matched_pathways.append(value)
        for gene_value in _row_gene_values(row):
            gene_value = str(gene_value or '').strip()
            if gene_value and gene_value.lower() not in ('nan', 'none') and gene_value not in matched_genes:
                matched_genes.append(gene_value)

    audit = {
        'pathway_filter_queries': pathway_queries,
        'pathway_match_mode': str(pathway_match or 'contains').strip().lower(),
        'gene_filter_queries': gene_queries,
        'gene_match_mode': 'exact_case_insensitive',
        'matched_pathways': matched_pathways,
        'matched_genes': matched_genes,
        'filtered_input_rows': int(len(edge_df)),
        'input_kind': 'gene_pathway_membership' if (gene_col and pathway_col) or typed_membership else 'gene_gene_edges',
    }
    return edge_df, audit


def plot_functional_evidence_network(edge_data, node_data=None, output_path=None,
                                     source_col=None, target_col=None, weight_col=None,
                                     evidence_col=None, node_col=None, function_col=None,
                                     key_genes=None, top_n=80, colors=None,
                                     custom_title=None, show_legend=True,
                                     node_label_fontsize=8, title_fontsize=14,
                                     legend_fontsize=9, edge_width=1.0,
                                     prefer_cytoscape=True, cytoscape_base_url=None,
                                     show_label_connectors=True,
                                     label_connector_color='#8C98A4', dpi=300):
    """Draw a GeneMANIA-style functional/evidence network with colored edge types."""
    key_set = set()
    if key_genes is not None:
        if isinstance(key_genes, str):
            key_genes = [part.strip() for part in key_genes.replace(';', ',').split(',') if part.strip()]
        key_set.update(str(g).strip() for g in key_genes if str(g).strip())

    graph, edge_df, source_col, target_col, weight_col = _build_graph_from_edge_table(
        edge_data, source_col=source_col, target_col=target_col, weight_col=weight_col
    )
    projected_edges = _project_gene_pathway_memberships_to_gene_edges(
        edge_df,
        source_col,
        target_col,
        weight_col=weight_col,
        key_set=key_set,
    )
    if not projected_edges.empty:
        graph, edge_df, source_col, target_col, weight_col = _build_graph_from_edge_table(
            projected_edges,
            source_col='source',
            target_col='target',
            weight_col='weight',
        )
    evidence_col = _detect_edge_annotation_column(edge_df, evidence_col)

    for _, row in edge_df.iterrows():
        source = str(row.get(source_col, '')).strip()
        target = str(row.get(target_col, '')).strip()
        if source in graph and target in graph[source]:
            evidence = str(row.get(evidence_col, 'Functional association')).strip() if evidence_col else 'Functional association'
            if not evidence or evidence.lower() in ('nan', 'none'):
                evidence = 'Functional association'
            graph[source][target]['evidence_type'] = evidence

    graph, edge_df = _filter_dense_functional_evidence_graph(
        graph,
        edge_df,
        source_col,
        target_col,
        key_set=key_set,
        top_n=top_n,
    )

    node_categories = {}
    if node_data is not None:
        node_df = pd.DataFrame(node_data).copy()
        if not node_df.empty:
            node_col = node_col if node_col in node_df.columns else _first_matching_column(node_df, ['gene', 'gene_name', 'node', 'id', 'feature_name'])
            function_col = function_col if function_col in node_df.columns else _first_matching_column(node_df, ['function', 'functional_category', 'category', 'pathway_class', 'role'])
            if node_col and function_col:
                for _, row in node_df.iterrows():
                    node = str(row.get(node_col, '')).strip()
                    category = str(row.get(function_col, '')).strip()
                    if node and category and category.lower() not in ('nan', 'none'):
                        node_categories[node] = category
    for node in graph.nodes():
        if node not in node_categories:
            inferred = _node_category_from_edge_rows(edge_df, node, source_col, target_col)
            if _is_generic_network_node_function(inferred):
                pathway_inferred = _node_function_from_pathway_edges(edge_df, node, source_col, target_col)
                if pathway_inferred:
                    inferred = pathway_inferred
            node_categories[node] = inferred or ('Key gene' if node in key_set else 'Gene/target')

    evidence_values = sorted(set(
        str(data.get('evidence_type', 'Functional association'))
        for _, _, data in graph.edges(data=True)
    ))
    default_edge_palette = [
        '#C94C4C', '#7F63B8', '#D28B25', '#4F7DCB', '#4C9A5A',
        '#4C9DA8', '#A39A2E', '#B35F92', '#5D8F6B', '#858585'
    ]
    if isinstance(colors, str):
        colors = [part.strip() for part in colors.replace(';', ',').split(',') if part.strip()]
    edge_palette = colors if colors else default_edge_palette
    edge_color_map = {ev: edge_palette[i % len(edge_palette)] for i, ev in enumerate(evidence_values)}

    node_palette = ['#4E79A7', '#59A14F', '#F28E2B', '#E15759', '#76B7B2', '#B07AA1', '#EDC948', '#9C755F', '#BAB0AC']
    categories = sorted(set(node_categories.values()))
    node_color_map = {cat: node_palette[i % len(node_palette)] for i, cat in enumerate(categories)}

    node_count_for_size = graph.number_of_nodes()
    fig, ax = plt.subplots(figsize=(12.2 if node_count_for_size <= 24 else 11.4, 8.4 if node_count_for_size <= 24 else 8.0))
    fig.patch.set_facecolor('white')
    pos = _component_aware_network_layout(graph, seed=42, small=False)

    weights = [abs(float(data.get('weight', 1.0))) for _, _, data in graph.edges(data=True)]
    max_weight = max(weights) if weights else 1.0
    edge_count = graph.number_of_edges()
    edge_alpha = 0.28 if edge_count <= 120 else (0.13 if edge_count <= 420 else 0.07)
    edge_width_scale = 1.00 if edge_count <= 120 else (0.72 if edge_count <= 420 else 0.48)
    for evidence in evidence_values:
        edgelist = [(u, v) for u, v, data in graph.edges(data=True) if str(data.get('evidence_type', 'Functional association')) == evidence]
        widths = [
            max(0.18, edge_width * edge_width_scale * (0.25 + 1.05 * abs(float(graph[u][v].get('weight', 1.0))) / max_weight))
            for u, v in edgelist
        ]
        nx.draw_networkx_edges(
            graph, pos, edgelist=edgelist, width=widths,
            edge_color=edge_color_map[evidence], alpha=edge_alpha,
            ax=ax
        )

    degree_values = [graph.degree(node) for node in graph.nodes()]
    max_degree = max(degree_values) if degree_values else 1
    dense_scale = 0.78 if graph.number_of_nodes() > 45 else 1.0
    for category in categories:
        nodes = [node for node in graph.nodes() if node_categories.get(node) == category]
        if not nodes:
            continue
        sizes = [
            min(
                860,
                (230 + 470 * ((graph.degree(node) / float(max_degree or 1)) ** 0.68) + (130 if node in key_set else 0)) * dense_scale
            )
            for node in nodes
        ]
        edgecolors = ['#111111' if node in key_set else '#FFFFFF' for node in nodes]
        linewidths = [2.2 if node in key_set else 0.9 for node in nodes]
        nx.draw_networkx_nodes(
            graph, pos, nodelist=nodes, node_color=node_color_map[category],
            node_size=sizes, edgecolors=edgecolors, linewidths=linewidths,
            alpha=0.90, ax=ax
        )

    node_count = graph.number_of_nodes()
    if node_count <= 24:
        label_nodes = list(graph.nodes())
    else:
        label_limit = 18 if node_count <= 45 else (16 if node_count <= 70 else 14)

        def _functional_label_rank(node):
            return (
                1 if node in key_set else 0,
                graph.degree(node),
                str(node),
            )

        label_nodes = _select_spaced_network_labels(
            graph.nodes(),
            pos,
            _functional_label_rank,
            max_labels=label_limit,
            min_distance=0.72 if node_count <= 45 else 0.82,
        )
    def _functional_network_label(node):
        text = str(node)
        category = str(node_categories.get(node, '')).strip().lower()
        if category == 'multiomics_priority':
            text = text.replace('core_cross_omics', 'core').replace('two_omics', 'two').replace('single_omics', 'single')
            text = text.replace('_', ' ')
        elif len(text) > 26 and '_' in text:
            text = text.replace('_', ' ')
        if len(text) > 32:
            text = text[:29].rstrip() + '...'
        return text

    label_texts = _draw_readable_network_labels(
        ax,
        pos,
        {node: _functional_network_label(node) for node in label_nodes},
        font_size=node_label_fontsize if node_count <= 60 else max(6, node_label_fontsize - 1),
        font_family='Arial',
        font_weight='bold',
        max_chars=24 if node_count <= 45 else 20,
        offset_fraction=0.120 if node_count <= 45 else 0.145,
        bbox=True,
        arrows=True,
        adjust=True,
        connector_lines=bool(show_label_connectors),
        connector_color=label_connector_color or '#8C98A4',
    )
    fig._functional_network_label_connectors = bool(show_label_connectors and label_texts)
    _pad_network_axis(ax, pos, pad_fraction=0.34)
    hidden_label_count = max(0, graph.number_of_nodes() - len(label_nodes))
    if hidden_label_count:
        ax.text(
            0.035, 0.055,
            f'{hidden_label_count} lower-degree labels hidden; node table exported',
            transform=ax.transAxes,
            ha='left',
            va='bottom',
            fontsize=max(6, node_label_fontsize - 1),
            color='#66707A',
            fontfamily='Arial',
            bbox=dict(boxstyle='round,pad=0.28', facecolor='white', edgecolor='#D8E1EA', linewidth=0.7, alpha=0.88),
        )

    ax.set_title(custom_title or 'Functional Evidence Network', fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    ax.axis('off')

    if show_legend:
        edge_limit = 10
        node_limit = 8
        edge_handles = [
            plt.Line2D([0], [0], color=edge_color_map[evidence], linewidth=max(1.6, edge_width * 2.0), label=evidence)
            for evidence in evidence_values[:edge_limit]
        ]
        if len(evidence_values) > edge_limit:
            edge_handles.append(mpatches.Patch(facecolor='white', edgecolor='white', label=f'... {len(evidence_values) - edge_limit} more edge types'))
        node_handles = [
            mpatches.Patch(facecolor=node_color_map[category], edgecolor='white', label=category)
            for category in categories[:node_limit]
        ]
        if len(categories) > node_limit:
            node_handles.append(mpatches.Patch(facecolor='white', edgecolor='white', label=f'... {len(categories) - node_limit} more node functions'))
        if key_set:
            node_handles.append(mpatches.Patch(facecolor='white', edgecolor='#111111', linewidth=2.0, label='Key gene outline'))
        edge_legend = ax.legend(
            handles=edge_handles,
            title='Edge evidence',
            loc='upper left',
            bbox_to_anchor=(1.01, 0.82),
            frameon=False,
            fontsize=legend_fontsize,
            title_fontsize=legend_fontsize,
        )
        if edge_legend:
            ax.add_artist(edge_legend)
            edge_legend.set_draggable(True)
        node_legend = ax.legend(
            handles=node_handles,
            title='Node function',
            loc='upper left',
            bbox_to_anchor=(1.01, 0.42),
            frameon=False,
            fontsize=legend_fontsize,
            title_fontsize=legend_fontsize,
        )
        if node_legend:
            node_legend.set_draggable(True)

    nodes_df = pd.DataFrame([
        {
            'node': node,
            'functional_category': node_categories.get(node, ''),
            'degree': graph.degree(node),
            'is_key_gene': node in key_set,
        }
        for node in graph.nodes()
    ]).sort_values(['degree', 'node'], ascending=[False, True])
    edge_summary = pd.DataFrame([
        {'evidence_type': evidence, 'edge_count': sum(1 for _, _, data in graph.edges(data=True) if str(data.get('evidence_type')) == evidence)}
        for evidence in evidence_values
    ])
    fig._functional_network_nodes = nodes_df
    fig._functional_network_edges = edge_df
    fig._edge_evidence_summary = edge_summary

    fig._vis_skip_auto_layout = True
    plt.tight_layout(rect=[0.02, 0.02, 0.76, 0.96])
    fig._cytoscape_xgmml_path = None
    fig._cytoscape_status = {'used_cytoscape': False, 'reason': 'No output path was provided.'}
    fig._cytoscape_used = False
    if output_path:
        output_dir = os.path.dirname(os.path.abspath(output_path))
        if output_dir:
            os.makedirs(output_dir, exist_ok=True)
        root, _ = os.path.splitext(os.path.abspath(output_path))
        xgmml_path = root + '_cytoscape_input.xgmml'
        try:
            _write_cytoscape_xgmml(graph, edge_df, node_categories, {}, {}, key_set, node_color_map, xgmml_path, title=custom_title or 'Functional Evidence Network')
            fig._cytoscape_xgmml_path = xgmml_path
        except Exception as exc:
            fig._cytoscape_status = {'used_cytoscape': False, 'reason': f'Cytoscape XGMML export failed: {exc}'}
        if prefer_cytoscape and fig._cytoscape_xgmml_path and os.path.exists(fig._cytoscape_xgmml_path):
            try:
                fig._cytoscape_status = _cytoscape_try_import_and_export(fig._cytoscape_xgmml_path, os.path.abspath(output_path), cytoscape_base_url)
            except Exception as exc:
                fig._cytoscape_status = {'used_cytoscape': False, 'reason': f'Cytoscape CyREST call failed: {exc}'}
        saved_by_cytoscape = (
            bool(fig._cytoscape_status.get('used_cytoscape'))
            and bool(fig._cytoscape_status.get('export_result'))
            and os.path.exists(os.path.abspath(output_path))
        )
        fig._cytoscape_used = saved_by_cytoscape
        if not saved_by_cytoscape:
            _save_publication_figure(
                fig, output_path, preferred_dpi=max(72, int(dpi or 300)),
                bbox_inches='tight', pad_inches=0.3,
            )
    return fig


def plot_four_method_hub_network(edge_data, output_path=None,
                                 source_col=None, target_col=None, weight_col=None,
                                 top_n=80, hub_top_n=10, consensus_min=4,
                                 custom_title=None, show_legend=True,
                                 node_label_fontsize=7, title_fontsize=14,
                                 legend_fontsize=8, edge_width=0.8,
                                 show_label_connectors=True,
                                 label_connector_color='#8C98A4',
                                 pathway_filter=None, pathway_match='contains',
                                 gene_filter=None, dpi=300,
                                 ppi_query=False, gene_col=None,
                                 ppi_source='STRING', ppi_species='Human',
                                 ppi_required_score=400,
                                 ppi_network_type='physical', ppi_add_nodes=0,
                                 ppi_api_base=STRING_DEFAULT_API_BASE,
                                 ppi_timeout=60.0,
                                 ppi_large_list_mode='auto',
                                 ppi_max_identifiers=0,
                                 ppi_max_online_identifiers=2000,
                                 ppi_max_network_nodes=DEFAULT_MAX_NETWORK_NODES,
                                 ppi_max_network_edges=DEFAULT_MAX_NETWORK_EDGES,
                                 ppi_bulk_cache_dir=None,
                                 score_all_nodes=True,
                                 layout_version='expanded_v2',
                                 ppi_rate_limit_seconds=1.0,
                                 ppi_session=None, ppi_sleep_fn=None):
    """Draw a paper-style Degree/EPC/MCC/MNC hub-gene screening panel."""
    top_n = max(1, int(top_n or 80))
    hub_top_n = max(1, int(hub_top_n or 10))
    requested_layout_version = str(layout_version or 'expanded_v2').strip().lower().replace('-', '_')
    if requested_layout_version in ('default', 'expanded', 'spacious', 'spacious_v2'):
        requested_layout_version = 'expanded_v2'
    if requested_layout_version != 'expanded_v2':
        raise ValueError("Four-Method layout_version currently supports only 'expanded_v2'.")
    query_mode = _normalize_four_method_ppi_query_mode(ppi_query)
    input_semantics = _four_method_input_semantics(
        edge_data, source_col=source_col, target_col=target_col, gene_col=gene_col
    )
    should_query_ppi = query_mode == 'always' or (
        query_mode == 'auto' and input_semantics != 'provided_gene_protein_edges'
    )
    ppi_result = None
    if should_query_ppi:
        if str(ppi_source or 'STRING').strip().upper() != 'STRING':
            raise ValueError("Four-Method PPI querying currently supports ppi_source='STRING'.")
        query_identifiers, filter_audit = _extract_four_method_ppi_query_identifiers(
            edge_data,
            source_col=source_col,
            target_col=target_col,
            gene_col=gene_col,
            pathway_filter=pathway_filter,
            pathway_match=pathway_match,
            gene_filter=gene_filter,
        )
        query_kwargs = {
            'species': ppi_species,
            'required_score': ppi_required_score,
            'network_type': ppi_network_type,
            'add_nodes': ppi_add_nodes,
            'api_base': ppi_api_base,
            'timeout': ppi_timeout,
            'large_list_mode': ppi_large_list_mode,
            'max_identifiers': ppi_max_identifiers,
            'max_online_identifiers': ppi_max_online_identifiers,
            'max_network_nodes': ppi_max_network_nodes,
            'max_network_edges': ppi_max_network_edges,
            'bulk_cache_dir': ppi_bulk_cache_dir,
            'rate_limit_seconds': ppi_rate_limit_seconds,
            'session': ppi_session,
        }
        if ppi_sleep_fn is not None:
            query_kwargs['sleep_fn'] = ppi_sleep_fn
        try:
            ppi_result = query_string_ppi_network(query_identifiers, **query_kwargs)
        except PPIQueryError as exc:
            raise ValueError(f'STRING PPI query failed [{exc.code}]: {exc}') from exc
        filtered_input = ppi_result.edges
        source_col = 'source'
        target_col = 'target'
        weight_col = 'combined_score'
        filter_audit.update({
            'ppi_query_mode': query_mode,
            'ppi_source': 'STRING',
            'ppi_input_semantics': input_semantics,
            'ppi_query_performed': True,
            'ppi_query_identifier_count': len(query_identifiers),
        })
    else:
        filtered_input, filter_audit = _filter_four_method_hub_input(
            edge_data,
            source_col=source_col,
            target_col=target_col,
            pathway_filter=pathway_filter,
            pathway_match=pathway_match,
            gene_filter=gene_filter,
        )
        filter_audit.update({
            'ppi_query_mode': query_mode,
            'ppi_source': 'provided_edge_table',
            'ppi_input_semantics': input_semantics,
            'ppi_query_performed': False,
        })
    graph, edge_df, source_col, target_col, weight_col = _prepare_four_method_hub_gene_edges(
        filtered_input, source_col=source_col, target_col=target_col, weight_col=weight_col
    )
    try:
        network_limits = validate_ppi_network_size(
            graph.number_of_nodes(),
            graph.number_of_edges(),
            max_network_nodes=ppi_max_network_nodes,
            max_network_edges=ppi_max_network_edges,
            stage='Four-Method topology scoring',
        )
    except PPIQueryError as exc:
        raise ValueError(f'Four-Method network guard failed [{exc.code}]: {exc}') from exc
    filter_audit.update({
        'ppi_identifier_limit': max(0, int(ppi_max_identifiers or 0)),
        'ppi_network_node_limit': network_limits['max_network_nodes'],
        'ppi_network_edge_limit': network_limits['max_network_edges'],
        'ppi_observed_network_nodes': int(graph.number_of_nodes()),
        'ppi_observed_network_edges': int(graph.number_of_edges()),
    })
    full_edge_df = edge_df.copy()
    scoring_node_limit = max(
        top_n * 5,
        hub_top_n * 20,
        240,
    )
    scoring_edge_df = edge_df
    scoring_filtered = False
    if not bool(score_all_nodes) and graph.number_of_nodes() > scoring_node_limit:
        weighted_strength = {node: 0.0 for node in graph.nodes()}
        for source, target, data in graph.edges(data=True):
            try:
                weight = abs(float(data.get('weight', 1.0)))
            except Exception:
                weight = 1.0
            weighted_strength[source] = weighted_strength.get(source, 0.0) + weight
            weighted_strength[target] = weighted_strength.get(target, 0.0) + weight

        scoring_nodes = sorted(
            graph.nodes(),
            key=lambda node: (
                graph.degree(node),
                weighted_strength.get(node, 0.0),
                str(node),
            ),
            reverse=True,
        )[:scoring_node_limit]
        scoring_node_set = set(str(node) for node in scoring_nodes)
        scoring_edge_df = edge_df[
            edge_df[source_col].astype(str).isin(scoring_node_set) &
            edge_df[target_col].astype(str).isin(scoring_node_set)
        ].copy()
        scoring_filtered = not scoring_edge_df.empty
        if scoring_edge_df.empty:
            scoring_edge_df = edge_df

    scores_df, classes_df = calculate_four_method_hub_scores(
        scoring_edge_df, source_col=source_col, target_col=target_col, weight_col=weight_col, top_n=hub_top_n
    )
    analysis_graph = graph.copy()
    if graph.number_of_nodes() > top_n:
        ranked_nodes = classes_df['gene'].astype(str).tolist()
        keep_nodes = set(ranked_nodes[:top_n])
        graph = graph.subgraph([n for n in graph.nodes() if n in keep_nodes]).copy()
        edge_df = edge_df[
            edge_df[source_col].astype(str).isin(graph.nodes()) &
            edge_df[target_col].astype(str).isin(graph.nodes())
        ].copy()

    class_map = dict(zip(classes_df['gene'].astype(str), classes_df['hub_class'].astype(str)))
    support_map = dict(zip(classes_df['gene'].astype(str), classes_df['supporting_method_count'].astype(float)))
    method_colors = {0: '#F4D7B7', 1: '#FDBB84', 2: '#FC8D59', 3: '#E34A33', 4: '#B30000'}

    if hub_top_n <= 10 and top_n <= 10:
        figure_size = (15.8, 10.8)
    elif hub_top_n <= 20 and top_n <= 20:
        figure_size = (19.2, 12.8)
    else:
        figure_size = (23.5, 15.8)
    fig = plt.figure(figsize=figure_size)
    fig.patch.set_facecolor('white')
    layout_profile = {
        'layout_version': requested_layout_version,
        'width_ratios': [1.15, 1.32, 1.32],
        'height_ratios': [1.08, 1.08, 0.74],
        'wspace': 0.075,
        'hspace': 0.13,
        'main_axis_padding': 0.14,
        'small_axis_padding': 0.18,
        'sparse_axis_padding': 0.12,
    }
    gs = fig.add_gridspec(
        3,
        3,
        width_ratios=layout_profile['width_ratios'],
        height_ratios=layout_profile['height_ratios'],
        wspace=layout_profile['wspace'],
        hspace=layout_profile['hspace'],
    )
    ax_main = fig.add_subplot(gs[:, 0])
    method_axes = {
        'Degree': fig.add_subplot(gs[0, 1]),
        'EPC': fig.add_subplot(gs[0, 2]),
        'MCC': fig.add_subplot(gs[1, 1]),
        'MNC': fig.add_subplot(gs[1, 2]),
    }
    ax_consensus = fig.add_subplot(gs[2, 1])
    ax_support = fig.add_subplot(gs[2, 2])

    panel_node_counts = {}
    panel_label_counts = {}

    def _draw_subgraph(ax, subgraph, title, highlight_nodes=None, score_map=None, small=False, omitted_count=0):
        ax.set_title(title, fontsize=max(9, title_fontsize - 2), fontweight='bold', fontfamily='Arial')
        ax.axis('off')
        if subgraph.number_of_nodes() == 0:
            ax.text(0.5, 0.5, 'No nodes', ha='center', va='center', fontsize=9)
            return
        display_limit = hub_top_n if small else top_n
        if subgraph.number_of_nodes() > display_limit:
            nodes_all = list(subgraph.nodes())

            def _node_display_rank(node):
                return (
                    float(score_map.get(node, 0.0)) if score_map else float(support_map.get(str(node), 0.0)),
                    subgraph.degree(node),
                    str(node),
                )

            keep_nodes = sorted(nodes_all, key=_node_display_rank, reverse=True)[:display_limit]
            omitted_count += subgraph.number_of_nodes() - len(keep_nodes)
            subgraph = subgraph.subgraph(keep_nodes).copy()
        pos = _component_aware_network_layout(subgraph, seed=42, small=small)
        nx.draw_networkx_edges(subgraph, pos, ax=ax, width=max(0.25, edge_width), alpha=0.34, edge_color='#777777')
        nodes = list(subgraph.nodes())
        if score_map:
            values = [float(score_map.get(node, 0.0)) for node in nodes]
            vmax = max(values) if values else 1.0
            colors = [plt.cm.YlOrRd(0.25 + 0.70 * (value / vmax if vmax else 0.0)) for value in values]
        else:
            colors = [method_colors.get(int(support_map.get(str(node), 0)), '#F4D7B7') for node in nodes]
        sizes = [
            (165 if small else 340)
            + (27 if small else 62) * subgraph.degree(node)
            + (
                55 if small and node in (highlight_nodes or set())
                else (80 if node in (highlight_nodes or set()) else 0)
            )
            for node in nodes
        ]
        edgecolors = ['#111111' if node in (highlight_nodes or set()) or support_map.get(str(node), 0) >= consensus_min else 'white' for node in nodes]
        linewidths = [2.0 if node in (highlight_nodes or set()) or support_map.get(str(node), 0) >= consensus_min else 0.9 for node in nodes]
        nx.draw_networkx_nodes(subgraph, pos, nodelist=nodes, node_color=colors, node_size=sizes, edgecolors=edgecolors, linewidths=linewidths, alpha=0.95, ax=ax)
        if small:
            if len(nodes) <= 10:
                label_limit = len(nodes)
                label_min_distance = 0.34
            elif len(nodes) <= 20:
                label_limit = len(nodes)
                label_min_distance = 0.26
            else:
                label_limit = min(20, len(nodes))
                label_min_distance = 0.42
        else:
            label_limit = len(nodes) if len(nodes) <= 20 else min(24, len(nodes))
            label_min_distance = 0.34 if len(nodes) <= 20 else 0.48
        if len(nodes) <= label_limit:
            label_nodes = nodes
        else:
            def _label_rank(node):
                return (
                    float(score_map.get(node, 0.0)) if score_map else float(support_map.get(str(node), 0.0)),
                    subgraph.degree(node),
                    str(node),
                )
            label_nodes = _select_spaced_network_labels(
                nodes,
                pos,
                _label_rank,
                max_labels=label_limit,
                min_distance=label_min_distance,
            )
        label_font = node_label_fontsize
        if small:
            label_font = max(5.5, node_label_fontsize - 1)
        label_texts = _draw_readable_network_labels(
            ax,
            pos,
            {node: node for node in label_nodes},
            font_size=label_font,
            font_family='Arial',
            font_weight='bold',
            max_chars=13 if small else 22,
            offset_fraction=0.135 if small else 0.085,
            bbox=True,
            arrows=True,
            adjust=True,
            connector_lines=bool(show_label_connectors),
            connector_color=label_connector_color or '#8C98A4',
        )
        panel_node_counts[str(title)] = len(nodes)
        panel_label_counts[str(title)] = len(label_nodes)
        ax._four_method_label_connectors = bool(show_label_connectors and label_texts)
        _pad_network_axis(
            ax,
            pos,
            pad_fraction=(
                layout_profile['sparse_axis_padding']
                if small and len(nodes) <= 10
                else (
                    layout_profile['small_axis_padding']
                    if small else layout_profile['main_axis_padding']
                )
            ),
        )
        note_lines = []
        if omitted_count:
            note_lines.append(f'{omitted_count} unshown top node{"s" if omitted_count != 1 else ""} in table')
        hidden_label_count = max(0, len(nodes) - len(label_nodes))
        if hidden_label_count:
            note_lines.append(f'{hidden_label_count} labels hidden')
        if note_lines:
            ax.text(
                0.035, 0.055,
                '\n'.join(note_lines),
                transform=ax.transAxes,
                ha='left',
                va='bottom',
                fontsize=max(6, node_label_fontsize - 1),
                color='#66707A',
                fontfamily='Arial',
                bbox=dict(boxstyle='round,pad=0.24', facecolor='white', edgecolor='#D8E1EA', linewidth=0.7, alpha=0.88),
            )

    _draw_subgraph(ax_main, graph, 'Input PPI / Interaction Network', highlight_nodes=set(classes_df.loc[classes_df['supporting_method_count'] >= consensus_min, 'gene'].astype(str)))

    for method, ax in method_axes.items():
        method_table = scores_df[scores_df['method'] == method].copy()
        top_nodes = method_table.head(hub_top_n)['gene'].astype(str).tolist()
        score_map = dict(zip(method_table['gene'].astype(str), method_table['score'].astype(float)))
        subgraph = analysis_graph.subgraph(
            [node for node in top_nodes if node in analysis_graph.nodes()]
        ).copy()
        _draw_subgraph(
            ax, subgraph, method, highlight_nodes=set(top_nodes),
            score_map=score_map, small=True, omitted_count=0,
        )

    max_support = int(classes_df['supporting_method_count'].max()) if not classes_df.empty else 0
    threshold = min(int(consensus_min or 4), max_support) if max_support else 0
    consensus_nodes = classes_df.loc[classes_df['supporting_method_count'] >= threshold, 'gene'].astype(str).tolist() if threshold else []
    if not consensus_nodes:
        consensus_nodes = classes_df.head(min(8, hub_top_n))['gene'].astype(str).tolist()
    consensus_graph = analysis_graph.subgraph(
        [node for node in consensus_nodes if node in analysis_graph.nodes()]
    ).copy()
    _draw_subgraph(ax_consensus, consensus_graph, 'Consensus Hub Network', highlight_nodes=set(consensus_nodes), small=True)

    support_table = classes_df.head(min(12, max(4, hub_top_n))).copy()
    ax_support.set_title('Method Support', fontsize=max(9, title_fontsize - 2), fontweight='bold', fontfamily='Arial')
    if support_table.empty:
        ax_support.text(0.5, 0.5, 'No hub table', ha='center', va='center')
        ax_support.axis('off')
    else:
        genes = support_table['gene'].astype(str).tolist()[::-1]
        counts = support_table['supporting_method_count'].astype(float).tolist()[::-1]
        bar_colors = [method_colors.get(int(c), '#F4D7B7') for c in counts]
        ax_support.barh(genes, counts, color=bar_colors, edgecolor='white', linewidth=0.8)
        ax_support.set_xlim(0, 4.2)
        # Method support is a discrete count across Degree, EPC, MCC, and MNC.
        # Explicit integer ticks prevent Matplotlib from showing misleading
        # fractional labels such as 0.5 or 1.5 on wider Top20/Top50 figures.
        ax_support.set_xticks(range(0, 5))
        ax_support.set_xticklabels([str(value) for value in range(0, 5)])
        ax_support.set_xlabel('Number of methods', fontsize=legend_fontsize)
        ax_support.tick_params(axis='both', labelsize=legend_fontsize)
        ax_support.grid(axis='x', alpha=0.18)
        for spine in ax_support.spines.values():
            spine.set_visible(False)

    fig.suptitle(custom_title or 'Four-Method Hub Gene Network', fontsize=title_fontsize + 1, fontweight='bold', fontfamily='Arial', y=0.985)
    if show_legend:
        handles = [
            mpatches.Patch(facecolor=method_colors[i], edgecolor='white', label=f'{i} method{"s" if i != 1 else ""}')
            for i in range(0, 5)
        ]
        legend = fig.legend(handles=handles, loc='lower center', ncol=5, frameon=False, fontsize=legend_fontsize, bbox_to_anchor=(0.5, 0.035))
        try:
            legend.set_draggable(True)
        except Exception:
            pass

    fig._four_method_hub_scores = scores_df
    fig._four_method_hub_classes = classes_df
    fig._four_method_hub_label_connectors = bool(show_label_connectors)
    fig._four_method_hub_scoring_node_limit = scoring_node_limit
    fig._four_method_hub_scoring_filtered = scoring_filtered
    fig._four_method_hub_score_all_nodes = bool(score_all_nodes)
    fig._four_method_network_node_limit = network_limits['max_network_nodes']
    fig._four_method_network_edge_limit = network_limits['max_network_edges']
    fig._four_method_requested_top_n = top_n
    fig._four_method_requested_hub_top_n = hub_top_n
    fig._four_method_panel_node_counts = panel_node_counts
    fig._four_method_panel_label_counts = panel_label_counts
    fig._four_method_layout_profile = dict(layout_profile)
    layout_export = dict(layout_profile)
    for key in ('width_ratios', 'height_ratios'):
        layout_export[key] = ';'.join(str(value) for value in layout_export[key])
    fig._four_method_layout_profile_table = pd.DataFrame([layout_export])
    fig._four_method_filter_audit = filter_audit
    fig._matched_pathways = filter_audit.get('matched_pathways', [])
    fig._matched_genes = filter_audit.get('matched_genes', [])
    fig._functional_network_edges = full_edge_df
    fig._functional_network_nodes = classes_df.rename(columns={'gene': 'node'})
    fig._four_method_ppi_proteins = (
        ppi_result.proteins.copy()
        if ppi_result is not None else pd.DataFrame(columns=STRING_MAPPING_COLUMNS)
    )
    fig._four_method_ppi_unmapped = (
        ppi_result.unmapped.copy()
        if ppi_result is not None else pd.DataFrame(columns=STRING_MAPPING_COLUMNS)
    )
    fig._four_method_ppi_query_metadata = (
        dict(ppi_result.metadata) if ppi_result is not None else {
            'provider': 'provided_edge_table',
            'query_performed': False,
            'input_semantics': input_semantics,
        }
    )
    fig._four_method_ppi_query_metadata_table = pd.DataFrame([
        fig._four_method_ppi_query_metadata
    ])
    fig._vis_skip_auto_layout = True
    fig.subplots_adjust(
        left=0.012,
        right=0.995,
        top=0.950,
        bottom=0.070,
        wspace=layout_profile['wspace'],
        hspace=layout_profile['hspace'],
    )
    if output_path:
        output_dir = os.path.dirname(os.path.abspath(output_path))
        if output_dir:
            os.makedirs(output_dir, exist_ok=True)
        _save_publication_figure(
            fig, output_path, preferred_dpi=max(72, int(dpi or 300)),
            bbox_inches='tight', pad_inches=0.3,
        )
    return fig


def _blend_colors(colors):
    """混合多个颜色（RGB 平均）"""
    from matplotlib.colors import to_rgb, to_hex
    rgbs = [to_rgb(c) for c in colors]
    avg = tuple(sum(x) / len(x) for x in zip(*rgbs))
    return to_hex(avg)


def plot_multi_network(datasets, group_names, gene_colors, disease_colors,
                       top_n=30, score_threshold=0.5, min_degree=1,
                       custom_title=None):
    """
    绘制多组 Network Chart，通过颜色标识不同组和重叠情况

    Parameters:
    -----------
    datasets : list of list[dict]
        每组的 gene-disease 关联数据（每个元素是 [{gene_name, disease, score}, ...]）
    group_names : list of str
        每组名称
    gene_colors : list of str
        每组的基因节点颜色
    disease_colors : list of str
        每组的疾病节点颜色
    top_n : int
        每组显示的顶部基因数
    score_threshold : float
        关联分数阈值
    min_degree : int
        最小节点度数
    custom_title : str or None
        自定义标题

    Returns:
    --------
    matplotlib.figure.Figure
    """
    if not datasets or not group_names:
        return None

    n_groups = len(datasets)

    # ------------------------------------------------------------------
    # 1. 数据处理：按 score 过滤 + top_n 筛选
    # ------------------------------------------------------------------
    filtered_datasets = []
    gene_sets = []    # 每组的基因集合
    disease_sets = [] # 每组的疾病集合

    for i, dataset in enumerate(datasets):
        # 按 score 过滤
        items = [item for item in dataset if item.get('score', 0) >= score_threshold]
        # 过滤 related_gene 类型
        items = [item for item in items if item.get('type', '') != 'related_gene']
        # 按 score 降序
        items.sort(key=lambda x: x.get('score', 0), reverse=True)
        # 取 top_n 基因
        gene_counts = {}
        for item in items:
            g = item.get('gene_name', '')
            if g:
                gene_counts[g] = gene_counts.get(g, 0) + 1
        sorted_genes = sorted(gene_counts.keys(),
                              key=lambda g: gene_counts[g], reverse=True)
        top_genes = set(sorted_genes[:top_n])
        items = [item for item in items if item.get('gene_name', '') in top_genes]

        filtered_datasets.append(items)
        gene_sets.append(set(item['gene_name'] for item in items if item.get('gene_name')))
        disease_sets.append(set(item['disease'] for item in items if item.get('disease')))

    # 检查过滤后是否还有数据
    if all(len(ds) == 0 for ds in filtered_datasets):
        return None

    # ------------------------------------------------------------------
    # 2. 节点组归属（frozenset 标识）
    # ------------------------------------------------------------------
    node_groups = {}  # node_name -> set of group indices
    for i, items in enumerate(filtered_datasets):
        for item in items:
            gene = item.get('gene_name', '')
            disease = item.get('disease', '')
            if gene:
                node_groups.setdefault(gene, set()).add(i)
            if disease:
                node_groups.setdefault(disease, set()).add(i)

    # 转为 frozenset
    for node in node_groups:
        node_groups[node] = frozenset(node_groups[node])

    all_genes = set()
    for gs in gene_sets:
        all_genes |= gs
    all_diseases = set()
    for ds in disease_sets:
        all_diseases |= ds

    # ------------------------------------------------------------------
    # 3. 节点着色
    # ------------------------------------------------------------------
    def _node_color(node_name, is_gene):
        groups = node_groups.get(node_name, frozenset())
        if len(groups) == 0:
            return '#CCCCCC'
        if len(groups) == 1:
            idx = next(iter(groups))
            return gene_colors[idx] if is_gene else disease_colors[idx]
        # 多组重叠 → 混合色
        base_colors = [gene_colors[idx] if is_gene else disease_colors[idx]
                       for idx in groups]
        return _blend_colors(base_colors)

    # ------------------------------------------------------------------
    # 4. 网络构建
    # ------------------------------------------------------------------
    G = nx.Graph()

    for node, groups in node_groups.items():
        is_gene = node in all_genes
        ntype = 'gene' if is_gene else 'disease'
        G.add_node(node, node_type=ntype, groups=groups)

    # 添加基因-疾病边
    for i, items in enumerate(filtered_datasets):
        for item in items:
            gene = item.get('gene_name', '')
            disease = item.get('disease', '')
            if not gene or not disease:
                continue
            if G.has_edge(gene, disease):
                G[gene][disease]['groups'].add(i)
                G[gene][disease]['weight'] = max(
                    G[gene][disease]['weight'], item.get('score', 1.0))
            else:
                G.add_edge(gene, disease,
                           weight=item.get('score', 1.0),
                           edge_type='gene_disease',
                           groups={i})

    # ------------------------------------------------------------------
    # 5. STRING 交互（合并所有组基因一次性查询）
    # ------------------------------------------------------------------
    all_gene_list = list(all_genes)
    string_interactions = get_string_interactions(all_gene_list)

    # ------------------------------------------------------------------
    # 6. 过滤低度数节点
    # ------------------------------------------------------------------
    if min_degree > 1:
        low_degree = [n for n, d in G.degree() if d < min_degree]
        G.remove_nodes_from(low_degree)
        for n in low_degree:
            node_groups.pop(n, None)

    if G.number_of_nodes() == 0:
        return None

    # 更新节点列表
    gene_nodes = [n for n in G.nodes() if G.nodes[n].get('node_type') == 'gene']
    disease_nodes = [n for n in G.nodes() if G.nodes[n].get('node_type') == 'disease']

    # ------------------------------------------------------------------
    # 7. 多环布局（与 plot_network 保持一致）
    # ------------------------------------------------------------------
    pos = {}

    # 基因按度数降序
    gene_connection_count = {g: G.degree(g) for g in gene_nodes}
    sorted_genes = sorted(gene_nodes,
                          key=lambda g: gene_connection_count.get(g, 0),
                          reverse=True)

    n_genes = len(sorted_genes)
    if n_genes > 0:
        genes_per_ring = max(6, n_genes // 3)
        n_rings = (n_genes + genes_per_ring - 1) // genes_per_ring
        gene_idx = 0
        for ring in range(n_rings):
            radius = 0.15 + 0.2 * ring
            start_idx = ring * genes_per_ring
            end_idx = min(start_idx + genes_per_ring, n_genes)
            genes_in_ring = end_idx - start_idx
            for i in range(genes_in_ring):
                gene = sorted_genes[gene_idx]
                angle_offset = ring * 0.3
                angle = 2 * np.pi * i / genes_in_ring + angle_offset
                pos[gene] = (radius * np.cos(angle), radius * np.sin(angle))
                gene_idx += 1

    n_diseases = len(disease_nodes)
    if n_diseases > 0:
        for i, disease in enumerate(disease_nodes):
            angle = 2 * np.pi * i / n_diseases
            radius = 0.85
            pos[disease] = (radius * np.cos(angle), radius * np.sin(angle))

    # ------------------------------------------------------------------
    # 8. 绘制
    # ------------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(14, 10))

    node_size = 800

    # --- 边着色辅助 ---
    def _edge_color(edge_data, default='#CCCCCC'):
        groups = edge_data.get('groups', set())
        if not groups:
            return default
        idxs = list(groups)
        if len(idxs) == 1:
            return gene_colors[idxs[0]]
        return _blend_colors([gene_colors[idx] for idx in idxs])

    # 绘制基因-疾病边（实线）
    gd_edges = [(u, v) for u, v in G.edges()
                if G[u][v].get('edge_type') == 'gene_disease']
    if gd_edges:
        gd_edge_colors = [_edge_color(G[u][v], '#F0B8A8') for u, v in gd_edges]
        nx.draw_networkx_edges(G, pos, edgelist=gd_edges, width=0.8,
                               style='solid', alpha=0.25,
                               edge_color=gd_edge_colors, ax=ax)

    # 绘制 STRING 交互边（虚线）
    valid_interactions = [(g1, g2) for g1, g2 in string_interactions
                          if g1 in gene_nodes and g2 in gene_nodes]
    if valid_interactions:
        for g1, g2 in valid_interactions:
            if not G.has_edge(g1, g2):
                G.add_edge(g1, g2, edge_type='string_interaction', groups=set())
        # STRING 边统一用浅蓝
        nx.draw_networkx_edges(G, pos, edgelist=valid_interactions, width=1.5,
                               style='dashed', alpha=0.3,
                               edge_color='#B5D8EC', ax=ax)

    # --- 节点 ---
    # 基因节点（圆形），逐色绘制
    gene_node_colors = [_node_color(g, True) for g in gene_nodes]
    if gene_nodes:
        nx.draw_networkx_nodes(G, pos, nodelist=gene_nodes,
                               node_color=gene_node_colors,
                               node_size=node_size, node_shape='o',
                               alpha=0.9, edgecolors='#333333',
                               linewidths=0.6, ax=ax)

    # 疾病节点（方形），逐色绘制
    disease_node_colors = [_node_color(d, False) for d in disease_nodes]
    if disease_nodes:
        nx.draw_networkx_nodes(G, pos, nodelist=disease_nodes,
                               node_color=disease_node_colors,
                               node_size=node_size, node_shape='s',
                               alpha=0.9, edgecolors='#333333',
                               linewidths=0.6, ax=ax)

    # --- 标签 ---
    gene_labels = {g: g for g in gene_nodes}
    nx.draw_networkx_labels(G, pos, labels=gene_labels, font_size=8,
                            font_family='Arial', ax=ax)

    # 疾病标签：数量少时显示全名，多时用编号
    disease_id_map = {d: idx + 1 for idx, d in enumerate(sorted(disease_nodes))}
    if len(disease_nodes) < 10:
        disease_labels = {}
        for d in disease_nodes:
            name = str(d)
            if len(name) > 25:
                words = name.split(' ')
                lines, cur = [], ''
                for w in words:
                    if cur and len(cur + ' ' + w) > 20:
                        lines.append(cur)
                        cur = w
                    else:
                        cur = (cur + ' ' + w).strip()
                if cur:
                    lines.append(cur)
                disease_labels[d] = '\n'.join(lines)
            else:
                disease_labels[d] = name
        max_len = max((len(str(d)) for d in disease_nodes), default=0)
        d_fontsize = 7 if max_len <= 15 else (6 if max_len <= 25 else (
            5 if max_len <= 35 else 4))
        nx.draw_networkx_labels(G, pos, labels=disease_labels,
                                font_size=d_fontsize, font_weight='bold',
                                font_family='Arial', ax=ax)
    else:
        disease_labels = {d: str(disease_id_map[d]) for d in disease_nodes}
        nx.draw_networkx_labels(G, pos, labels=disease_labels, font_size=9,
                                font_weight='bold', font_family='Arial',
                                ax=ax)

    # ------------------------------------------------------------------
    # 9. 图例
    # ------------------------------------------------------------------
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    handles = []
    # 每组：Gene 色块 + Disease 色块
    for i in range(n_groups):
        handles.append(Patch(facecolor=gene_colors[i], edgecolor='#333333',
                             linewidth=0.6,
                             label=f'{group_names[i]} Gene'))
        handles.append(Patch(facecolor=disease_colors[i], edgecolor='#333333',
                             linewidth=0.6,
                             label=f'{group_names[i]} Disease'))
    # Overlap 说明
    if n_groups > 1:
        overlap_color = _blend_colors(gene_colors[:n_groups])
        handles.append(Patch(facecolor=overlap_color, edgecolor='#333333',
                             linewidth=0.6, label='Overlap'))
    # 边说明
    handles.append(Line2D([0], [0], color='#F0B8A8', linewidth=0.8,
                           linestyle='-', alpha=0.5,
                           label='Gene-Disease Association'))
    if valid_interactions:
        handles.append(Line2D([0], [0], color='#B5D8EC', linewidth=1.5,
                               linestyle='--', alpha=0.6,
                               label='STRING Interaction'))

    legend = ax.legend(handles=handles, loc='upper left',
                       bbox_to_anchor=(1.02, 1), fontsize=9,
                       framealpha=0.9, edgecolor='#CCCCCC')
    legend.set_draggable(True)

    # 疾病编号映射表（10+ 疾病时显示）
    if len(disease_nodes) >= 10:
        sorted_diseases = sorted(disease_nodes)
        disease_text = _format_disease_mapping_text(sorted_diseases, disease_id_map)
        mapping_text = ax.text(1.02, 0.5, disease_text, transform=ax.transAxes, fontsize=8,
                               verticalalignment='top', fontfamily='monospace', clip_on=False,
                               linespacing=_safe_text_linespacing(1.15),
                               bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))
        mapping_text._vis_legend_like = True
        mapping_text._vis_legend_title = 'Disease ID Mapping'

    # ------------------------------------------------------------------
    # 10. 标题 & 布局
    # ------------------------------------------------------------------
    title = custom_title if custom_title else 'Multi-Group Gene-Disease Network'
    ax.set_title(title, fontsize=14, fontweight='bold', fontfamily='Arial')
    ax.axis('off')

    if len(disease_nodes) < 10:
        plt.tight_layout(rect=[0.02, 0.02, 0.88, 0.98])
    else:
        plt.tight_layout(rect=[0.02, 0.02, 0.75, 0.98])

    return fig


def _bubble_gene_count(value):
    """Count genes from common GSEA gene-list cell formats."""
    if value is None:
        return 0
    try:
        if pd.isna(value):
            return 0
    except (TypeError, ValueError):
        pass
    if isinstance(value, (list, tuple, set)):
        return len([item for item in value if str(item).strip()])
    text = str(value).strip()
    if not text or text.lower() in ('nan', 'none', 'null'):
        return 0
    for sep in ('\r\n', '\n', '\r', '\t', ',', '|'):
        text = text.replace(sep, ';')
    return len([part for part in (item.strip() for item in text.split(';')) if part])


def _bubble_count_size_legend_spec(gene_counts, min_bubble_size=100, max_bubble_size=500, max_bins=5):
    """Return count-to-size mapping and non-overlapping size legend entries."""
    clean_counts = []
    for count in gene_counts or []:
        try:
            numeric = int(round(float(count)))
        except (TypeError, ValueError):
            continue
        if numeric >= 0:
            clean_counts.append(numeric)
    if not clean_counts:
        fallback_size = int((min_bubble_size + max_bubble_size) / 2)
        return {}, [{'start': 0, 'end': 0, 'label': '0 genes', 'size': fallback_size, 'kind': 'exact'}]

    min_bubble_size = int(min_bubble_size)
    max_bubble_size = int(max_bubble_size)
    unique_counts = sorted(set(clean_counts))
    min_count = min(unique_counts)
    max_count = max(unique_counts)

    def size_for_position(position, denominator):
        if denominator <= 0:
            return int((min_bubble_size + max_bubble_size) / 2)
        return int(round(min_bubble_size + (max_bubble_size - min_bubble_size) * (position / float(denominator))))

    size_lookup = {}
    legend_entries = []
    if len(unique_counts) <= 5:
        denominator = max(len(unique_counts) - 1, 0)
        for index, count in enumerate(unique_counts):
            size = size_for_position(index, denominator)
            size_lookup[count] = size
            label = f'{count} genes'
            legend_entries.append({'start': count, 'end': count, 'label': label, 'size': size, 'kind': 'exact'})
        return size_lookup, legend_entries

    n_bins = min(int(max_bins or 5), max_count - min_count + 1)
    ranges = np.array_split(np.arange(min_count, max_count + 1), n_bins)
    denominator = max(len(ranges) - 1, 0)
    for index, values in enumerate(ranges):
        if len(values) == 0:
            continue
        start = int(values[0])
        end = int(values[-1])
        if legend_entries:
            assert legend_entries[-1]['end'] < start
        size = size_for_position(index, denominator)
        for count in range(start, end + 1):
            size_lookup[count] = size
        label = f'{start}-{end} genes' if start != end else f'{start} genes'
        legend_entries.append({'start': start, 'end': end, 'label': label, 'size': size, 'kind': 'range'})
    return size_lookup, legend_entries


def _bubble_size_legend_labelspacing(legend_entries, legend_fontsize=10, min_spacing=1.5):
    """Scale vertical legend spacing with the largest bubble marker size."""
    sizes = []
    for entry in legend_entries or []:
        try:
            sizes.append(float(entry.get('size', 0)))
        except (TypeError, ValueError, AttributeError):
            continue
    if not sizes:
        return float(min_spacing)
    font_size = max(float(legend_fontsize or 10), 1.0)
    marker_diameter = np.sqrt(max(sizes))
    return float(max(min_spacing, min(6.0, marker_diameter / font_size * 1.35)))


def _bubble_size_legend_handleheight(legend_entries, legend_fontsize=10, min_height=1.0):
    """Give large bubble legend handles enough row height."""
    sizes = []
    for entry in legend_entries or []:
        try:
            sizes.append(float(entry.get('size', 0)))
        except (TypeError, ValueError, AttributeError):
            continue
    if not sizes:
        return float(min_height)
    font_size = max(float(legend_fontsize or 10), 1.0)
    marker_diameter = np.sqrt(max(sizes))
    return float(max(min_height, min(5.6, marker_diameter / font_size * 1.20)))


def _pad_bubble_axes_for_marker_extent(ax, x_values, y_values, bubble_sizes,
                                       min_fraction=0.065, max_fraction=0.20):
    """Pad axes so large scatter markers are not clipped at plot boundaries."""
    if ax is None:
        return None

    sizes = []
    for size in (bubble_sizes if bubble_sizes is not None else []):
        try:
            size = float(size)
        except (TypeError, ValueError):
            continue
        if np.isfinite(size) and size > 0:
            sizes.append(size)
    if not sizes:
        return None

    marker_radius_points = np.sqrt(max(sizes)) * 0.5

    def axis_fraction(axis_points):
        try:
            axis_points = float(axis_points)
        except (TypeError, ValueError):
            axis_points = 0.0
        if axis_points <= 0:
            return float(min_fraction)
        return float(max(min_fraction, min(max_fraction, marker_radius_points / axis_points * 1.65)))

    try:
        bbox = ax.get_window_extent()
        dpi = float(getattr(ax.figure, 'dpi', 72) or 72)
        x_axis_points = float(bbox.width) * 72.0 / dpi
        y_axis_points = float(bbox.height) * 72.0 / dpi
    except Exception:
        x_axis_points = 0.0
        y_axis_points = 0.0

    x_fraction = axis_fraction(x_axis_points)
    y_fraction = axis_fraction(y_axis_points)

    x0, x1 = ax.get_xlim()
    x_span = max(abs(float(x1) - float(x0)), 1e-9)
    x_pad = x_span * x_fraction
    if x0 <= x1:
        ax.set_xlim(x0 - x_pad, x1 + x_pad)
    else:
        ax.set_xlim(x0 + x_pad, x1 - x_pad)

    y0, y1 = ax.get_ylim()
    y_span = max(abs(float(y1) - float(y0)), 1.0)
    finite_y = []
    for value in (y_values if y_values is not None else []):
        try:
            value = float(value)
        except (TypeError, ValueError):
            continue
        if np.isfinite(value):
            finite_y.append(value)
    if len(finite_y) >= 2:
        unique_y = sorted(set(finite_y))
        diffs = [b - a for a, b in zip(unique_y, unique_y[1:]) if b > a]
        row_spacing = min(diffs) if diffs else 1.0
    else:
        row_spacing = 1.0
    y_pad = max(y_span * y_fraction, row_spacing * 0.34)
    y_pad = min(y_pad, row_spacing * 0.75)
    if y0 <= y1:
        ax.set_ylim(y0 - y_pad, y1 + y_pad)
    else:
        ax.set_ylim(y0 + y_pad, y1 - y_pad)

    ax._bubble_axis_padding_fraction = (x_fraction, y_fraction)
    ax._bubble_axis_padding_points = marker_radius_points
    return x_fraction, y_fraction


def _parse_pathway_filter_queries(pathway_filter):
    """Return cleaned pathway-name queries from a string or iterable."""
    if pathway_filter is None:
        return []
    if isinstance(pathway_filter, str):
        values = re.split(r'[,;；，|\r\n]+', pathway_filter)
    else:
        try:
            values = list(pathway_filter)
        except TypeError:
            values = [pathway_filter]

    queries = []
    seen = set()
    for value in values:
        text = str(value or '').strip()
        normalized = re.sub(r'[\W_]+', ' ', text, flags=re.UNICODE).strip().casefold()
        if not normalized or normalized in seen:
            continue
        seen.add(normalized)
        queries.append(text)
    return queries


def _parse_gene_filter_queries(gene_filter):
    """Return unique gene selectors, preserving the user's display spelling."""
    if gene_filter is None:
        return []
    if isinstance(gene_filter, str):
        values = re.split(r'[,;；，|\r\n]+', gene_filter)
    else:
        try:
            values = list(gene_filter)
        except TypeError:
            values = [gene_filter]

    queries = []
    seen = set()
    for value in values:
        text = str(value or '').strip()
        normalized = text.casefold()
        if not normalized or normalized in seen:
            continue
        seen.add(normalized)
        queries.append(text)
    return queries


def _normalize_pathway_match_text(value):
    """Normalize pathway IDs/names so ``cell cycle`` matches KEGG-style labels."""
    return re.sub(r'[\W_]+', ' ', str(value or ''), flags=re.UNICODE).strip().casefold()


def pathway_name_matches(value, pathway_filter=None, match_mode='contains'):
    """Return whether one pathway name matches any requested pathway query."""
    queries = _parse_pathway_filter_queries(pathway_filter)
    if not queries:
        return True
    normalized_mode = str(match_mode or 'contains').strip().lower()
    if normalized_mode not in ('contains', 'exact'):
        raise ValueError("pathway match_mode must be 'contains' or 'exact'.")
    normalized_value = _normalize_pathway_match_text(value)
    normalized_queries = [_normalize_pathway_match_text(query) for query in queries]
    if normalized_mode == 'exact':
        return any(normalized_value == query for query in normalized_queries)
    return any(query in normalized_value for query in normalized_queries)


def pathway_value_matches(value, pathway_filter=None, match_mode='contains'):
    """Match a pathway cell, including semicolon/pipe-delimited annotations."""
    queries = _parse_pathway_filter_queries(pathway_filter)
    if not queries:
        return True
    values = [part.strip() for part in re.split(r'[;|\r\n]+', str(value or '')) if part.strip()]
    if not values:
        values = [value]
    return any(pathway_name_matches(part, queries, match_mode) for part in values)


def gene_name_matches(value, gene_filter=None):
    """Match an exact gene symbol/name case-insensitively."""
    queries = _parse_gene_filter_queries(gene_filter)
    if not queries:
        return True
    normalized_value = str(value or '').strip().casefold()
    return normalized_value in {str(query).strip().casefold() for query in queries}


def filter_gene_rows(data, gene_filter=None, gene_col='gene_name'):
    """Filter a table to explicitly requested genes using exact matching."""
    if data is None:
        return None
    queries = _parse_gene_filter_queries(gene_filter)
    if not queries:
        return data.copy()
    if gene_col not in data.columns:
        return data.iloc[0:0].copy()

    mask = data[gene_col].map(lambda gene: gene_name_matches(gene, queries))
    filtered = data.loc[mask].copy()
    query_matches = {
        query: [
            str(gene) for gene in data[gene_col].tolist()
            if gene_name_matches(gene, [query])
        ]
        for query in queries
    }
    filtered.attrs['gene_filter_queries'] = queries
    filtered.attrs['gene_match_mode'] = 'exact_case_insensitive'
    filtered.attrs['matched_genes'] = list(dict.fromkeys(filtered[gene_col].astype(str).tolist()))
    filtered.attrs['gene_query_matches'] = query_matches
    filtered.attrs['unmatched_gene_queries'] = [
        query for query, matches in query_matches.items() if not matches
    ]
    return filtered


def filter_gene_pathway_map(gene_pathways_map, pathway_filter=None, match_mode='contains'):
    """Filter a ``gene -> pathways`` mapping while preserving genes and order."""
    if not gene_pathways_map:
        return {}
    queries = _parse_pathway_filter_queries(pathway_filter)
    if not queries:
        return {
            gene: list(pathways or [])
            for gene, pathways in gene_pathways_map.items()
        }
    filtered = {}
    for gene, pathways in gene_pathways_map.items():
        matches = [
            pathway for pathway in (pathways or [])
            if pathway_name_matches(pathway, queries, match_mode)
        ]
        if matches:
            filtered[gene] = matches
    return filtered


def filter_pathway_genes(pathway_genes, pathway_filter=None, match_mode='contains'):
    """Filter a ``pathway -> genes`` mapping while preserving pathway order."""
    if not pathway_genes:
        return {}
    queries = _parse_pathway_filter_queries(pathway_filter)
    if not queries:
        return dict(pathway_genes)
    return {
        pathway: genes
        for pathway, genes in pathway_genes.items()
        if pathway_name_matches(pathway, queries, match_mode)
    }


def filter_pathway_rows(data, pathway_filter=None, term_col='Term', match_mode='contains'):
    """Filter pathway rows by case-insensitive exact or related-name matching.

    Punctuation, spaces, underscores, and hyphens are treated as equivalent.
    Thus ``cell cycle`` matches both ``KEGG_CELL_CYCLE`` and
    ``Mitotic cell cycle`` when ``match_mode`` is ``contains``.
    """
    if data is None:
        return None
    queries = _parse_pathway_filter_queries(pathway_filter)
    if not queries:
        return data.copy()
    if term_col not in data.columns:
        return data.iloc[0:0].copy()

    normalized_mode = str(match_mode or 'contains').strip().lower()
    if normalized_mode not in ('contains', 'exact'):
        raise ValueError("pathway match_mode must be 'contains' or 'exact'.")

    mask = data[term_col].map(
        lambda term: pathway_value_matches(term, queries, normalized_mode)
    )

    filtered = data.loc[mask].copy()
    query_matches = {
        query: [
            str(term) for term in data[term_col].tolist()
            if pathway_name_matches(term, [query], normalized_mode)
        ]
        for query in queries
    }
    filtered.attrs['pathway_filter_queries'] = queries
    filtered.attrs['pathway_match_mode'] = normalized_mode
    filtered.attrs['matched_pathways'] = filtered[term_col].astype(str).tolist()
    filtered.attrs['pathway_query_matches'] = query_matches
    filtered.attrs['unmatched_pathway_queries'] = [
        query for query, matches in query_matches.items() if not matches
    ]
    return filtered


def plot_bubble(gsea_results, output_path=None, top_n=20, pvalue_threshold=0.05, nes_threshold=0, up_color='#F4B8C1', down_color='#A8D0E6', custom_title=None, show_grid=True, show_pvalue_color=False, pv_min_color='#FF6B6B', pv_max_color='#6B9FFF', fdr_threshold=0.05,
                min_bubble_size=100, max_bubble_size=500, bubble_edge_width=0.5, pathway_label_fontsize=7, title_fontsize=14, label_fontsize=12, tick_fontsize=10, legend_fontsize=10, legend_bubble_size=None, fdr_colorbar_fontsize=9,
                pathway_filter=None, pathway_match='contains', include_nonsignificant_targets=True):
    """
    Plot Bubble Plot (for GSEA Pathway Enrichment Results)
    
    Parameters:
    gsea_results: DataFrame - GSEA results, containing Term, NES, pval, FDR q-val, Genes columns
    output_path: str - Output image path, if None, display image
    top_n: int - Number of top N pathways to display
    pvalue_threshold: float - p-value threshold, default 0.05
    nes_threshold: float - NES threshold, default 0
    up_color: str - Up-regulated pathway color, default red
    down_color: str - Down-regulated pathway color, default blue
    pathway_filter: str/list - Optional pathway names, for example ``cell cycle``
    pathway_match: str - ``contains`` (default) or ``exact``
    include_nonsignificant_targets: bool - Keep explicitly requested pathways
        even when their FDR is above ``pvalue_threshold``
    
    Returns:
    matplotlib.figure.Figure - Bubble plot object
    """
    if gsea_results is None or gsea_results.empty:
        return None
    
    # Check if required columns exist (support multiple column name formats)
    required_columns = ['Term', 'NES']
    for col in required_columns:
        if col not in gsea_results.columns:
            return None
    
    # Get FDR column (support multiple column name formats)
    fdr_col = None
    for col_name in ['FDR q-val', 'FDR', 'fdr', 'FDR q-value']:
        if col_name in gsea_results.columns:
            fdr_col = col_name
            break
    
    if fdr_col is None:
        return None
    
    pathway_queries = _parse_pathway_filter_queries(pathway_filter)
    pathway_results = filter_pathway_rows(
        gsea_results,
        pathway_filter=pathway_queries,
        term_col='Term',
        match_mode=pathway_match,
    )
    if pathway_results is None or pathway_results.empty:
        return None

    # A named pathway is an explicit selection rather than a significance
    # claim. Keep it visible by default while retaining its original FDR so
    # the figure does not imply significance that the result table lacks.
    if pathway_queries and include_nonsignificant_targets:
        threshold_mask = pd.Series(True, index=pathway_results.index, dtype=bool)
    else:
        threshold_mask = abs(pathway_results['NES']) > nes_threshold
        threshold_mask &= pathway_results[fdr_col] < pvalue_threshold
    significant_pathways = pathway_results[threshold_mask].copy()
    
    if significant_pathways.empty:
        return None
    
    # An explicit pathway selection is authoritative: once matching rows are
    # found, do not silently discard some of the requested terms via Top N.
    significant_pathways = significant_pathways.reindex(
        significant_pathways['NES'].abs().sort_values(ascending=False).index
    )
    if not pathway_queries:
        significant_pathways = significant_pathways.head(top_n)
    
    # When show_pvalue_color is enabled, sort by FDR descending so that
    # in the plot the smallest FDR ends up at the TOP (y=0 is bottom, last index is top)
    if show_pvalue_color and fdr_col is not None:
        significant_pathways = significant_pathways.sort_values(by=fdr_col, ascending=False).reset_index(drop=True)
    
    # Calculate gene count
    gene_count_col = next(
        (col for col in ['Genes', 'Lead_genes', 'genes', 'lead_genes'] if col in significant_pathways.columns),
        None
    )
    if gene_count_col:
        gene_counts = [_bubble_gene_count(value) for value in significant_pathways[gene_count_col]]
    else:
        gene_counts = [0] * len(significant_pathways)
    size_lookup, legend_entries = _bubble_count_size_legend_spec(
        gene_counts,
        min_bubble_size=min_bubble_size,
        max_bubble_size=max_bubble_size,
    )
    
    # 创建更宽的图形以容纳左侧标签和右侧图例
    fig, ax = plt.subplots(figsize=(10, 11.69))
    
    # 设置全局字体为Arial
    plt.rcParams['font.family'] = 'Arial'
    plt.rcParams['font.size'] = pathway_label_fontsize
    
    # 计算行间距（Y轴上每个点之间的距离）
    # 计算最大气泡大小（直接使用档位大小）
    
    # 定义5个档位的固定大小（根据min/max线性生成）
    
    # Calculate bubble sizes (based on tiers)
    bubble_sizes = [size_lookup.get(count, min_bubble_size) for count in gene_counts]
    
    # Draw bubble plot
    y_pos = range(len(significant_pathways))
    
    # Determine colors based on show_pvalue_color flag
    if show_pvalue_color:
        print(f"[DEBUG] show_pvalue_color=True, columns={list(significant_pathways.columns)}")
        from matplotlib.colors import Normalize, LinearSegmentedColormap, to_rgb, TwoSlopeNorm
        min_rgb = to_rgb(pv_min_color)
        max_rgb = to_rgb(pv_max_color)
        mid_rgb = (1.0, 1.0, 1.0)
        cmap = LinearSegmentedColormap.from_list('pv_cmap', [min_rgb, mid_rgb, max_rgb])
        fdr_values = significant_pathways[fdr_col].values
        vmin_b = min(fdr_values) if len(fdr_values) > 0 else 0
        vmax_b = max(fdr_values) if len(fdr_values) > 0 else 0.25
        if vmax_b <= 0:
            vmax_b = 0.25
        vcenter_b = fdr_threshold
        if vcenter_b <= vmin_b:
            vcenter_b = vmin_b + (vmax_b - vmin_b) * 0.01
        if vcenter_b >= vmax_b:
            vcenter_b = vmax_b - (vmax_b - vmin_b) * 0.01
        if vmin_b == vmax_b:
            norm = Normalize(vmin=vmin_b, vmax=vmax_b + 0.001)
        else:
            norm = TwoSlopeNorm(vmin=vmin_b, vcenter=vcenter_b, vmax=vmax_b)
        colors = [cmap(norm(fdr)) for fdr in fdr_values]
    else:
        # positive for up-regulated color, negative for down-regulated color
        colors = [up_color if nes > 0 else down_color for nes in significant_pathways['NES']]
    
    scatter = ax.scatter(significant_pathways['NES'], y_pos, s=bubble_sizes, c=colors, alpha=1.0,
                         edgecolors='black', linewidth=bubble_edge_width, zorder=3, clip_on=False)
    
    # Add pathway labels
    pathway_labels = [_wrap_pathway_display_label(t, pathway_type='auto', max_chars=42) for t in significant_pathways['Term']]
    ax.set_yticks(y_pos)
    ax.set_yticklabels(pathway_labels)
    
    _set_diverging_axis_extent(
        ax,
        significant_pathways['NES'],
        center_line_kwargs={'color': 'black', 'linestyle': '-', 'alpha': 0.3}
    )
    _pad_bubble_axes_for_marker_extent(ax, significant_pathways['NES'], y_pos, bubble_sizes)
    
    # Set labels and title
    ax.set_xlabel('Normalized Enrichment Score (NES)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel('Pathway', fontsize=label_fontsize, fontfamily='Arial')
    default_title = (
        f'Pathway Bubble Plot: {", ".join(pathway_queries)}'
        if pathway_queries else
        f'Top {len(significant_pathways)} GSEA Enriched Pathways'
    )
    ax.set_title(custom_title if custom_title else default_title, fontfamily='Arial',
                fontsize=title_fontsize, fontweight='bold')
    
    # Add size legend. Marker sizes match the plotted bubble sizes exactly.
    legend_elements = []
    legend_labels = []
    for entry in legend_entries:
        legend_elements.append(plt.scatter([], [], s=entry['size'], c='gray', alpha=1.0, edgecolors='black', linewidth=bubble_edge_width))
        legend_labels.append(entry['label'])
    legend_labelspacing = _bubble_size_legend_labelspacing(legend_entries, legend_fontsize)
    legend_handleheight = _bubble_size_legend_handleheight(legend_entries, legend_fontsize)
    if legend_elements:
        legend = ax.legend(
            legend_elements,
            legend_labels,
            loc='center left',
            bbox_to_anchor=(1.02, 0.5),
            title='Gene Count',
            fontsize=legend_fontsize,
            labelspacing=legend_labelspacing,
            handleheight=legend_handleheight,
            handletextpad=1.5,
            borderpad=max(1.0, legend_labelspacing * 0.55),
            frameon=True,
            fancybox=True,
            shadow=False,
        )
        legend.get_frame().set_linewidth(1.0)
        legend.set_draggable(True)
    
    # Add grid (below bubbles)
    if show_grid:
        ax.grid(True, alpha=0.3, linestyle='-', linewidth=0.5, zorder=0)
    else:
        ax.grid(False)
    ax.set_axisbelow(True)  # Grid lines below data points
    
    # Add FDR draggable colorbar if show_pvalue_color is enabled
    if show_pvalue_color:
        from matplotlib.colors import Normalize, LinearSegmentedColormap, to_rgb, TwoSlopeNorm
        min_rgb = to_rgb(pv_min_color)
        max_rgb = to_rgb(pv_max_color)
        mid_rgb = (1.0, 1.0, 1.0)
        cmap = LinearSegmentedColormap.from_list('pv_cmap', [min_rgb, mid_rgb, max_rgb])
        fdr_values_all = significant_pathways[fdr_col].values
        vmin_cb = min(fdr_values_all) if len(fdr_values_all) > 0 else 0
        vmax_cb = max(fdr_values_all) if len(fdr_values_all) > 0 else 0.25
        if vmax_cb <= 0:
            vmax_cb = 0.25
        vcenter_cb = fdr_threshold
        if vcenter_cb <= vmin_cb:
            vcenter_cb = vmin_cb + (vmax_cb - vmin_cb) * 0.01
        if vcenter_cb >= vmax_cb:
            vcenter_cb = vmax_cb - (vmax_cb - vmin_cb) * 0.01
        if vmin_cb == vmax_cb:
            norm_cb = Normalize(vmin=vmin_cb, vmax=vmax_cb + 0.001)
        else:
            norm_cb = TwoSlopeNorm(vmin=vmin_cb, vcenter=vcenter_cb, vmax=vmax_cb)
        _create_draggable_colorbar(fig, cmap, norm_cb, label='FDR', label_fontsize=fdr_colorbar_fontsize, tick_fontsize=fdr_colorbar_fontsize)
    
    fig._bubble_size_lookup = size_lookup
    fig._bubble_size_legend_entries = legend_entries
    fig._bubble_size_legend_labelspacing = legend_labelspacing
    fig._bubble_size_legend_handleheight = legend_handleheight
    fig._bubble_axis_padding_fraction = getattr(ax, '_bubble_axis_padding_fraction', None)
    fig._pathway_filter_queries = pathway_queries
    fig._pathway_match_mode = str(pathway_match or 'contains').strip().lower()
    fig._matched_pathways = significant_pathways['Term'].astype(str).tolist()
    fig._target_pathways_include_nonsignificant = bool(pathway_queries and include_nonsignificant_targets)

    # Adjust layout to leave space for legend
    # Use looser layout to ensure all information is fully displayed
    plt.tight_layout(rect=[0.02, 0.02, 0.85, 0.98])
    
    # Save or return
    if output_path:
        plt.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
        print(f"Bubble plot saved to: {output_path}")
    
    return fig


# Default colors for multi-group bubble chart
DEFAULT_MULTI_COLORS = ['#F4B8C1', '#A8D0E6', '#B5D8A8', '#D0A8E6', '#F5D5A0',
                        '#A8E6CF', '#FFB7B2', '#B5EAD7', '#C7CEEA', '#E2F0CB']


def plot_multi_bubble(datasets, group_names=None, group_colors=None,
                      output_path=None, top_n=20, pvalue_threshold=0.05,
                      nes_threshold=0, custom_title=None, show_grid=True,
                      min_bubble_size=50, max_bubble_size=300, bubble_edge_width=0.5,
                      pathway_label_fontsize=7, title_fontsize=14, label_fontsize=12,
                      tick_fontsize=10, legend_fontsize=10, legend_bubble_size=40,
                      fdr_colorbar_fontsize=9, overlap_color='#C0C0C0',
                      pathway_filter=None, pathway_match='contains',
                      include_nonsignificant_targets=True):
    """
    绘制多组 GSEA 结果的同轴叠加气泡图

    Parameters:
    -----------
    datasets : list of DataFrame
        每个 DataFrame 包含 GSEA 结果（需要 Term, NES, FDR 列）
    group_names : list of str
        每组的名称标签
    group_colors : list of str
        每组的颜色（如 ['#F4B8C1', '#A8D0E6', '#B5D8A8', '#D0A8E6']）
    output_path : str
        输出图片路径，如果为 None 则不保存
    top_n : int
        显示的通路数量上限
    pvalue_threshold : float
        FDR 阈值，默认 0.05
    nes_threshold : float
        NES 绝对值阈值，默认 0
    custom_title : str
        自定义标题
    show_grid : bool
        是否显示网格
    min_bubble_size : int
        最小气泡大小
    max_bubble_size : int
        最大气泡大小
    bubble_edge_width : float
        气泡边框宽度
    pathway_label_fontsize : int
        通路标签字号
    title_fontsize : int
        标题字号
    label_fontsize : int
        轴标签字号
    tick_fontsize : int
        刻度字号
    legend_fontsize : int
        图例字号
    legend_bubble_size : int
        图例气泡大小
    fdr_colorbar_fontsize : int
        FDR 色条字号

    Returns:
    --------
    matplotlib.figure.Figure - 多组气泡图对象
    """
    if not datasets or all(d is None or d.empty for d in datasets):
        return None

    n_groups = len(datasets)
    pathway_queries = _parse_pathway_filter_queries(pathway_filter)

    # Default group names
    if group_names is None:
        group_names = [f'Group {i+1}' for i in range(n_groups)]

    # Default group colors
    if group_colors is None:
        group_colors = DEFAULT_MULTI_COLORS[:n_groups]
    # Extend colors if not enough
    while len(group_colors) < n_groups:
        group_colors.append(DEFAULT_MULTI_COLORS[len(group_colors) % len(DEFAULT_MULTI_COLORS)])

    # --- Step 1: Data preparation ---
    filtered_datasets = []
    all_pathways_nes = {}  # {pathway: [|NES| values across groups]}

    for idx, df in enumerate(datasets):
        if df is None or df.empty:
            filtered_datasets.append(None)
            continue

        # Check NES/Term columns
        if 'NES' not in df.columns or 'Term' not in df.columns:
            filtered_datasets.append(None)
            continue

        pathway_df = filter_pathway_rows(
            df,
            pathway_filter=pathway_queries,
            term_col='Term',
            match_mode=pathway_match,
        )
        if pathway_df.empty:
            filtered_datasets.append(None)
            continue

        # Get FDR column (support multiple column name formats)
        fdr_col = None
        for col_name in ['FDR q-val', 'FDR', 'fdr', 'FDR q-value']:
            if col_name in pathway_df.columns:
                fdr_col = col_name
                break

        if fdr_col is None:
            filtered_datasets.append(None)
            continue

        # Filter significant pathways
        if pathway_queries and include_nonsignificant_targets:
            threshold_mask = pd.Series(True, index=pathway_df.index, dtype=bool)
        else:
            threshold_mask = abs(pathway_df['NES']) > nes_threshold
            threshold_mask &= pathway_df[fdr_col] < pvalue_threshold
        sig = pathway_df[threshold_mask].copy()

        if sig.empty:
            filtered_datasets.append(None)
            continue

        # Store fdr_col name for later use
        sig.attrs['fdr_col'] = fdr_col
        filtered_datasets.append(sig)

        # Collect pathway |NES| values
        for _, row in sig.iterrows():
            term = row['Term']
            nes_abs = abs(row['NES'])
            if term not in all_pathways_nes:
                all_pathways_nes[term] = []
            all_pathways_nes[term].append(nes_abs)

    # Check if we have any valid data
    if not all_pathways_nes:
        return None

    # Select top_n pathways by average |NES|
    pathway_avg_nes = {p: sum(vals) / len(vals) for p, vals in all_pathways_nes.items()}
    sorted_pathways = sorted(pathway_avg_nes.keys(), key=lambda p: pathway_avg_nes[p], reverse=True)
    selected_pathways = sorted_pathways if pathway_queries else sorted_pathways[:top_n]

    # Reverse for plotting (highest at top)
    selected_pathways = list(reversed(selected_pathways))
    n_pathways = len(selected_pathways)

    if n_pathways == 0:
        return None

    # --- Step 2: Calculate gene counts across all datasets ---
    all_gene_counts = []
    for idx, sig in enumerate(filtered_datasets):
        if sig is None:
            continue
        for _, row in sig.iterrows():
            if row['Term'] not in selected_pathways:
                continue
            gene_count = 0
            # Try Genes or Lead_genes column
            for genes_col in ['Genes', 'Lead_genes', 'genes', 'lead_genes']:
                if genes_col in sig.columns:
                    gene_count = _bubble_gene_count(row.get(genes_col))
                    break
            if gene_count > 0:
                all_gene_counts.append(gene_count)

    has_gene_data = len(all_gene_counts) > 0

    size_lookup, legend_entries = _bubble_count_size_legend_spec(
        all_gene_counts if has_gene_data else [0],
        min_bubble_size=min_bubble_size,
        max_bubble_size=max_bubble_size,
    )

    def _get_bubble_size(gene_count):
        """Map gene count to bubble size based on tiers."""
        if not has_gene_data or gene_count == 0:
            return int((min_bubble_size + max_bubble_size) / 2)
        return size_lookup.get(int(gene_count), int((min_bubble_size + max_bubble_size) / 2))

    # --- Step 3: Create figure ---
    fig_height = max(6, n_pathways * 0.5)
    fig, ax = plt.subplots(figsize=(10, fig_height))

    plt.rcParams['font.family'] = 'Arial'
    plt.rcParams['font.size'] = pathway_label_fontsize

    # --- Step 4: Calculate dodge offsets ---
    dodge_width = 0.25  # Total width for dodge (keep small to stay near Y tick)
    if n_groups == 1:
        offsets = [0.0]
    else:
        offsets = np.linspace(-dodge_width / 2, dodge_width / 2, n_groups)

    # --- Step 5: Draw bubbles for each group ---
    pathway_to_y = {p: i for i, p in enumerate(selected_pathways)}
    plotted_nes_values = []
    plotted_y_values = []
    plotted_bubble_sizes = []

    # Add horizontal reference lines for visual alignment
    for y_pos in range(n_pathways):
        ax.axhline(y=y_pos, color='#E0E0E0', linestyle='-', linewidth=0.3, zorder=0)

    # Mark pathways shared by multiple groups with background highlight
    has_shared = False
    for j, pathway in enumerate(selected_pathways):
        groups_with_pathway = sum(1 for df in filtered_datasets if df is not None and pathway in df['Term'].values)
        if groups_with_pathway >= 2:
            alpha = min(0.1 + 0.05 * (groups_with_pathway - 1), 0.4)
            ax.axhspan(j - 0.4, j + 0.4, color=overlap_color, alpha=alpha, zorder=0)
            has_shared = True

    for grp_idx, sig in enumerate(filtered_datasets):
        if sig is None:
            continue

        for _, row in sig.iterrows():
            term = row['Term']
            if term not in pathway_to_y:
                continue

            y_base = pathway_to_y[term]
            y_pos = y_base + offsets[grp_idx]
            nes_val = row['NES']
            plotted_nes_values.append(nes_val)
            plotted_y_values.append(y_pos)

            # Calculate gene count for bubble size
            gene_count = 0
            for genes_col in ['Genes', 'Lead_genes', 'genes', 'lead_genes']:
                if genes_col in sig.columns:
                    gene_count = _bubble_gene_count(row.get(genes_col))
                    break

            bsize = _get_bubble_size(gene_count)
            plotted_bubble_sizes.append(bsize)

            ax.scatter(nes_val, y_pos, s=bsize, c=group_colors[grp_idx],
                       alpha=0.85, edgecolors='black', linewidth=bubble_edge_width, zorder=3,
                       clip_on=False)

    # --- Step 6: Axis settings ---
    pathway_labels = [_wrap_pathway_display_label(t, pathway_type='auto', max_chars=44) for t in selected_pathways]
    ax.set_yticks(range(n_pathways))
    ax.set_yticklabels(pathway_labels, fontsize=pathway_label_fontsize)

    _set_diverging_axis_extent(
        ax,
        plotted_nes_values,
        center_line_kwargs={'color': 'black', 'linestyle': '--', 'alpha': 0.4, 'linewidth': 0.8}
    )
    _pad_bubble_axes_for_marker_extent(ax, plotted_nes_values, plotted_y_values, plotted_bubble_sizes)

    ax.set_xlabel('Normalized Enrichment Score (NES)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel('Pathway', fontsize=label_fontsize, fontfamily='Arial')
    default_title = (
        f'Multi-Group Pathway Bubble Plot: {", ".join(pathway_queries)}'
        if pathway_queries else
        f'Multi-Group GSEA Bubble Chart (Top {n_pathways})'
    )
    ax.set_title(
        custom_title if custom_title else default_title,
        fontfamily='Arial', fontsize=title_fontsize, fontweight='bold'
    )

    ax.tick_params(axis='x', labelsize=tick_fontsize)
    ax.tick_params(axis='y', labelsize=pathway_label_fontsize)

    # Grid
    if show_grid:
        ax.grid(True, alpha=0.3, linestyle='-', linewidth=0.5, zorder=0)
    else:
        ax.grid(False)
    ax.set_axisbelow(True)

    # --- Step 7: Legends ---
    # Group legend (colored circles + group name)
    from matplotlib.patches import Patch
    group_handles = []
    for i in range(n_groups):
        if filtered_datasets[i] is not None:
            group_handles.append(Patch(facecolor=group_colors[i], edgecolor='black',
                                       linewidth=0.5, label=group_names[i]))

    # Bubble size legend
    size_handles = []
    size_labels = []
    if has_gene_data:
        for entry in legend_entries:
            size_handles.append(
                plt.scatter([], [], s=entry['size'], c='gray', alpha=0.8,
                            edgecolors='black', linewidth=bubble_edge_width)
            )
            size_labels.append(entry['label'])

    # Add shared/overlap legend entry
    if has_shared:
        group_handles.append(Patch(facecolor=overlap_color, edgecolor='#aaa',
                                   linewidth=0.5, alpha=0.3, label='Shared'))

    # Combine legends
    all_handles = group_handles + size_handles
    all_labels = [h.get_label() for h in group_handles] + size_labels
    legend_labelspacing = _bubble_size_legend_labelspacing(legend_entries, legend_fontsize)
    legend_handleheight = _bubble_size_legend_handleheight(legend_entries, legend_fontsize)

    if all_handles:
        legend = fig.legend(all_handles, all_labels, loc='center left',
                            bbox_to_anchor=(0.87, 0.5), fontsize=legend_fontsize,
                            labelspacing=legend_labelspacing, handleheight=legend_handleheight,
                            handletextpad=1.0, borderpad=max(1.0, legend_labelspacing * 0.55),
                            frameon=True, fancybox=True, shadow=False,
                            title='Legend')
        legend.get_frame().set_linewidth(1.0)
        legend.set_draggable(True)

    # --- Step 8: Layout and save ---
    fig._bubble_size_lookup = size_lookup
    fig._bubble_size_legend_entries = legend_entries
    fig._bubble_size_legend_labelspacing = legend_labelspacing
    fig._bubble_size_legend_handleheight = legend_handleheight
    fig._bubble_axis_padding_fraction = getattr(ax, '_bubble_axis_padding_fraction', None)
    fig._pathway_filter_queries = pathway_queries
    fig._pathway_match_mode = str(pathway_match or 'contains').strip().lower()
    fig._matched_pathways = list(reversed(selected_pathways))
    fig._target_pathways_include_nonsignificant = bool(pathway_queries and include_nonsignificant_targets)

    plt.tight_layout(rect=[0.02, 0.02, 0.85, 0.98])

    if output_path:
        plt.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
        print(f"Multi-group bubble plot saved to: {output_path}")

    return fig


KEGG_FUNCTIONAL_CATEGORY_COLORS = {
    'Metabolism': '#66C2A5',
    'Genetic Information Processing': '#8DA0CB',
    'Environmental Information Processing': '#FC8D62',
    'Cellular Processes': '#E78AC3',
    'Organismal Systems': '#A6D854',
    'Human Diseases': '#FFD92F',
    'Drug Development': '#E5C494',
    'Unclassified': '#B3B3B3',
}


def _clean_pathway_display_text(value):
    text = str(value or '').strip()
    text = re.sub(r'[_\s]+', ' ', text)
    text = re.sub(r'\s+', ' ', text)
    return text.strip(' -:;')


def _pathway_display_name(pathway, pathway_type='auto'):
    """Return a readable pathway name, falling back to the original ID when no name exists."""
    text = str(pathway or '').strip()
    if not text:
        return ''

    normalized_type = str(pathway_type or '').strip().lower()
    if normalized_type in ('', 'auto'):
        lower = text.lower()
        if lower.startswith(('bp:go:', 'cc:go:', 'mf:go:', 'bp_go', 'cc_go', 'mf_go', 'go:', 'go_')):
            normalized_type = 'go'
        elif re.match(r'^(?:kegg|path)[:_\s-]+', text, flags=re.IGNORECASE) or \
                re.match(r'^(?:map|hsa|mmu|rno|dre|ko)?\d{5}(?:[\s_:\-]|$)', text, flags=re.IGNORECASE):
            normalized_type = 'kegg'
    if normalized_type == 'go':
        candidate = re.sub(r'^(?:BP|CC|MF)[:_]+', '', text, flags=re.IGNORECASE).strip()
        name = re.sub(r'^(?:GO[:_]?)?\d{7}[\s_:\-]*', '', candidate, flags=re.IGNORECASE).strip()
        if name:
            return _clean_pathway_display_text(name)
        if re.match(r'^GO[_:](?!\d)', candidate, flags=re.IGNORECASE):
            candidate = re.sub(r'^GO[_:]+', '', candidate, flags=re.IGNORECASE).strip()
        return _clean_pathway_display_text(candidate or text)

    if normalized_type == 'kegg':
        candidate = re.sub(r'^(?:KEGG|path)[:_\s-]+', '', text, flags=re.IGNORECASE).strip()
        name = re.sub(r'^(?:map|hsa|mmu|rno|dre|ko)?\d{5}[\s_:\-]*', '', candidate, flags=re.IGNORECASE).strip()
        if name:
            return _clean_pathway_display_text(name)
        if candidate != text and not re.match(r'^(?:map|hsa|mmu|rno|dre|ko)?\d{5}$', candidate, flags=re.IGNORECASE):
            return _clean_pathway_display_text(candidate)
        return _clean_pathway_display_text(candidate or text)

    return _clean_pathway_display_text(text)


def _wrap_pathway_display_label(pathway, pathway_type='auto', max_chars=42):
    """Wrap a pathway/GO label without dropping words or adding ellipses."""
    label = _pathway_display_name(pathway, pathway_type)
    if not label:
        return ''
    max_chars = max(8, int(max_chars or 42))
    if len(label) <= max_chars:
        return label
    words = label.split()
    if not words:
        return label
    lines = []
    current = ''
    for word in words:
        candidate = word if not current else f'{current} {word}'
        if len(candidate) <= max_chars:
            current = candidate
            continue
        if current:
            lines.append(current)
        current = word
    if current:
        lines.append(current)
    return '\n'.join(lines)


def _pathway_label_line_count(label):
    """Count visual text lines for pathway tick labels."""
    return max(1, str(label or '').count('\n') + 1)


def _pathway_label_layout_units(labels):
    """Estimate vertical label demand, accounting for wrapped multi-line names."""
    units = 0.0
    for label in labels or []:
        line_count = _pathway_label_line_count(label)
        units += 1.0 + max(0, line_count - 1) * 0.62
    return max(units, 1.0)


def _pathway_panel_height_for_labels(labels, min_height=2.4):
    """Choose panel height from pathway label count and wrapped line count."""
    return max(float(min_height), 1.0 + _pathway_label_layout_units(labels) * 0.46)


def _go_classification_display_label(go_term):
    """Display GO classification labels on one readable line."""
    label = _pathway_display_name(go_term, pathway_type='go')
    return re.sub(r'\s+', ' ', str(label or '')).strip()


def _extract_kegg_numeric_code(pathway):
    match = re.search(r'(?<!\d)(\d{5})(?!\d)', str(pathway or ''))
    return int(match.group(1)) if match else None


def _kegg_pathway_functional_category(pathway):
    """Classify KEGG pathways into stable top-level functional groups."""
    text = str(pathway or '')
    lower = text.lower()
    code = _extract_kegg_numeric_code(text)

    if code is not None:
        if 0 <= code < 1300 or 9100 <= code < 9120:
            return 'Metabolism'
        if 3000 <= code < 3300 or 9120 <= code < 9130:
            return 'Genetic Information Processing'
        if 2000 <= code < 2100 or 4000 <= code < 4100 or 4300 <= code < 4500 or 9130 <= code < 9140:
            return 'Environmental Information Processing'
        if 4100 <= code < 4200 or 4500 <= code < 4600 or 4800 <= code < 4900 or 9140 <= code < 9150:
            return 'Cellular Processes'
        if 4200 <= code < 4300 or 4600 <= code < 4800 or 4900 <= code < 5000 or 9150 <= code < 9160:
            return 'Organismal Systems'
        if 5000 <= code < 5500 or 9160 <= code < 9170:
            return 'Human Diseases'
        if 7000 <= code < 7300:
            return 'Drug Development'

    keyword_groups = [
        ('Human Diseases', (
            'disease', 'cancer', 'carcinoma', 'infection', 'infectious', 'viral', 'bacterial',
            'diabetes', 'alzheimer', 'parkinson', 'huntington', 'addiction'
        )),
        ('Genetic Information Processing', (
            'ribosome', 'spliceosome', 'replication', 'repair', 'transcription', 'translation',
            'rna transport', 'protein export', 'proteasome'
        )),
        ('Environmental Information Processing', (
            'signaling', 'signal transduction', 'receptor', 'membrane transport', 'transporters',
            'abc transporters', 'phosphotransferase'
        )),
        ('Cellular Processes', (
            'cell cycle', 'apoptosis', 'autophagy', 'adhesion', 'cytoskeleton', 'phagosome',
            'endocytosis', 'lysosome', 'peroxisome', 'ferroptosis', 'necroptosis'
        )),
        ('Organismal Systems', (
            'immune', 'endocrine', 'nervous', 'cardiovascular', 'digestive', 'hormone',
            'muscle contraction', 'secretion', 'sensory', 'circadian'
        )),
        ('Metabolism', (
            'metabolism', 'biosynthesis', 'degradation', 'glycolysis', 'citrate cycle',
            'fatty acid', 'amino acid', 'nucleotide', 'carbohydrate', 'lipid metabolism',
            'energy metabolism', 'oxidative phosphorylation'
        )),
        ('Drug Development', ('drug', 'antifolate', 'antineoplastic')),
    ]
    for category, keywords in keyword_groups:
        if any(keyword in lower for keyword in keywords):
            return category
    return 'Unclassified'


def plot_pathway(gene_pathways_map, output_path=None, top_n=20, min_genes=2, pathway_type='auto', custom_title=None, show_grid=True,
                 bp_color='#F4B8C1', cc_color='#55aaff', mf_color='#8F85C2', pvalue_data=None, go_split=False, pv_min_color='#FF6B6B', pv_max_color='#6B9FFF', fdr_threshold=0.05,
                 bar_height=0.8, bar_edge_width=0.5, value_label_fontsize=9, pathway_label_fontsize=10, title_fontsize=14, label_fontsize=12, tick_fontsize=10, legend_fontsize=9, legend_width=None, fdr_colorbar_fontsize=9,
                 pathway_filter=None, pathway_match='contains'):
    """
    Plot Pathway Analysis Chart (Bar Chart)
    KEGG pathways: Show readable pathway names and color bars by top-level functional class
    GO pathways: Show readable pathway names directly on the left, colored by CC/BP/MF category
    
    Parameters:
    gene_pathways_map: dict - Gene to pathway mapping, format: {gene_symbol: [pathway_ids]}
    output_path: str - Output image path, if None, display image
    top_n: int - Number of top N pathways to display
    min_genes: int - Minimum number of genes
    pathway_type: str - Pathway type: 'kegg', 'go', or 'auto' (auto-detect)
    custom_title: str - Custom chart title
    show_grid: bool - Whether to show grid lines, default True
    pvalue_data: dict - Optional p-value/FDR data, format: {pathway_name: fdr_value}
    
    Returns:
    matplotlib.figure.Figure - Pathway chart object
    """
    pathway_queries = _parse_pathway_filter_queries(pathway_filter)
    gene_pathways_map = filter_gene_pathway_map(
        gene_pathways_map,
        pathway_filter=pathway_queries,
        match_mode=pathway_match,
    )
    if not gene_pathways_map:
        return None
    
    # Count genes in each pathway
    pathway_gene_count = {}
    for gene, pathways in gene_pathways_map.items():
        for pathway in pathways:
            if pathway not in pathway_gene_count:
                pathway_gene_count[pathway] = set()
            pathway_gene_count[pathway].add(gene)
    
    # Convert to DataFrame
    pathway_df = pd.DataFrame([
        {'pathway_id': pathway, 'gene_count': len(genes)}
        for pathway, genes in pathway_gene_count.items()
    ])
    
    # Explicitly selected pathways remain visible even when their gene count
    # is below the global minimum used for unfiltered overview plots.
    if not pathway_queries:
        pathway_df = pathway_df[pathway_df['gene_count'] >= min_genes]
    
    if pathway_df.empty:
        return None
    
    # Select top N pathways in visual top-to-bottom order.
    pathway_limit = len(pathway_df) if pathway_queries else top_n
    pathway_df = pathway_df.nlargest(pathway_limit, 'gene_count').sort_values('gene_count', ascending=False).reset_index(drop=True)
    
    # When pvalue_data exists, sort by p-value ascending so the smallest
    # p-value is first in the data and appears at the top after y-axis inversion.
    if pvalue_data:
        def _get_pval_for_sort(pathway_name):
            pathway_str = str(pathway_name)
            if pathway_str in pvalue_data:
                return pvalue_data[pathway_str]
            stripped = pathway_str.strip()
            if stripped in pvalue_data:
                return pvalue_data[stripped]
            for key, val in pvalue_data.items():
                if key.strip().lower() == stripped.lower():
                    return val
            return 999  # No match, sort to bottom
        
        pathway_df = pathway_df.copy()
        pathway_df['_pval_sort'] = pathway_df['pathway_id'].apply(lambda x: _get_pval_for_sort(str(x)))
        # Check if any pathway matched (not all 999)
        if (pathway_df['_pval_sort'] < 999).any():
            pathway_df = pathway_df.sort_values('_pval_sort', ascending=True).reset_index(drop=True)
            pathway_df = pathway_df.drop(columns=['_pval_sort'])
        else:
            pathway_df = pathway_df.drop(columns=['_pval_sort'])
    elif go_split and pathway_type == 'go':
        pass  # go_split sorting handled below after auto-detect
    
    # Auto-detect pathway type
    if pathway_type == 'auto':
        # Check if it contains GO pathways (GO:xxxxxxx or BP:GO:xxxxxxx format)
        sample_pathway = str(pathway_df['pathway_id'].iloc[0])
        if sample_pathway.startswith('GO:') or sample_pathway.startswith('GO_') or \
           sample_pathway[:3] in ('BP:', 'CC:', 'MF:', 'BP_', 'CC_', 'MF_'):
            pathway_type = 'go'
        else:
            pathway_type = 'kegg'
    
    # GO category colors and full names
    go_category_colors = {
        'BP': bp_color,    # Biological Process
        'CC': cc_color,    # Cellular Component
        'MF': mf_color,    # Molecular Function
        'Unknown': '#CCCCCC'  # Unknown category - gray
    }
    go_category_fullnames = {
        'BP': 'Biological Process',
        'CC': 'Cellular Component',
        'MF': 'Molecular Function'
    }
    
    def parse_go_category(pathway_id):
        """Parse GO pathway category"""
        pathway_str = str(pathway_id)
        # Format: "BP:GO:0006281" or "MF:GO:0003674"
        if pathway_str[:3] in ('BP:', 'CC:', 'MF:'):
            return pathway_str[:2], pathway_str[3:]  # category, rest_of_id
        # Format: "BP_GO:0006281"
        if pathway_str[:3] in ('BP_', 'CC_', 'MF_'):
            return pathway_str[:2], pathway_str[3:]
        # Format: "GO:0006281" (no category prefix)
        return 'Unknown', pathway_str
    
    # GO split: sort pathways by category (BP, CC, MF) when go_split=True
    if go_split and pathway_type == 'go':
        # Parse categories
        pathway_df = pathway_df.copy()
        category_order = {'BP': 0, 'CC': 1, 'MF': 2, 'Unknown': 3}
        pathway_df['_go_category'] = pathway_df['pathway_id'].apply(
            lambda x: parse_go_category(str(x))[0]
        )
        pathway_df['_cat_order'] = pathway_df['_go_category'].map(category_order).fillna(3)
        
        if pvalue_data:
            # When pvalue_data exists + go_split: group by GO category, sort within each group by FDR
            # Data order is visual top-to-bottom after y-axis inversion.
            def _get_pval_go(pathway_name):
                pathway_str = str(pathway_name)
                if pathway_str in pvalue_data:
                    return pvalue_data[pathway_str]
                stripped = pathway_str.strip()
                if stripped in pvalue_data:
                    return pvalue_data[stripped]
                for key, val in pvalue_data.items():
                    if key.strip().lower() == stripped.lower():
                        return val
                return 999
            pathway_df['_pval_sort'] = pathway_df['pathway_id'].apply(lambda x: _get_pval_go(str(x)))
            pathway_df = pathway_df.sort_values(['_cat_order', '_pval_sort'], ascending=[True, True]).reset_index(drop=True)
            pathway_df = pathway_df.drop(columns=['_pval_sort'])
        else:
            pathway_df = pathway_df.sort_values(['_cat_order', 'gene_count'], ascending=[True, False]).reset_index(drop=True)
    
    # Parse pathway labels shown on the left axis.
    pathway_labels = []  # Labels displayed on the left
    pathway_full_names = []  # Full readable labels for optional metadata/legends
    is_kegg = (pathway_type == 'kegg')
    
    for pathway in pathway_df['pathway_id']:
        pathway_str = str(pathway)
        pathway_labels.append(_wrap_pathway_display_label(pathway_str, pathway_type, max_chars=34))
        pathway_full_names.append(_pathway_display_name(pathway_str, pathway_type))
    
    # 创建更宽的图形以容纳左侧标签和右侧图例
    label_units = _pathway_label_layout_units(pathway_labels)
    fig_height = max(7.0, 2.8 + label_units * 0.34)
    fig, ax = plt.subplots(figsize=(12, fig_height))
    
    # 设置全局字体为Arial
    plt.rcParams['font.family'] = 'Arial'
    plt.rcParams['font.size'] = pathway_label_fontsize
    
    # 绘制水平条形图
    y_pos = range(len(pathway_df))
    kegg_categories = []
    go_categories = []
    
    # p-value 颜色映射逻辑
    _pvalue_color_applied = False
    if pvalue_data:
        from matplotlib.colors import Normalize
        
        # 辅助函数：模糊匹配通路名获取 p 值
        def _match_pvalue_pathway(pathway_name, pvalue_dict):
            pathway_str = str(pathway_name)
            if pathway_str in pvalue_dict:
                return pvalue_dict[pathway_str]
            stripped = pathway_str.strip()
            if stripped in pvalue_dict:
                return pvalue_dict[stripped]
            for key, val in pvalue_dict.items():
                if key.strip().lower() == stripped.lower():
                    return val
            return None
        
        # 收集所有匹配到的 p 值
        pathway_ids_list = pathway_df['pathway_id'].tolist()
        matched_pvalues = []
        pathway_pval_map = {}
        for pid in pathway_ids_list:
            pval = _match_pvalue_pathway(pid, pvalue_data)
            pathway_pval_map[str(pid)] = pval
            if pval is not None:
                matched_pvalues.append(pval)
        
        if matched_pvalues:
            _pvalue_color_applied = True
            from matplotlib.colors import LinearSegmentedColormap, to_rgb, TwoSlopeNorm
            min_rgb = to_rgb(pv_min_color)
            max_rgb = to_rgb(pv_max_color)
            mid_rgb = (1.0, 1.0, 1.0)
            cmap = LinearSegmentedColormap.from_list('pv_cmap', [min_rgb, mid_rgb, max_rgb])
            vmin_pw = min(matched_pvalues)
            vmax_pw = max(matched_pvalues)
            vcenter_pw = fdr_threshold
            if vcenter_pw <= vmin_pw:
                vcenter_pw = vmin_pw + (vmax_pw - vmin_pw) * 0.01
            if vcenter_pw >= vmax_pw:
                vcenter_pw = vmax_pw - (vmax_pw - vmin_pw) * 0.01
            if vmin_pw == vmax_pw:
                norm = Normalize(vmin=vmin_pw, vmax=vmax_pw + 0.001)
            else:
                norm = TwoSlopeNorm(vmin=vmin_pw, vcenter=vcenter_pw, vmax=vmax_pw)
            
            # 为每个条形计算颜色
            bar_colors = []
            for pid in pathway_ids_list:
                pval = pathway_pval_map[str(pid)]
                if pval is not None:
                    bar_colors.append(cmap(norm(pval)))
                else:
                    bar_colors.append('#CCCCCC')  # 无数据的用灰色
            
            bars = ax.barh(y_pos, pathway_df['gene_count'], color=bar_colors, alpha=0.9, edgecolor='white')
            
            # 添加 FDR draggable colorbar
            _create_draggable_colorbar(fig, cmap, norm, label='FDR', label_fontsize=fdr_colorbar_fontsize, tick_fontsize=fdr_colorbar_fontsize)
    
    if not _pvalue_color_applied:
        if is_kegg:
            kegg_categories = [_kegg_pathway_functional_category(pathway) for pathway in pathway_df['pathway_id']]
            bar_colors = [KEGG_FUNCTIONAL_CATEGORY_COLORS.get(category, KEGG_FUNCTIONAL_CATEGORY_COLORS['Unclassified']) for category in kegg_categories]
            bars = ax.barh(y_pos, pathway_df['gene_count'], color=bar_colors, alpha=0.9, edgecolor='white')
        else:
            go_categories = [parse_go_category(pathway)[0] for pathway in pathway_df['pathway_id']]
            bar_colors = [go_category_colors.get(category, go_category_colors['Unknown']) for category in go_categories]
            bars = ax.barh(y_pos, pathway_df['gene_count'], color=bar_colors, alpha=0.9, edgecolor='white')
    
    # 添加数值标签
    max_gene_count = float(pd.to_numeric(pathway_df['gene_count'], errors='coerce').max() or 1.0)
    value_offset = max(0.20, max_gene_count * 0.045)
    right_padding = max(0.75, max_gene_count * 0.22)
    ax.set_xlim(0, max_gene_count + right_padding)
    for i, (bar, count) in enumerate(zip(bars, pathway_df['gene_count'])):
        ax.text(
            float(count) + value_offset,
            bar.get_y() + bar.get_height() / 2,
            str(count),
            va='center',
            ha='left',
            fontsize=value_label_fontsize,
            fontfamily='Arial',
            clip_on=False,
        )
    
    # Set left labels
    ax.set_yticks(y_pos)
    ax.set_yticklabels(pathway_labels, fontsize=pathway_label_fontsize)
    for tick_label in ax.get_yticklabels():
        tick_label.set_linespacing(0.92)
    ax.tick_params(axis='y', pad=6)
    ax.invert_yaxis()
    ax.set_xlabel('Gene Count', fontsize=label_fontsize, fontfamily='Arial')
    _apply_integer_count_axis(ax, axis='x')
    ax.set_ylabel('Pathway', fontsize=label_fontsize, fontfamily='Arial')
    
    title_prefix = 'KEGG' if is_kegg else 'GO'
    if pvalue_data:
        title_suffix = 'by FDR'
    else:
        title_suffix = 'by Gene Count'
    ax.set_title(custom_title if custom_title else f'{title_prefix} Pathways - Top {len(pathway_df)} {title_suffix}', 
                fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    
    # 添加网格
    if show_grid:
        ax.grid(True, alpha=0.3, axis='x')
    else:
        ax.grid(False)
    ax.set_axisbelow(True)
    
    # GO split: add category separator lines and labels
    if go_split and pathway_type == 'go' and '_go_category' in pathway_df.columns:
        categories = pathway_df['_go_category'].tolist()
        # Find category boundaries and draw separators
        prev_cat = None
        cat_boundaries = []  # (start_idx, end_idx, category)
        seg_start = 0
        for i, cat in enumerate(categories):
            if prev_cat is not None and cat != prev_cat:
                cat_boundaries.append((seg_start, i - 1, prev_cat))
                seg_start = i
                ax.axhline(y=i - 0.5, color='gray', linestyle='--', linewidth=0.8, alpha=0.5)
            prev_cat = cat
        # Last segment
        if prev_cat is not None:
            cat_boundaries.append((seg_start, len(categories) - 1, prev_cat))
        
        # Add category labels on the right side
        from matplotlib.transforms import blended_transform_factory
        trans = blended_transform_factory(ax.transAxes, ax.transData)
        go_fullnames = {'BP': 'BP', 'CC': 'CC', 'MF': 'MF', 'Unknown': '?'}
        for seg_start_i, seg_end_i, seg_cat in cat_boundaries:
            mid_y = (seg_start_i + seg_end_i) / 2.0
            ax.text(1.01, mid_y, go_fullnames.get(seg_cat, seg_cat),
                    fontsize=10, fontweight='bold', va='center', ha='left',
                    color='#555555', transform=trans, clip_on=False)
    
    fig._pathway_display_labels = pathway_labels
    fig._pathway_label_layout_units = label_units
    fig._pathway_kegg_functional_categories = kegg_categories
    fig._pathway_go_categories = go_categories
    fig._pathway_count_order = 'largest_top'
    fig._pathway_filter_queries = pathway_queries
    fig._pathway_match_mode = str(pathway_match or 'contains').strip().lower()
    fig._matched_pathways = pathway_df['pathway_id'].astype(str).tolist()

    # KEGG pathways use a compact function-class legend; pathway names are shown on the y-axis.
    if is_kegg and not _pvalue_color_applied:
        unique_categories = []
        for category in kegg_categories:
            if category not in unique_categories:
                unique_categories.append(category)
        legend_handles = []
        for category in unique_categories:
            handle = plt.Rectangle(
                (0, 0),
                1,
                1,
                fc=KEGG_FUNCTIONAL_CATEGORY_COLORS.get(category, KEGG_FUNCTIONAL_CATEGORY_COLORS['Unclassified']),
                alpha=0.9,
                edgecolor='white'
            )
            legend_handles.append(handle)
        
        legend = ax.legend(legend_handles, unique_categories,
                           loc='center left', bbox_to_anchor=(1.02, 0.5),
                           fontsize=legend_fontsize, title='KEGG Function Class', title_fontsize=max(legend_fontsize, 10),
                           frameon=True, fancybox=True)
        legend.set_draggable(True)
        plt.tight_layout(rect=[0.05, 0.02, 0.78, 0.98])
    else:
        # GO or p-value color mode: no pathway legend needed
        plt.tight_layout(rect=[0.05, 0.05, 0.92, 0.92])
    
    # Save or return
    if output_path:
        plt.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
        print(f"Pathway plot saved to: {output_path}")
    
    return fig


def plot_ridge(pvalue_results, output_path=None, top_n=10, pvalue_threshold=0.05, log2fc_threshold=1.0, up_color='#F4B8C1', down_color='#A8D0E6', custom_title=None, show_grid=True, show_pvalue_color=False, pv_min_color='#FF6B6B', pv_max_color='#6B9FFF', fdr_threshold=0.05,
               ridge_height=4.0, ridge_line_width=1.0, fill_alpha=0.6, pathway_label_fontsize=7, title_fontsize=13, label_fontsize=12, tick_fontsize=10, legend_fontsize=9, fdr_colorbar_fontsize=9):
    """
    Plot Ridge Plot
    
    Parameters:
    pvalue_results: DataFrame - DataFrame containing pvalue, padj, log2fc columns
    output_path: str - Output image path, if None, display image
    top_n: int - Number of top N genes to display
    pvalue_threshold: float - p-value threshold, default 0.05
    log2fc_threshold: float - log2FC threshold, default 1.0
    up_color: str - Up-regulated gene color, default red
    down_color: str - Down-regulated gene color, default blue
    
    Returns:
    matplotlib.figure.Figure - Ridge plot object
    """
    if pvalue_results is None or pvalue_results.empty:
        return None
    
    # Check required columns
    required_columns = ['padj', 'log2fc']
    for col in required_columns:
        if col not in pvalue_results.columns:
            print(f"Ridge plot missing required column: {col}")
            return None
    
    # Create copy to avoid modifying original data
    df = pvalue_results.copy()
    
    # Handle invalid values
    df = df.dropna(subset=['padj', 'log2fc'])
    # Replace padj=0 with a very small value (padj=0 means extremely significant, not invalid)
    df.loc[df['padj'] == 0, 'padj'] = 1e-17
    df = df[np.isfinite(df['log2fc'])]  # Remove rows with infinite log2fc
    
    if df.empty:
        print("Ridge plot data is empty")
        return None
    
    # Calculate -log10(padj)
    df['-log10_padj'] = -np.log10(df['padj'].clip(lower=1e-300))
    
    # Categorize genes (using original log2fc values, not clipped)
    df['category'] = 'not_significant'
    
    # Up-regulated genes: padj < threshold and log2fc > threshold
    up_mask = (df['padj'] < pvalue_threshold) & (df['log2fc'] > log2fc_threshold)
    df.loc[up_mask, 'category'] = 'up_regulated'
    
    # Down-regulated genes: padj < threshold and log2fc < -threshold
    down_mask = (df['padj'] < pvalue_threshold) & (df['log2fc'] < -log2fc_threshold)
    df.loc[down_mask, 'category'] = 'down_regulated'
    
    # Add gene names (if exists)
    if 'geneid' in df.columns:
        df['gene_name'] = df['geneid']
    elif 'gene_name' in df.columns:
        df['gene_name'] = df['gene_name']
    else:
        df['gene_name'] = [f'Gene_{i}' for i in range(len(df))]
    
    # Balance both directions when they exist; otherwise keep the available side.
    if len(df) > top_n:
        up_df = df[df['log2fc'] > 0]
        down_df = df[df['log2fc'] < 0].copy()
        if not up_df.empty and not down_df.empty:
            up_genes = up_df.nlargest(top_n // 2, 'log2fc', keep='first')
            down_df['_abs_log2fc'] = down_df['log2fc'].abs()
            down_genes = down_df.nlargest(top_n - len(up_genes), '_abs_log2fc', keep='first').drop(columns=['_abs_log2fc'])
            df_selected = pd.concat([up_genes, down_genes]).sort_values('log2fc', ascending=True)
        else:
            df_abs = df.copy()
            df_abs['_abs_log2fc'] = df_abs['log2fc'].abs()
            df_selected = df_abs.nlargest(top_n, '_abs_log2fc', keep='first').drop(columns=['_abs_log2fc'])
            df_selected = df_selected.sort_values('log2fc', ascending=True)
    else:
        df_selected = df
    
    # When show_pvalue_color is enabled, sort by padj descending so that
    # most significant (smallest padj) ends up at TOP (last index in y_positions)
    if show_pvalue_color:
        padj_sort_col = None
        for col_name in ['padj', 'FDR q-val', 'FDR', 'fdr', 'FDR q-value', 'pvalue', 'pval']:
            if col_name in df_selected.columns:
                padj_sort_col = col_name
                break
        if padj_sort_col is not None:
            df_selected = df_selected.sort_values(by=padj_sort_col, ascending=False).reset_index(drop=True)
    
    # If no gene name column, use index
    if 'gene_name' not in df_selected.columns:
        df_selected['gene_name'] = [f'Gene_{i}' for i in df_selected.index]
    
    from scipy.stats import gaussian_kde
    
    # 设置随机种子确保可重复
    np.random.seed(42)
    
    # 创建图形 - 适合屏幕显示的比例
    fig, axes = plt.subplots(figsize=(10, 8))
    
    # 设置全局字体为Arial
    plt.rcParams['font.family'] = 'Arial'
    plt.rcParams['font.size'] = pathway_label_fontsize
    
    # 定义颜色
    if show_pvalue_color:
        print(f"[DEBUG] show_pvalue_color=True, columns={list(df.columns)}")
        cmap = _create_pvalue_cmap(pv_min_color, pv_max_color)
        # Get padj column for color mapping
        fdr_col = None
        for col_name in ['padj', 'FDR q-val', 'FDR', 'fdr', 'FDR q-value', 'pvalue', 'pval']:
            if col_name in df_selected.columns:
                fdr_col = col_name
                break
        if fdr_col is None:
            print(f"[WARNING] No FDR column found in data. Available columns: {list(df.columns)}")
            colors = {'not_significant': '#CCCCCC', 'up_regulated': up_color, 'down_regulated': down_color}
            use_pvalue_color = False
        else:
            fdr_vals = df_selected[fdr_col].values
            norm = _create_threshold_norm(fdr_vals, threshold=fdr_threshold, default_vmax=0.25)
            ridge_pvalue_colors = []
            for fdr in fdr_vals:
                try:
                    fdr = float(fdr)
                except (TypeError, ValueError):
                    fdr = None
                ridge_pvalue_colors.append(
                    cmap(norm(fdr)) if fdr is not None and np.isfinite(fdr) else '#CCCCCC'
                )
            use_pvalue_color = True
            colors = {'not_significant': '#CCCCCC', 'up_regulated': up_color, 'down_regulated': down_color}
    else:
        use_pvalue_color = False
        colors = {'not_significant': '#CCCCCC', 'up_regulated': up_color, 'down_regulated': down_color}
    
    # Ridge Plot 参数（类似 R ggridges 的 scale=5 效果）
    ridge_scale = ridge_height  # 控制密度曲线高度，越大越像山峰，越有重叠
    n_genes = len(df_selected)
    y_spacing = 1.0  # Y轴方向每个ridge的间距
    y_positions = np.arange(n_genes) * y_spacing
    
    # 绘制每个基因的密度曲线 ridge
    for i, (_, row) in enumerate(df_selected.iterrows()):
        gene_name = row['gene_name']
        log2fc = row['log2fc']
        category = row['category']
        if show_pvalue_color and use_pvalue_color:
            color = ridge_pvalue_colors[i]
        else:
            color = colors[category]
        y_base = y_positions[i]
        
        # 基于 log2fc 生成模拟分布数据（正态分布）
        spread = abs(log2fc) * 0.5 + 0.5  # 更宽的展幅，让山峰更宽更自然
        x_data = np.random.normal(loc=log2fc, scale=spread, size=500)
        
        # 计算 KDE 核密度估计
        try:
            kde = gaussian_kde(x_data, bw_method=0.5)
            x_range = np.linspace(x_data.min() - 1.0, x_data.max() + 1.0, 300)
            density = kde(x_range)
        except Exception:
            # 若 KDE 失败，退回到简单高斯曲线
            x_range = np.linspace(log2fc - 1.5, log2fc + 1.5, 200)
            density = np.exp(-0.5 * ((x_range - log2fc) / max(spread, 0.1)) ** 2)
        
        # 缩放密度高度
        max_density = density.max()
        if max_density > 0:
            density_scaled = density / max_density * ridge_scale
        else:
            density_scaled = density
        
        # 填充密度曲线区域（ggridges 风格）
        axes.fill_between(x_range, y_base, y_base + density_scaled,
                          color=color, alpha=fill_alpha, linewidth=0, zorder=2 + i)
        # 画轮廓线
        axes.plot(x_range, y_base + density_scaled,
                  color=color, linewidth=ridge_line_width, alpha=0.9, zorder=2 + i)
        # 基线
        axes.plot([x_range[0], x_range[-1]], [y_base, y_base],
                  color='#666666', linewidth=0.3, alpha=0.5, zorder=1)
    
    # 设置 Y 轴标签为基因名
    axes.set_yticks(y_positions)
    axes.set_yticklabels(df_selected['gene_name'].values, fontsize=8, fontfamily='Arial')
    
    # 设置标签和标题
    axes.set_xlabel('log2(Fold Change)', fontsize=label_fontsize, fontfamily='Arial')
    axes.set_ylabel('')  # 不需要 Y 轴标题，基因名已作为标签
    axes.set_title(custom_title if custom_title else f'Ridge Plot - Top {len(df_selected)} Genes',
                   fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    
    # 设置坐标范围
    axes.set_ylim(-0.5, y_positions[-1] + ridge_scale * 0.5 + 1.0 if n_genes > 0 else 1)
    
    # Set the diverging x-axis; draw the zero line only when both sides exist.
    _set_diverging_axis_extent(
        axes,
        df_selected['log2fc'],
        padding_fraction=0.30,
        minimum_padding=1.0,
        center_line_kwargs={'color': 'black', 'linestyle': '--', 'alpha': 0.6, 'linewidth': 1, 'zorder': 1}
    )
    
    # 添加图例（用 fill patch 表示密度区域）
    from matplotlib.patches import Patch
    if not (show_pvalue_color and use_pvalue_color):
        legend_elements = [
            Patch(facecolor=up_color, alpha=0.7, label='Up-regulated'),
            Patch(facecolor=down_color, alpha=0.7, label='Down-regulated'),
            Patch(facecolor='#CCCCCC', alpha=0.7, label='Not Significant'),
        ]
        legend = axes.legend(handles=legend_elements, loc='upper right', fontsize=8, framealpha=0.9)
        legend.set_draggable(True)
    
    # Add FDR draggable colorbar if show_pvalue_color is enabled
    if show_pvalue_color and use_pvalue_color:
        from matplotlib.colors import Normalize, LinearSegmentedColormap, to_rgb, TwoSlopeNorm
        min_rgb = to_rgb(pv_min_color)
        max_rgb = to_rgb(pv_max_color)
        mid_rgb = (1.0, 1.0, 1.0)
        cmap = LinearSegmentedColormap.from_list('pv_cmap', [min_rgb, mid_rgb, max_rgb])
        fdr_vals_cb = df_selected[fdr_col].values
        vmin_rcb = min(fdr_vals_cb) if len(fdr_vals_cb) > 0 else 0
        vmax_rcb = max(fdr_vals_cb) if len(fdr_vals_cb) > 0 else 0.25
        if vmax_rcb <= 0:
            vmax_rcb = 0.25
        vcenter_rcb = fdr_threshold
        if vcenter_rcb <= vmin_rcb:
            vcenter_rcb = vmin_rcb + (vmax_rcb - vmin_rcb) * 0.01
        if vcenter_rcb >= vmax_rcb:
            vcenter_rcb = vmax_rcb - (vmax_rcb - vmin_rcb) * 0.01
        if vmin_rcb == vmax_rcb:
            norm_cb = Normalize(vmin=vmin_rcb, vmax=vmax_rcb + 0.001)
        else:
            norm_cb = TwoSlopeNorm(vmin=vmin_rcb, vcenter=vcenter_rcb, vmax=vmax_rcb)
        _create_draggable_colorbar(fig, cmap, norm_cb, label='FDR', label_fontsize=fdr_colorbar_fontsize, tick_fontsize=fdr_colorbar_fontsize)
    
    # 添加网格（仅X轴）
    if show_grid:
        axes.grid(True, alpha=0.2, axis='x', zorder=0)
    else:
        axes.grid(False)
    
    # 使用tight_layout确保布局合理
    try:
        fig.tight_layout(pad=1.5)
    except Exception:
        fig.subplots_adjust(left=0.35, right=0.95, top=0.95, bottom=0.08)
    
    # Save or return
    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
        print(f"Ridge plot saved to: {output_path}")
    
    return fig


def plot_ridge_cluster_style(gsea_results, output_path=None, top_n=20, up_color='#F4B8C1', down_color='#A8D0E6', custom_title=None, show_grid=True, show_pvalue_color=False, pv_min_color='#FF6B6B', pv_max_color='#6B9FFF', fdr_threshold=0.05,
                             ridge_height=4.0, ridge_line_width=1.0, fill_alpha=0.6, pathway_label_fontsize=7, title_fontsize=13, label_fontsize=12, tick_fontsize=10, legend_fontsize=9, fdr_colorbar_fontsize=9,
                             pathway_filter=None, pathway_match='contains'):
    """
    Plot Ridgeline Plot - for GSEA results
    
    Parameters:
    gsea_results: DataFrame - GSEA analysis results, containing 'Term', 'NES', 'pval', 'FDR q-val' columns
    output_path: str - Output image path, if None, display image
    top_n: int - Number of top pathways to display
    up_color: str - Up-regulated pathway color, default red
    down_color: str - Down-regulated pathway color, default blue
    pathway_filter: str/list - Optional pathway names, for example ``cell cycle``
    pathway_match: str - ``contains`` (default) or ``exact``
    
    Returns:
    matplotlib.figure.Figure - Ridgeline plot object
    """
    if gsea_results is None or gsea_results.empty:
        return None
    
    # Check if required columns exist
    required_columns = ['Term', 'NES']
    for col in required_columns:
        if col not in gsea_results.columns:
            print(f"Ridgeline plot missing required column: {col}")
            return None
    
    pathway_queries = _parse_pathway_filter_queries(pathway_filter)
    gsea_results_copy = filter_pathway_rows(
        gsea_results,
        pathway_filter=pathway_queries,
        term_col='Term',
        match_mode=pathway_match,
    )
    if gsea_results_copy.empty:
        return None
    unmatched_pathway_queries = list(
        gsea_results_copy.attrs.get('unmatched_pathway_queries', [])
    )

    # Balance both NES directions when they exist; otherwise keep the available side.
    gsea_results_copy['abs_NES'] = abs(gsea_results_copy['NES'])

    up_candidates = gsea_results_copy[gsea_results_copy['NES'] > 0]
    down_candidates = gsea_results_copy[gsea_results_copy['NES'] < 0]
    if pathway_queries:
        top_pathways = gsea_results_copy.sort_values('NES', ascending=True)
    elif not up_candidates.empty and not down_candidates.empty:
        up_pathways = up_candidates.nlargest(top_n // 2, 'abs_NES', keep='first')
        down_pathways = down_candidates.nlargest(top_n - len(up_pathways), 'abs_NES', keep='first')
        top_pathways = pd.concat([down_pathways, up_pathways]).sort_values('NES', ascending=True)
    else:
        top_pathways = gsea_results_copy.nlargest(top_n, 'abs_NES', keep='first').sort_values('NES', ascending=True)
    
    # When show_pvalue_color is enabled, sort by FDR descending so that
    # smallest FDR ends up at the TOP (last index = top of y-axis)
    if show_pvalue_color:
        ridge_fdr_sort_col = None
        for col_name in ['FDR q-val', 'FDR', 'fdr', 'FDR q-value']:
            if col_name in top_pathways.columns:
                ridge_fdr_sort_col = col_name
                break
        if ridge_fdr_sort_col is not None:
            top_pathways = top_pathways.sort_values(by=ridge_fdr_sort_col, ascending=False).reset_index(drop=True)
    
    # If top_pathways has fewer than required, use all available pathways
    if len(top_pathways) < top_n:
        top_n = len(top_pathways)
    
    # Create figure - A4 paper size
    fig, ax = plt.subplots(figsize=(8.27, 11.69))
    
    # Set global font to Arial
    plt.rcParams['font.family'] = 'Arial'
    plt.rcParams['font.size'] = pathway_label_fontsize
    
    # Calculate y-axis positions
    y_positions = np.arange(len(top_pathways))
    
    # Define colors - based on NES values or FDR p-value coloring
    nes_values = top_pathways['NES'].values
    
    if show_pvalue_color:
        print(f"[DEBUG] show_pvalue_color=True, columns={list(top_pathways.columns)}")
        from matplotlib.colors import Normalize, LinearSegmentedColormap, to_rgb, TwoSlopeNorm
        min_rgb = to_rgb(pv_min_color)
        max_rgb = to_rgb(pv_max_color)
        mid_rgb = (1.0, 1.0, 1.0)
        cmap = LinearSegmentedColormap.from_list('pv_cmap', [min_rgb, mid_rgb, max_rgb])
        # Get FDR column
        ridge_fdr_col = None
        for col_name in ['FDR q-val', 'FDR', 'fdr', 'FDR q-value']:
            if col_name in top_pathways.columns:
                ridge_fdr_col = col_name
                break
        if ridge_fdr_col is not None:
            fdr_vals = top_pathways[ridge_fdr_col].values
            vmin_rd = min(fdr_vals) if len(fdr_vals) > 0 else 0
            vmax_rd = max(fdr_vals) if len(fdr_vals) > 0 else 0.25
            if vmax_rd <= 0:
                vmax_rd = 0.25
            vcenter_rd = fdr_threshold
            if vcenter_rd <= vmin_rd:
                vcenter_rd = vmin_rd + (vmax_rd - vmin_rd) * 0.01
            if vcenter_rd >= vmax_rd:
                vcenter_rd = vmax_rd - (vmax_rd - vmin_rd) * 0.01
            if vmin_rd == vmax_rd:
                norm = Normalize(vmin=vmin_rd, vmax=vmax_rd + 0.001)
            else:
                norm = TwoSlopeNorm(vmin=vmin_rd, vcenter=vcenter_rd, vmax=vmax_rd)
            colors = [cmap(norm(fdr)) for fdr in fdr_vals]
        else:
            print(f"[WARNING] No FDR column found in data. Available columns: {list(top_pathways.columns)}")
            colors = [up_color if val > 0 else down_color for val in nes_values]
    else:
        colors = []
        for val in nes_values:
            if val > 0:
                colors.append(up_color)  # Up-regulated pathways use user-selected color
            else:
                colors.append(down_color)  # Down-regulated pathways use user-selected color
    
    # Plot density curve for each pathway
    for i, (idx, row) in enumerate(top_pathways.iterrows()):
        pathway_name = row['Term']
        nes_value = row['NES']
        
        # Generate distribution data around NES value for each pathway
        # Use normal distribution to simulate density
        x_data = np.random.normal(loc=nes_value, scale=0.3, size=200)
        
        # Calculate kernel density estimate
        from scipy.stats import gaussian_kde
        kde = gaussian_kde(x_data)
        x_range = np.linspace(x_data.min(), x_data.max(), 200)
        density = kde(x_range)
        
        # Normalize density values
        density = (density - density.min()) / (density.max() - density.min()) if density.max() != density.min() else density
        
        # Scale density height
        density_scaled = density * 0.4  # Base height
        
        # Plot density curve
        color = colors[i]
        ax.fill_between(x_range, y_positions[i] + density_scaled, y_positions[i], color=color, alpha=fill_alpha)
    
    # Set y-axis labels - wrap long pathway names without hiding GO term text
    ax.set_yticks(y_positions)
    pathway_labels = [
        _wrap_pathway_display_label(name, pathway_type='auto', max_chars=44)
        for name in top_pathways['Term'].values
    ]
    ax.set_yticklabels(pathway_labels, fontsize=pathway_label_fontsize, fontfamily='Arial')
    
    # Set labels and title
    ax.set_xlabel('Normalized Enrichment Score (NES)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel('Pathways', fontsize=label_fontsize, fontfamily='Arial')
    default_title = (
        f'Pathway Ridge Plot: {", ".join(pathway_queries)}'
        if pathway_queries else
        f'Ridgeline Plot - Top {len(top_pathways)} Pathways'
    )
    ax.set_title(custom_title if custom_title else default_title, fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    
    # Add grid and set it below the data
    if show_grid:
        ax.grid(True, alpha=0.3, axis='x')
    else:
        ax.grid(False)
    ax.set_axisbelow(True)
    
    _set_diverging_axis_extent(
        ax,
        top_pathways['NES'],
        padding_fraction=0.30,
        minimum_padding=1.0,
        center_line_kwargs={'color': 'black', 'linestyle': '--', 'alpha': 0.4, 'linewidth': 0.8}
    )
    
    # Add legend, place outside the plot to avoid遮挡
    from matplotlib.patches import Patch
    if not show_pvalue_color:
        legend_elements = [
            Patch(facecolor=up_color, label='Up-regulated'),
            Patch(facecolor=down_color, label='Down-regulated')
        ]
        legend = ax.legend(handles=legend_elements, loc='upper left', bbox_to_anchor=(1, 1))
        legend.set_draggable(True)
    
    # Add FDR draggable legend if show_pvalue_color is enabled
    if show_pvalue_color:
        from matplotlib.colors import Normalize, LinearSegmentedColormap, to_rgb, TwoSlopeNorm
        min_rgb = to_rgb(pv_min_color)
        max_rgb = to_rgb(pv_max_color)
        mid_rgb = (1.0, 1.0, 1.0)
        cmap = LinearSegmentedColormap.from_list('pv_cmap', [min_rgb, mid_rgb, max_rgb])
        ridge_fdr_col2 = None
        for col_name in ['FDR q-val', 'FDR', 'fdr', 'FDR q-value']:
            if col_name in top_pathways.columns:
                ridge_fdr_col2 = col_name
                break
        if ridge_fdr_col2 is not None:
            fdr_vals2 = top_pathways[ridge_fdr_col2].values
            vmin_rd2 = min(fdr_vals2) if len(fdr_vals2) > 0 else 0
            vmax_rd2 = max(fdr_vals2) if len(fdr_vals2) > 0 else 0.25
            if vmax_rd2 <= 0:
                vmax_rd2 = 0.25
            vcenter_rd2 = fdr_threshold
            if vcenter_rd2 <= vmin_rd2:
                vcenter_rd2 = vmin_rd2 + (vmax_rd2 - vmin_rd2) * 0.01
            if vcenter_rd2 >= vmax_rd2:
                vcenter_rd2 = vmax_rd2 - (vmax_rd2 - vmin_rd2) * 0.01
            if vmin_rd2 == vmax_rd2:
                norm2 = Normalize(vmin=vmin_rd2, vmax=vmax_rd2 + 0.001)
            else:
                norm2 = TwoSlopeNorm(vmin=vmin_rd2, vcenter=vcenter_rd2, vmax=vmax_rd2)
            _create_draggable_colorbar(fig, cmap, norm2, label='FDR', label_fontsize=fdr_colorbar_fontsize, tick_fontsize=fdr_colorbar_fontsize)
    
    # 使用subplots_adjust确保左侧有足够空间显示通路名称
    fig.subplots_adjust(left=0.40, right=0.92, top=0.95, bottom=0.05)
    fig._pathway_filter_queries = pathway_queries
    fig._pathway_match_mode = str(pathway_match or 'contains').strip().lower()
    fig._matched_pathways = top_pathways['Term'].astype(str).tolist()
    fig._unmatched_pathway_queries = unmatched_pathway_queries
    
    # Save or return
    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
        print(f"Ridgeline plot saved to: {output_path}")
    
    return fig


def plot_multi_ridge_cluster_style(datasets, group_names=None, group_colors=None,
                                    output_path=None, top_n=20, pvalue_threshold=0.05,
                                    nes_threshold=0, custom_title=None, show_grid=True,
                                    ridge_height=0.7, ridge_line_width=1.5, fill_alpha=0.6,
                                    pathway_label_fontsize=9, title_fontsize=14,
                                    label_fontsize=12, tick_fontsize=10, legend_fontsize=10,
                                    fdr_colorbar_fontsize=9, overlap_color='#C0C0C0',
                                    pathway_filter=None, pathway_match='contains',
                                    include_nonsignificant_targets=True):
    """
    绘制多组 GSEA 结果的同轴叠加通路 Ridge Plot

    Parameters:
    -----------
    datasets : list of DataFrame
        每个 DataFrame 包含 GSEA 结果（需要 Term, NES, FDR 列）
    group_names : list of str
        每组名称
    group_colors : list of str
        每组颜色
    output_path : str
        输出图片路径，如果为 None 则不保存
    top_n : int
        显示的通路数量上限
    pvalue_threshold : float
        FDR 阈值，默认 0.05
    nes_threshold : float
        NES 绝对值阈值，默认 0
    custom_title : str
        自定义标题
    show_grid : bool
        是否显示网格

    Returns:
    --------
    matplotlib.figure.Figure - 多组通路 Ridge Plot 对象
    """
    if not datasets or all(d is None or d.empty for d in datasets):
        return None

    n_groups = len(datasets)
    pathway_queries = _parse_pathway_filter_queries(pathway_filter)

    # Default group names
    if group_names is None:
        group_names = [f'Group {i+1}' for i in range(n_groups)]

    # Default group colors
    if group_colors is None:
        group_colors = DEFAULT_MULTI_COLORS[:n_groups]
    while len(group_colors) < n_groups:
        group_colors.append(DEFAULT_MULTI_COLORS[len(group_colors) % len(DEFAULT_MULTI_COLORS)])

    # --- Step 1: Data preparation - filter and collect pathways ---
    filtered_datasets = []
    all_pathways_nes = {}  # {pathway: [|NES| values across groups]}

    for idx, df in enumerate(datasets):
        if df is None or df.empty:
            filtered_datasets.append(None)
            continue

        if 'NES' not in df.columns or 'Term' not in df.columns:
            filtered_datasets.append(None)
            continue

        pathway_df = filter_pathway_rows(
            df,
            pathway_filter=pathway_queries,
            term_col='Term',
            match_mode=pathway_match,
        )
        if pathway_df.empty:
            filtered_datasets.append(None)
            continue

        # Get FDR column
        fdr_col = None
        for col_name in ['FDR q-val', 'FDR', 'fdr', 'FDR q-value']:
            if col_name in pathway_df.columns:
                fdr_col = col_name
                break

        # Filter significant pathways
        sig = pathway_df.copy()
        if fdr_col is not None and not (pathway_queries and include_nonsignificant_targets):
            sig = sig[(sig[fdr_col] < pvalue_threshold)]
        if nes_threshold > 0 and not (pathway_queries and include_nonsignificant_targets):
            sig = sig[abs(sig['NES']) > nes_threshold]

        if sig.empty:
            filtered_datasets.append(None)
            continue

        filtered_datasets.append(sig)

        # Collect pathway |NES| values
        for _, row in sig.iterrows():
            term = row['Term']
            nes_abs = abs(row['NES'])
            if term not in all_pathways_nes:
                all_pathways_nes[term] = []
            all_pathways_nes[term].append(nes_abs)

    if not all_pathways_nes:
        return None

    # Select top_n pathways by average |NES|
    pathway_avg_nes = {p: sum(vals) / len(vals) for p, vals in all_pathways_nes.items()}
    sorted_pathways = sorted(pathway_avg_nes.keys(), key=lambda p: pathway_avg_nes[p], reverse=True)
    selected_pathways = sorted_pathways if pathway_queries else sorted_pathways[:top_n]

    # Reverse for plotting (highest avg|NES| at top)
    selected_pathways = list(reversed(selected_pathways))
    n_pathways = len(selected_pathways)

    if n_pathways == 0:
        return None

    # --- Step 2: Create figure ---
    fig_height = max(6, n_pathways * 0.55)
    fig, ax = plt.subplots(figsize=(10, fig_height))

    plt.rcParams['font.family'] = 'Arial'
    plt.rcParams['font.size'] = pathway_label_fontsize

    # --- Step 3: Calculate dodge offsets ---
    dodge_width = 0.25
    if n_groups == 1:
        offsets = [0.0]
    else:
        offsets = np.linspace(-dodge_width / 2, dodge_width / 2, n_groups)

    pathway_to_y = {p: i for i, p in enumerate(selected_pathways)}

    # Add horizontal reference lines
    for y_pos in range(n_pathways):
        ax.axhline(y=y_pos, color='#E0E0E0', linestyle='-', linewidth=0.3, zorder=0)

    # Mark pathways shared by multiple groups with background highlight
    has_shared = False
    for j, pathway in enumerate(selected_pathways):
        groups_with_pathway = sum(1 for df in filtered_datasets if df is not None and pathway in df['Term'].values)
        if groups_with_pathway >= 2:
            alpha = min(0.1 + 0.05 * (groups_with_pathway - 1), 0.4)
            ax.axhspan(j - 0.4, j + 0.4, color=overlap_color, alpha=alpha, zorder=0)
            has_shared = True

    # --- Step 4: Draw ridge curves for each group ---
    from scipy.stats import gaussian_kde
    np.random.seed(42)
    plotted_nes_values = []

    for grp_idx, sig in enumerate(filtered_datasets):
        if sig is None:
            continue

        color = group_colors[grp_idx]
        offset = offsets[grp_idx]

        for _, row in sig.iterrows():
            term = row['Term']
            if term not in pathway_to_y:
                continue

            y_base = pathway_to_y[term] + offset
            nes_value = row['NES']
            plotted_nes_values.append(nes_value)

            # Generate distribution data around NES value
            x_data = np.random.normal(loc=nes_value, scale=0.3, size=200)

            # Calculate kernel density estimate
            try:
                kde = gaussian_kde(x_data)
                x_range = np.linspace(x_data.min(), x_data.max(), 200)
                density = kde(x_range)
            except Exception:
                x_range = np.linspace(nes_value - 1.0, nes_value + 1.0, 200)
                density = np.exp(-0.5 * ((x_range - nes_value) / 0.3) ** 2)

            # Normalize density values
            if density.max() != density.min():
                density = (density - density.min()) / (density.max() - density.min())

            # Scale density height
            density_scaled = density * ridge_height

            # Plot filled ridge curve
            ax.fill_between(x_range, y_base + density_scaled, y_base,
                            color=color, alpha=fill_alpha, linewidth=0, zorder=2 + grp_idx)
            # Outline
            ax.plot(x_range, y_base + density_scaled,
                    color=color, linewidth=ridge_line_width, alpha=0.9, zorder=2 + grp_idx)

    # --- Step 5: Axis settings ---
    pathway_labels = [
        _wrap_pathway_display_label(name, pathway_type='auto', max_chars=44)
        for name in selected_pathways
    ]

    ax.set_yticks(range(n_pathways))
    ax.set_yticklabels(pathway_labels, fontsize=pathway_label_fontsize)

    _set_diverging_axis_extent(
        ax,
        plotted_nes_values,
        padding_fraction=0.30,
        minimum_padding=1.0,
        center_line_kwargs={'color': 'black', 'linestyle': '--', 'alpha': 0.4, 'linewidth': 0.8}
    )

    ax.set_xlabel('Normalized Enrichment Score (NES)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel('Pathway', fontsize=label_fontsize, fontfamily='Arial')
    default_title = (
        f'Multi-Group Pathway Ridge Plot: {", ".join(pathway_queries)}'
        if pathway_queries else
        f'Multi-Group Ridge Plot - Top {n_pathways} Pathways'
    )
    ax.set_title(
        custom_title if custom_title else default_title,
        fontfamily='Arial', fontsize=title_fontsize, fontweight='bold'
    )

    ax.tick_params(axis='x', labelsize=tick_fontsize)
    ax.tick_params(axis='y', labelsize=pathway_label_fontsize)

    # Grid
    if show_grid:
        ax.grid(True, alpha=0.3, linestyle='-', linewidth=0.5, axis='x', zorder=0)
    else:
        ax.grid(False)
    ax.set_axisbelow(True)

    # --- Step 6: Legend ---
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=group_colors[i], alpha=fill_alpha, label=group_names[i])
                       for i in range(n_groups)]
    if has_shared:
        legend_elements.append(Patch(facecolor=overlap_color, edgecolor='#aaa',
                                     linewidth=0.5, alpha=0.3, label='Shared'))
    legend = ax.legend(handles=legend_elements, loc='upper left', bbox_to_anchor=(1, 1),
                       fontsize=legend_fontsize)
    legend.set_draggable(True)

    # Adjust layout
    fig.subplots_adjust(left=0.35, right=0.88, top=0.95, bottom=0.06)
    fig._pathway_filter_queries = pathway_queries
    fig._pathway_match_mode = str(pathway_match or 'contains').strip().lower()
    fig._matched_pathways = list(selected_pathways)
    fig._target_pathways_include_nonsignificant = bool(pathway_queries and include_nonsignificant_targets)

    # Save or return
    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
        print(f"Multi-group Ridge Plot (pathway) saved to: {output_path}")

    return fig


def plot_multi_ridge(datasets, group_names=None, group_colors=None,
                     output_path=None, top_n=10, pvalue_threshold=0.05,
                     log2fc_threshold=1.0, custom_title=None, show_grid=True,
                     ridge_height=0.7, ridge_line_width=1.5, fill_alpha=0.6,
                     pathway_label_fontsize=9, title_fontsize=14,
                     label_fontsize=12, tick_fontsize=10, legend_fontsize=10,
                     overlap_color='#C0C0C0'):
    """
    绘制多组基因表达的同轴叠加 Ridge Plot

    Parameters:
    -----------
    datasets : list of DataFrame
        每个 DataFrame 包含 p 值结果（需要 gene_name/geneid, padj, log2fc 列）
    group_names : list of str
        每组名称
    group_colors : list of str
        每组颜色
    output_path : str
        输出图片路径，如果为 None 则不保存
    top_n : int
        显示的基因数量上限
    pvalue_threshold : float
        padj 阈值，默认 0.05
    log2fc_threshold : float
        |log2FC| 阈值，默认 1.0
    custom_title : str
        自定义标题
    show_grid : bool
        是否显示网格

    Returns:
    --------
    matplotlib.figure.Figure - 多组基因 Ridge Plot 对象
    """
    if not datasets or all(d is None or d.empty for d in datasets):
        return None

    n_groups = len(datasets)

    # Default group names
    if group_names is None:
        group_names = [f'Group {i+1}' for i in range(n_groups)]

    # Default group colors
    if group_colors is None:
        group_colors = DEFAULT_MULTI_COLORS[:n_groups]
    while len(group_colors) < n_groups:
        group_colors.append(DEFAULT_MULTI_COLORS[len(group_colors) % len(DEFAULT_MULTI_COLORS)])

    # --- Step 1: Data preparation - filter significant genes ---
    filtered_datasets = []
    all_genes_fc = {}  # {gene_name: [|log2fc| values across groups]}

    for idx, df in enumerate(datasets):
        if df is None or df.empty:
            filtered_datasets.append(None)
            continue

        # Check required columns
        if 'padj' not in df.columns or 'log2fc' not in df.columns:
            filtered_datasets.append(None)
            continue

        # Get gene name column
        if 'gene_name' in df.columns:
            gene_col = 'gene_name'
        elif 'geneid' in df.columns:
            gene_col = 'geneid'
        else:
            filtered_datasets.append(None)
            continue

        # Filter significant genes
        sig = df[
            (df['padj'] < pvalue_threshold) &
            (abs(df['log2fc']) > log2fc_threshold)
        ].copy()

        if sig.empty:
            filtered_datasets.append(None)
            continue

        sig['_gene_name'] = sig[gene_col]
        filtered_datasets.append(sig)

        # Collect gene |log2fc| values
        for _, row in sig.iterrows():
            gene = row['_gene_name']
            fc_abs = abs(row['log2fc'])
            if gene not in all_genes_fc:
                all_genes_fc[gene] = []
            all_genes_fc[gene].append(fc_abs)

    if not all_genes_fc:
        return None

    # Select top_n genes by average |log2fc|
    gene_avg_fc = {g: sum(vals) / len(vals) for g, vals in all_genes_fc.items()}
    sorted_genes = sorted(gene_avg_fc.keys(), key=lambda g: gene_avg_fc[g], reverse=True)
    selected_genes = sorted_genes[:top_n]

    # Reverse for plotting (highest avg|log2fc| at top)
    selected_genes = list(reversed(selected_genes))
    n_genes = len(selected_genes)

    if n_genes == 0:
        return None

    # --- Step 2: Create figure ---
    fig_height = max(6, n_genes * 0.6)
    fig, ax = plt.subplots(figsize=(10, fig_height))

    plt.rcParams['font.family'] = 'Arial'
    plt.rcParams['font.size'] = pathway_label_fontsize

    # --- Step 3: Calculate dodge offsets ---
    dodge_width = 0.25
    if n_groups == 1:
        offsets = [0.0]
    else:
        offsets = np.linspace(-dodge_width / 2, dodge_width / 2, n_groups)

    gene_to_y = {g: i for i, g in enumerate(selected_genes)}

    # Add horizontal reference lines
    for y_pos in range(n_genes):
        ax.axhline(y=y_pos, color='#E0E0E0', linestyle='-', linewidth=0.3, zorder=0)

    # Mark genes shared by multiple groups with background highlight
    has_shared = False
    for j, gene in enumerate(selected_genes):
        groups_with_gene = sum(1 for df in filtered_datasets if df is not None and gene in df['_gene_name'].values)
        if groups_with_gene >= 2:
            alpha = min(0.1 + 0.05 * (groups_with_gene - 1), 0.4)
            ax.axhspan(j - 0.4, j + 0.4, color=overlap_color, alpha=alpha, zorder=0)
            has_shared = True

    # --- Step 4: Draw ridge curves for each group ---
    from scipy.stats import gaussian_kde
    np.random.seed(42)
    plotted_log2fc_values = []

    for grp_idx, sig in enumerate(filtered_datasets):
        if sig is None:
            continue

        color = group_colors[grp_idx]
        offset = offsets[grp_idx]

        for _, row in sig.iterrows():
            gene = row['_gene_name']
            if gene not in gene_to_y:
                continue

            y_base = gene_to_y[gene] + offset
            log2fc = row['log2fc']
            plotted_log2fc_values.append(log2fc)

            # Generate distribution data around log2fc value
            spread = abs(log2fc) * 0.5 + 0.5
            x_data = np.random.normal(loc=log2fc, scale=spread, size=500)

            # Calculate KDE
            try:
                kde = gaussian_kde(x_data, bw_method=0.5)
                x_range = np.linspace(x_data.min() - 1.0, x_data.max() + 1.0, 300)
                density = kde(x_range)
            except Exception:
                x_range = np.linspace(log2fc - 1.5, log2fc + 1.5, 200)
                density = np.exp(-0.5 * ((x_range - log2fc) / max(spread, 0.1)) ** 2)

            # Scale density height
            max_density = density.max()
            if max_density > 0:
                density_scaled = density / max_density * ridge_height
            else:
                density_scaled = density

            # Plot filled ridge curve
            ax.fill_between(x_range, y_base, y_base + density_scaled,
                            color=color, alpha=fill_alpha, linewidth=0, zorder=2 + grp_idx)
            # Outline
            ax.plot(x_range, y_base + density_scaled,
                    color=color, linewidth=ridge_line_width, alpha=0.9, zorder=2 + grp_idx)

    # --- Step 5: Axis settings ---
    ax.set_yticks(range(n_genes))
    ax.set_yticklabels(selected_genes, fontsize=pathway_label_fontsize)

    _set_diverging_axis_extent(
        ax,
        plotted_log2fc_values,
        padding_fraction=0.30,
        minimum_padding=1.0,
        center_line_kwargs={'color': 'black', 'linestyle': '--', 'alpha': 0.6, 'linewidth': 1, 'zorder': 1}
    )

    ax.set_xlabel('log2(Fold Change)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel('', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_title(
        custom_title if custom_title else f'Multi-Group Ridge Plot - Top {n_genes} Genes',
        fontfamily='Arial', fontsize=title_fontsize, fontweight='bold'
    )

    ax.tick_params(axis='x', labelsize=tick_fontsize)
    ax.tick_params(axis='y', labelsize=pathway_label_fontsize)

    # Grid
    if show_grid:
        ax.grid(True, alpha=0.2, axis='x', zorder=0)
    else:
        ax.grid(False)
    ax.set_axisbelow(True)

    # --- Step 6: Legend ---
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=group_colors[i], alpha=fill_alpha, label=group_names[i])
                       for i in range(n_groups)]
    if has_shared:
        legend_elements.append(Patch(facecolor=overlap_color, edgecolor='#aaa',
                                     linewidth=0.5, alpha=0.3, label='Shared'))
    legend = ax.legend(handles=legend_elements, loc='upper right', fontsize=legend_fontsize,
                       framealpha=0.9)
    legend.set_draggable(True)

    # Adjust layout
    try:
        fig.tight_layout(pad=1.5)
    except Exception:
        fig.subplots_adjust(left=0.25, right=0.95, top=0.95, bottom=0.08)

    # Save or return
    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
        print(f"Multi-group Ridge Plot (gene) saved to: {output_path}")

    return fig


def _gsea_pathway_count_from_row(row):
    """Extract a pathway gene count from common GSEA result columns."""
    for column in ('count', 'Count', 'gene_count', 'Gene Count', 'Gene count', 'matched_size', 'set_size', 'size'):
        try:
            value = row.get(column)
        except Exception:
            value = None
        if value is None or pd.isna(value):
            continue
        try:
            count = int(round(float(value)))
        except (TypeError, ValueError):
            continue
        if count > 0:
            return count

    try:
        tag_value = row.get('Tag %')
    except Exception:
        tag_value = None
    if tag_value is not None and not pd.isna(tag_value):
        tag_match = re.match(r'\s*(\d+)\s*/', str(tag_value))
        if tag_match:
            return int(tag_match.group(1))

    for column in ('Lead_genes', 'lead_genes', 'Leading edge genes', 'genes', 'Genes'):
        try:
            value = row.get(column)
        except Exception:
            value = None
        if value is None or pd.isna(value):
            continue
        genes = [gene.strip() for gene in re.split(r'[;,|]\s*', str(value)) if gene.strip()]
        if genes:
            return len(genes)
    return None


def _add_up_down_count_labels(ax, y_pos, up_values, down_values,
                              up_labels=None, down_labels=None,
                              fontsize=9, fontfamily='Arial'):
    """Place count labels at the ends of right-side up bars and left-side down bars."""
    up_values = np.asarray(up_values, dtype=float)
    down_values = np.asarray(down_values, dtype=float)
    max_value = max(
        float(np.nanmax(np.abs(up_values))) if up_values.size else 0.0,
        float(np.nanmax(np.abs(down_values))) if down_values.size else 0.0,
        1.0,
    )
    x_left, x_right = ax.get_xlim()
    x_span = max(abs(x_right - x_left), max_value * 2.0, 1.0)
    label_offset = max(0.10, max_value * 0.035)
    label_edge_margin = max(0.28, x_span * 0.12)
    left_label_limit = min(x_left, x_right) + label_edge_margin
    right_label_limit = max(x_left, x_right) - label_edge_margin
    up_labels = list(up_labels) if up_labels is not None else [str(int(round(v))) if v > 0 else '' for v in up_values]
    down_labels = list(down_labels) if down_labels is not None else [str(int(round(v))) if v > 0 else '' for v in down_values]

    count_texts = []
    for idx, y in enumerate(y_pos):
        up_value = float(up_values[idx]) if idx < len(up_values) else 0.0
        down_value = float(down_values[idx]) if idx < len(down_values) else 0.0
        up_label = str(up_labels[idx]) if idx < len(up_labels) and up_labels[idx] not in (None, '') else ''
        down_label = str(down_labels[idx]) if idx < len(down_labels) and down_labels[idx] not in (None, '') else ''
        if up_value > 0 and up_label:
            up_x = min(up_value + label_offset, right_label_limit)
            up_ha = 'right' if up_x >= right_label_limit else 'left'
            count_texts.append(ax.text(up_x, y, up_label,
                                       va='center', ha=up_ha, fontsize=fontsize,
                                       fontfamily=fontfamily, clip_on=True, zorder=5))
        if down_value > 0 and down_label:
            down_x = max(-down_value - label_offset, left_label_limit)
            down_ha = 'left' if down_x <= left_label_limit else 'right'
            count_texts.append(ax.text(down_x, y, down_label,
                                       va='center', ha=down_ha, fontsize=fontsize,
                                       fontfamily=fontfamily, clip_on=True, zorder=5))
    return count_texts


def plot_pathway_up_down(gene_pathways_map=None, pvalue_results=None, output_path=None, top_n=20, up_color='#F4B8C1', down_color='#A8D0E6', custom_title=None, show_grid=True, pvalue_data=None, pv_min_color='#FF6B6B', pv_max_color='#6B9FFF', fdr_threshold=0.05,
                         gsea_results=None,
                         bar_height=0.8, center_line_width=1.0, bar_edge_width=0.5, pathway_label_fontsize=10, title_fontsize=14, label_fontsize=12, tick_fontsize=10, legend_fontsize=9, fdr_colorbar_fontsize=9,
                         pathway_filter=None, pathway_match='contains'):
    """
    Plot Symmetric Up-Down Pathway Chart, up-regulated on the right side of the central axis, down-regulated on the left
    
    Parameters:
    gene_pathways_map: dict - Gene to pathway mapping, format: {gene_symbol: [pathway_ids]}, from GMT file on gene list query page
    pvalue_results: DataFrame - p-value analysis results, containing 'gene_name' and 'log2fc' columns, from original data analysis page
    gsea_results: DataFrame - GSEA result table containing 'Term' and 'NES' columns
    output_path: str - Output image path, if None, display image
    top_n: int - Number of top pathways to display
    up_color: str - Up-regulated pathway color, default red
    down_color: str - Down-regulated pathway color, default blue
    pvalue_data: dict - Optional p-value/FDR data, format: {pathway_name: fdr_value}
    
    Returns:
    matplotlib.figure.Figure - Symmetric up-down pathway chart object
    """
    score_label = 'Regulation Score (Up-regulated Genes - Down-regulated Genes)'
    default_title = 'Symmetric Up-Down Pathway Regulation'
    gsea_source = gsea_results
    count_only_source = False
    pathway_queries = _parse_pathway_filter_queries(pathway_filter)

    if gsea_source is not None:
        gsea_source = filter_pathway_rows(
            gsea_source,
            pathway_filter=pathway_queries,
            term_col='Term',
            match_mode=pathway_match,
        )
        if gsea_source.empty or 'Term' not in gsea_source.columns or 'NES' not in gsea_source.columns:
            return None

        pathway_data = []
        inferred_pvalue_data = {}
        fdr_candidates = ['FDR q-val', 'FDR q-value', 'FDR', 'fdr', 'padj', 'p.adjust', 'pvalue', 'p-value', 'P-value']
        fdr_col = next((col for col in fdr_candidates if col in gsea_source.columns), None)
        for _, row in gsea_source.iterrows():
            try:
                nes = float(row['NES'])
            except (TypeError, ValueError):
                continue
            if not np.isfinite(nes):
                continue
            pathway = str(row['Term']).strip()
            if not pathway:
                continue
            pathway_row = {'pathway': pathway, 'regulation_score': nes}
            count_value = _gsea_pathway_count_from_row(row)
            if count_value is not None:
                pathway_row['display_count'] = count_value
            pathway_data.append(pathway_row)
            if fdr_col and pvalue_data is None:
                try:
                    fdr_value = float(row[fdr_col])
                except (TypeError, ValueError):
                    continue
                if np.isfinite(fdr_value):
                    inferred_pvalue_data[pathway] = fdr_value

        if not pathway_data:
            return None

        if pvalue_data is None and inferred_pvalue_data:
            pvalue_data = inferred_pvalue_data
        pathway_df = pd.DataFrame(pathway_data)
        score_label = 'Normalized Enrichment Score (NES)'
        default_title = 'Up-Down Pathway Chart - GSEA NES'
    else:
        gene_pathways_map = filter_gene_pathway_map(
            gene_pathways_map,
            pathway_filter=pathway_queries,
            match_mode=pathway_match,
        )
        if not gene_pathways_map:
            return None

        # Count up-regulated and down-regulated genes in each pathway
        pathway_regulation = {}

        # If p-value results are provided, use log2fc to determine gene regulation direction
        if pvalue_results is not None and not pvalue_results.empty and 'gene_name' in pvalue_results.columns and 'log2fc' in pvalue_results.columns:
            # Create gene log2fc mapping
            gene_log2fc_map = {}
            for _, row in pvalue_results.iterrows():
                gene_name = row['gene_name']
                log2fc = row['log2fc']
                gene_log2fc_map[gene_name] = log2fc

            # Count up-regulated and down-regulated genes in each pathway
            for gene, pathways in gene_pathways_map.items():
                if gene in gene_log2fc_map:
                    try:
                        log2fc = float(gene_log2fc_map[gene])
                    except (TypeError, ValueError):
                        continue
                    if log2fc > 0:
                        regulation = 'up'
                    elif log2fc < 0:
                        regulation = 'down'
                    else:
                        continue
                    for pathway in pathways:
                        if pathway not in pathway_regulation:
                            pathway_regulation[pathway] = {'up': 0, 'down': 0}
                        pathway_regulation[pathway][regulation] += 1
        else:
            # If no p-value results, count total genes in each pathway
            count_only_source = True
            for gene, pathways in gene_pathways_map.items():
                for pathway in pathways:
                    if pathway not in pathway_regulation:
                        pathway_regulation[pathway] = {'up': 0, 'down': 0, 'total': 0}
                    pathway_regulation[pathway]['total'] += 1

        # Create DataFrame for plotting
        pathway_data = []
        for pathway, counts in pathway_regulation.items():
            if 'total' in counts:
                # If no log2fc information, use total gene count as indicator
                total_genes = counts['total']
                pathway_data.append({'pathway': pathway, 'regulation_score': total_genes, 'display_count': total_genes})
            else:
                # If log2fc information is available, use up-down difference as indicator
                up_count = counts['up']
                down_count = counts['down']
                regulation_score = up_count - down_count  # Positive value means more up-regulated genes, negative means more down-regulated genes
                pathway_data.append({'pathway': pathway, 'regulation_score': regulation_score, 'up_count': up_count, 'down_count': down_count, 'display_count': up_count + down_count})

        if not pathway_data:
            return None

        pathway_df = pd.DataFrame(pathway_data)
        if 'up_count' in pathway_df.columns and 'down_count' in pathway_df.columns:
            score_label = 'Gene Count'
            default_title = 'Up-Down Pathway Chart - Regulated Gene Counts'
    
    count_source_mode = 'up_count' in pathway_df.columns and 'down_count' in pathway_df.columns
    total_count_mode = count_only_source and 'display_count' in pathway_df.columns
    count_ranked_mode = count_source_mode or total_count_mode
    if pathway_queries:
        if count_source_mode:
            pathway_df['abs_score'] = (
                pd.to_numeric(pathway_df['up_count'], errors='coerce').fillna(0) +
                pd.to_numeric(pathway_df['down_count'], errors='coerce').fillna(0)
            )
        else:
            pathway_df['abs_score'] = abs(pathway_df['regulation_score'])
        top_pathways_df = pathway_df.sort_values(
            ['abs_score', 'regulation_score'], ascending=[False, False]
        ).reset_index(drop=True)
    elif count_source_mode:
        pathway_df['abs_score'] = (
            pd.to_numeric(pathway_df['up_count'], errors='coerce').fillna(0) +
            pd.to_numeric(pathway_df['down_count'], errors='coerce').fillna(0)
        )
        top_pathways_df = (
            pathway_df
            .nlargest(top_n, 'abs_score', keep='first')
            .sort_values(['abs_score', 'regulation_score'], ascending=[False, False])
            .reset_index(drop=True)
        )
    else:
        # Balance both directions when they exist; otherwise keep the available side.
        pathway_df['abs_score'] = abs(pathway_df['regulation_score'])
        if total_count_mode:
            top_pathways_df = (
                pathway_df
                .nlargest(top_n, 'abs_score', keep='first')
                .sort_values(['abs_score', 'regulation_score'], ascending=[False, False])
                .reset_index(drop=True)
            )
        else:
            up_candidates = pathway_df[pathway_df['regulation_score'] > 0]
            down_candidates = pathway_df[pathway_df['regulation_score'] < 0]
            if not up_candidates.empty and not down_candidates.empty:
                up_pathways = up_candidates.nlargest(top_n // 2, 'abs_score', keep='first')
                down_pathways = down_candidates.nlargest(top_n - len(up_pathways), 'abs_score', keep='first')
                top_pathways_df = pd.concat([up_pathways, down_pathways]).sort_values('regulation_score', ascending=False).reset_index(drop=True)
            else:
                top_pathways_df = pathway_df.nlargest(top_n, 'abs_score', keep='first').sort_values('regulation_score', ascending=False).reset_index(drop=True)
    
    # When pvalue_data exists, sort by p-value ascending so the smallest
    # p-value is first in the data and appears at the top after y-axis inversion.
    if pvalue_data:
        def _get_pval_updown_sort(pathway_name):
            pathway_str = str(pathway_name)
            if pathway_str in pvalue_data:
                return pvalue_data[pathway_str]
            stripped = pathway_str.strip()
            if stripped in pvalue_data:
                return pvalue_data[stripped]
            for key, val in pvalue_data.items():
                if key.strip().lower() == stripped.lower():
                    return val
            return 999  # No match, sort to bottom
        
        top_pathways_df = top_pathways_df.copy()
        top_pathways_df['_pval_sort'] = top_pathways_df['pathway'].apply(lambda x: _get_pval_updown_sort(str(x)))
        if (top_pathways_df['_pval_sort'] < 999).any():
            top_pathways_df = top_pathways_df.sort_values('_pval_sort', ascending=True).reset_index(drop=True)
        top_pathways_df = top_pathways_df.drop(columns=['_pval_sort'])
    
    if top_pathways_df.empty:
        return None
    
    # Create a wider portrait figure so long pathway labels and count labels both fit.
    fig, ax = plt.subplots(figsize=(10.8, 11.69))
    
    # Set global font to Arial
    plt.rcParams['font.family'] = 'Arial'
    plt.rcParams['font.size'] = pathway_label_fontsize
    
    y_pos = np.arange(len(top_pathways_df))
    height = 0.35  # Width of each bar
    
    # Get regulation score values
    regulation_scores = top_pathways_df['regulation_score'].values
    count_mode = 'up_count' in top_pathways_df.columns and 'down_count' in top_pathways_df.columns
    if count_mode:
        score_label = 'Gene Count'
        up_bar_values = pd.to_numeric(top_pathways_df['up_count'], errors='coerce').fillna(0).to_numpy(dtype=float)
        down_bar_values = pd.to_numeric(top_pathways_df['down_count'], errors='coerce').fillna(0).to_numpy(dtype=float)
        up_count_labels = [str(int(round(value))) if value > 0 else '' for value in up_bar_values]
        down_count_labels = [str(int(round(value))) if value > 0 else '' for value in down_bar_values]
        extent_values = np.concatenate([up_bar_values, -down_bar_values])
    else:
        up_bar_values = np.where(regulation_scores > 0, np.abs(regulation_scores), 0.0).astype(float)
        down_bar_values = np.where(regulation_scores < 0, np.abs(regulation_scores), 0.0).astype(float)
        if 'display_count' in top_pathways_df.columns:
            display_counts = pd.to_numeric(top_pathways_df['display_count'], errors='coerce')
            up_count_labels = [
                str(int(round(count))) if up_bar_values[idx] > 0 and pd.notna(count) else ''
                for idx, count in enumerate(display_counts)
            ]
            down_count_labels = [
                str(int(round(count))) if down_bar_values[idx] > 0 and pd.notna(count) else ''
                for idx, count in enumerate(display_counts)
            ]
        else:
            up_count_labels = [''] * len(up_bar_values)
            down_count_labels = [''] * len(down_bar_values)
        extent_values = regulation_scores
    
    # Plot up-regulated pathways (positive regulation scores, right side) and down-regulated pathways (negative regulation scores, left side)
    positive_mask = regulation_scores > 0
    negative_mask = regulation_scores < 0
    zero_mask = regulation_scores == 0
    
    # p-value 颜色映射逻辑
    _pvalue_color_applied = False
    if pvalue_data:
        from matplotlib.colors import Normalize
        
        # 辅助函数：模糊匹配通路名获取 p 值
        def _match_pvalue_updown(pathway_name, pvalue_dict):
            pathway_str = str(pathway_name)
            if pathway_str in pvalue_dict:
                return pvalue_dict[pathway_str]
            stripped = pathway_str.strip()
            if stripped in pvalue_dict:
                return pvalue_dict[stripped]
            for key, val in pvalue_dict.items():
                if key.strip().lower() == stripped.lower():
                    return val
            return None
        
        # 收集所有匹配到的 p 值
        pathways_list = top_pathways_df['pathway'].tolist()
        matched_pvalues = []
        pathway_pval_map = {}
        for pname in pathways_list:
            pval = _match_pvalue_updown(pname, pvalue_data)
            pathway_pval_map[str(pname)] = pval
            if pval is not None:
                matched_pvalues.append(pval)
        
        if matched_pvalues:
            _pvalue_color_applied = True
            from matplotlib.colors import LinearSegmentedColormap, to_rgb, TwoSlopeNorm
            min_rgb = to_rgb(pv_min_color)
            max_rgb = to_rgb(pv_max_color)
            mid_rgb = (1.0, 1.0, 1.0)
            cmap = LinearSegmentedColormap.from_list('pv_cmap', [min_rgb, mid_rgb, max_rgb])
            vmin_ud = min(matched_pvalues)
            vmax_ud = max(matched_pvalues)
            vcenter_ud = fdr_threshold
            if vcenter_ud <= vmin_ud:
                vcenter_ud = vmin_ud + (vmax_ud - vmin_ud) * 0.01
            if vcenter_ud >= vmax_ud:
                vcenter_ud = vmax_ud - (vmax_ud - vmin_ud) * 0.01
            if vmin_ud == vmax_ud:
                norm = Normalize(vmin=vmin_ud, vmax=vmax_ud + 0.001)
            else:
                norm = TwoSlopeNorm(vmin=vmin_ud, vcenter=vcenter_ud, vmax=vmax_ud)
            
            # 为每个条形计算颜色
            bar_colors = []
            for pname in pathways_list:
                pval = pathway_pval_map[str(pname)]
                if pval is not None:
                    bar_colors.append(cmap(norm(pval)))
                else:
                    bar_colors.append('#CCCCCC')  # 无数据的用灰色
            
            if count_mode:
                ax.barh(y_pos, -down_bar_values, height, color=bar_colors, alpha=0.8)
                ax.barh(y_pos, up_bar_values, height, color=bar_colors, alpha=0.8)
            else:
                # 统一用 colormap 颜色绘制所有条形
                ax.barh(y_pos, regulation_scores, height, color=bar_colors, alpha=0.8)
            
            # 添加 FDR draggable colorbar
            _create_draggable_colorbar(fig, cmap, norm, label='FDR', label_fontsize=fdr_colorbar_fontsize, tick_fontsize=fdr_colorbar_fontsize)
    
    if not _pvalue_color_applied:
        # 默认行为：上调/下调用不同颜色
        if count_mode:
            ax.barh(y_pos, up_bar_values, height, label='Up-regulated', color=up_color, alpha=0.8)
            ax.barh(y_pos, -down_bar_values, height, label='Down-regulated', color=down_color, alpha=0.8)
        else:
            # Plot up-regulated pathways (positive values)
            if np.any(positive_mask):
                ax.barh(y_pos[positive_mask], regulation_scores[positive_mask], height, 
                        label='Up-regulated', color=up_color, alpha=0.8)
                        
            # Plot down-regulated pathways (negative values)
            if np.any(negative_mask):
                ax.barh(y_pos[negative_mask], regulation_scores[negative_mask], height, 
                        label='Down-regulated', color=down_color, alpha=0.8)
            
            # If there are pathways with score 0, display in gray
            if np.any(zero_mask):
                ax.barh(y_pos[zero_mask], regulation_scores[zero_mask], height, 
                        label='No Change', color='#95a5a6', alpha=0.8)

    finite_extent_values = np.asarray(extent_values, dtype=float)
    finite_extent_values = finite_extent_values[np.isfinite(finite_extent_values)]
    max_abs_extent_value = float(np.nanmax(np.abs(finite_extent_values))) if finite_extent_values.size else 1.0
    count_label_axis_padding = max(1.2, max_abs_extent_value * 0.18)
    _set_diverging_axis_extent(
        ax,
        extent_values,
        padding_fraction=0.18,
        minimum_padding=count_label_axis_padding,
        center_line_kwargs={'color': 'black', 'linestyle': '-', 'linewidth': center_line_width}
    )

    count_texts = _add_up_down_count_labels(
        ax,
        y_pos,
        up_bar_values,
        down_bar_values,
        up_labels=up_count_labels,
        down_labels=down_count_labels,
        fontsize=max(7, tick_fontsize),
    )
    
    # Set y-axis labels
    ax.set_yticks(y_pos)
    pathway_labels = [
        _wrap_pathway_display_label(name, pathway_type='auto', max_chars=44)
        for name in top_pathways_df['pathway']
    ]
    ax.set_yticklabels(pathway_labels, fontsize=pathway_label_fontsize)
    ax.invert_yaxis()
    
    # Set labels and title
    ax.set_xlabel(score_label, fontsize=label_fontsize, fontfamily='Arial')
    if score_label == 'Gene Count':
        _apply_integer_count_axis(ax, axis='x')
    ax.set_ylabel('Pathways', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_title(custom_title if custom_title else f'{default_title} - Top {len(top_pathways_df)} Pathways{" (by FDR)" if pvalue_data else ""}', fontfamily='Arial',
                fontsize=title_fontsize, fontweight='bold')
    
    # Add legend, place outside the plot to avoid overlap
    if not _pvalue_color_applied:
        legend = ax.legend(loc='upper left', bbox_to_anchor=(1, 1))
        legend.set_draggable(True)
    
    # Add grid and set it below the data
    if show_grid:
        ax.grid(True, alpha=0.3, axis='x')
    else:
        ax.grid(False)
    ax.set_axisbelow(True)

    fig._up_down_pathway_up_counts = up_bar_values
    fig._up_down_pathway_down_counts = down_bar_values
    fig._up_down_pathway_count_labels = {'up': up_count_labels, 'down': down_count_labels}
    fig._up_down_pathway_count_texts = count_texts
    fig._up_down_pathway_count_order = 'largest_top' if count_ranked_mode else 'score_top'
    fig._pathway_filter_queries = pathway_queries
    fig._pathway_match_mode = pathway_match
    fig._matched_pathways = top_pathways_df['pathway'].astype(str).tolist()
    
    # Use looser layout to ensure all information is fully displayed
    plt.tight_layout(rect=[0.05, 0.05, 0.95, 0.92])
    
    # Save or return
    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
        print(f"Symmetric up-down pathway plot saved to: {output_path}")
    
    return fig


def plot_chord_diagram(gene_pathways_map, gsea_results=None, output_path=None, top_n_genes=15, top_n_pathways=15, gene_expression_data=None, up_color='#F4B8C1', down_color='#A8D0E6', pathway_up_color='#EF4143', pathway_down_color='#73BAD6', custom_title=None, show_pvalue_colorbar=False, pv_min_color='#FF6B6B', pv_max_color='#6B9FFF', fdr_threshold=0.05,
                       gene_point_size=None, chord_line_width=1.0, pathway_arc_width=0.08, gene_label_fontsize=8, pathway_label_fontsize=9, title_fontsize=14, legend_fontsize=9, legend_marker_size=1.0, fdr_colorbar_fontsize=9, ax=None,
                       pathway_filter=None, pathway_match='contains'):
    """
    Plot Circular Chord Diagram (GOCircle) - Ring plot showing pathway enrichment analysis results
    
    Parameters:
    gene_pathways_map: dict - Gene to pathway mapping, format: {gene_symbol: [pathway_ids]}
    gsea_results: DataFrame - GSEA results, containing NES and gene count information
    gene_expression_data: DataFrame - Gene expression data, containing log2fc and other information
    output_path: str - Output image path, if None, display image
    top_n_genes: int - Number of top N genes to display
    top_n_pathways: int - Number of top N pathways to display
    up_color: str - Up-regulated gene color, default red
    down_color: str - Down-regulated gene color, default blue
    
    Returns:
    matplotlib.figure.Figure - Circular chord diagram object
    """
    pathway_queries = _parse_pathway_filter_queries(pathway_filter)
    gene_pathways_map = filter_gene_pathway_map(
        gene_pathways_map,
        pathway_filter=pathway_queries,
        match_mode=pathway_match,
    )
    if not gene_pathways_map:
        return None
    
    # Count genes in each pathway and pathways associated with each gene
    pathway_gene_count = {}
    gene_pathway_count = {}
    
    for gene, pathways in gene_pathways_map.items():
        for pathway in pathways:
            if pathway not in pathway_gene_count:
                pathway_gene_count[pathway] = set()
            pathway_gene_count[pathway].add(gene)
            
            if gene not in gene_pathway_count:
                gene_pathway_count[gene] = set()
            gene_pathway_count[gene].add(pathway)
    
    # Select top N genes and pathways
    sorted_genes = sorted(gene_pathway_count.items(), key=lambda x: len(x[1]), reverse=True)
    # If top_n_genes is large, display all genes
    actual_top_genes = min(top_n_genes, len(sorted_genes))
    top_genes = [item[0] for item in sorted_genes[:actual_top_genes]]
    
    sorted_pathways = sorted(pathway_gene_count.items(), key=lambda x: len(x[1]), reverse=True)
    top_pathways = [
        item[0]
        for item in (sorted_pathways if pathway_queries else sorted_pathways[:top_n_pathways])
    ]
    
    # When FDR coloring is enabled, build the pathway -> FDR mapping once and use it
    # for both sector colors and the colorbar.
    chord_fdr_col = None
    term_fdr_dict = {}
    pathway_fdr = {}
    matched_chord_fdr_values = []
    if show_pvalue_colorbar and gsea_results is not None and not gsea_results.empty:
        chord_fdr_col = _find_fdr_column(gsea_results)
        if chord_fdr_col is not None and 'Term' in gsea_results.columns:
            term_fdr_dict = {
                str(t).strip().lower(): f
                for t, f in zip(gsea_results['Term'], gsea_results[chord_fdr_col])
            }
            for pathway in top_pathways:
                fdr_value = _lookup_by_pathway_name(pathway, term_fdr_dict)
                pathway_fdr[pathway] = fdr_value
                if fdr_value is not None:
                    matched_chord_fdr_values.append(fdr_value)

            def _chord_fdr_sort_value(pathway_name):
                try:
                    value = float(pathway_fdr.get(pathway_name))
                except (TypeError, ValueError):
                    return 999
                return value if np.isfinite(value) else 999

            top_pathways = sorted(top_pathways, key=_chord_fdr_sort_value)
    
    # Check if there is enough data to plot the chart
    if not top_genes and not top_pathways:
        print("Warning: Not enough data to plot circular chord diagram")
        return None
    
    # Create figure - wide format to accommodate polar plot + legends
    try:
        if ax is None:
            fig = plt.figure(figsize=(16, 11))
            ax = fig.add_subplot(111, projection='polar')
        else:
            fig = ax.get_figure()
        
        # Set global font to Arial
        plt.rcParams['font.family'] = 'Arial'
        plt.rcParams['font.size'] = gene_label_fontsize
    except Exception as e:
        print(f"Error creating figure: {e}")
        return None
    
    # Calculate angles - assign uniform angles to each pathway
    n_pathways = len(top_pathways)
    pathway_angles = np.linspace(0, 2 * np.pi, n_pathways, endpoint=False)
    pathway_width = 2 * np.pi / n_pathways
    
    # Define radial ranges for four-layer sectors
    inner_blank_radius = 0.05      # Innermost blank area
    inner_blank_thickness = 0.05   # Blank layer thickness
    
    nes_radius_base = 0.10         # NES layer base radius (increased, expanded inward)
    nes_thickness = 0.18            # NES layer thickness (increased thickness)
    
    gene_radius_base = 0.35       # Gene layer base radius (adjusted position)
    gene_thickness = 0.25          # Gene layer thickness (increased thickness)
    
    label_radius_outer = 0.65      # Pathway name label radius (靠近基因层)
    
    # Draw first layer: Innermost blank area, nothing displayed
    # This layer is just left blank, no content drawn
    
    # Draw second layer: NES and gene count
    # Get NES values from GSEA results
    pathway_nes = {}
    if gsea_results is not None and not gsea_results.empty:
        if 'Term' in gsea_results.columns and 'NES' in gsea_results.columns:
            # Pre-build term->NES dict for O(1) lookup
            term_nes_dict = {str(t).lower(): n for t, n in zip(gsea_results['Term'], gsea_results['NES'])}
            for pathway in top_pathways:
                pathway_lower = pathway.lower()
                if pathway_lower in term_nes_dict:
                    pathway_nes[pathway] = term_nes_dict[pathway_lower]
                else:
                    # Partial match fallback
                    matched = next((nes for term, nes in term_nes_dict.items() if pathway_lower in term or term in pathway_lower), None)
                    pathway_nes[pathway] = matched if matched is not None else 0
        else:
            pathway_nes = {pathway: 0 for pathway in top_pathways}
    else:
        pathway_nes = {pathway: 0 for pathway in top_pathways}
    
    # Calculate NES color mapping. Use a robust range so a few extreme NES values
    # do not make the middle ring and colorbar look almost white.
    nes_values = _finite_float_values(pathway_nes.values())
    if not nes_values:
        nes_values = [0.0]

    finite_chord_fdr_values = _finite_float_values(matched_chord_fdr_values)
    use_chord_fdr_colors = bool(
        show_pvalue_colorbar and chord_fdr_col is not None and finite_chord_fdr_values
    )
    chord_fdr_cmap = None
    chord_fdr_norm = None
    if use_chord_fdr_colors:
        chord_fdr_cmap = _create_pvalue_cmap(pv_min_color, pv_max_color, name='chord_fdr_cmap')
        chord_fdr_norm = _create_threshold_norm(
            finite_chord_fdr_values,
            threshold=fdr_threshold,
            default_vmax=0.25
        )

    from matplotlib.colors import LinearSegmentedColormap, ListedColormap, to_rgb
    middle_ring_cmap = chord_fdr_cmap
    middle_ring_norm = chord_fdr_norm
    middle_ring_label = 'Middle Ring FDR'
    middle_ring_small_values_on_top = True
    middle_ring_clip = None
    if not use_chord_fdr_colors:
        middle_ring_cmap = LinearSegmentedColormap.from_list(
            'chord_nes_cmap',
            [
                (0.00, '#2166AC'),
                (0.22, '#2C7FB8'),
                (0.44, '#9ECAE1'),
                (0.499, '#DDEDF7'),
                (0.500, '#FFFFFF'),
                (0.501, '#FDE0DD'),
                (0.56, '#F4A6A0'),
                (0.78, '#D6604D'),
                (1.00, '#B2182B'),
            ]
        )
        middle_ring_norm, nes_abs_max = _create_signed_zero_white_norm(nes_values, center=0.0, percentile=80, zero_gap=0.028)
        middle_ring_clip = (-nes_abs_max, nes_abs_max)
        middle_ring_label = 'Middle Ring NES'
        middle_ring_small_values_on_top = False
    
    # Draw NES/FDR sectors, adjust thickness proportionally based on gene count
    pathway_display_colors = {}
    for i, pathway in enumerate(top_pathways):
        if use_chord_fdr_colors:
            fdr_value = pathway_fdr.get(pathway)
            try:
                fdr_value = float(fdr_value)
            except (TypeError, ValueError):
                fdr_value = None
            color = (
                chord_fdr_cmap(chord_fdr_norm(fdr_value))
                if fdr_value is not None and np.isfinite(fdr_value)
                else '#D0D0D0'
            )
        else:
            try:
                nes_value = float(pathway_nes[pathway])
            except (TypeError, ValueError):
                nes_value = 0.0
            if not np.isfinite(nes_value):
                nes_value = 0.0
            if middle_ring_clip is not None:
                nes_value = float(np.clip(nes_value, middle_ring_clip[0], middle_ring_clip[1]))
            color = middle_ring_cmap(middle_ring_norm(nes_value))
        pathway_display_colors[pathway] = color
        
        # Adjust sector radial thickness based on gene count, but do not overlap gene box
        pathway_gene_count_val = len(pathway_gene_count[pathway]) if pathway in pathway_gene_count else 1
        max_possible_gene_count = max([len(gene_set) for gene_set in pathway_gene_count.values()]) if pathway_gene_count else 1
        max_nes_thickness = 0.18  # Maximum NES thickness (increased)
        thickness_factor = pathway_gene_count_val / max_possible_gene_count  # Normalization factor
        # Calculate available space, ensure no overlap with gene layer
        available_space = gene_radius_base - (nes_radius_base + 0.02)  # Reserve 0.02 spacing
        radial_thickness = min(max_nes_thickness, available_space * thickness_factor)  # Adjust thickness based on gene count, not exceeding available space
        
        # Draw NES sector
        ax.bar(pathway_angles[i], radial_thickness, width=pathway_width*0.9, bottom=nes_radius_base, 
              color=color, alpha=0.92 if not use_chord_fdr_colors else 0.84, edgecolor='none')
    
    # Draw third layer: Transparent background box, showing genes and up/down regulation colors and positions
    # Assign related genes to each pathway
    pathway_genes = {}
    for gene in top_genes:
        for pathway in gene_pathway_count.get(gene, set()): 
            if pathway in top_pathways:
                if pathway not in pathway_genes:
                    pathway_genes[pathway] = []
                pathway_genes[pathway].append(gene)
    
    # Pre-build lookup dicts for performance
    pathway_idx_map = {p: i for i, p in enumerate(top_pathways)}
    gene_expr_lookup = {}
    if gene_expression_data is not None and 'gene_name' in gene_expression_data.columns and 'log2fc' in gene_expression_data.columns:
        for _, expr_row in gene_expression_data.iterrows():
            gene_expr_lookup[expr_row['gene_name']] = expr_row['log2fc']
    
    # Collect all scatter points for batch drawing
    up_angles, up_radii = [], []
    down_angles, down_radii = [], []
        
    # Draw gene sector boxes (draw large sector boxes for each pathway, then display gene points inside)
    for pathway_name, genes_in_pathway in pathway_genes.items():
        pathway_idx = pathway_idx_map[pathway_name]
        pathway_angle = pathway_angles[pathway_idx]
            
        # Calculate gene count
        num_genes = len(genes_in_pathway)
            
        # If no genes, skip
        if num_genes == 0:
            continue
            
        # Sort genes by log2fc value for radial position arrangement
        genes_with_log2fc = []
        for gene in genes_in_pathway:
            gene_log2fc = gene_expr_lookup.get(gene, 0)
            genes_with_log2fc.append((gene, gene_log2fc))
            
        # Sort by log2fc value
        genes_with_log2fc.sort(key=lambda x: x[1])
            
        # 绘制大的通路扇形框，进一步扩大宽度以完全容纳基因点
        ax.bar(pathway_angle, gene_thickness, width=pathway_width*1.0, bottom=gene_radius_base - 0.02, 
              color='lightgray', alpha=0.3, edgecolor='gray', linewidth=0.5)
            
        # 在扇形区域内放置基因点
        # 将基因按log2fc值分为上调（正）和下调（负）两组
        up_genes = [(gene, log2fc) for gene, log2fc in genes_with_log2fc if log2fc > 0]
        down_genes = [(gene, log2fc) for gene, log2fc in genes_with_log2fc if log2fc <= 0]
                
        # 定义边界缓冲区，确保基因点不会贴着扇形边界
        boundary_buffer = 0.05  # 边界缓冲区，占基因扇形厚度的5%
                
        # 处理上调基因（log2fc > 0），位于基因扇形的外部分，但不贴着外边界
        if up_genes:
            up_min_log2fc = min(log2fc for _, log2fc in up_genes)
            up_max_log2fc = max(log2fc for _, log2fc in up_genes)
            up_log2fc_range = up_max_log2fc - up_min_log2fc if up_max_log2fc != up_min_log2fc else 1
        
            # 上调基因扇形的边界
            up_sector_inner = gene_radius_base + gene_thickness * 0.60
            up_sector_outer = gene_radius_base + gene_thickness * 0.90
            
            # 使用点显示：为点添加上下浮动效果，使布局更紧凑
            point_spacing = 0.006
            max_points_per_row = max(1, int((pathway_width * 0.98) / point_spacing))
            
            for gene_idx, (gene, gene_log2fc) in enumerate(up_genes):
                normalized_log2fc = (gene_log2fc - up_min_log2fc) / (up_log2fc_range if up_log2fc_range > 0 else 1)
                position_ratio = 0.5 + normalized_log2fc * 0.5
                base_radial_pos = gene_radius_base + position_ratio * gene_thickness
                n_points = min(6, len(gene_pathway_count.get(gene, set())))
                
                for j in range(n_points):
                    total_point_idx = gene_idx * n_points + j
                    row = total_point_idx // max_points_per_row
                    col = total_point_idx % max_points_per_row
                    angle_offset = (col - max_points_per_row / 2 + 0.5) * point_spacing
                    point_angle = pathway_angle + angle_offset
                    sector_start = pathway_angle - pathway_width*0.38
                    sector_end = pathway_angle + pathway_width*0.38
                    point_angle = max(sector_start, min(sector_end, point_angle))
                    radial_offset = row * 0.006
                    float_offset = (np.random.random() - 0.5) * 0.01
                    adjusted_radial_pos = base_radial_pos + radial_offset + float_offset
                    adjusted_radial_pos = max(up_sector_inner, min(up_sector_outer, adjusted_radial_pos))
                    up_angles.append(point_angle)
                    up_radii.append(adjusted_radial_pos)
                
        # 处理下调基因（log2fc <= 0），位于基因扇形的内部分，但不贴着内边界
        if down_genes:
            down_min_log2fc = min(log2fc for _, log2fc in down_genes)
            down_max_log2fc = max(log2fc for _, log2fc in down_genes)
            down_log2fc_range = down_max_log2fc - down_min_log2fc if down_max_log2fc != down_min_log2fc else 1
        
            # 下调基因扇形的边界
            down_sector_inner = gene_radius_base * 1.10
            down_sector_outer = gene_radius_base + gene_thickness * 0.40
            
            point_spacing = 0.006
            max_points_per_row = max(1, int((pathway_width * 0.98) / point_spacing))
            
            for gene_idx, (gene, gene_log2fc) in enumerate(down_genes):
                normalized_log2fc = (gene_log2fc - down_min_log2fc) / (down_log2fc_range if down_log2fc_range > 0 else 1)
                position_ratio = normalized_log2fc * 0.5
                base_radial_pos = gene_radius_base + position_ratio * gene_thickness
                n_points = min(6, len(gene_pathway_count.get(gene, set())))
                
                for j in range(n_points):
                    total_point_idx = gene_idx * n_points + j
                    row = total_point_idx // max_points_per_row
                    col = total_point_idx % max_points_per_row
                    angle_offset = (col - max_points_per_row / 2 + 0.5) * point_spacing
                    point_angle = pathway_angle + angle_offset
                    sector_start = pathway_angle - pathway_width*0.38
                    sector_end = pathway_angle + pathway_width*0.38
                    point_angle = max(sector_start, min(sector_end, point_angle))
                    radial_offset = row * 0.006
                    float_offset = (np.random.random() - 0.5) * 0.01
                    adjusted_radial_pos = base_radial_pos + radial_offset + float_offset
                    adjusted_radial_pos = max(down_sector_inner, min(down_sector_outer, adjusted_radial_pos))
                    down_angles.append(point_angle)
                    down_radii.append(adjusted_radial_pos)

    # Batch draw all scatter points with borders and stacked layout
    # 使用堆叠布局：每个通路的基因点分开显示，不重叠
    if up_angles:
        # 上调基因点：使用 pathway_up_color 参数
        ax.scatter(up_angles, up_radii, s=14, c=pathway_up_color, alpha=0.9, zorder=10, 
                  edgecolors='#BF1E2E', linewidths=0.3)  # Up-regulated
    if down_angles:
        # 下调基因点：使用 pathway_down_color 参数
        ax.scatter(down_angles, down_radii, s=14, c=pathway_down_color, alpha=0.9, zorder=10,
                  edgecolors='#033250', linewidths=0.3)  # Down-regulated

    # Add pathway name labels - Fourth layer: Pathway names displayed on the outermost layer
    pathway_id_map = {}
    for i, pathway in enumerate(top_pathways):
        angle = pathway_angles[i]
        pathway_id = f'P{i+1}'  # Create pathway ID like P1, P2, etc.
        pathway_id_map[pathway_id] = pathway  # Map ID to full name
        
        # Calculate text rotation angle so that text box is tangent to the circle and text is upright from the center perspective
        # For upper half (0 to π), text is horizontal to the right
        # For lower half (π to 2π), text is horizontal to the left but remains upright
        if 0 <= angle <= np.pi:
            # Upper half: text horizontal to the right
            rotation_angle = 0
            ha_alignment = 'left'
            va_alignment = 'center'
        else:
            # Lower half: text horizontal to the left, remains upright
            rotation_angle = 0
            ha_alignment = 'right'
            va_alignment = 'center'
        
        # Display pathway ID instead of full name to avoid overlap
        # Adjust label radius to ensure text does not overlap
        adjusted_label_radius = label_radius_outer
        
        ax.text(angle, adjusted_label_radius, pathway_id, ha=ha_alignment, va=va_alignment, 
               rotation=rotation_angle,
               rotation_mode='anchor', fontsize=7, fontweight='bold',
               bbox=dict(boxstyle='round,pad=0.05', facecolor='white', alpha=0.7, edgecolor='none'))

    # ---- Legends: use figure-level coordinates so they stay outside the centered circle ----
    legend_anchor_x = 0.80
    fig._chord_diagram_layout_anchor = 'center'
    fig._chord_diagram_legend_anchor_x = legend_anchor_x
    fig._pathway_filter_queries = pathway_queries
    fig._pathway_match_mode = pathway_match
    fig._matched_pathways = list(top_pathways)
    
    # Color legend (Up / Down regulated genes) - anchored to top of right panel
    legend_elements = [
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor=pathway_up_color,
                   markeredgecolor='#BF1E2E', markersize=8 * legend_marker_size),
        plt.Line2D([0], [0], marker='o', color='w', markerfacecolor=pathway_down_color,
                   markeredgecolor='#033250', markersize=8 * legend_marker_size),
    ]
    legend_labels = ['Up-regulated Genes', 'Down-regulated Genes']
    
    color_legend = fig.legend(
        legend_elements, legend_labels,
        loc='upper left',
        bbox_to_anchor=(legend_anchor_x, 0.92),       # figure coordinates
        bbox_transform=fig.transFigure,
        fontsize=legend_fontsize, frameon=True, fancybox=True, shadow=False
    )
    color_legend.get_frame().set_linewidth(1.0)
    color_legend.set_draggable(True)
    
    # Pathway ID -> name mapping - rendered as draggable fig.legend
    if pathway_id_map:
        from matplotlib.patches import Patch
        pathway_handles = []
        pathway_labels = []
        for pid, pname in list(pathway_id_map.items())[:15]:
            display = _wrap_pathway_display_label(pname, pathway_type='auto', max_chars=42)
            if use_chord_fdr_colors:
                pathway_handles.append(Patch(facecolor='white', edgecolor='white', linewidth=0.0))
            else:
                pathway_handles.append(Patch(facecolor=pathway_display_colors.get(pname, 'white'),
                                             edgecolor='gray', linewidth=0.5, alpha=0.8))
            pathway_labels.append(display)
        if len(pathway_id_map) > 15:
            pathway_handles.append(Patch(facecolor='white', edgecolor='white'))
            pathway_labels.append(f'{len(pathway_id_map) - 15} additional pathways')

        pathway_legend = fig.legend(
            pathway_handles, pathway_labels,
            loc='upper left',
            bbox_to_anchor=(legend_anchor_x, 0.85),
            fontsize=7,
            framealpha=0.9,
            edgecolor='#cccccc',
            title='Pathway Names',
            title_fontsize=8,
            handlelength=0 if use_chord_fdr_colors else 1.0,
            handletextpad=0 if use_chord_fdr_colors else 0.5,
            labelspacing=0.3
        )
        pathway_legend.set_draggable(True)
    
    # Set figure properties
    ax.set_theta_zero_location('N')  # Top as 0 degrees
    ax.set_theta_direction(-1)  # Clockwise direction
    ax.set_ylim(0, 0.75)  # Set radial range for new layout adjustment
    ax.set_title(custom_title if custom_title else 'Circular Chord Diagram - Gene-Pathway Associations', pad=30, fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    
    # Keep the circular chord diagram centered; legends live in the right margin.
    # Do NOT use set_aspect('equal') on polar - it shrinks the plot unnecessarily
    fig.subplots_adjust(left=0.16, right=0.84, top=0.90, bottom=0.05)
    
    # Hide polar axis ticks and borders
    ax.set_xticks([])
    ax.set_yticks([])
    # Hide all borders
    if 'polar' in ax.spines:
        ax.spines['polar'].set_visible(False)
    # Hide other possible borders
    for spine_name in ax.spines:
        ax.spines[spine_name].set_visible(False)

    # Remove the old subplots_adjust that conflicts with new layout
    # (replaced by fig.subplots_adjust above)

    # Add a continuous colorbar for the middle ring colors.
    _add_colorbar_legend_axis(
        fig,
        middle_ring_cmap,
        middle_ring_norm,
        label=middle_ring_label,
        label_fontsize=fdr_colorbar_fontsize,
        tick_fontsize=fdr_colorbar_fontsize,
        rect=(0.92, 0.24, 0.025, 0.24),
        small_values_on_top=middle_ring_small_values_on_top
    )

    # Save or return
    if output_path:
        file_ext = os.path.splitext(output_path)[1].lower() if output_path else ''
        if file_ext in ('.pdf', '.svg', '.eps'):
            fig.savefig(output_path, bbox_inches='tight', pad_inches=0.3, format=file_ext.lstrip('.'))
        else:
            fig.savefig(output_path, dpi=600, bbox_inches='tight', pad_inches=0.3)
        print(f"Circular chord diagram saved to: {output_path}")

    return fig





if __name__ == '__main__':
    # 测试代码
    print("可视化模块测试...")
    
    # 创建测试数据
    test_pvalue_data = pd.DataFrame({
        'geneid': [f'Gene{i}' for i in range(1, 101)],
        'pvalue': np.random.uniform(0.0001, 0.1, 100),
        'padj': np.random.uniform(0.0001, 0.1, 100),
        'log2fc': np.random.uniform(-3, 3, 100)
    })
    # 计算-log10(padj)值
    test_pvalue_data['-log10(padj)'] = -np.log10(test_pvalue_data['padj'])
    
    test_search_data = [
        {'gene_name': 'BRCA1', 'disease': 'Breast Cancer', 'score': 0.9},
        {'gene_name': 'BRCA1', 'disease': 'Ovarian Cancer', 'score': 0.85},
        {'gene_name': 'TP53', 'disease': 'Lung Cancer', 'score': 0.88},
        {'gene_name': 'TP53', 'disease': 'Colon Cancer', 'score': 0.82},
        {'gene_name': 'EGFR', 'disease': 'Lung Cancer', 'score': 0.92},
        {'gene_name': 'EGFR', 'disease': 'Glioblastoma', 'score': 0.87},
    ]
    
    test_pathway_map = {
        'BRCA1': ['GO:0006281', 'GO:0006289', 'GO:0000724'],
        'TP53': ['GO:0006281', 'GO:0006915', 'GO:0008630'],
        'EGFR': ['GO:0007167', 'GO:0007173', 'GO:0008284'],
    }
    
    # GSEA测试数据
    test_gsea_data = pd.DataFrame({
        'Term': [
            'Oxidative phosphorylation',
            'Ribosome',
            'Spliceosome',
            'Protein export',
            'Proteasome',
            'Cell cycle',
            'Autophagy',
            'Lysosome',
            'Phagosome',
            'Endocytosis'
        ],
        'NES': np.random.uniform(-2.5, 2.5, 10),
        'pval': np.random.uniform(0.0001, 0.05, 10),
        'FDR q-val': np.random.uniform(0.0001, 0.1, 10),
        'Genes': [
            'Gene1;Gene2;Gene3;Gene4;Gene5',
            'Gene6;Gene7;Gene8;Gene9;Gene10',
            'Gene11;Gene12;Gene13;Gene14;Gene15',
            'Gene16;Gene17;Gene18;Gene19;Gene20',
            'Gene21;Gene22;Gene23;Gene24;Gene25',
            'Gene26;Gene27;Gene28;Gene29;Gene30',
            'Gene31;Gene32;Gene33;Gene34;Gene35',
            'Gene36;Gene37;Gene38;Gene39;Gene40',
            'Gene41;Gene42;Gene43;Gene44;Gene45',
            'Gene46;Gene47;Gene48;Gene49;Gene50'
        ]
    })
    
    # 测试火山图
    plot_volcano(test_pvalue_data, output_path='test_volcano.png')
    
    # 测试热图
    plot_heatmap(test_search_data, output_path='test_heatmap.png')
    
    # 测试网络图
    plot_network(test_search_data, output_path='test_network.png')
    
    # 测试气泡图（GSEA结果）
    plot_bubble(test_gsea_data, output_path='test_bubble.png')
    
    # 测试通路图
    plot_pathway(test_pathway_map, output_path='test_pathway.png')
    
    # 测试峰峦图
    plot_ridge(test_pvalue_data, output_path='test_ridge_old.png')
    
    # 测试新峰峦图（基于cluster样式）
    plot_ridge_cluster_style(test_pvalue_data, output_path='test_ridge_new.png')
    
    # 测试上调下调通路图
    test_pathway_up_down_map = {
        'BRCA1': ['Apoptosis_up', 'Cell Cycle_up', 'DNA Repair_down'],
        'TP53': ['Apoptosis_up', 'Cell Cycle_down', 'DNA Damage_up'],
        'EGFR': ['Cell Growth_up', 'Apoptosis_down', 'Migration_up'],
        'MYC': ['Cell Proliferation_up', 'Metabolism_up', 'Differentiation_down'],
        'AKT1': ['Survival_up', 'Apoptosis_down', 'Migration_up']
    }
    plot_pathway_up_down(test_pathway_up_down_map, output_path='test_pathway_up_down.png')
    
    # 测试弦表图（现在是圆形实现）
    plot_chord_diagram(test_pathway_up_down_map, gsea_results=test_gsea_data, output_path='test_chord_diagram.png')
    print('Circular chord diagram test completed')


def _infer_expression_conditions_from_columns(columns):
    """Infer replicate groups from common wide expression-matrix column names."""

    groups = {}
    technical_suffix = re.compile(
        r'(?:[._\-\s]+(?:normalized|normalised|norm|counts?|expression|expr|tpm|fpkm|rpkm|cpm|rpm))+$',
        flags=re.IGNORECASE,
    )
    replicate_suffix = re.compile(
        r'(?:[._\-\s]*(?:rep(?:licate)?|sample|s)?[._\-\s]*\d+)$',
        flags=re.IGNORECASE,
    )
    for column in columns:
        text = str(column).strip()
        base = technical_suffix.sub('', text).strip(' ._-')
        base = replicate_suffix.sub('', base).strip(' ._-')
        if not base and '_' in text:
            base = text.split('_', 1)[0].strip()
        group_name = base or 'Sample'
        groups.setdefault(group_name, []).append(column)
    return groups


def plot_violin(normalized_data, gene_name, conditions=None, output_path=None,
                colors=None, custom_title=None, show_grid=True,
                violin_width=0.8, violin_edge_width=1.0, inner_line_width=1.0,
                title_fontsize=14, label_fontsize=12, tick_fontsize=10,
                legend_fontsize=9, padj=None, padj_fontsize=10,
                show_padj=True):
    """
    Plot Gene Expression Violin Plot (seaborn style with stripplot overlay)
    
    Parameters:
    normalized_data: DataFrame - rows are genes, columns are samples
    gene_name: str - Name of the gene to plot
    conditions: dict - {group_name: [column_names]}, if None auto-infer from column names
    output_path: str - Output image path, if None just return fig
    colors: list - Color per group
    custom_title: str - Custom title
    show_grid: bool - Whether to show y-axis grid lines
    padj: float - Adjusted p-value for the selected gene
    show_padj: bool - Whether to write the selected gene's padj in the plot
    
    Returns:
    matplotlib.figure.Figure - Violin plot figure object
    """
    if normalized_data is None or normalized_data.empty:
        return None
    
    # Check if gene exists in index
    if gene_name not in normalized_data.index:
        print(f"Gene {gene_name} does not exist in data")
        return None
    
    default_colors = ['#e04d39', '#5bbad6', '#1e9f86', '#f0a500', '#7b68ee', '#ff6f91', '#845EC2']
    if colors is None:
        colors = default_colors
    
    fig, ax = plt.subplots(figsize=(8, 8))
    
    # Prepare long-format data for seaborn
    plot_data = []
    group_names = []
    group_colors = []
    
    if conditions:
        for idx, (group_name, columns) in enumerate(conditions.items()):
            valid_cols = [c for c in columns if c in normalized_data.columns]
            if valid_cols:
                values = normalized_data.loc[gene_name, valid_cols].values.astype(float)
                for v in values:
                    plot_data.append({'Group': group_name, 'Expression': v})
                if group_name not in group_names:
                    group_names.append(group_name)
                    group_colors.append(colors[idx % len(colors)])
    else:
        # Auto-infer groups from common replicate names such as tumor1,
        # normal20, Ctrl_1, and tumor1_normalized.
        col_groups = _infer_expression_conditions_from_columns(normalized_data.columns)
        
        for idx, (group_name, columns) in enumerate(col_groups.items()):
            values = normalized_data.loc[gene_name, columns].values.astype(float)
            for v in values:
                plot_data.append({'Group': group_name, 'Expression': v})
            group_names.append(group_name)
            group_colors.append(colors[idx % len(colors)])
    
    if not plot_data:
        print(f"No valid data for gene {gene_name}")
        return None
    
    df_plot = pd.DataFrame(plot_data)
    
    # Build palette dict
    palette = {name: color for name, color in zip(group_names, group_colors)}
    
    # Violin plot
    sns.violinplot(data=df_plot, x='Group', y='Expression', palette=palette,
                   inner=None, alpha=0.7, ax=ax, order=group_names)
    
    # Overlay strip plot (individual points)
    sns.stripplot(data=df_plot, x='Group', y='Expression', color='black',
                  size=3, alpha=0.4, jitter=True, ax=ax, order=group_names)
    
    # Style
    ax.set_title(custom_title or f'Violin Plot - {gene_name}',
                 fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    ax.set_ylabel('Expression Level', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_xlabel('', fontsize=label_fontsize)
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)

    if show_padj:
        resolved_padj = (
            padj if padj is not None else
            _resolve_gene_padj(normalized_data, gene_name, conditions=conditions)
        )
        _annotate_gene_padj(ax, resolved_padj, fontsize=padj_fontsize)
    
    if show_grid:
        ax.grid(True, alpha=0.3, axis='y')
    else:
        ax.grid(False)
    
    # Legend
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=c, alpha=0.7, label=n) for n, c in zip(group_names, group_colors)]
    legend = ax.legend(handles=legend_elements, loc='upper right', fontsize=legend_fontsize, framealpha=0.9)
    legend.set_draggable(True)
    
    plt.tight_layout()
    
    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
        print(f"Violin plot saved to: {output_path}")
    
    return fig


def _plot_volcano_default(ax, df, pvalue_threshold, log2fc_threshold, up_color, down_color):
    """Plot default volcano plot with up/down regulated gene coloring"""
    # Assign categories
    df = df.copy()
    df['category'] = 'not_significant'
    
    # Up-regulated genes: padj < threshold and log2fc > threshold
    up_mask = (df['padj'] < pvalue_threshold) & (df['log2fc'] > log2fc_threshold)
    df.loc[up_mask, 'category'] = 'up_regulated'
    
    # Down-regulated genes: padj < threshold and log2fc < -threshold
    down_mask = (df['padj'] < pvalue_threshold) & (df['log2fc'] < -log2fc_threshold)
    df.loc[down_mask, 'category'] = 'down_regulated'
    
    # Count genes in each category
    up_count = (df['category'] == 'up_regulated').sum()
    down_count = (df['category'] == 'down_regulated').sum()
    not_sig_count = (df['category'] == 'not_significant').sum()
    
    # Define colors and labels
    colors = {'not_significant': '#CCCCCC', 'up_regulated': up_color, 'down_regulated': down_color}
    labels = {
        'not_significant': f'Not Significant ({not_sig_count})', 
        'up_regulated': f'Up-regulated ({up_count})', 
        'down_regulated': f'Down-regulated ({down_count})'
    }
    
    # Plot order: non-significant first, then significant (so significant points are on top)
    plot_order = ['not_significant', 'down_regulated', 'up_regulated']
    
    for category in plot_order:
        subset = df[df['category'] == category]
        if len(subset) > 0:
            ax.scatter(subset['log2fc'], subset['-log10_padj'], 
                      c=colors[category], alpha=0.6, s=30, label=labels[category], edgecolors='none')


def _mark_top_n_genes(ax, df, pvalue_threshold, log2fc_threshold, top_n, up_color, down_color):
    """Mark top N up-regulated and down-regulated genes with special highlighting using adjustText"""
    # Filter significant genes
    sig_genes = df[df['padj'] < pvalue_threshold].copy()
    
    # Get top N genes based on smallest padj (most significant)
    top_sig_genes = sig_genes.nsmallest(top_n, 'padj')
    
    # Split into up and down regulated for proper coloring
    up_top = top_sig_genes[top_sig_genes['log2fc'] > log2fc_threshold]
    down_top = top_sig_genes[top_sig_genes['log2fc'] < -log2fc_threshold]
    
    # Create sets of indices to avoid marking same gene multiple times
    marked_indices = set()
    marked_indices.update(up_top.index.values)
    marked_indices.update(down_top.index.values)
    
    # Get current axis limits
    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    
    # Collect text objects for adjustText
    text_objects = []
    
    # Plot highlighted points and collect text objects
    for idx, gene_idx in enumerate(marked_indices):
        row = df.loc[gene_idx]
        color = _volcano_color_for_row(
            row, pvalue_threshold, log2fc_threshold, up_color, down_color,
            ns_color='#666666', selected=True
        )
        label_text = _volcano_display_label(row, fallback=f'Feature_{gene_idx}')
        
        # Plot with thin black circle outline (保持原有大小30，不放大到80)
        ax.scatter(row['log2fc'], row['-log10_padj'], 
                  c=color, alpha=0.9, s=30, edgecolors='black', linewidth=0.8, zorder=10)
        
        # Create text object without positioning it yet
        text_obj = ax.text(row['log2fc'], row['-log10_padj'], label_text, 
                          fontsize=8, alpha=0.95, ha='center', va='center',
                          zorder=15)
        text_objects.append(text_obj)
    
    # Use adjustText to automatically position labels to avoid overlap
    if text_objects:
        adjust_text(text_objects, 
                   x=[row['log2fc'] for idx in marked_indices for row in [df.loc[idx]]],
                   y=[row['-log10_padj'] for idx in marked_indices for row in [df.loc[idx]]],
                   ax=ax,
                   force_points=1.0,  # Increase repulsion force from points
                   force_text=0.8,    # Repulsion force between texts
                   expand_points=(1.5, 1.5),  # Increase area around points
                   expand_text=(1.3, 1.3),    # Expand area around texts
                   arrowprops=dict(arrowstyle='-', color='black', lw=0.5, alpha=0.7),
                   precision=0.001,
                   avoid_self=True,   # Avoid the point the text is attached to
                   # Add boundaries to prevent labels from going outside plot area
                   lim=(xlim[0] + (xlim[1] - xlim[0]) * 0.05,  # Left boundary (5% margin)
                        xlim[1] - (xlim[1] - xlim[0]) * 0.05,  # Right boundary (5% margin)
                        ylim[0] + (ylim[1] - ylim[0]) * 0.05,  # Bottom boundary (5% margin)
                        ylim[1] - (ylim[1] - ylim[0]) * 0.05)) # Top boundary (5% margin)


def _mark_custom_genes(ax, df, selected_genes, pvalue_threshold, log2fc_threshold, up_color, down_color):
    """Mark custom selected genes with special highlighting using adjustText"""
    # Process selected genes
    selected_genes_set = set([g.strip() for g in selected_genes if g.strip()])
    
    # Find matching genes
    matching_genes = df[df['gene_name'].str.strip().isin(selected_genes_set)]
    
    if matching_genes.empty:
        return
    
    # Get current axis limits
    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    
    # Collect text objects for adjustText
    text_objects = []
    
    # Plot highlighted points for each selected gene and collect text objects
    for idx, (gene_idx, row) in enumerate(matching_genes.iterrows()):
        color = _volcano_color_for_row(
            row, pvalue_threshold, log2fc_threshold, up_color, down_color,
            ns_color='#666666', selected=True
        )
        
        label_text = _volcano_display_label(row, fallback=f'Feature_{gene_idx}')
        
        # Plot with thin black circle outline (保持原有大小30，不放大到80)
        ax.scatter(row['log2fc'], row['-log10_padj'], 
                  c=color, alpha=0.9, s=30, edgecolors='black', linewidth=0.8, zorder=10)
        
        # Create text object without positioning it yet
        text_obj = ax.text(row['log2fc'], row['-log10_padj'], label_text, 
                          fontsize=8, alpha=0.95, ha='center', va='center',
                          zorder=15)
        text_objects.append(text_obj)
    
    # Use adjustText to automatically position labels to avoid overlap
    if text_objects:
        gene_indices = list(matching_genes.index)
        adjust_text(text_objects, 
                   x=[row['log2fc'] for idx in gene_indices for row in [df.loc[idx]]],
                   y=[row['-log10_padj'] for idx in gene_indices for row in [df.loc[idx]]],
                   ax=ax,
                   force_points=1.0,  # Increase repulsion force from points
                   force_text=0.8,    # Repulsion force between texts
                   expand_points=(1.5, 1.5),  # Increase area around points
                   expand_text=(1.3, 1.3),    # Expand area around texts
                   arrowprops=dict(arrowstyle='-', color='black', lw=0.5, alpha=0.7),
                   precision=0.001,
                   avoid_self=True,   # Avoid the point the text is attached to
                   # Add boundaries to prevent labels from going outside plot area
                   lim=(xlim[0] + (xlim[1] - xlim[0]) * 0.05,  # Left boundary (5% margin)
                        xlim[1] - (xlim[1] - xlim[0]) * 0.05,  # Right boundary (5% margin)
                        ylim[0] + (ylim[1] - ylim[0]) * 0.05,  # Bottom boundary (5% margin)
                        ylim[1] - (ylim[1] - ylim[0]) * 0.05)) # Top boundary (5% margin)


def _add_gene_label_with_line(ax, x, y, gene_name, is_up_regulated, label_index=0):
    """Add gene label with connecting line from gene point to label
    优化连线布局：优先使用水平或接近水平的连线，减少竖线，保持整洁美观
    强化重叠检测：确保基因名之间绝对不互相重叠，特别是左侧下调基因区域
    label_index: 用于交替显示左右位置的索引"""
    # Get current axis limits
    xlim = ax.get_xlim()
    ylim = ax.get_ylim()
    
    # 基础参数设置 - 更精确的标签尺寸估算
    point_radius = 0.012 * (xlim[1] - xlim[0])  # 减小基因点半径（相对于坐标范围），使标签更贴近点
    # 根据基因名长度动态调整标签宽度，增加安全边距
    base_width = 0.015 + len(gene_name) * 0.007  # 减小基础宽度和字符宽度系数
    label_width = min(0.045, base_width) * (xlim[1] - xlim[0])  # 减小最大宽度
    label_height = 0.025 * (ylim[1] - ylim[0])   # 减小标签高度确保充分间距
    # 合理设置间距要求，避免过度分离
    min_spacing_x = label_width * 1.2  # 水平间距减少到120%
    min_spacing_y = label_height * 1.2  # 垂直间距减少到120%
    
    # 根据label_index决定显示位置：偶数索引右侧，奇数索引左侧
    if label_index % 2 == 0:
        # 右侧显示：从圆心最右侧边开始
        base_x = x + point_radius  # 圆心右侧边缘
        ha = 'left'  # 水平对齐：左对齐
        line_start_x = x + point_radius  # 连线起点：圆的右侧边缘
    else:
        # 左侧显示：从圆心最左侧边开始
        base_x = x - point_radius  # 圆心左侧边缘
        ha = 'right'  # 水平对齐：右对齐
        line_start_x = x - point_radius  # 连线起点：圆的左侧边缘
    
    # 优化的垂直位置选项 - 优先选择接近水平的连线
    # 减少垂直偏移量，优先选择y坐标相近的位置，增加更多选项
    vertical_offsets = [0, 0.005, -0.005, 0.01, -0.01, 0.015, -0.015, 0.02, -0.02, 0.025, -0.025]  # 缩小偏移范围，让标签更靠近点
    
    # 获取已存在的标签位置用于间距检测
    existing_labels = getattr(ax, '_gene_labels', [])
    
    # 统一的严格间距检测 - 强化重叠判断
    for v_offset in vertical_offsets:
        test_y = y + v_offset * (ylim[1] - ylim[0])
        
        # 检查边界
        if not (ylim[0] <= test_y <= ylim[1]):
            continue
        
        # 计算标签的实际边界框（增加安全边距）
        safety_margin_x = label_width * 0.05  # 减小水平安全边距
        safety_margin_y = label_height * 0.05  # 减小垂直安全边距
        
        if label_index % 2 == 0:  # 右侧显示
            label_left = base_x
            label_right = base_x + label_width + safety_margin_x
            if label_right > xlim[1]:
                continue
        else:  # 左侧显示
            label_left = base_x - label_width - safety_margin_x
            label_right = base_x
            if label_left < xlim[0]:
                continue
        
        # 标签垂直边界（增加安全边距）
        label_top = test_y + label_height/2 + safety_margin_y
        label_bottom = test_y - label_height/2 - safety_margin_y
        
        # 严格的重叠检测 - 任何重叠都不允许
        overlap = False
        for existing_label in existing_labels:
            existing_left, existing_right, existing_top, existing_bottom = existing_label
            
            # 严格的重叠检测：只要有任何重叠区域就认为冲突
            horizontal_overlap = not (label_right < existing_left or label_left > existing_right)
            vertical_overlap = not (label_top < existing_bottom or label_bottom > existing_top)
            
            # 只要水平和垂直方向有任何重叠，就认为发生冲突
            if horizontal_overlap and vertical_overlap:
                overlap = True
                break
        
        if not overlap:
            # 记录新标签位置（使用实际边界框）
            label_info = (label_left, label_right, label_top, label_bottom)
            if not hasattr(ax, '_gene_labels'):
                ax._gene_labels = []
            ax._gene_labels.append(label_info)
            
            # 绘制优化的连接线：优先水平连线，减少垂直成分
            line_end_x = base_x
            line_end_y = test_y
            
            # 绘制更整洁的连线（保持适当粗细）
            ax.plot([line_start_x, line_end_x], [y, line_end_y], 
                   color='black', linewidth=0.5, alpha=0.7, zorder=12)
            
            # 直接在基因点边缘显示基因名（无背景框）
            ax.annotate(gene_name, (base_x, test_y), 
                       xytext=(0, 0), textcoords='offset points', 
                       fontsize=8, alpha=0.95, ha=ha, va='center',  # 稍微增大字体，提高可读性
                       zorder=15)
            return
    
    # 如果所有紧密位置都不行，使用较近的备用布局
    # 尝试更紧凑的备用位置
    fallback_positions = [
        (x + 0.08 * (xlim[1] - xlim[0]), y + 0.02 * (ylim[1] - ylim[0])),  # 右侧近上
        (x - 0.08 * (xlim[1] - xlim[0]), y + 0.02 * (ylim[1] - ylim[0])),  # 左侧近上
        (x + 0.08 * (xlim[1] - xlim[0]), y - 0.02 * (ylim[1] - ylim[0])),  # 右侧近下
        (x - 0.08 * (xlim[1] - xlim[0]), y - 0.02 * (ylim[1] - ylim[0])),  # 左侧近下
        (x + 0.12 * (xlim[1] - xlim[0]), y + 0.01 * (ylim[1] - ylim[0])),  # 右侧稍远
        (x - 0.12 * (xlim[1] - xlim[0]), y + 0.01 * (ylim[1] - ylim[0])),  # 左侧稍远
        (x + 0.12 * (xlim[1] - xlim[0]), y - 0.01 * (ylim[1] - ylim[0])),  # 右侧稍远下
        (x - 0.12 * (xlim[1] - xlim[0]), y - 0.01 * (ylim[1] - ylim[0])),  # 左侧稍远下
        (x + 0.15 * (xlim[1] - xlim[0]), y),  # 右侧水平
        (x - 0.15 * (xlim[1] - xlim[0]), y),  # 左侧水平
    ]
    
    for target_x, target_y in fallback_positions:
        if (xlim[0] <= target_x <= xlim[1]) and (ylim[0] <= target_y <= ylim[1]):
            # 计算从圆边缘到标签的连线
            if target_x > x:  # 标签在右侧
                start_x = x + point_radius
            else:  # 标签在左侧
                start_x = x - point_radius
            start_y = y
            
            end_x = target_x
            end_y = target_y
            
            # 绘制整洁的连线（更细的线，更低的透明度）
            ax.plot([start_x, end_x], [start_y, end_y], 
                   color='black', linewidth=0.4, alpha=0.6, zorder=12)
            
            # 添加标签（无背景框，合适字体大小）
            if target_x > x:
                ha_alignment = 'left'
            else:
                ha_alignment = 'right'
                
            ax.annotate(gene_name, (target_x, target_y), 
                       xytext=(0, 0), textcoords='offset points', 
                       fontsize=7.5, alpha=0.9, ha=ha_alignment, va='center',
                       zorder=15)
            return


def plot_go_classification(gene_go_annotations, output_path=None, top_n=10, min_genes=2,
                           bp_color='#F4B8C1', cc_color='#55aaff', mf_color='#8F85C2',
                           show_grid=True, bar_height=0.8, bar_edge_width=0.5,
                           value_label_fontsize=9, pathway_label_fontsize=10,
                           title_fontsize=14, label_fontsize=12, tick_fontsize=10,
                           legend_fontsize=9, legend_width=None, fdr_colorbar_fontsize=9):
    """
    Plot GO Classification Chart - Display GO terms grouped by MF, CC, BP categories
    Uses the same data source as regular pathway view, but categorized by function type
    
    Parameters:
    gene_go_annotations: dict - Gene GO annotations, format: {gene_symbol: {'MF': [GO_ids], 'CC': [GO_ids], 'BP': [GO_ids]}}
    output_path: str - Output image path, if None, display image
    top_n: int - Number of top N GO terms to display in each category
    min_genes: int - Minimum number of genes per GO term
    
    Returns:
    matplotlib.figure.Figure - GO classification chart object
    """
    if not gene_go_annotations:
        return None
    
    # Debug: Print information about input data
    total_genes = len(gene_go_annotations)
    print(f"DEBUG: Processing {total_genes} genes for GO classification")
    print(f"DEBUG: Sample genes: {list(gene_go_annotations.keys())[:5] if len(gene_go_annotations) > 5 else list(gene_go_annotations.keys())}")
    
    # Check a sample gene's GO structure
    if gene_go_annotations:
        sample_gene = next(iter(gene_go_annotations.keys()))
        sample_data = gene_go_annotations[sample_gene]
        print(f"DEBUG: Sample gene {sample_gene} GO structure: {sample_data}")
        for category in ['MF', 'CC', 'BP']:
            if category in sample_data:
                print(f"DEBUG: {category} terms for {sample_gene}: {len(sample_data[category])} terms")
                if sample_data[category]:
                    print(f"DEBUG: First few {category} terms: {sample_data[category][:3]}")
    
    # Convert to the same format as regular pathway view
    # Create pathway to gene mapping from GO annotations
    pathway_genes_map = {}
    
    # Process each gene's GO annotations
    for gene_symbol, go_categories in gene_go_annotations.items():
        if isinstance(go_categories, dict):
            # Process each GO category (MF, CC, BP)
            for category_name, go_ids in go_categories.items():
                if isinstance(go_ids, list):
                    # Process each GO ID in this category
                    for go_id in go_ids:
                        if isinstance(go_id, str):
                            # Create pathway ID with category prefix for classification
                            pathway_id = f"{category_name}:{go_id}"
                            
                            # Update pathway to gene mapping (same as regular pathway view)
                            if pathway_id not in pathway_genes_map:
                                pathway_genes_map[pathway_id] = []
                            if gene_symbol not in pathway_genes_map[pathway_id]:
                                pathway_genes_map[pathway_id].append(gene_symbol)
    
    print(f"DEBUG: Created pathway mapping with {len(pathway_genes_map)} pathways")
    
    # Convert to DataFrame format (same as regular pathway view)
    pathway_df = pd.DataFrame([
        {'pathway_id': pathway, 'gene_count': len(genes)}
        for pathway, genes in pathway_genes_map.items()
        if len(genes) >= min_genes
    ])
    
    if pathway_df.empty:
        print("DEBUG: No pathways meet minimum gene requirement")
        return None
    
    print(f"DEBUG: Pathway DataFrame has {len(pathway_df)} entries")
    
    # Separate pathways by category for classification view
    category_data = {'MF': [], 'CC': [], 'BP': []}
    
    for _, row in pathway_df.iterrows():
        pathway_id = row['pathway_id']
        # Extract category from pathway ID (format: "CATEGORY:GO_ID")
        if ':' in pathway_id:
            category = pathway_id.split(':')[0]
            if category in category_data:
                # Store the original pathway ID and gene count
                category_data[category].append({
                    'pathway_id': pathway_id,
                    'gene_count': row['gene_count'],
                    'go_term': pathway_id.split(':', 1)[1]  # Extract GO term without category prefix
                })
    
    # Sort each category by gene count and take top N
    for category in category_data:
        category_data[category].sort(key=lambda x: x['gene_count'], reverse=True)
        category_data[category] = category_data[category][:top_n]
        print(f"DEBUG: Category {category} has {len(category_data[category])} pathways after filtering")
    
    # Create separate plots for each category
    all_categories = ['MF', 'CC', 'BP']
    category_names = {'MF': 'Molecular Function', 'CC': 'Cellular Component', 'BP': 'Biological Process'}
    category_abbreviations = {'MF': 'MF', 'CC': 'CC', 'BP': 'BP'}
    colors = {'MF': mf_color, 'CC': cc_color, 'BP': bp_color}
    
    # Filter to only categories that have data
    categories = [cat for cat in all_categories if category_data[cat]]
    
    if not categories:
        print("DEBUG: No categories have data after filtering")
        return None
    
    category_layout = {}
    for category in categories:
        category_pathways = category_data[category]
        go_terms = [item['go_term'] for item in category_pathways]
        pathway_labels = [
            _go_classification_display_label(go_term)
            for go_term in go_terms
        ]
        category_layout[category] = {
            'labels': pathway_labels,
            'height': _pathway_panel_height_for_labels(pathway_labels, min_height=2.4)
        }

    # Create subplots only for categories with data
    num_panels = len(categories)
    height_ratios = [category_layout[category]['height'] for category in categories]
    fig_height = max(6, 1.8 + sum(height_ratios))
    fig, axes = plt.subplots(num_panels, 1, figsize=(14, fig_height), gridspec_kw={'height_ratios': height_ratios})
    
    # Ensure axes is always iterable (single subplot returns a single Axes, not array)
    if num_panels == 1:
        axes = [axes]
    
    for idx, category in enumerate(categories):
        ax = axes[idx]
        
        # Get data for current category
        category_pathways = category_data[category]
        
        y_pos = range(len(category_pathways))
        
        # Extract gene counts and GO terms
        gene_counts = [item['gene_count'] for item in category_pathways]
        go_terms = [item['go_term'] for item in category_pathways]
        
        # Create horizontal bar chart
        bars = ax.barh(y_pos, gene_counts, height=bar_height, color=colors[category], alpha=0.8, edgecolor='white', linewidth=bar_edge_width)
        
        # Prepare labels without hiding GO term text
        pathway_labels = category_layout[category]['labels']
        
        # Set labels
        ax.set_yticks(y_pos)
        ax.set_yticklabels(pathway_labels, fontfamily='Arial', fontsize=pathway_label_fontsize)
        for tick_label in ax.get_yticklabels():
            tick_label.set_linespacing(0.92)
        ax.tick_params(axis='y', pad=6)
        
        # Add count labels to bars with enough right-side room.
        max_count = max(gene_counts) if gene_counts else 1
        value_offset = max(0.20, max_count * 0.045)
        right_padding = max(0.75, max_count * 0.22)
        ax.set_xlim(0, max_count + right_padding)
        for i, (bar, count) in enumerate(zip(bars, gene_counts)):
            ax.text(
                float(count) + value_offset,
                bar.get_y() + bar.get_height() / 2,
                str(count),
                va='center',
                ha='left',
                fontfamily='Arial',
                fontsize=value_label_fontsize,
                clip_on=False,
            )
        
        # Set axis labels
        ax.set_ylabel('')
        
        # Invert y-axis so highest counts are at the top
        ax.invert_yaxis()
        
        # Add grid
        if show_grid:
            ax.grid(axis='x', alpha=0.3, linestyle='--')
        else:
            ax.grid(False)
        ax.set_axisbelow(True)
        
        # Set x-axis limit to accommodate labels
        ax.tick_params(axis='x', labelsize=tick_fontsize)
        _apply_integer_count_axis(ax, axis='x')
        
        print(f"DEBUG: Category {category} displaying {len(category_pathways)} terms, max count: {max_count}")
    
    # Add overall title
    fig.suptitle('GO Classification Analysis - Distribution by Category', 
                fontfamily='Arial', fontweight='bold', fontsize=title_fontsize, y=0.97)
    
    # Add category color legend at the bottom
    from matplotlib.patches import Patch
    legend_elements = []
    for cat in categories:
        legend_elements.append(
            Patch(facecolor=colors[cat], edgecolor='white',
                  label=f'{cat} ({category_names[cat]})')
        )
    if legend_elements:
        go_legend = fig.legend(handles=legend_elements,
                   loc='lower center',
                   bbox_to_anchor=(0.5, 0.01),
                   ncol=len(legend_elements),
                   fontsize=legend_fontsize,
                   frameon=False)
        go_legend.set_draggable(True)
    
    # Single-line GO labels need stable left-side room rather than text wrapping.
    fig.subplots_adjust(left=0.38, right=0.96, top=0.93, bottom=0.065, hspace=0.24)
    
    # Save or return
    if output_path:
        plt.savefig(output_path, dpi=300, bbox_inches='tight', pad_inches=0.3)
        print(f"GO classification plot saved to: {output_path}")
    
    return fig


def plot_volcano_with_three_methods(pvalue_results, expression_df=None, output_path=None, pvalue_threshold=0.05,
                                     log2fc_threshold=1.0, plot_method='Default', top_n=10, regulation_type='Both',
                                     rank_by='log2fc', both_top_mode='overall',
                                     selected_genes=None, up_color='#F4B8C1', down_color='#A8D0E6', 
                                     ns_color='#CCCCCC', show_grid=True, include_padj_zero=False, custom_title=None,
                                     point_size=30, highlight_point_size=50, threshold_line_width=1,
                                     gene_label_fontsize=9, title_fontsize=14, label_fontsize=12,
                                     tick_fontsize=10, legend_fontsize=10, legend_marker_size=1.0,
                                     significance_col='padj'):
    """
    Plot Volcano Plot with Three Methods
    
    Parameters:
    pvalue_results: DataFrame - DataFrame containing pvalue, padj, log2fc, gene_name columns
    expression_df: DataFrame - Expression data (not used for volcano plot, kept for compatibility)
    output_path: str - Output image path, if None, display image
    pvalue_threshold: float - p-value threshold, default 0.05
    log2fc_threshold: float - log2FC threshold, default 1.0
    plot_method: str - Plotting method: 'Default', 'Specific Genes Volcano', 'Top N Genes'
    top_n: int - Number of top genes to show (for 'Top N Genes' method)
    regulation_type: str - Regulation type: 'Up-regulated', 'Down-regulated', 'Both'
    rank_by: str - Top N ranking metric: 'log2fc', 'padj', or 'pvalue'
    significance_col: str - Significance metric used for filtering and the y-axis: 'padj' or 'pvalue'
    both_top_mode: str - Both selection: 'overall' or 'per_direction'
    selected_genes: list - List of user-selected genes (for 'Specific Genes Volcano' method)
    up_color: str - Up-regulated gene color, default red
    down_color: str - Down-regulated gene color, default blue
    
    Returns:
    matplotlib.figure.Figure - Volcano plot object
    """
    if pvalue_results is None or pvalue_results.empty:
        return None
    
    significance_col = _normalize_volcano_significance_column(significance_col)

    # Check if required columns exist
    required_columns = [significance_col, 'log2fc']
    for col in required_columns:
        if col not in pvalue_results.columns:
            return None
    
    # Create copy to avoid modifying original data
    df = pvalue_results.copy()
    df['_significance'] = pd.to_numeric(df[significance_col], errors='coerce')
    df['log2fc'] = pd.to_numeric(df['log2fc'], errors='coerce')
    significance_label = 'raw p-value' if significance_col == 'pvalue' else 'adjusted p-value'
    significance_short_label = 'p' if significance_col == 'pvalue' else 'padj'
    
    df = _ensure_volcano_gene_name_column(df)
    
    # Handle invalid values
    df = df.dropna(subset=['_significance', 'log2fc'])
    
    if include_padj_zero:
        # 分离 padj=0 的基因，后续特殊处理
        padj_zero_mask = df['_significance'] == 0
        padj_zero_df = df[padj_zero_mask].copy()
        df = df[~padj_zero_mask].copy()
        df = df[df['_significance'] > 0]
    else:
        # 不包含 padj=0 的基因，直接过滤掉
        df = df[df['_significance'] > 0].copy()
        padj_zero_df = pd.DataFrame()
    
    df = df[np.isfinite(df['log2fc'])]
    
    if df.empty:
        return None
    
    # Calculate -log10 of the selected significance metric.
    df['-log10_significance'] = -np.log10(df['_significance'].clip(lower=1e-300))
    
    if plot_method == 'Default':
        # Method 1: Default volcano plot (same as current implementation)
        return _plot_volcano_default_method(df, output_path, pvalue_threshold, log2fc_threshold, up_color, down_color, custom_title, show_grid=show_grid, padj_zero_df=padj_zero_df, ns_color=ns_color,
                                            point_size=point_size, highlight_point_size=highlight_point_size,
                                            threshold_line_width=threshold_line_width,
                                            gene_label_fontsize=gene_label_fontsize,
                                            title_fontsize=title_fontsize, label_fontsize=label_fontsize,
                                            tick_fontsize=tick_fontsize, legend_fontsize=legend_fontsize,
                                            legend_marker_size=legend_marker_size,
                                            significance_label=significance_label,
                                            significance_short_label=significance_short_label)
    
    elif plot_method == 'Specific Genes Volcano':
        # Method 2: Volcano plot highlighting specific genes
        if selected_genes is None or len(selected_genes) == 0:
            return None
        return _plot_specific_genes_volcano(df, selected_genes, output_path, pvalue_threshold, log2fc_threshold, up_color, down_color, custom_title, show_grid=show_grid, padj_zero_df=padj_zero_df, ns_color=ns_color,
                                            point_size=point_size, highlight_point_size=highlight_point_size,
                                            threshold_line_width=threshold_line_width,
                                            gene_label_fontsize=gene_label_fontsize,
                                            title_fontsize=title_fontsize, label_fontsize=label_fontsize,
                                            tick_fontsize=tick_fontsize, legend_fontsize=legend_fontsize,
                                            legend_marker_size=legend_marker_size,
                                            significance_label=significance_label,
                                            significance_short_label=significance_short_label)
    
    elif plot_method == 'Top N Genes':
        # Method 3: Show top N genes by regulation type
        return _plot_top_n_genes_volcano(df, output_path, pvalue_threshold, log2fc_threshold, 
                                         top_n, regulation_type, up_color, down_color, custom_title,
                                         rank_by=rank_by, both_top_mode=both_top_mode,
                                         show_grid=show_grid, padj_zero_df=padj_zero_df, ns_color=ns_color,
                                         point_size=point_size, highlight_point_size=highlight_point_size,
                                         threshold_line_width=threshold_line_width,
                                         gene_label_fontsize=gene_label_fontsize,
                                         title_fontsize=title_fontsize, label_fontsize=label_fontsize,
                                         tick_fontsize=tick_fontsize, legend_fontsize=legend_fontsize,
                                         legend_marker_size=legend_marker_size,
                                         significance_label=significance_label,
                                         significance_short_label=significance_short_label)
    
    return None


def _plot_volcano_default_method(df, output_path, pvalue_threshold, log2fc_threshold, up_color, down_color, custom_title=None, show_grid=True, padj_zero_df=None, ns_color='#CCCCCC',
                                  point_size=30, highlight_point_size=50,
                                  threshold_line_width=1, gene_label_fontsize=9,
                                  title_fontsize=14, label_fontsize=12,
                                  tick_fontsize=10, legend_fontsize=10,
                                  legend_marker_size=1.0,
                                  significance_label='adjusted p-value',
                                  significance_short_label='padj'):
    """Plot default volcano plot"""
    fig, ax = plt.subplots(figsize=(8.27, 11.69))
    
    # Categorize genes
    _assign_volcano_categories(
        df, pvalue_threshold, log2fc_threshold, significance_col='_significance'
    )
    
    # Count genes
    up_count = (df['category'] == 'up_regulated').sum()
    down_count = (df['category'] == 'down_regulated').sum()
    not_sig_count = (df['category'] == 'not_significant').sum()
    
    colors = {'not_significant': ns_color, 'up_regulated': up_color, 'down_regulated': down_color}
    labels = {
        'not_significant': f'Not Significant ({not_sig_count})',
        'up_regulated': f'Up-regulated ({up_count})',
        'down_regulated': f'Down-regulated ({down_count})'
    }
    
    plot_order = ['not_significant', 'down_regulated', 'up_regulated']
    for category in plot_order:
        subset = df[df['category'] == category]
        if len(subset) > 0:
            ax.scatter(subset['log2fc'], subset['-log10_significance'],
                      c=colors[category], alpha=0.85, s=point_size, label=labels[category], edgecolors='none')
    
    # Add threshold lines
    ax.axhline(y=-np.log10(pvalue_threshold), color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    ax.axvline(x=log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    ax.axvline(x=-log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    
    # 计算 y 轴范围（仅基于非零 padj 基因）
    y_max = df['-log10_significance'].max() * 1.1
    if y_max < -np.log10(pvalue_threshold) * 1.5:
        y_max = -np.log10(pvalue_threshold) * 2
    
    # 处理 padj=0 基因：放在图像顶部边界
    if padj_zero_df is not None and len(padj_zero_df) > 0:
        padj_zero_df = padj_zero_df.copy()
        padj_zero_df['-log10_significance'] = y_max  # 放在顶部边界
        # 分类 padj=0 基因
        padj_zero_df['category'] = 'not_significant'
        padj_zero_df.loc[padj_zero_df['log2fc'] > log2fc_threshold, 'category'] = 'up_regulated'
        padj_zero_df.loc[padj_zero_df['log2fc'] < -log2fc_threshold, 'category'] = 'down_regulated'
        # 绘制 padj=0 基因散点（与正常基因相同样式）
        for category in plot_order:
            subset = padj_zero_df[padj_zero_df['category'] == category]
            if len(subset) > 0:
                ax.scatter(subset['log2fc'], subset['-log10_significance'],
                          c=colors[category], alpha=0.85, s=point_size, edgecolors='none')
    
    # Set axis range（考虑 padj=0 基因的 x 范围）
    all_log2fc = pd.concat([df['log2fc'], padj_zero_df['log2fc']]) if (padj_zero_df is not None and len(padj_zero_df) > 0) else df['log2fc']
    x_min = all_log2fc.min()
    x_max = all_log2fc.max()
    x_margin = (x_max - x_min) * 0.1
    ax.set_xlim(x_min - x_margin, x_max + x_margin)
    ax.set_ylim(0, y_max)
    
    # Labels and title
    ax.set_xlabel('log2(Fold Change)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel(f'-log10({significance_label})', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_title(custom_title if custom_title else 'Volcano Plot - Default', fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    
    # Threshold text
    x_pos = all_log2fc.max() * 1.25
    y_pos = -np.log10(pvalue_threshold)
    ax.text(x_pos, y_pos, f'{significance_short_label}={pvalue_threshold}', fontsize=gene_label_fontsize, color='#666666', ha='left', va='center')
    
    # Legend
    legend = ax.legend(loc='upper left', bbox_to_anchor=(1, 1), fontsize=legend_fontsize, framealpha=0.9, markerscale=legend_marker_size)
    legend.set_draggable(True)
    ax.tick_params(axis='both', labelsize=tick_fontsize)
    if show_grid:
        ax.grid(True, alpha=0.3, linestyle='-', linewidth=0.5, zorder=0)
    else:
        ax.grid(False)
    ax.set_axisbelow(True)
    ax.set_facecolor('#fafafa')
    
    plt.tight_layout(rect=[0.05, 0.05, 0.95, 0.92])
    
    if output_path:
        fig.savefig(output_path, dpi=300, bbox_inches='tight', pad_inches=0.3)
    
    return fig


def _plot_specific_genes_volcano(df, selected_genes, output_path, pvalue_threshold, log2fc_threshold, up_color, down_color, custom_title=None, show_grid=True, padj_zero_df=None, ns_color='#CCCCCC',
                                  point_size=30, highlight_point_size=50,
                                  threshold_line_width=1, gene_label_fontsize=9,
                                  title_fontsize=14, label_fontsize=12,
                                  tick_fontsize=10, legend_fontsize=10,
                                  legend_marker_size=1.0,
                                  significance_label='adjusted p-value',
                                  significance_short_label='padj'):
    """Plot volcano plot highlighting specific genes"""
    fig, ax = plt.subplots(figsize=(8.27, 11.69))
    
    # 先计算 y_max（基于非零 padj 基因）
    y_max = df['-log10_significance'].max() * 1.1
    if y_max < -np.log10(pvalue_threshold) * 1.5:
        y_max = -np.log10(pvalue_threshold) * 2
    
    # 合并 padj=0 基因到 df 中（放在顶部边界）
    if padj_zero_df is not None and len(padj_zero_df) > 0:
        padj_zero_df = padj_zero_df.copy()
        padj_zero_df['-log10_significance'] = y_max
        df = pd.concat([df, padj_zero_df], ignore_index=True)
    
    _scatter_volcano_categories(
        ax, df, pvalue_threshold, log2fc_threshold, up_color, down_color,
        ns_color=ns_color, point_size=point_size, alpha=0.65, label_counts=True,
        significance_col='_significance', y_col='-log10_significance'
    )
    
    # Build a lowercase lookup map for case-insensitive matching
    gene_name_lower_map = {}  # lowercase -> original gene_name value
    for gn in df['gene_name'].unique():
        gene_name_lower_map[str(gn).strip().lower()] = gn
    
    # Highlight specific genes
    matched_genes = []
    unmatched_genes = []
    for gene in selected_genes:
        gene_stripped = gene.strip()
        # Try exact match first
        gene_rows = df[df['gene_name'] == gene_stripped]
        # If no exact match, try case-insensitive match
        if len(gene_rows) == 0:
            matched_name = gene_name_lower_map.get(gene_stripped.lower())
            if matched_name is not None:
                gene_rows = df[df['gene_name'] == matched_name]
        # If still no match, try matching against gene_id column
        if len(gene_rows) == 0 and 'gene_id' in df.columns:
            gene_rows = df[df['gene_id'].astype(str).str.strip() == gene_stripped]
        
        if len(gene_rows) > 0:
            matched_genes.append(gene)
            for idx, row in gene_rows.iterrows():
                color = _volcano_color_for_row(
                    row, pvalue_threshold, log2fc_threshold, up_color, down_color,
                    ns_color='#666666', selected=True, significance_col='_significance'
                )
                
                ax.scatter(row['log2fc'], row['-log10_significance'],
                          c=color, alpha=0.9, s=highlight_point_size, 
                          edgecolors='black', linewidths=1, zorder=5)
                
                # Add gene label
                ax.annotate(_volcano_display_label(row, fallback=gene), 
                          xy=(row['log2fc'], row['-log10_significance']),
                          xytext=(5, 5), textcoords='offset points',
                          fontsize=gene_label_fontsize, fontweight='bold', fontfamily='Arial',
                          bbox=dict(boxstyle='round,pad=0.3', facecolor='yellow', 
                                   alpha=0.7, edgecolor='black'),
                          zorder=6)
        else:
            unmatched_genes.append(gene)
    
    # Add threshold lines
    ax.axhline(y=-np.log10(pvalue_threshold), color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    ax.axvline(x=log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    ax.axvline(x=-log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    
    # Set axis range
    x_min = df['log2fc'].min()
    x_max = df['log2fc'].max()
    x_margin = (x_max - x_min) * 0.1
    ax.set_xlim(x_min - x_margin, x_max + x_margin)
    ax.set_ylim(0, y_max)
    
    # Labels and title
    ax.set_xlabel('log2(Fold Change)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel(f'-log10({significance_label})', fontsize=label_fontsize, fontfamily='Arial')
    genes_str = ', '.join(matched_genes[:10])
    if len(matched_genes) > 10:
        genes_str += f'... (+{len(matched_genes)-10} more)'
    title = f'Volcano Plot - Specific Genes: {genes_str}' if matched_genes else 'Volcano Plot - No Matching Genes Found'
    if unmatched_genes:
        unmatched_str = ', '.join(unmatched_genes[:5])
        if len(unmatched_genes) > 5:
            unmatched_str += f'... (+{len(unmatched_genes)-5} more)'
        title += f'\n(Not found: {unmatched_str})'
    ax.set_title(custom_title if custom_title else title, fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    
    # Threshold text
    x_pos = df['log2fc'].max() * 1.25
    y_pos = -np.log10(pvalue_threshold)
    ax.text(x_pos, y_pos, f'{significance_short_label}={pvalue_threshold}', fontsize=gene_label_fontsize, color='#666666', ha='left', va='center')
    
    # Legend
    legend = ax.legend(loc='upper left', bbox_to_anchor=(1, 1), fontsize=legend_fontsize, framealpha=0.9, markerscale=legend_marker_size)
    legend.set_draggable(True)
    ax.tick_params(axis='both', labelsize=tick_fontsize)
    if show_grid:
        ax.grid(True, alpha=0.3, linestyle='-', linewidth=0.5, zorder=0)
    else:
        ax.grid(False)
    ax.set_axisbelow(True)
    ax.set_facecolor('#fafafa')
    
    plt.tight_layout(rect=[0.05, 0.05, 0.95, 0.92])
    
    if output_path:
        fig.savefig(output_path, dpi=300, bbox_inches='tight', pad_inches=0.3)
    
    return fig


def _plot_specific_genes_heatmap(pvalue_df, expression_df, selected_genes, output_path, up_color, down_color):
    """Plot heatmap for specific genes from volcano plot results"""
    import seaborn as sns
    from scipy import stats
    from matplotlib.colors import LinearSegmentedColormap
    
    # Filter expression data for selected genes
    matched_genes = [gene for gene in selected_genes if gene in expression_df.index]
    
    if not matched_genes:
        raise ValueError("None of the specified genes found in expression data")
    
    # Extract expression data for matched genes
    heatmap_data = expression_df.loc[matched_genes].copy()
    
    # Z-score normalization by row (gene)
    data_values = heatmap_data.values.astype(float)
    row_means = np.nanmean(data_values, axis=1, keepdims=True)
    row_stds = np.nanstd(data_values, axis=1, keepdims=True)
    row_stds = np.where(row_stds == 0, 1e-10, row_stds)
    z_scores = (data_values - row_means) / row_stds
    z_scores = np.nan_to_num(z_scores, nan=0.0, posinf=0.0, neginf=0.0)
    
    heatmap_zscore = pd.DataFrame(z_scores, index=matched_genes, columns=heatmap_data.columns)
    
    # Create figure
    fig, ax = plt.subplots(figsize=(8.27, 11.69))
    
    # Create custom colormap with 8 user-specified color points (blue=low, red=high)
    custom_colors = ['#A8D0E6', '#B5D8EC', '#D4E8F2', '#EDF4F8', '#FDF0E8', '#F9D4BF', '#F0B8A8', '#F4B8C1']
    enhanced_cmap = LinearSegmentedColormap.from_list('custom_heatmap', custom_colors)
    
    # Plot heatmap
    sns.heatmap(heatmap_zscore,
                cmap=enhanced_cmap,
                center=0,
                vmin=-2, vmax=2,
                cbar=True,
                cbar_kws={'label': 'Z-score', 'shrink': 0.8},
                ax=ax,
                yticklabels=True,
                xticklabels=True)
    
    ax.set_title(f'Heatmap for Specific Genes (N={len(matched_genes)})',
                fontsize=14, fontweight='bold', fontfamily='Arial')
    ax.set_xlabel('Samples', fontsize=12, fontfamily='Arial')
    ax.set_ylabel('Genes', fontsize=12, fontfamily='Arial')
    
    plt.setp(ax.get_xticklabels(), rotation=45, ha='right', fontsize=9)
    plt.setp(ax.get_yticklabels(), fontsize=8)
    
    plt.tight_layout(rect=[0.05, 0.05, 0.95, 0.92])
    
    if output_path:
        fig.savefig(output_path, dpi=300, bbox_inches='tight', pad_inches=0.3)
    
    return fig


def _plot_top_n_genes_volcano(df, output_path, pvalue_threshold, log2fc_threshold, 
                               top_n, regulation_type, up_color, down_color, custom_title=None, show_grid=True, padj_zero_df=None, ns_color='#CCCCCC',
                               point_size=30, highlight_point_size=50,
                               threshold_line_width=1, gene_label_fontsize=9,
                               title_fontsize=14, label_fontsize=12,
                               tick_fontsize=10, legend_fontsize=10,
                               legend_marker_size=1.0, rank_by='log2fc',
                               both_top_mode='overall',
                               significance_label='adjusted p-value',
                               significance_short_label='padj'):
    """Plot volcano highlighting top N genes by regulation type"""
    fig, ax = plt.subplots(figsize=(8.27, 11.69))
    
    # 先计算 y_max（基于非零 padj 基因）
    y_max = df['-log10_significance'].max() * 1.1
    if y_max < -np.log10(pvalue_threshold) * 1.5:
        y_max = -np.log10(pvalue_threshold) * 2
    
    # 合并 padj=0 基因
    if padj_zero_df is not None and len(padj_zero_df) > 0:
        padj_zero_df = padj_zero_df.copy()
        padj_zero_df['-log10_significance'] = y_max
        padj_zero_df['_significance'] = 0.0
        df = pd.concat([df, padj_zero_df], ignore_index=True)
    
    _scatter_volcano_categories(
        ax, df, pvalue_threshold, log2fc_threshold, up_color, down_color,
        ns_color=ns_color, point_size=point_size, alpha=0.65, label_counts=True,
        significance_col='_significance', y_col='-log10_significance'
    )
    
    # Filter significant genes
    sig_df = df[
        (df['_significance'] < pvalue_threshold)
        & (abs(df['log2fc']) > log2fc_threshold)
    ].copy()
    
    if sig_df.empty:
        # No significant genes, just show the background
        ax.set_title(custom_title if custom_title else f'Volcano Plot - Top {top_n} Genes (No Significant Genes Found)',
                    fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    else:
        sig_df = _select_top_ranked_rows(
            sig_df,
            top_n=top_n,
            regulation_type=regulation_type,
            rank_by=rank_by,
            both_top_mode=both_top_mode,
        )
        
        # Color by regulation direction
        up_genes = sig_df[sig_df['log2fc'] > 0]
        down_genes = sig_df[sig_df['log2fc'] < 0]
        selected_up_color = _volcano_selected_color(up_color)
        selected_down_color = _volcano_selected_color(down_color)
        
        if len(up_genes) > 0:
            ax.scatter(up_genes['log2fc'], up_genes['-log10_significance'],
                      c=selected_up_color, alpha=0.95, s=highlight_point_size,
                      label=f'Selected Up-regulated (n={len(up_genes)})',
                      edgecolors='black', linewidths=0.7, zorder=5)
        
        if len(down_genes) > 0:
            ax.scatter(down_genes['log2fc'], down_genes['-log10_significance'],
                      c=selected_down_color, alpha=0.95, s=highlight_point_size,
                      label=f'Selected Down-regulated (n={len(down_genes)})',
                      edgecolors='black', linewidths=0.7, zorder=5)
        
        # Add gene labels
        for idx, row in sig_df.iterrows():
            ax.annotate(_volcano_display_label(row),
                       xy=(row['log2fc'], row['-log10_significance']),
                       xytext=(5, 5),
                       textcoords='offset points',
                       fontsize=gene_label_fontsize,
                       fontfamily='Arial',
                       bbox=dict(boxstyle='round,pad=0.3', facecolor='white',
                                edgecolor='gray', alpha=0.7))
    
    # Add threshold lines
    ax.axhline(y=-np.log10(pvalue_threshold), color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    ax.axvline(x=log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    ax.axvline(x=-log2fc_threshold, color='#666666', linestyle='--', alpha=0.8, linewidth=threshold_line_width)
    
    # Set axis range
    x_min = df['log2fc'].min()
    x_max = df['log2fc'].max()
    x_margin = (x_max - x_min) * 0.1
    ax.set_xlim(x_min - x_margin, x_max + x_margin)
    ax.set_ylim(0, y_max)
    
    # Labels and title
    ax.set_xlabel('log2(Fold Change)', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel(f'-log10({significance_label})', fontsize=label_fontsize, fontfamily='Arial')
    reg_label = f'{regulation_type}' if regulation_type != 'Both' else 'Up/Down'
    if regulation_type == 'Both' and _normalize_both_top_mode(both_top_mode) == 'per_direction':
        reg_label = f'{reg_label} per Direction'
    rank_metric = _normalize_top_rank_metric(rank_by)
    rank_label = 'padj' if rank_metric == 'padj' else 'pvalue' if rank_metric == 'pvalue' else '|log2FC|'
    ax.set_title(custom_title if custom_title else f'Volcano Plot - Top {top_n} {reg_label} Genes by {rank_label}',
                fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    
    # Threshold text
    x_pos = df['log2fc'].max() * 1.25
    y_pos = -np.log10(pvalue_threshold)
    ax.text(x_pos, y_pos, f'{significance_short_label}={pvalue_threshold}', fontsize=gene_label_fontsize, color='#666666', ha='left', va='center')
    
    # Legend
    legend = ax.legend(loc='upper left', bbox_to_anchor=(1, 1), fontsize=legend_fontsize, framealpha=0.9, markerscale=legend_marker_size)
    legend.set_draggable(True)
    ax.tick_params(axis='both', labelsize=tick_fontsize)
    if show_grid:
        ax.grid(True, alpha=0.3, linestyle='-', linewidth=0.5, zorder=0)
    else:
        ax.grid(False)
    ax.set_axisbelow(True)
    ax.set_facecolor('#fafafa')
    
    plt.tight_layout(rect=[0.05, 0.05, 0.95, 0.92])
    
    if output_path:
        fig.savefig(output_path, dpi=300, bbox_inches='tight', pad_inches=0.3)
    
    return fig


def plot_box(normalized_data, gene_name, conditions=None, output_path=None,
             colors=None, custom_title=None, show_grid=True, ax=None,
             box_width=0.5, box_line_width=2, median_line_width=2.5,
             point_size=30, point_edge_width=0.5, title_fontsize=14,
             label_fontsize=12, tick_fontsize=10, legend_fontsize=9,
             padj=None, padj_fontsize=10, show_padj=True):
    """
    Plot box plot for gene expression data, styled similar to R ggboxplot.
    
    Parameters:
    - normalized_data: DataFrame with gene expression data (rows=genes, cols=samples)
    - gene_name: str, gene name to plot
    - conditions: dict, group conditions {group_name: [column_names]}
    - output_path: str, save path
    - colors: list of colors for each group, default ['#e04d39', '#5bbad6', '#1e9f86', '#f0a500', '#7b68ee']
    - custom_title: str, custom title
    - padj: float, adjusted p-value for the selected gene
    - show_padj: bool, write the selected gene's padj in the plot
    
    Returns:
    matplotlib.figure.Figure - Box plot figure object
    """
    import matplotlib.patches as mpatches
    from matplotlib.colors import to_rgba
    
    if normalized_data is None or normalized_data.empty:
        return None
    
    # Check if gene exists
    if gene_name not in normalized_data.index:
        print(f"Gene {gene_name} does not exist in data")
        return None
    
    # Default colors (similar to R palette)
    if colors is None:
        colors = ['#e04d39', '#5bbad6', '#1e9f86', '#f0a500', '#7b68ee', '#ff6f91', '#845EC2']
    
    # Set global font
    plt.rcParams['font.family'] = 'Arial'
    plt.rcParams['font.size'] = 7
    
    if ax is None:
        fig, ax = plt.subplots(figsize=(8, 8))
    else:
        fig = ax.get_figure()
    
    # Prepare data: group by conditions
    grouped_data = []
    group_names = []
    group_colors = []
    
    if conditions:
        for idx, (group_name, columns) in enumerate(conditions.items()):
            valid_cols = [c for c in columns if c in normalized_data.columns]
            if valid_cols:
                values = normalized_data.loc[gene_name, valid_cols].values.astype(float)
                grouped_data.append(values)
                group_names.append(group_name)
                group_colors.append(colors[idx % len(colors)])
    else:
        # If no conditions are provided, infer them from common replicate names.
        detected_groups = _infer_expression_conditions_from_columns(normalized_data.columns)
        
        for idx, (gname, cols) in enumerate(detected_groups.items()):
            values = normalized_data.loc[gene_name, cols].values.astype(float)
            grouped_data.append(values)
            group_names.append(gname)
            group_colors.append(colors[idx % len(colors)])
    
    if not grouped_data:
        print(f"No valid data found for gene {gene_name}")
        return None
    
    # Draw boxplot (R ggboxplot style)
    positions = list(range(1, len(grouped_data) + 1))
    bp = ax.boxplot(grouped_data, positions=positions, widths=box_width,
                    patch_artist=True, showfliers=True,
                    notch=False, showmeans=False)
    
    # Style: white fill + colored border (like R color = Group)
    for idx, (box, median, flier) in enumerate(zip(
            bp['boxes'], bp['medians'], bp['fliers'])):
        color = group_colors[idx]
        # Box: white fill + colored border
        box.set(facecolor='white', edgecolor=color, linewidth=box_line_width)
        # Median line: colored
        median.set(color=color, linewidth=median_line_width)
        # Fliers: colored
        flier.set(marker='o', markerfacecolor=color, markeredgecolor=color,
                  markersize=5, alpha=0.6)
    
    # Whiskers and caps (paired per group)
    for idx in range(len(grouped_data)):
        color = group_colors[idx]
        # Whiskers: 2 per box
        bp['whiskers'][idx * 2].set(color=color, linewidth=1.5, linestyle='-')
        bp['whiskers'][idx * 2 + 1].set(color=color, linewidth=1.5, linestyle='-')
        # Caps: 2 per box
        bp['caps'][idx * 2].set(color=color, linewidth=1.5)
        bp['caps'][idx * 2 + 1].set(color=color, linewidth=1.5)
    
    # Add jittered scatter overlay (like R add = "point")
    for idx, data in enumerate(grouped_data):
        x = np.random.normal(positions[idx], 0.04, size=len(data))
        base_rgba = to_rgba(group_colors[idx], alpha=0.72)
        edge_rgba = to_rgba(group_colors[idx])
        dark_edge = (
            edge_rgba[0] * 0.72,
            edge_rgba[1] * 0.72,
            edge_rgba[2] * 0.72,
            1.0,
        )
        ax.scatter(x, data, facecolors=base_rgba, s=point_size,
                   edgecolors=dark_edge, linewidths=point_edge_width, zorder=5)
    
    # Stata-style theme
    ax.set_facecolor('#f0f0f0')  # Light gray background
    if show_grid:
        ax.grid(True, axis='y', color='white', linewidth=1, alpha=0.8)
    else:
        ax.grid(False)
    ax.set_axisbelow(True)
    
    # Labels and title
    ax.set_xticks(positions)
    ax.set_xticklabels(group_names, fontsize=tick_fontsize, fontfamily='Arial')
    ax.set_ylabel('Expression Value', fontsize=label_fontsize, fontfamily='Arial')
    ax.set_title(custom_title or f'Box Plot - {gene_name}',
                 fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')

    if show_padj:
        resolved_padj = (
            padj if padj is not None else
            _resolve_gene_padj(normalized_data, gene_name, conditions=conditions)
        )
        _annotate_gene_padj(ax, resolved_padj, fontsize=padj_fontsize)
    
    # Remove top/right spines, lighten left/bottom
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_color('#cccccc')
    ax.spines['bottom'].set_color('#cccccc')
    
    # Legend
    legend_patches = [mpatches.Patch(edgecolor=c, facecolor=c, linewidth=2, label=name)
                      for c, name in zip(group_colors, group_names)]
    ax.legend(handles=legend_patches, loc='upper right', fontsize=legend_fontsize, framealpha=0.9)
    
    # Y-axis expand 10%
    y_min, y_max = ax.get_ylim()
    y_range = y_max - y_min
    ax.set_ylim(y_min - y_range * 0.1, y_max + y_range * 0.1)
    
    plt.tight_layout()
    
    # Save or return
    if output_path:
        fig.savefig(output_path, dpi=300, bbox_inches='tight', pad_inches=0.3)
        print(f"Box plot saved to: {output_path}")
    
    return fig


def _wrap_chord_chart_label(value, max_chars=30):
    """Wrap long Chord Chart labels into two word-preserving lines."""
    text = ' '.join(('' if value is None else str(value)).strip().split())
    if not text:
        return ''
    max_chars = max(8, int(max_chars or 30))
    words = text.split()
    if len(text) <= max_chars or len(words) <= 1:
        return text

    target = len(text) / 2.0
    best_left = words[0]
    best_right = ' '.join(words[1:])
    best_score = None
    for split_index in range(1, len(words)):
        left = ' '.join(words[:split_index])
        right = ' '.join(words[split_index:])
        overflow = max(0, len(left) - max_chars) + max(0, len(right) - max_chars)
        score = abs(len(left) - target) + abs(len(right) - target) + overflow * 4
        if best_score is None or score < best_score:
            best_score = score
            best_left = left
            best_right = right
    return '\n'.join((best_left, best_right))


def _full_chord_chart_pathway_label(value, max_chars=36):
    """Return the complete original pathway text, wrapped without dropping content."""
    full_text = _clean_pathway_display_text(value)
    return _wrap_chord_chart_label(full_text, max_chars=max_chars)


def _chord_chart_label_rotation_alignment(angle_deg):
    norm_deg = float(angle_deg) % 360.0
    if 0 <= norm_deg <= 90 or 270 <= norm_deg <= 360:
        return 'left', float(angle_deg)
    return 'right', float(angle_deg) + 180.0


def _chord_chart_gene_label_anchor_angle(anchor_values, theta1, theta2):
    fallback = (float(theta1) + float(theta2)) / 2.0
    clean_values = []
    for value in anchor_values or []:
        try:
            value = float(value)
        except (TypeError, ValueError):
            continue
        if not np.isfinite(value):
            continue
        while value - fallback > 180.0:
            value -= 360.0
        while value - fallback < -180.0:
            value += 360.0
        clean_values.append(value)
    if not clean_values:
        return fallback
    return float(np.mean(clean_values))


def plot_chord_chart(pathway_genes, output_path=None, pathway_colors=None,
                     custom_title=None, show_grid=True, transparency=0.5, pvalue_data=None, pv_min_color='#FF6B6B', pv_max_color='#6B9FFF', fdr_threshold=0.05,
                     pathway_arc_width=0.07, gene_link_width=1.0, pathway_label_fontsize=10, gene_label_fontsize=None, title_fontsize=14, legend_fontsize=9, fdr_colorbar_fontsize=9,
                     ax=None, pathway_filter=None, pathway_match='contains'):
    """
    Draw a bipartite Chord Chart: pathways on upper half, genes on lower half.
    Chords connect each gene to its pathway(s).

    Parameters:
    - pathway_genes: dict, {pathway_name: [gene1, gene2]} mapping
    - output_path: optional save path
    - pathway_colors: list, colors for each pathway (in pathway order)
    - custom_title: optional title
    - show_grid: whether to show grid (unused, kept for API compat)
    - transparency: chord transparency (0-1), default 0.5
    - pvalue_data: dict, {pathway_name: fdr_value} for FDR colormap coloring

    Returns: matplotlib figure
    """
    import matplotlib.patches as mpatches

    default_colors = ['#E64B35', '#4DBBD5', '#00A087', '#3C5488', '#F39B7F',
                      '#8491B4', '#91D1C2', '#DC0000', '#7E6148', '#B09C85']

    pathway_queries = _parse_pathway_filter_queries(pathway_filter)
    pathway_genes = filter_pathway_genes(
        pathway_genes,
        pathway_filter=pathway_queries,
        match_mode=pathway_match,
    )
    if not pathway_genes:
        return None

    # --- 1. Data preparation ---
    pathways = list(pathway_genes.keys())
    
    # When pvalue_data exists, sort pathways by p-value ascending (most significant first)
    if pvalue_data is not None:
        pvalue_data_lower = {k.lower(): v for k, v in pvalue_data.items()}
        def _get_chord_chart_pval(pw_name):
            matched_value = _lookup_by_pathway_name(pw_name, pvalue_data_lower)
            try:
                matched_value = float(matched_value)
            except (TypeError, ValueError):
                return 999
            return matched_value if np.isfinite(matched_value) else 999
        pathways = sorted(pathways, key=lambda p: _get_chord_chart_pval(p))
    
    n_pw = len(pathways)

    # Collect all genes and count how many pathways each gene belongs to
    gene_pw_count = {}  # gene -> number of pathways it belongs to
    gene_pw_list = {}   # gene -> list of pathway indices
    for pi, pw in enumerate(pathways):
        for g in pathway_genes[pw]:
            if g not in gene_pw_count:
                gene_pw_count[g] = 0
                gene_pw_list[g] = []
            gene_pw_count[g] += 1
            gene_pw_list[g].append(pi)

    # Sort genes: shared genes first (desc by pathway count), then alphabetical
    genes = sorted(gene_pw_count.keys(), key=lambda g: (-gene_pw_count[g], g))
    n_genes = len(genes)
    gene_idx = {g: i for i, g in enumerate(genes)}

    if n_genes == 0:
        return None
    if gene_label_fontsize is None:
        gene_label_fontsize = pathway_label_fontsize
    requested_label_fontsize = max(8.0, float(pathway_label_fontsize), float(gene_label_fontsize))
    label_density = max(n_genes + n_pw, 1)
    if label_density <= 60:
        density_limited_fontsize = 10.0
    elif label_density <= 110:
        density_limited_fontsize = 9.0
    else:
        density_limited_fontsize = 8.0
    shared_label_fontsize = max(7.0, min(requested_label_fontsize, density_limited_fontsize))
    if n_genes <= 45:
        gene_density_fontsize = min(shared_label_fontsize, 6.2)
    elif n_genes <= 80:
        gene_density_fontsize = 5.2
    elif n_genes <= 120:
        gene_density_fontsize = 4.6
    else:
        gene_density_fontsize = 4.0
    gene_display_fontsize = max(4.0, min(float(gene_label_fontsize), gene_density_fontsize))
    pathway_display_fontsize = shared_label_fontsize
    visible_gene_label_indices = set(range(n_genes))

    # Colors for pathways
    if pvalue_data is not None:
        from matplotlib.colors import Normalize, LinearSegmentedColormap, to_rgb, TwoSlopeNorm
        min_rgb = to_rgb(pv_min_color)
        max_rgb = to_rgb(pv_max_color)
        mid_rgb = (1.0, 1.0, 1.0)
        cmap = LinearSegmentedColormap.from_list('pv_cmap', [min_rgb, mid_rgb, max_rgb])
        # Match FDR values to pathways (case-insensitive fuzzy matching)
        pw_fdr_values = []
        pvalue_data_lower = {k.lower(): v for k, v in pvalue_data.items()}
        for pw in pathways:
            matched_fdr = _lookup_by_pathway_name(pw, pvalue_data_lower)
            pw_fdr_values.append(matched_fdr if matched_fdr is not None else 0.25)
        vmin_cc = min(pw_fdr_values) if pw_fdr_values else 0
        vmax_cc = max(pw_fdr_values) if pw_fdr_values else 0.25
        if vmax_cc <= 0:
            vmax_cc = 0.25
        vcenter_cc = fdr_threshold
        if vcenter_cc <= vmin_cc:
            vcenter_cc = vmin_cc + (vmax_cc - vmin_cc) * 0.01
        if vcenter_cc >= vmax_cc:
            vcenter_cc = vmax_cc - (vmax_cc - vmin_cc) * 0.01
        if vmin_cc == vmax_cc:
            norm = Normalize(vmin=vmin_cc, vmax=vmax_cc + 0.001)
        else:
            norm = TwoSlopeNorm(vmin=vmin_cc, vcenter=vcenter_cc, vmax=vmax_cc)
        pw_colors = [cmap(norm(fdr)) for fdr in pw_fdr_values]
    elif pathway_colors is None:
        pw_colors = [default_colors[i % len(default_colors)] for i in range(n_pw)]
    else:
        pw_colors = list(pathway_colors)
        while len(pw_colors) < n_pw:
            pw_colors.append(default_colors[len(pw_colors) % len(default_colors)])

    # --- 2. Layout: compute arc spans ---
    # Pathway arc width = number of genes in that pathway
    pw_widths = np.array([len(pathway_genes[pw]) for pw in pathways], dtype=float)
    # Gene arc width = number of pathways the gene belongs to
    gene_widths = np.array([gene_pw_count[g] for g in genes], dtype=float)

    total_pw_width = pw_widths.sum()
    total_gene_width = gene_widths.sum()
    total_width = total_pw_width + total_gene_width

    # Gaps
    pw_gap_deg = 1.5    # gap between pathway arcs
    gene_gap_deg = 1.45  # gap between gene arcs
    region_gap_deg = 6.0  # gap between pathway region and gene region

    total_gap = pw_gap_deg * max(n_pw - 1, 0) + gene_gap_deg * max(n_genes - 1, 0) + region_gap_deg * 2
    available_deg = 360.0 - total_gap
    if available_deg <= 0:
        available_deg = 300.0
        pw_gap_deg = 0.5
        gene_gap_deg = 0.35
        region_gap_deg = 2.0
        total_gap = pw_gap_deg * max(n_pw - 1, 0) + gene_gap_deg * max(n_genes - 1, 0) + region_gap_deg * 2
        available_deg = 360.0 - total_gap

    # Distribute available degrees proportionally
    pw_total_deg = available_deg * (total_pw_width / total_width)
    gene_total_deg = available_deg * (total_gene_width / total_width)

    pw_angles = (pw_widths / total_pw_width * pw_total_deg) if total_pw_width > 0 else np.zeros(n_pw)
    gene_angles = (gene_widths / total_gene_width * gene_total_deg) if total_gene_width > 0 else np.zeros(n_genes)

    # Pathways: upper half (180° to 360°, i.e. left-top to right-top)
    # Genes: lower half (0° to 180°, i.e. right-bottom to left-bottom)
    pw_starts = np.zeros(n_pw)
    current_angle = 180.0 + region_gap_deg / 2.0  # start from left, going counter-clockwise upward
    for i in range(n_pw):
        pw_starts[i] = current_angle
        current_angle += pw_angles[i]
        if i < n_pw - 1:
            current_angle += pw_gap_deg

    # Genes: from 180° going clockwise (decreasing angle) into lower half
    gene_starts = np.zeros(n_genes)
    current_angle = 180.0 - region_gap_deg / 2.0  # start from left, going clockwise downward
    for i in range(n_genes):
        gene_starts[i] = current_angle - gene_angles[i]
        current_angle = gene_starts[i]
        if i < n_genes - 1:
            current_angle -= gene_gap_deg

    # --- 3. Drawing ---
    if ax is None:
        fig_size = max(18.0, min(34.0, 13.5 + max(n_pw, n_genes) * 0.105))
        fig, ax = plt.subplots(figsize=(fig_size, fig_size))
    else:
        fig = ax.get_figure()
        fig_size = max(fig.get_size_inches())

    outer_r = 1.16
    sector_width = pathway_arc_width
    inner_r = outer_r - sector_width
    pathway_label_radius = outer_r + 0.28
    gene_label_radius = outer_r + 0.18
    gene_label_layout = 'radial_aligned'
    axis_limit = max(2.25, gene_label_radius + 0.42)
    ax.set_xlim(-axis_limit, axis_limit)
    ax.set_ylim(-axis_limit, axis_limit)
    ax.set_aspect('equal')
    ax.axis('off')
    ax.set_autoscale_on(False)
    ax._vis_keep_artist_sizes_on_scroll = True
    chord_export_artists = []

    # --- 3a. Draw pathway arcs (upper half) ---
    # Track sub-arc positions within each pathway arc for chord endpoints
    # Each pathway arc is subdivided among its genes
    pw_sub_positions = {}  # pw_index -> {gene: angle_position}
    for pi, pw in enumerate(pathways):
        theta1 = pw_starts[pi]
        theta2 = pw_starts[pi] + pw_angles[pi]
        wedge = mpatches.Wedge(
            (0, 0), outer_r, theta1, theta2,
            width=sector_width, facecolor=pw_colors[pi], edgecolor='white',
            linewidth=0.5, alpha=0.9
        )
        ax.add_patch(wedge)

        # Subdivide arc among genes in this pathway
        gene_list = pathway_genes[pw]
        n_g = len(gene_list)
        pw_sub_positions[pi] = {}
        if n_g > 0:
            sub_span = pw_angles[pi] / n_g
            for gi_local, g in enumerate(gene_list):
                # Position = center of this gene's sub-arc within pathway arc
                pos_angle = theta1 + sub_span * (gi_local + 0.5)
                pw_sub_positions[pi][g] = pos_angle

        # Label
        mid_deg = (theta1 + theta2) / 2.0
        mid_rad = np.radians(mid_deg)
        lx = pathway_label_radius * np.cos(mid_rad)
        ly = pathway_label_radius * np.sin(mid_rad)
        label = _full_chord_chart_pathway_label(pw, max_chars=28)
        ha, rotation = _chord_chart_label_rotation_alignment(mid_deg)
        pathway_text = ax.text(lx, ly, label, ha=ha, va='center', fontsize=pathway_display_fontsize, fontfamily='Arial',
                rotation=rotation, rotation_mode='anchor', multialignment=ha, linespacing=1.08,
                clip_on=False, zorder=6)
        chord_export_artists.append(pathway_text)

    # --- 3b. Draw gene arcs (lower half) ---
    gene_sub_positions = {}  # gene_index -> {pw_index: angle_position}
    for gi, g in enumerate(genes):
        theta1 = gene_starts[gi]
        theta2 = theta1 + gene_angles[gi]
        wedge = mpatches.Wedge(
            (0, 0), outer_r, theta1, theta2,
            width=sector_width, facecolor='#D0D0D0', edgecolor='white',
            linewidth=0.5, alpha=0.9
        )
        ax.add_patch(wedge)

        # Subdivide arc among pathways this gene belongs to
        pw_list = gene_pw_list[g]
        n_p = len(pw_list)
        gene_sub_positions[gi] = {}
        if n_p > 0:
            sub_span = gene_angles[gi] / n_p
            for pi_local, pi in enumerate(pw_list):
                pos_angle = theta1 + sub_span * (pi_local + 0.5)
                gene_sub_positions[gi][pi] = pos_angle

        # Label - anchor the visible name to the center of this gene's chord endpoints.
        anchor_values = list(gene_sub_positions[gi].values())
        label_anchor_deg = _chord_chart_gene_label_anchor_angle(
            anchor_values,
            theta1,
            theta2,
        )
        label_anchor_rad = np.radians(label_anchor_deg)
        lx = gene_label_radius * np.cos(label_anchor_rad)
        ly = gene_label_radius * np.sin(label_anchor_rad)
        label_text = _wrap_chord_chart_label(g, max_chars=12)
        ha, rotation = _chord_chart_label_rotation_alignment(label_anchor_deg)
        gene_text = ax.text(lx, ly, label_text, ha=ha, va='center', fontsize=gene_display_fontsize,
                fontfamily='Arial', rotation=rotation, rotation_mode='anchor',
                color='#333333', fontweight='medium', multialignment=ha, linespacing=1.02,
                clip_on=False, zorder=6)
        chord_export_artists.append(gene_text)
        try:
            gene_text.set_antialiased(True)
        except Exception:
            pass

    # --- 3c. Draw chords (bezier curves: pathway arc <-> gene arc) ---
    for pi, pw in enumerate(pathways):
        for g in pathway_genes[pw]:
            gi = gene_idx[g]
            # Get angle positions
            if g not in pw_sub_positions[pi] or pi not in gene_sub_positions[gi]:
                continue
            pw_angle_deg = pw_sub_positions[pi][g]
            gene_angle_deg = gene_sub_positions[gi][pi]

            pw_rad = np.radians(pw_angle_deg)
            gene_rad = np.radians(gene_angle_deg)

            x1 = inner_r * np.cos(pw_rad)
            y1 = inner_r * np.sin(pw_rad)
            x2 = inner_r * np.cos(gene_rad)
            y2 = inner_r * np.sin(gene_rad)

            # Quadratic bezier curve through near-center control point
            ctrl_factor = 0.15  # control point distance from center (0 = center)
            cx = ctrl_factor * (np.cos(pw_rad) + np.cos(gene_rad)) / 2.0
            cy = ctrl_factor * (np.sin(pw_rad) + np.sin(gene_rad)) / 2.0

            t = np.linspace(0, 1, 80)
            bx = (1 - t) ** 2 * x1 + 2 * (1 - t) * t * cx + t ** 2 * x2
            by = (1 - t) ** 2 * y1 + 2 * (1 - t) * t * cy + t ** 2 * y2

            ax.plot(bx, by, color=pw_colors[pi], alpha=transparency,
                    linewidth=gene_link_width, solid_capstyle='round')

    # --- Title ---
    title = custom_title if custom_title else 'Chord Chart'
    ax.set_title(title, fontsize=title_fontsize, fontweight='bold', fontfamily='Arial', pad=20)

    # List every pathway with its complete original text. This legend is also
    # retained in FDR-color mode so long radial labels can be read unambiguously.
    legend_handles = []
    legend_labels = []
    for pi, pw in enumerate(pathways):
        legend_handles.append(mpatches.Patch(
            facecolor=pw_colors[pi],
            edgecolor='white',
            linewidth=0.5,
            alpha=0.9,
        ))
        legend_labels.append(_full_chord_chart_pathway_label(pw, max_chars=42))
    pathway_legend_columns = max(1, int(np.ceil(len(pathways) / 16.0)))
    if legend_handles:
        pathway_legend = ax.legend(
            legend_handles,
            legend_labels,
            loc='center left',
            bbox_to_anchor=(1.02, 0.5),
            fontsize=legend_fontsize,
            title='Pathways (full names)',
            title_fontsize=legend_fontsize,
            frameon=True,
            framealpha=0.9,
            borderaxespad=0.0,
            ncol=pathway_legend_columns,
        )
        pathway_legend.set_draggable(True)
        chord_export_artists.append(pathway_legend)

    # Add FDR draggable colorbar if pvalue_data is provided
    if pvalue_data is not None:
        from matplotlib.colors import Normalize, LinearSegmentedColormap, to_rgb, TwoSlopeNorm
        min_rgb = to_rgb(pv_min_color)
        max_rgb = to_rgb(pv_max_color)
        mid_rgb = (1.0, 1.0, 1.0)
        cmap = LinearSegmentedColormap.from_list('pv_cmap', [min_rgb, mid_rgb, max_rgb])
        pw_fdr_values_cb = []
        pvalue_data_lower_cb = {k.lower(): v for k, v in pvalue_data.items()}
        for pw in pathways:
            matched_fdr = _lookup_by_pathway_name(pw, pvalue_data_lower_cb)
            pw_fdr_values_cb.append(matched_fdr if matched_fdr is not None else 0.25)
        vmin_ccb = min(pw_fdr_values_cb) if pw_fdr_values_cb else 0
        vmax_ccb = max(pw_fdr_values_cb) if pw_fdr_values_cb else 0.25
        if vmax_ccb <= 0:
            vmax_ccb = 0.25
        vcenter_ccb = fdr_threshold
        if vcenter_ccb <= vmin_ccb:
            vcenter_ccb = vmin_ccb + (vmax_ccb - vmin_ccb) * 0.01
        if vcenter_ccb >= vmax_ccb:
            vcenter_ccb = vmax_ccb - (vmax_ccb - vmin_ccb) * 0.01
        if vmin_ccb == vmax_ccb:
            norm_cb = Normalize(vmin=vmin_ccb, vmax=vmax_ccb + 0.001)
        else:
            norm_cb = TwoSlopeNorm(vmin=vmin_ccb, vcenter=vcenter_ccb, vmax=vmax_ccb)
        _create_draggable_colorbar(fig, cmap, norm_cb, label='FDR', label_fontsize=fdr_colorbar_fontsize, tick_fontsize=fdr_colorbar_fontsize)

    fig.tight_layout(rect=[0.02, 0.02, 0.80, 0.98])
    fig._chord_chart_label_fontsize = shared_label_fontsize
    fig._chord_chart_gene_label_fontsize = gene_display_fontsize
    fig._chord_chart_pathway_label_radius = pathway_label_radius
    fig._chord_chart_gene_label_radius = gene_label_radius
    fig._chord_chart_figure_size = fig_size
    fig._chord_chart_visible_gene_label_count = n_genes
    fig._chord_chart_total_gene_label_count = n_genes
    fig._chord_chart_all_gene_labels_visible = True
    fig._chord_chart_gene_label_layout = gene_label_layout
    fig._chord_chart_gene_label_guides = False
    fig._chord_chart_gene_guides_removed = True
    fig._chord_chart_gene_labels_crisp = True
    fig._chord_chart_gene_label_anchor_mode = 'gene_chord_endpoint_center'
    fig._chord_chart_pdf_export_size_inches = (fig_size, fig_size)
    fig._chord_chart_export_all_text_artists = True
    fig._chord_chart_export_extra_artists = tuple(chord_export_artists)
    fig._chord_chart_full_pathway_labels = tuple(
        _clean_pathway_display_text(pathway) for pathway in pathways
    )
    fig._chord_chart_pathway_legend_count = len(legend_labels)
    fig._chord_chart_all_pathway_names_visible = True
    fig._vis_keep_artist_sizes_on_scroll = True
    fig._vis_skip_auto_layout = True
    fig._pathway_filter_queries = pathway_queries
    fig._pathway_match_mode = pathway_match
    fig._matched_pathways = list(pathways)

    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.45,
                    bbox_extra_artists=tuple(chord_export_artists))

    return fig


def plot_pie(data, output_path=None, colors=None, custom_title=None, show_grid=True,
             pie_radius=1.0, wedge_edge_width=1.5, percent_fontsize=10, title_fontsize=14, legend_fontsize=9, legend_width=None):
    """
    Draw a Pie Chart.

    Parameters:
    - data: DataFrame with columns ['group'/'category', 'value'/'count']
            OR a Series (index=labels, values=counts)
    - colors: list of colors for each sector
    - custom_title: optional title
    - show_grid: unused, kept for API compatibility
    """
    default_colors = ['#E64B35', '#4DBBD5', '#00A087', '#3C5488', '#F39B7F',
                       '#8491B4', '#91D1C2', '#DC0000', '#7E6148', '#B09C85']

    # --- Parse data ---
    if isinstance(data, pd.Series):
        labels = data.index.tolist()
        values = data.values.tolist()
    elif isinstance(data, pd.DataFrame):
        # Detect label column
        label_col = None
        for c in ['group', 'category', 'Group', 'Category']:
            if c in data.columns:
                label_col = c
                break
        if label_col is None:
            label_col = data.columns[0]

        # Detect value column
        value_col = None
        for c in ['value', 'count', 'Value', 'Count']:
            if c in data.columns:
                value_col = c
                break
        if value_col is None:
            value_col = data.columns[1]

        labels = data[label_col].tolist()
        values = data[value_col].tolist()
    else:
        raise ValueError("data must be a pandas DataFrame or Series")

    n = len(labels)
    if colors is None:
        colors = [default_colors[i % len(default_colors)] for i in range(n)]

    # --- Draw ---
    fig, ax = plt.subplots(figsize=(10, 10))

    wedges, texts, autotexts = ax.pie(
        values,
        labels=None,
        autopct='%1.1f%%',
        startangle=90,
        colors=colors[:n],
        pctdistance=0.75,
        wedgeprops=dict(edgecolor='white', linewidth=wedge_edge_width)
    )

    # Style percentage labels
    for at in autotexts:
        at.set_fontfamily('Arial')
        at.set_fontsize(percent_fontsize)
        at.set_color('white')
        at.set_fontweight('bold')

    # Legend on the right
    ax.legend(wedges, labels, title=None, loc='center left',
              bbox_to_anchor=(1.0, 0.5), fontsize=legend_fontsize,
              frameon=False, prop={'family': 'Arial', 'size': legend_fontsize})

    # Title
    title = custom_title if custom_title else 'Pie Chart'
    ax.set_title(title, fontsize=title_fontsize, fontweight='bold', fontfamily='Arial', pad=20)

    # Clean axes (theme_void style)
    ax.axis('equal')

    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)

    return fig


def _first_present_column(data, candidates, fallback_index=0):
    for column in candidates:
        if column in data.columns:
            return column
    return data.columns[fallback_index]


def _ordered_union(sequences):
    ordered = []
    seen = set()
    for sequence in sequences:
        for value in sequence:
            key = str(value)
            if key not in seen:
                seen.add(key)
                ordered.append(value)
    return ordered


def _pathway_gene_counts(gene_pathways_map, min_genes=1):
    counts = {}
    for gene, pathways in gene_pathways_map.items():
        for pathway in pathways:
            counts.setdefault(pathway, set()).add(gene)
    return {
        pathway: len(genes)
        for pathway, genes in counts.items()
        if len(genes) >= min_genes
    }


def _pathway_regulation_scores(gene_pathways_map, pvalue_results):
    scores = {}
    gene_log2fc = {}
    if pvalue_results is not None and not pvalue_results.empty:
        if 'gene_name' in pvalue_results.columns and 'log2fc' in pvalue_results.columns:
            gene_log2fc = {
                row['gene_name']: row['log2fc']
                for _, row in pvalue_results.iterrows()
            }

    for gene, pathways in gene_pathways_map.items():
        log2fc = gene_log2fc.get(gene)
        for pathway in pathways:
            scores.setdefault(pathway, {'up': 0, 'down': 0, 'total': 0})
            scores[pathway]['total'] += 1
            if log2fc is not None:
                if log2fc > 0:
                    scores[pathway]['up'] += 1
                else:
                    scores[pathway]['down'] += 1

    result = {}
    for pathway, values in scores.items():
        if gene_log2fc:
            result[pathway] = values['up'] - values['down']
        else:
            result[pathway] = values['total']
    return result


def plot_multi_pathway(gene_pathway_maps, group_names=None, group_colors=None,
                       output_path=None, top_n=20, min_genes=2, custom_title=None,
                       show_grid=True, bar_height=0.8, bar_edge_width=0.5,
                       pathway_label_fontsize=10, title_fontsize=14, label_fontsize=12,
                       tick_fontsize=10, legend_fontsize=9,
                       pathway_filter=None, pathway_match='contains'):
    """Draw grouped horizontal pathway bars using each group's Top N union."""
    if not gene_pathway_maps:
        return None

    n_groups = len(gene_pathway_maps)
    if group_names is None:
        group_names = [f'Group {i+1}' for i in range(n_groups)]
    if group_colors is None:
        group_colors = DEFAULT_MULTI_COLORS[:n_groups]

    pathway_queries = _parse_pathway_filter_queries(pathway_filter)
    per_group_counts = []
    selected_sequences = []
    for mapping in gene_pathway_maps:
        mapping = filter_gene_pathway_map(
            mapping,
            pathway_filter=pathway_queries,
            match_mode=pathway_match,
        )
        counts = _pathway_gene_counts(
            mapping,
            min_genes=1 if pathway_queries else min_genes,
        )
        per_group_counts.append(counts)
        ranked_counts = sorted(
            counts.items(), key=lambda item: item[1], reverse=True
        )
        if not pathway_queries:
            ranked_counts = ranked_counts[:top_n]
        selected_sequences.append([
            pathway for pathway, _ in ranked_counts
        ])

    selected_pathways = _ordered_union(selected_sequences)
    if not selected_pathways:
        return None

    selected_pathways.sort(
        key=lambda pathway: max(counts.get(pathway, 0) for counts in per_group_counts),
        reverse=True,
    )

    fig_height = max(6, len(selected_pathways) * 0.45)
    fig, ax = plt.subplots(figsize=(11, fig_height))
    y_pos = np.arange(len(selected_pathways))
    height = min(bar_height / max(n_groups, 1), 0.8)

    for idx, counts in enumerate(per_group_counts):
        offset = (idx - (n_groups - 1) / 2) * height
        values = [counts.get(pathway, 0) for pathway in selected_pathways]
        ax.barh(
            y_pos + offset,
            values,
            height=height * 0.9,
            color=group_colors[idx % len(group_colors)],
            edgecolor='white',
            linewidth=bar_edge_width,
            label=group_names[idx],
        )

    ax.set_yticks(y_pos)
    pathway_labels = [
        _wrap_pathway_display_label(name, pathway_type='auto', max_chars=44)
        for name in selected_pathways
    ]
    ax.set_yticklabels(pathway_labels, fontsize=pathway_label_fontsize)
    ax.invert_yaxis()
    ax.set_xlabel('Gene Count', fontsize=label_fontsize)
    _apply_integer_count_axis(ax, axis='x')
    ax.set_ylabel('Pathway', fontsize=label_fontsize)
    ax.tick_params(axis='x', labelsize=tick_fontsize)
    if show_grid:
        ax.grid(True, axis='x', alpha=0.25)
    else:
        ax.grid(False)
    ax.set_axisbelow(True)
    ax.set_title(custom_title or 'Multi-Group Pathway Chart', fontsize=title_fontsize, fontweight='bold')
    ax.legend(loc='center left', bbox_to_anchor=(1.01, 0.5), fontsize=legend_fontsize, frameon=False)
    fig._pathway_filter_queries = pathway_queries
    fig._pathway_match_mode = pathway_match
    fig._matched_pathways = list(selected_pathways)
    fig.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
    return fig


def plot_multi_pathway_up_down(gene_pathway_maps=None, pvalue_results_list=None,
                               group_names=None, group_colors=None,
                               output_path=None, top_n=20, custom_title=None,
                               show_grid=True, bar_height=0.8, center_line_width=1.0,
                               bar_edge_width=0.5, pathway_label_fontsize=10,
                               title_fontsize=14, label_fontsize=12, tick_fontsize=10,
                               legend_fontsize=9, gsea_results_list=None,
                               pathway_filter=None, pathway_match='contains'):
    """Draw grouped diverging pathway bars using each group's Top N union."""
    if gsea_results_list is not None:
        if not gsea_results_list:
            return None
        n_groups = len(gsea_results_list)
    else:
        if not gene_pathway_maps:
            return None
        n_groups = len(gene_pathway_maps)

    if n_groups == 0:
        return None

    if group_names is None:
        group_names = [f'Group {i+1}' for i in range(n_groups)]
    if group_colors is None:
        group_colors = DEFAULT_MULTI_COLORS[:n_groups]
    if pvalue_results_list is None:
        pvalue_results_list = [None] * n_groups

    pathway_queries = _parse_pathway_filter_queries(pathway_filter)
    per_group_scores = []
    selected_sequences = []
    x_label = 'Up / Down Regulation Score'
    if gsea_results_list is not None:
        x_label = 'Normalized Enrichment Score (NES)'
        for gsea_df in gsea_results_list:
            scores = {}
            if gsea_df is not None:
                gsea_df = filter_pathway_rows(
                    gsea_df,
                    pathway_filter=pathway_queries,
                    term_col='Term',
                    match_mode=pathway_match,
                )
            if gsea_df is not None and 'Term' in gsea_df.columns and 'NES' in gsea_df.columns:
                for _, row in gsea_df.iterrows():
                    try:
                        nes = float(row['NES'])
                    except (TypeError, ValueError):
                        continue
                    if np.isfinite(nes):
                        pathway = str(row['Term']).strip()
                        if pathway:
                            scores[pathway] = nes
            per_group_scores.append(scores)
            ranked_scores = sorted(
                scores.items(), key=lambda item: abs(item[1]), reverse=True
            )
            if not pathway_queries:
                ranked_scores = ranked_scores[:top_n]
            selected_sequences.append([
                pathway for pathway, _ in ranked_scores
            ])
    else:
        for mapping, pvalue_results in zip(gene_pathway_maps, pvalue_results_list):
            mapping = filter_gene_pathway_map(
                mapping,
                pathway_filter=pathway_queries,
                match_mode=pathway_match,
            )
            scores = _pathway_regulation_scores(mapping, pvalue_results)
            per_group_scores.append(scores)
            ranked_scores = sorted(
                scores.items(), key=lambda item: abs(item[1]), reverse=True
            )
            if not pathway_queries:
                ranked_scores = ranked_scores[:top_n]
            selected_sequences.append([
                pathway for pathway, _ in ranked_scores
            ])

    selected_pathways = _ordered_union(selected_sequences)
    if not selected_pathways:
        return None

    selected_pathways.sort(
        key=lambda pathway: max(abs(scores.get(pathway, 0)) for scores in per_group_scores),
        reverse=True,
    )

    fig_height = max(6, len(selected_pathways) * 0.45)
    fig, ax = plt.subplots(figsize=(11, fig_height))
    y_pos = np.arange(len(selected_pathways))
    height = min(bar_height / max(n_groups, 1), 0.8)
    all_regulation_values = []

    for idx, scores in enumerate(per_group_scores):
        offset = (idx - (n_groups - 1) / 2) * height
        values = [scores.get(pathway, 0) for pathway in selected_pathways]
        all_regulation_values.extend(values)
        ax.barh(
            y_pos + offset,
            values,
            height=height * 0.9,
            color=group_colors[idx % len(group_colors)],
            edgecolor='white',
            linewidth=bar_edge_width,
            label=group_names[idx],
        )

    _set_diverging_axis_extent(
        ax,
        all_regulation_values,
        minimum_padding=0.5,
        center_line_kwargs={'color': '#333333', 'linewidth': center_line_width}
    )
    ax.set_yticks(y_pos)
    pathway_labels = [
        _wrap_pathway_display_label(name, pathway_type='auto', max_chars=44)
        for name in selected_pathways
    ]
    ax.set_yticklabels(pathway_labels, fontsize=pathway_label_fontsize)
    ax.invert_yaxis()
    ax.set_xlabel(x_label, fontsize=label_fontsize)
    if gsea_results_list is None:
        _apply_integer_count_axis(ax, axis='x')
    ax.set_ylabel('Pathway', fontsize=label_fontsize)
    ax.tick_params(axis='x', labelsize=tick_fontsize)
    if show_grid:
        ax.grid(True, axis='x', alpha=0.25)
    else:
        ax.grid(False)
    ax.set_axisbelow(True)
    ax.set_title(custom_title or 'Multi-Group Up-Down Pathway Chart', fontsize=title_fontsize, fontweight='bold')
    ax.legend(loc='center left', bbox_to_anchor=(1.01, 0.5), fontsize=legend_fontsize, frameon=False)
    fig._pathway_filter_queries = pathway_queries
    fig._pathway_match_mode = pathway_match
    fig._matched_pathways = list(selected_pathways)
    fig.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
    return fig


def plot_multi_pie(datasets, group_names=None, output_path=None, custom_title=None,
                   pie_radius=1.0, wedge_edge_width=1.5, percent_fontsize=10,
                   title_fontsize=14, legend_fontsize=9):
    """Draw faceted donut charts with a shared category palette."""
    if not datasets:
        return None

    n_groups = len(datasets)
    if group_names is None:
        group_names = [f'Group {i+1}' for i in range(n_groups)]

    parsed = []
    all_labels = []
    for data in datasets:
        label_col = _first_present_column(data, ['group', 'category', 'Group', 'Category'])
        value_col = _first_present_column(data, ['value', 'count', 'Value', 'Count'], fallback_index=1)
        labels = data[label_col].astype(str).tolist()
        values = data[value_col].tolist()
        parsed.append((labels, values))
        all_labels.extend(labels)

    categories = _ordered_union([all_labels])
    category_colors = {
        category: DEFAULT_MULTI_COLORS[idx % len(DEFAULT_MULTI_COLORS)]
        for idx, category in enumerate(categories)
    }

    cols = min(3, max(1, n_groups))
    rows = int(np.ceil(n_groups / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(5 * cols, 4.6 * rows), squeeze=False)

    for idx, (labels, values) in enumerate(parsed):
        ax = axes[idx // cols][idx % cols]
        colors = [category_colors[label] for label in labels]
        wedges, _, autotexts = ax.pie(
            values,
            labels=None,
            autopct='%1.1f%%',
            startangle=90,
            radius=pie_radius,
            colors=colors,
            pctdistance=0.75,
            wedgeprops=dict(width=0.45, edgecolor='white', linewidth=wedge_edge_width),
        )
        for text in autotexts:
            text.set_fontsize(percent_fontsize)
            text.set_color('white')
            text.set_fontweight('bold')
        ax.set_title(group_names[idx], fontsize=title_fontsize - 1, fontweight='bold')
        ax.axis('equal')

    for idx in range(n_groups, rows * cols):
        axes[idx // cols][idx % cols].set_visible(False)

    legend_handles = [
        mpatches.Patch(color=color, label=category)
        for category, color in category_colors.items()
    ]
    fig.legend(
        handles=legend_handles,
        loc='center left',
        bbox_to_anchor=(0.98, 0.5),
        fontsize=legend_fontsize,
        frameon=False,
    )
    fig.suptitle(custom_title or 'Multi-Group Pie Chart', fontsize=title_fontsize, fontweight='bold')
    fig.tight_layout(rect=[0, 0, 0.88, 0.95])

    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
    return fig


def plot_multi_line(datasets, group_names=None, group_colors=None, output_path=None,
                    custom_title=None, show_grid=True, show_points=True,
                    line_width=1.8, marker_size=40, marker_edge_width=0.5,
                    title_fontsize=12, label_fontsize=12, tick_fontsize=10,
                    legend_fontsize=10):
    """Draw overlayed lines; missing x values stay as NaN gaps."""
    if not datasets:
        return None

    n_groups = len(datasets)
    if group_names is None:
        group_names = [f'Group {i+1}' for i in range(n_groups)]
    if group_colors is None:
        group_colors = DEFAULT_MULTI_COLORS[:n_groups]

    first = datasets[0]
    x_col = first.columns[0]
    y_col = first.columns[1]
    x_values = _ordered_union([df.iloc[:, 0].tolist() for df in datasets])

    rows = []
    for group_name, data in zip(group_names, datasets):
        local_x = data.iloc[:, 0]
        local_y = data.iloc[:, 1]
        series = pd.Series(local_y.values, index=local_x.astype(str))
        for x_value in x_values:
            rows.append({
                x_col: x_value,
                y_col: series.get(str(x_value), np.nan),
                'Group': group_name,
            })
    long_df = pd.DataFrame(rows)
    long_df[x_col] = pd.Categorical(long_df[x_col], categories=x_values, ordered=True)
    return plot_line(
        long_df,
        x_col=x_col,
        y_col=y_col,
        group_col='Group',
        output_path=output_path,
        colors=group_colors,
        custom_title=custom_title or 'Multi-Group Line Chart',
        show_grid=show_grid,
        show_points=show_points,
        line_width=line_width,
        marker_size=marker_size,
        marker_edge_width=marker_edge_width,
        title_fontsize=title_fontsize,
        label_fontsize=label_fontsize,
        tick_fontsize=tick_fontsize,
        legend_fontsize=legend_fontsize,
    )


def plot_multi_bar(datasets, group_names=None, group_colors=None, output_path=None,
                   custom_title=None, show_grid=True, show_values=True,
                   orientation='vertical', bar_width=0.8, bar_edge_width=0.5,
                   value_label_fontsize=9, title_fontsize=12, label_fontsize=12,
                   tick_fontsize=10, legend_fontsize=10):
    """Draw grouped bars; missing categories are filled with zero."""
    if not datasets:
        return None

    n_groups = len(datasets)
    if group_names is None:
        group_names = [f'Group {i+1}' for i in range(n_groups)]
    if group_colors is None:
        group_colors = DEFAULT_MULTI_COLORS[:n_groups]

    first = datasets[0]
    x_col = first.columns[0]
    y_col = first.columns[1]
    categories = _ordered_union([df.iloc[:, 0].astype(str).tolist() for df in datasets])
    rows = []
    for group_name, data in zip(group_names, datasets):
        series = pd.Series(data.iloc[:, 1].values, index=data.iloc[:, 0].astype(str))
        for category in categories:
            rows.append({
                x_col: category,
                y_col: series.get(category, 0),
                'Group': group_name,
            })
    long_df = pd.DataFrame(rows)
    return plot_bar(
        long_df,
        x_col=x_col,
        y_col=y_col,
        group_col='Group',
        output_path=output_path,
        colors=group_colors,
        custom_title=custom_title or 'Multi-Group Bar Chart',
        show_grid=show_grid,
        show_values=show_values,
        orientation=orientation,
        bar_width=bar_width,
        bar_edge_width=bar_edge_width,
        value_label_fontsize=value_label_fontsize,
        title_fontsize=title_fontsize,
        label_fontsize=label_fontsize,
        tick_fontsize=tick_fontsize,
        legend_fontsize=legend_fontsize,
    )


def plot_multi_chord_diagrams(group_payloads, group_names=None, output_path=None,
                              custom_title=None, pathway_filter=None,
                              pathway_match='contains', **kwargs):
    """Draw faceted circular chord diagrams, one facet per group."""
    if not group_payloads:
        return None

    n_groups = len(group_payloads)
    if group_names is None:
        group_names = [f'Group {i+1}' for i in range(n_groups)]

    cols = min(3, max(1, n_groups))
    rows = int(np.ceil(n_groups / cols))
    fig, axes = plt.subplots(
        rows,
        cols,
        figsize=(6 * cols, 5.5 * rows),
        subplot_kw={'projection': 'polar'},
        squeeze=False,
    )
    for idx, payload in enumerate(group_payloads):
        ax = axes[idx // cols][idx % cols]
        plot_chord_diagram(
            payload['gene_pathways_map'],
            gsea_results=payload.get('gsea_results'),
            gene_expression_data=payload.get('gene_expression_data'),
            output_path=None,
            custom_title=group_names[idx],
            ax=ax,
            pathway_filter=pathway_filter,
            pathway_match=pathway_match,
            **kwargs,
        )
    for idx in range(n_groups, rows * cols):
        axes[idx // cols][idx % cols].set_visible(False)
    fig.suptitle(custom_title or 'Multi-Group Chord Diagram', fontsize=kwargs.get('title_fontsize', 14), fontweight='bold')
    fig._pathway_filter_queries = _parse_pathway_filter_queries(pathway_filter)
    fig._pathway_match_mode = pathway_match
    fig._matched_pathways = _ordered_union([[
        pathway
        for payload in group_payloads
        for pathways in filter_gene_pathway_map(
            payload.get('gene_pathways_map', {}),
            pathway_filter=pathway_filter,
            match_mode=pathway_match,
        ).values()
        for pathway in pathways
    ]])
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
    return fig


def plot_multi_chord_charts(group_payloads, group_names=None, output_path=None,
                            custom_title=None, pathway_filter=None,
                            pathway_match='contains', **kwargs):
    """Draw faceted bipartite chord charts, one facet per group."""
    if not group_payloads:
        return None

    n_groups = len(group_payloads)
    if group_names is None:
        group_names = [f'Group {i+1}' for i in range(n_groups)]

    cols = min(3, max(1, n_groups))
    rows = int(np.ceil(n_groups / cols))
    fig, axes = plt.subplots(rows, cols, figsize=(6 * cols, 5.5 * rows), squeeze=False)
    for idx, payload in enumerate(group_payloads):
        ax = axes[idx // cols][idx % cols]
        plot_chord_chart(
            payload['pathway_genes'],
            output_path=None,
            custom_title=group_names[idx],
            pvalue_data=payload.get('pvalue_data'),
            ax=ax,
            pathway_filter=pathway_filter,
            pathway_match=pathway_match,
            **kwargs,
        )
    for idx in range(n_groups, rows * cols):
        axes[idx // cols][idx % cols].set_visible(False)
    fig.suptitle(custom_title or 'Multi-Group Chord Chart', fontsize=kwargs.get('title_fontsize', 14), fontweight='bold')
    fig._pathway_filter_queries = _parse_pathway_filter_queries(pathway_filter)
    fig._pathway_match_mode = pathway_match
    fig._matched_pathways = _ordered_union([
        list(filter_pathway_genes(
            payload.get('pathway_genes', {}),
            pathway_filter=pathway_filter,
            match_mode=pathway_match,
        ))
        for payload in group_payloads
    ])
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
    return fig


def _pca_clean_label(value, fallback=''):
    """Return a display-safe PCA label without showing missing-value markers."""
    invalid_values = {'', 'na', 'n/a', 'nan', 'none', 'null', '<na>'}
    try:
        if pd.isna(value):
            return fallback
    except (TypeError, ValueError):
        pass
    text = str(value).strip()
    if text.lower() in invalid_values:
        return fallback
    return text


def _pca_find_column(df, candidates, required=False, label='column'):
    """Find a PCA column case-insensitively from common aliases."""
    lower_to_col = {str(col).strip().lower(): col for col in df.columns}
    for candidate in candidates:
        key = str(candidate).strip().lower()
        if key in lower_to_col:
            return lower_to_col[key]
    if required:
        raise ValueError(f'PCA Plot requires {label}: one of {", ".join(candidates)}.')
    return None


def _pca_axis_label(pc_col, df):
    """Build an axis label with variance percent when the score table contains it."""
    pc_text = str(pc_col)
    variance_candidates = [
        f'{pc_text}_variance_percent',
        f'{pc_text.lower()}_variance_percent',
        f'{pc_text.upper()}_variance_percent',
        f'{pc_text} variance percent',
        f'{pc_text} variance',
    ]
    var_col = _pca_find_column(df, variance_candidates, required=False)
    if var_col is not None:
        values = pd.to_numeric(df[var_col], errors='coerce').dropna()
        if not values.empty:
            return f'{pc_text} ({float(values.iloc[0]):.1f}%)'
    return pc_text


def _pca_add_confidence_ellipse(ax, x_values, y_values, color, alpha=0.16, linewidth=1.2):
    """Add a compact 95% covariance ellipse for groups with enough samples."""
    x = pd.to_numeric(pd.Series(x_values), errors='coerce').to_numpy(dtype=float)
    y = pd.to_numeric(pd.Series(y_values), errors='coerce').to_numpy(dtype=float)
    mask = np.isfinite(x) & np.isfinite(y)
    x = x[mask]
    y = y[mask]
    if len(x) < 3:
        return
    cov = np.cov(x, y)
    if cov.shape != (2, 2) or not np.all(np.isfinite(cov)):
        return
    vals, vecs = np.linalg.eigh(cov)
    vals = np.maximum(vals, 0)
    if float(vals.max()) <= 0:
        return
    order = vals.argsort()[::-1]
    vals = vals[order]
    vecs = vecs[:, order]
    angle = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
    chi_square_95 = 5.991
    width, height = 2 * np.sqrt(vals * chi_square_95)
    ellipse = mpatches.Ellipse(
        (float(np.mean(x)), float(np.mean(y))),
        width=float(width),
        height=float(height),
        angle=float(angle),
        facecolor=color,
        edgecolor=color,
        linewidth=linewidth,
        alpha=alpha,
        zorder=1,
    )
    ax.add_patch(ellipse)


def plot_pca(data, pc_x='PC1', pc_y='PC2', group_col='group', sample_col='sample',
             output_path=None, colors=None, custom_title=None,
             show_labels=False, show_ellipse=True, show_grid=True,
             point_size=70, point_edge_width=0.7, ellipse_alpha=0.16,
             title_fontsize=13, label_fontsize=12, tick_fontsize=10,
             legend_fontsize=10, ax=None):
    """
    Draw a PCA scatter plot from Raw Data Analysis *_analysis_pca_scores.csv.

    Expected columns include sample, group, PC1, PC2, and optional PC3 plus
    PC1_variance_percent / PC2_variance_percent.
    """
    if data is None or data.empty:
        return None

    df = data.copy()
    x_col = _pca_find_column(df, [pc_x, 'PC1', 'pc1'], required=True, label='PC X column')
    y_col = _pca_find_column(df, [pc_y, 'PC2', 'pc2'], required=True, label='PC Y column')
    group_col = _pca_find_column(df, [group_col, 'group', 'condition', 'class'], required=False) or group_col
    sample_col = _pca_find_column(df, [sample_col, 'sample', 'sample_name', 'name'], required=False) or sample_col

    df[x_col] = pd.to_numeric(df[x_col], errors='coerce')
    df[y_col] = pd.to_numeric(df[y_col], errors='coerce')
    df = df.dropna(subset=[x_col, y_col])
    if df.empty:
        return None

    legend_title = str(group_col)
    if group_col not in df.columns:
        df['_group'] = 'Samples'
        group_col = '_group'
        legend_title = 'group'
    else:
        df['_group_display'] = [_pca_clean_label(value, fallback='') for value in df[group_col].tolist()]
        valid_group_mask = df['_group_display'].ne('')
        if valid_group_mask.any():
            df = df[valid_group_mask].copy()
            group_col = '_group_display'
        else:
            df['_group'] = 'Samples'
            group_col = '_group'
            legend_title = 'group'
    if df.empty:
        return None

    if sample_col not in df.columns:
        df['_sample'] = [f'Sample {i + 1}' for i in range(len(df))]
        sample_col = '_sample'
    else:
        df['_sample_display'] = [
            _pca_clean_label(value, fallback=f'Sample {i + 1}')
            for i, value in enumerate(df[sample_col].tolist())
        ]
        sample_col = '_sample_display'

    default_colors = [
        '#E64B35', '#4DBBD5', '#00A087', '#3C5488', '#F39B7F',
        '#8491B4', '#91D1C2', '#DC0000', '#7E6148', '#B09C85'
    ]
    groups = []
    for value in df[group_col].tolist():
        label = _pca_clean_label(value, fallback='')
        if label and label not in groups:
            groups.append(label)
    if not groups:
        groups = ['Samples']
    if colors is None or not colors:
        colors = [default_colors[i % len(default_colors)] for i in range(len(groups))]

    if ax is None:
        fig, ax = plt.subplots(figsize=(8.5, 7.0))
    else:
        fig = ax.get_figure()
    fig.patch.set_facecolor('white')
    ax.set_facecolor('#F7F8FA')

    markers = ['o', 's', '^', 'D', 'v', 'P', 'X', '<', '>', 'h']
    for idx, group in enumerate(groups):
        subset = df[df[group_col] == group]
        if subset.empty:
            continue
        color = colors[idx % len(colors)]
        ax.scatter(
            subset[x_col],
            subset[y_col],
            s=point_size,
            color=color,
            marker=markers[idx % len(markers)],
            edgecolors='white',
            linewidths=point_edge_width,
            alpha=0.92,
            label=str(group),
            zorder=3,
        )
        if show_ellipse:
            _pca_add_confidence_ellipse(
                ax,
                subset[x_col],
                subset[y_col],
                color=color,
                alpha=ellipse_alpha,
            )
        if show_labels:
            for _, row in subset.iterrows():
                ax.annotate(
                    str(row[sample_col]),
                    (row[x_col], row[y_col]),
                    xytext=(4, 4),
                    textcoords='offset points',
                    fontsize=max(6, tick_fontsize - 1),
                    color='#333333',
                    alpha=0.85,
                )

    ax.axhline(0, color='#8A8A8A', linewidth=0.8, linestyle='--', alpha=0.55, zorder=0)
    ax.axvline(0, color='#8A8A8A', linewidth=0.8, linestyle='--', alpha=0.55, zorder=0)
    if show_grid:
        ax.grid(True, linestyle='--', linewidth=0.5, alpha=0.35, color='#BFC5CC')
    else:
        ax.grid(False)

    ax.set_xlabel(_pca_axis_label(x_col, df), fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel(_pca_axis_label(y_col, df), fontsize=label_fontsize, fontfamily='Arial')
    ax.set_title(custom_title or 'PCA Plot', fontsize=title_fontsize, fontweight='bold', fontfamily='Arial')
    ax.tick_params(axis='both', labelsize=tick_fontsize)
    for spine in ax.spines.values():
        spine.set_linewidth(0.8)
        spine.set_color('#6F7782')

    legend = ax.legend(
        title=legend_title,
        fontsize=legend_fontsize,
        title_fontsize=legend_fontsize,
        frameon=True,
        framealpha=0.92,
        edgecolor='#D0D4D9',
        loc='best',
    )
    if legend:
        legend.set_draggable(True)

    fig.tight_layout()
    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)
    return fig


def _venn_split_items(value, uppercase=False):
    """Split one cell/string into clean feature IDs for Venn sets."""
    if value is None:
        return []
    try:
        if pd.isna(value):
            return []
    except Exception:
        pass
    if isinstance(value, (list, tuple, set)):
        items = []
        for item in value:
            items.extend(_venn_split_items(item, uppercase=uppercase))
        return items
    text = str(value).strip()
    if not text or text.lower() in ('nan', 'none', 'null'):
        return []
    for sep in ('\r\n', '\n', '\r', '\t', ';', '|', ','):
        text = text.replace(sep, ';')
    items = []
    for part in text.split(';'):
        item = part.strip()
        if not item or item.lower() in ('nan', 'none', 'null'):
            continue
        items.append(item.upper() if uppercase else item)
    return items


def _venn_normalize_sets(sets=None, set_names=None, uppercase=False):
    """Normalize a dict/list of sets to ordered names and Python sets."""
    if sets is None:
        return [], []
    names = []
    values = []
    if isinstance(sets, dict):
        for key, value in sets.items():
            names.append(str(key))
            values.append(set(_venn_split_items(value, uppercase=uppercase)))
    else:
        raw_sets = list(sets)
        raw_names = list(set_names or [])
        for idx, value in enumerate(raw_sets):
            name = raw_names[idx] if idx < len(raw_names) and str(raw_names[idx]).strip() else f'Set {idx + 1}'
            names.append(str(name))
            values.append(set(_venn_split_items(value, uppercase=uppercase)))
    cleaned_names = []
    cleaned_values = []
    for name, value in zip(names, values):
        if value:
            cleaned_names.append(str(name).strip() or f'Set {len(cleaned_names) + 1}')
            cleaned_values.append(value)
    return cleaned_names, cleaned_values


def _venn_sets_from_dataframe(data, set_cols=None, item_col=None, group_col=None,
                              set_names=None, max_sets=6, uppercase=False):
    """Extract Venn sets from a wide table or a long membership table."""
    if data is None or data.empty:
        return [], []
    df = data.copy()
    max_sets = max(2, min(12, int(max_sets or 6)))
    columns = list(df.columns)
    lower_to_col = {str(col).strip().lower(): col for col in columns}

    def find_col(name, aliases):
        if name and str(name).strip() and str(name).strip().lower() not in ('none', 'auto'):
            key = str(name).strip().lower()
            if key in lower_to_col:
                return lower_to_col[key]
            if name in columns:
                return name
        for alias in aliases:
            key = str(alias).strip().lower()
            if key in lower_to_col:
                return lower_to_col[key]
        return None

    item_col = find_col(item_col, ['gene', 'gene_name', 'geneid', 'feature', 'feature_id', 'protein', 'metabolite', 'item'])
    group_col = find_col(group_col, ['set', 'set_name', 'group', 'category', 'comparison', 'omics', 'omics_type'])
    if item_col is not None and group_col is not None and item_col != group_col:
        names = []
        values = []
        for group in df[group_col].dropna().astype(str).unique().tolist():
            members = []
            mask = df[group_col].astype(str) == str(group)
            for value in df.loc[mask, item_col].tolist():
                members.extend(_venn_split_items(value, uppercase=uppercase))
            member_set = set(members)
            if member_set:
                names.append(str(group))
                values.append(member_set)
            if len(values) >= max_sets:
                break
        return names, values

    if isinstance(set_cols, str):
        set_cols = [part.strip() for part in set_cols.replace(';', ',').split(',') if part.strip()]
    selected_cols = []
    for col in list(set_cols or []):
        resolved = find_col(col, [])
        if resolved is not None and resolved not in selected_cols:
            selected_cols.append(resolved)
    if not selected_cols:
        for col in columns:
            values = []
            for value in df[col].tolist():
                values.extend(_venn_split_items(value, uppercase=uppercase))
            if values:
                selected_cols.append(col)
            if len(selected_cols) >= max_sets:
                break
    selected_cols = selected_cols[:max_sets]

    raw_names = list(set_names or [])
    names = []
    values = []
    for idx, col in enumerate(selected_cols):
        members = []
        for value in df[col].tolist():
            members.extend(_venn_split_items(value, uppercase=uppercase))
        member_set = set(members)
        if member_set:
            name = raw_names[idx] if idx < len(raw_names) and str(raw_names[idx]).strip() else str(col)
            names.append(str(name))
            values.append(member_set)
    return names, values


def _venn_exact_region_specs(set_names, set_values):
    """Return exact Venn regions with stable label positions."""
    if len(set_values) == 2:
        a, b = set_values
        return [
            {'region': f'{set_names[0]} only', 'code': 'A only', 'members': a - b, 'xy': (-0.74, 0.0), 'membership': [1, 0]},
            {'region': f'{set_names[1]} only', 'code': 'B only', 'members': b - a, 'xy': (0.74, 0.0), 'membership': [0, 1]},
            {'region': f'{set_names[0]} & {set_names[1]}', 'code': 'A+B', 'members': a & b, 'xy': (0.0, 0.0), 'membership': [1, 1]},
        ]
    a, b, c = set_values
    return [
        {'region': f'{set_names[0]} only', 'code': 'A only', 'members': a - b - c, 'xy': (-0.96, 0.42), 'membership': [1, 0, 0]},
        {'region': f'{set_names[1]} only', 'code': 'B only', 'members': b - a - c, 'xy': (0.96, 0.42), 'membership': [0, 1, 0]},
        {'region': f'{set_names[2]} only', 'code': 'C only', 'members': c - a - b, 'xy': (0.0, -1.00), 'membership': [0, 0, 1]},
        {'region': f'{set_names[0]} & {set_names[1]}', 'code': 'A+B', 'members': (a & b) - c, 'xy': (0.0, 0.72), 'membership': [1, 1, 0]},
        {'region': f'{set_names[0]} & {set_names[2]}', 'code': 'A+C', 'members': (a & c) - b, 'xy': (-0.58, -0.45), 'membership': [1, 0, 1]},
        {'region': f'{set_names[1]} & {set_names[2]}', 'code': 'B+C', 'members': (b & c) - a, 'xy': (0.58, -0.45), 'membership': [0, 1, 1]},
        {'region': f'{set_names[0]} & {set_names[1]} & {set_names[2]}', 'code': 'A+B+C', 'members': a & b & c, 'xy': (0.0, -0.03), 'membership': [1, 1, 1]},
    ]


def _venn_set_code(index):
    """Return compact labels for legacy multi-set overlap summaries."""
    if 0 <= index < 26:
        return chr(65 + index)
    return f'S{index + 1}'


def _venn_all_region_specs(set_names, set_values):
    """Return exact membership regions for any supported number of sets."""
    n_sets = len(set_values)
    if n_sets < 2:
        return []
    codes = [_venn_set_code(idx) for idx in range(n_sets)]
    specs = []
    for mask in range(1, 2 ** n_sets):
        present = [idx for idx in range(n_sets) if mask & (1 << idx)]
        absent = [idx for idx in range(n_sets) if idx not in present]
        members = set(set_values[present[0]])
        for idx in present[1:]:
            members &= set_values[idx]
        for idx in absent:
            members -= set_values[idx]

        degree = len(present)
        membership = [idx in present for idx in range(n_sets)]
        code = '+'.join(codes[idx] for idx in present)
        if degree == 1:
            region = f'{set_names[present[0]]} only'
            code = f'{code} only'
        else:
            region = ' & '.join(str(set_names[idx]) for idx in present)
        specs.append({
            'region': region,
            'code': code,
            'members': members,
            'membership': membership,
            'degree': degree,
        })
    specs.sort(key=lambda spec: (spec.get('degree', 0), spec.get('code', '')))
    return specs


def _venn_region_table(region_specs, set_names):
    """Build a one-member-per-row table for supplementary intersection review."""
    rows = []
    for spec in region_specs:
        members = sorted(spec['members'])
        if members:
            for member in members:
                row = {
                    'region': spec['region'],
                    'count': len(members),
                    'member': member,
                }
                for idx, name in enumerate(set_names):
                    row[f'in_{name}'] = bool(spec['membership'][idx])
                rows.append(row)
        else:
            row = {'region': spec['region'], 'count': 0, 'member': ''}
            for idx, name in enumerate(set_names):
                row[f'in_{name}'] = bool(spec['membership'][idx])
            rows.append(row)
    return pd.DataFrame(rows)


def _venn_count_label(count, total, show_percent=False, region_code=None):
    prefix = str(region_code or '').strip()
    count_text = f'n={count}'
    if not show_percent:
        return f'{prefix}\n{count_text}' if prefix else count_text
    pct = (count / total * 100.0) if total else 0.0
    return f'{prefix}\n{count_text}\n{pct:.1f}%' if prefix else f'{count_text}\n{pct:.1f}%'


def _plot_multiset_venn_summary(ax, names, values, colors, region_specs, union_count,
                                custom_title=None, show_percent=False, show_zero_labels=False,
                                show_legend=False, fill_alpha=0.34, circle_line_width=1.6,
                                title_fontsize=14, label_fontsize=12, set_label_fontsize=12,
                                legend_fontsize=10, max_intersections=None, summary_reason=None):
    """Draw a readable exact-overlap summary for four or more sets.

    Four or more sets cannot be represented as an area-accurate, readable Venn
    diagram.  For this case we deliberately switch to an intersection-matrix
    layout: set sizes on the left, exact non-zero intersections on the right.
    The exported region table still contains every exact combination.
    """
    n_sets = len(values)
    codes = [_venn_set_code(idx) for idx in range(n_sets)]
    fig = ax.get_figure()
    ax.set_aspect('auto')
    ax.axis('off')
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)

    title = custom_title or 'Venn Plot'
    ax.set_title(
        title,
        fontsize=title_fontsize,
        fontweight='bold',
        fontfamily='Arial',
        pad=12,
    )
    reason_text = str(summary_reason or '').strip()
    if not reason_text:
        reason_text = f'{n_sets} sets, {union_count} unique features. Four or more sets are shown as exact intersections, not area-scaled circles.'
    ax.text(
        0.50,
        0.975,
        reason_text,
        transform=ax.transAxes,
        ha='center',
        va='top',
        fontsize=max(7, min(legend_fontsize, label_fontsize - 2)),
        color='#52616B',
        fontfamily='Arial',
    )

    def _compact_set_names(all_names):
        raw_names = [str(name or '').strip() for name in all_names]
        if len(raw_names) < 2:
            return raw_names
        prefix = raw_names[0]
        for text in raw_names[1:]:
            while prefix and not text.startswith(prefix):
                prefix = prefix[:-1]
        cut_points = [prefix.rfind(delimiter) for delimiter in ('_', '-', ' ', '.', ':')]
        cut = max(cut_points or [-1])
        common_prefix = prefix[:cut + 1] if cut >= 6 else ''
        compact = []
        for text in raw_names:
            short = text[len(common_prefix):] if common_prefix and text.startswith(common_prefix) else text
            short = short.replace('_', ' ').replace('-', ' ').strip()
            compact.append(short or text)
        return compact

    compact_names = _compact_set_names(names)

    def _wrap_name(value, max_len=28):
        text = str(value or '').strip()
        if len(text) <= max_len:
            return text
        return text[:max(1, max_len - 3)].rstrip() + '...'

    display_specs = [spec for spec in region_specs if show_zero_labels or len(spec.get('members', set())) > 0]
    if not display_specs:
        display_specs = region_specs[:1]
    total_display_specs = len(display_specs)

    def display_sort_key(spec):
        count = len(spec.get('members', set()))
        degree = int(spec.get('degree', 0) or sum(bool(v) for v in spec.get('membership', [])))
        return (-count, -degree, str(spec.get('code', '')))

    max_display = 22 if n_sets <= 6 else (18 if n_sets <= 9 else 15)
    if max_intersections is not None:
        try:
            max_display = min(max_display, max(1, int(max_intersections)))
        except Exception:
            pass
    display_specs = sorted(display_specs, key=display_sort_key)
    truncated = len(display_specs) > max_display
    display_specs = display_specs[:max_display]
    n_intersections = max(1, len(display_specs))

    left_x0, left_x1 = 0.035, 0.425
    matrix_x0, matrix_x1 = 0.505, 0.965
    top_y, bottom_y = 0.62, 0.22
    row_gap = (top_y - bottom_y) / max(1, n_sets - 1)
    y_positions = [top_y - idx * row_gap for idx in range(n_sets)]

    ax.text(left_x0, 0.895, 'Set size', transform=ax.transAxes,
            ha='left', va='center', fontsize=max(8, set_label_fontsize),
            fontweight='bold', color='#263238', fontfamily='Arial')
    ax.text(matrix_x0, 0.895, 'Exact intersections', transform=ax.transAxes,
            ha='left', va='center', fontsize=max(8, set_label_fontsize),
            fontweight='bold', color='#263238', fontfamily='Arial')

    max_set_size = max([len(v) for v in values] or [1])
    bar_x0, bar_x1 = left_x0 + 0.275, left_x1
    label_font = max(6.4, min(set_label_fontsize, 10.5) - (0.8 if n_sets > 8 else 0))
    for idx, (name, members) in enumerate(zip(names, values)):
        y = y_positions[idx]
        ax.add_patch(mpatches.Rectangle(
            (left_x0, y - 0.014), 0.018, 0.028,
            transform=ax.transAxes, facecolor=colors[idx], edgecolor='white',
            linewidth=0.7, alpha=0.95, zorder=3,
        ))
        ax.text(left_x0 + 0.026, y, f'{codes[idx]}. {_wrap_name(compact_names[idx])}',
                transform=ax.transAxes, ha='left', va='center',
                fontsize=label_font, color='#263238', fontfamily='Arial')
        bar_width = (bar_x1 - bar_x0) * (len(members) / max_set_size if max_set_size else 0)
        ax.add_patch(mpatches.Rectangle(
            (bar_x0, y - 0.012), max(0.004, bar_width), 0.024,
            transform=ax.transAxes, facecolor=colors[idx], edgecolor='none',
            alpha=0.55, zorder=2,
        ))
        ax.text(bar_x1 + 0.008, y, str(len(members)), transform=ax.transAxes,
                ha='left', va='center', fontsize=max(6.5, label_font - 0.3),
                color='#111111', fontfamily='Arial')

    counts = [len(spec.get('members', set())) for spec in display_specs]
    max_count = max(counts or [1])
    usable_width = matrix_x1 - matrix_x0
    step = usable_width / max(1, n_intersections)
    bar_width = min(0.022, step * 0.62)
    bar_base = 0.705
    bar_top = 0.855
    matrix_dot_font = max(6.0, min(label_fontsize, 9.0) - (0.8 if n_intersections > 16 else 0))

    for xi, spec in enumerate(display_specs):
        x = matrix_x0 + step * (xi + 0.5)
        count = len(spec.get('members', set()))
        height = (bar_top - bar_base) * (count / max_count if max_count else 0)
        ax.add_patch(mpatches.Rectangle(
            (x - bar_width / 2, bar_base), bar_width, max(0.003, height),
            transform=ax.transAxes, facecolor='#4E79A7', edgecolor='white',
            linewidth=0.45, zorder=4,
        ))
        label = str(count)
        if show_percent:
            pct = (count / union_count * 100.0) if union_count else 0.0
            label = f'{count}\n{pct:.1f}%'
        ax.text(x, bar_base + height + 0.014, label,
                transform=ax.transAxes, ha='center', va='bottom',
                fontsize=max(5.7, matrix_dot_font - 0.6), color='#111111',
                fontweight='bold', fontfamily='Arial', linespacing=0.95)

    for y in y_positions:
        ax.plot([matrix_x0, matrix_x1], [y, y], transform=ax.transAxes,
                color='#EEF2F6', linewidth=0.8, zorder=0)

    for xi, spec in enumerate(display_specs):
        x = matrix_x0 + step * (xi + 0.5)
        membership = list(spec.get('membership', []))
        active_y = []
        for set_index, y in enumerate(y_positions):
            active = bool(membership[set_index]) if set_index < len(membership) else False
            face = colors[set_index] if active else '#FFFFFF'
            edge = colors[set_index] if active else '#CBD5DF'
            size = 0.009 if n_intersections <= 18 else 0.0075
            ax.add_patch(mpatches.Circle(
                (x, y), size, transform=ax.transAxes,
                facecolor=face, edgecolor=edge, linewidth=0.65, alpha=0.98,
                zorder=5,
            ))
            if active:
                active_y.append(y)
        if active_y:
            ax.plot([x, x], [min(active_y), max(active_y)], transform=ax.transAxes,
                    color='#52616B', linewidth=1.0, alpha=0.75, zorder=4)
    note = f'Showing top {len(display_specs)} of {total_display_specs} exact regions'
    if truncated:
        note += '; full member table is exported'
    if n_intersections > 18:
        note += '; use UpSet Plot for labeled high-density intersections'
    else:
        note += '; colored dots mark included sets'
    ax.text(matrix_x0, 0.075, note, transform=ax.transAxes,
            ha='left', va='center', fontsize=max(6.5, legend_fontsize - 1),
            color='#66707A', fontfamily='Arial')

    if show_legend:
        handles = [
            mpatches.Patch(facecolor=colors[idx], edgecolor=colors[idx], alpha=fill_alpha,
                           label=f'{codes[idx]}. {names[idx]} (n={len(values[idx])})')
            for idx in range(n_sets)
        ]
        legend = fig.legend(
            handles=handles,
            loc='lower center',
            bbox_to_anchor=(0.52, 0.01),
            ncol=min(4, len(handles)),
            frameon=False,
            fontsize=legend_fontsize,
        )
        if legend:
            legend.set_draggable(True)


def _venn_exact_matrix_reason(set_names, set_values):
    """Return a reason when a circle Venn would be visually misleading."""
    n_sets = len(set_values)
    if n_sets > 3:
        union_count = len(set().union(*set_values)) if set_values else 0
        return f'{n_sets} sets, {union_count} unique features. Four or more sets are shown as exact intersections, not area-scaled circles.'
    if n_sets < 2:
        return ''
    if n_sets == 2:
        return ''

    for idx, members in enumerate(set_values):
        others = [set_values[j] for j in range(n_sets) if j != idx]
        other_union = set().union(*others) if others else set()
        if members and members.issubset(other_union):
            return (
                f'{set_names[idx]} has no unique members in the selected sets. '
                'Nested/subset relationships are shown as exact intersections, not area-scaled circles.'
            )

    for i in range(n_sets):
        for j in range(i + 1, n_sets):
            left = set_values[i]
            right = set_values[j]
            if left == right:
                return (
                    f'{set_names[i]} and {set_names[j]} contain identical members. '
                    'Identical sets are shown as exact intersections, not overlapping circles.'
                )
            if left and left.issubset(right):
                return (
                    f'{set_names[i]} is a subset of {set_names[j]}. '
                    'Subset relationships are shown as exact intersections, not area-scaled circles.'
                )
            if right and right.issubset(left):
                return (
                    f'{set_names[j]} is a subset of {set_names[i]}. '
                    'Subset relationships are shown as exact intersections, not area-scaled circles.'
                )
            if not (left & right):
                return (
                    f'{set_names[i]} and {set_names[j]} have no shared members. '
                    'Disjoint sets are shown as exact intersections, not overlapping circles.'
                )
    return ''


def plot_venn(data=None, sets=None, set_cols=None, item_col=None, group_col=None,
              set_names=None, output_path=None, colors=None, custom_title=None,
              max_sets=12, uppercase=False, show_percent=False, show_zero_labels=False,
              show_legend=False, fill_alpha=0.34, circle_line_width=1.6,
              title_fontsize=14, label_fontsize=12, set_label_fontsize=12,
              legend_fontsize=10, max_intersections=None, ax=None):
    """
    Draw a publication-ready Venn overlap figure for two or three sets.

    Input can be a wide table where each selected column is one set, a long table
    with item/group columns, or a direct dict/list of sets.
    """
    max_sets = max(2, min(12, int(max_sets or 12)))
    if isinstance(set_names, str):
        set_names = [part.strip() for part in set_names.replace(';', ',').split(',') if part.strip()]
    if isinstance(colors, str):
        colors = [part.strip() for part in colors.replace(';', ',').split(',') if part.strip()]
    if sets is not None:
        names, values = _venn_normalize_sets(sets=sets, set_names=set_names, uppercase=uppercase)
    else:
        names, values = _venn_sets_from_dataframe(
            data,
            set_cols=set_cols,
            item_col=item_col,
            group_col=group_col,
            set_names=set_names,
            max_sets=max_sets,
            uppercase=uppercase,
        )
    if len(values) < 2:
        raise ValueError('Venn Plot requires at least two non-empty sets.')
    if len(values) > max_sets:
        names = names[:max_sets]
        values = values[:max_sets]

    default_colors = [
        '#E64B35', '#4DBBD5', '#00A087', '#F39B7F',
        '#8491B4', '#91D1C2', '#DC0000', '#7E6148',
        '#B09C85', '#3C5488', '#00A087', '#4DBBD5',
    ]
    if not colors:
        colors = default_colors
    colors = [colors[i % len(colors)] for i in range(len(values))]
    union_count = len(set().union(*values)) if values else 0

    if ax is None:
        fig, ax = plt.subplots(figsize=(8.0, 6.6))
    else:
        fig = ax.get_figure()
    fig.patch.set_facecolor('white')

    matrix_reason = _venn_exact_matrix_reason(names, values)
    if matrix_reason:
        region_specs = _venn_all_region_specs(names, values)
        _plot_multiset_venn_summary(
            ax,
            names,
            values,
            colors,
            region_specs,
            union_count,
            custom_title=custom_title or 'Exact Set Intersections',
            show_percent=show_percent,
            show_zero_labels=show_zero_labels,
            show_legend=show_legend,
            fill_alpha=fill_alpha,
            circle_line_width=circle_line_width,
            title_fontsize=title_fontsize,
            label_fontsize=label_fontsize,
            set_label_fontsize=set_label_fontsize,
            legend_fontsize=legend_fontsize,
            max_intersections=max_intersections,
            summary_reason=matrix_reason,
        )
        fig._venn_set_names = names
        fig._venn_regions = region_specs
        fig._venn_region_table = _venn_region_table(region_specs, names)
        fig._venn_layout = 'exact_intersection_matrix'
        fig.tight_layout()
        if output_path:
            _save_publication_figure(fig, output_path, preferred_dpi=1200, bbox_inches='tight', pad_inches=0.35)
        return fig

    region_specs = _venn_exact_region_specs(names, values)
    ax.set_aspect('equal')
    ax.axis('off')

    if len(values) == 2:
        circle_specs = [(-0.42, 0.0, 0.98), (0.42, 0.0, 0.98)]
        set_summary_positions = [(1.74, 0.52), (1.74, 0.20)]
        ax.set_xlim(-1.62, 2.65)
        ax.set_ylim(-1.22, 1.42)
    else:
        circle_specs = [(-0.52, 0.30, 0.98), (0.52, 0.30, 0.98), (0.0, -0.50, 0.98)]
        set_summary_positions = [(1.82, 1.07), (1.82, 0.70), (1.82, 0.33)]
        ax.set_xlim(-1.70, 2.85)
        ax.set_ylim(-1.70, 1.52)

    handles = []
    for idx, (cx, cy, radius) in enumerate(circle_specs):
        circle = mpatches.Circle(
            (cx, cy),
            radius,
            facecolor=colors[idx],
            edgecolor=colors[idx],
            linewidth=circle_line_width,
            alpha=fill_alpha,
        )
        ax.add_patch(circle)
        handles.append(mpatches.Patch(facecolor=colors[idx], edgecolor=colors[idx], alpha=fill_alpha, label=f'{names[idx]} (n={len(values[idx])})'))

    for idx, (label_x, label_y) in enumerate(set_summary_positions):
        ax.text(
            label_x,
            label_y,
            f'{chr(65 + idx)}. {names[idx]}\n(n={len(values[idx])})',
            ha='left',
            va='center',
            fontsize=set_label_fontsize,
            fontweight='bold',
            color='#263238',
            fontfamily='Arial',
            linespacing=1.08,
            zorder=8,
            bbox={
                'boxstyle': 'round,pad=0.30',
                'facecolor': 'white',
                'edgecolor': colors[idx],
                'linewidth': 1.4,
                'alpha': 0.96,
            },
        )

    for spec in region_specs:
        count = len(spec['members'])
        if count == 0 and not show_zero_labels:
            continue
        x, y = spec['xy']
        is_zero = count == 0
        ax.text(
            x,
            y,
            _venn_count_label(count, union_count, show_percent=show_percent, region_code=spec.get('code')),
            ha='center',
            va='center',
            fontsize=max(7, label_fontsize - 2) if len(values) == 3 else (max(8, label_fontsize - 1) if is_zero else label_fontsize),
            fontweight='normal' if is_zero else 'bold',
            color='#66707A' if is_zero else '#111111',
            fontfamily='Arial',
            linespacing=1.1,
            zorder=5,
            bbox={
                'boxstyle': 'round,pad=0.22',
                'facecolor': 'white',
                'edgecolor': 'none',
                'alpha': 0.70 if not is_zero else 0.45,
            },
        )

    ax.set_title(custom_title or 'Venn Plot', fontsize=title_fontsize, fontweight='bold', fontfamily='Arial', pad=14)
    if show_legend:
        legend = ax.legend(
            handles=handles,
            loc='lower center',
            bbox_to_anchor=(0.5, -0.08),
            ncol=len(handles),
            frameon=False,
            fontsize=legend_fontsize,
        )
        if legend:
            legend.set_draggable(True)

    fig._venn_set_names = names
    fig._venn_regions = region_specs
    fig._venn_region_table = _venn_region_table(region_specs, names)
    fig._venn_layout = 'venn_circles'
    fig.tight_layout()
    if output_path:
        _save_publication_figure(fig, output_path, preferred_dpi=1200, bbox_inches='tight', pad_inches=0.35)
    return fig


def _upset_find_col(df, requested=None, aliases=()):
    columns = list(df.columns)
    lower_to_col = {str(col).strip().lower(): col for col in columns}
    if requested and str(requested).strip() and str(requested).strip().lower() not in ('auto', 'none'):
        key = str(requested).strip().lower()
        if key in lower_to_col:
            return lower_to_col[key]
        if requested in columns:
            return requested
    for alias in aliases:
        key = str(alias).strip().lower()
        if key in lower_to_col:
            return lower_to_col[key]
    return None


def _upset_sets_from_dataframe(data, set_cols=None, item_col=None, group_col=None,
                               set_names=None, max_sets=12, uppercase=False):
    if data is None or data.empty:
        return [], []
    df = data.copy()
    max_sets = max(2, int(max_sets or 12))
    columns = list(df.columns)

    item_col = _upset_find_col(
        df, item_col,
        ('feature_key', 'feature_label', 'feature_name', 'gene_name', 'gene',
         'geneid', 'feature', 'feature_id', 'protein', 'metabolite', 'item', 'member')
    )
    group_col = _upset_find_col(
        df, group_col,
        ('set_name', 'set', 'group', 'category', 'comparison', 'omics', 'omics_type')
    )
    if item_col is not None and group_col is not None and item_col != group_col:
        names, values = [], []
        for group in df[group_col].dropna().astype(str).unique().tolist():
            members = []
            mask = df[group_col].astype(str) == str(group)
            for value in df.loc[mask, item_col].tolist():
                members.extend(_venn_split_items(value, uppercase=uppercase))
            member_set = set(members)
            if member_set:
                names.append(str(group))
                values.append(member_set)
            if len(values) >= max_sets:
                break
        return names, values

    if isinstance(set_cols, str):
        set_cols = [part.strip() for part in set_cols.replace(';', ',').split(',') if part.strip()]
    selected_cols = []
    for col in list(set_cols or []):
        resolved = _upset_find_col(df, col, ())
        if resolved is not None and resolved not in selected_cols:
            selected_cols.append(resolved)
    if not selected_cols:
        skip_cols = {
            'set_signature', 'sets_present', 'intersection_size', 'set_count',
            'feature_names', 'feature_labels', 'feature_keys'
        }
        for col in columns:
            if str(col).strip().lower() in skip_cols:
                continue
            values = []
            for value in df[col].tolist():
                values.extend(_venn_split_items(value, uppercase=uppercase))
            if values:
                selected_cols.append(col)
            if len(selected_cols) >= max_sets:
                break
    selected_cols = selected_cols[:max_sets]

    raw_names = list(set_names or [])
    names, values = [], []
    for idx, col in enumerate(selected_cols):
        members = []
        for value in df[col].tolist():
            members.extend(_venn_split_items(value, uppercase=uppercase))
        member_set = set(members)
        if member_set:
            name = raw_names[idx] if idx < len(raw_names) and str(raw_names[idx]).strip() else str(col)
            names.append(str(name))
            values.append(member_set)
    return names, values


def _upset_precomputed_from_dataframe(data, signature_col=None, size_col=None,
                                      label_col=None, max_sets=12):
    if data is None or data.empty:
        return None
    df = data.copy()
    signature_col = _upset_find_col(df, signature_col, ('set_signature', 'sets_present', 'intersection', 'combination'))
    size_col = _upset_find_col(df, size_col, ('intersection_size', 'size', 'count', 'n'))
    label_col = _upset_find_col(df, label_col, ('feature_names', 'feature_labels', 'feature_keys', 'members'))
    if signature_col is None or size_col is None:
        return None

    set_order = []
    rows = []
    for _, row in df.iterrows():
        signature = str(row.get(signature_col, '') or '').strip()
        if not signature or signature.lower() in ('nan', 'none'):
            continue
        parts = [part.strip() for part in signature.replace('|', ';').split(';') if part.strip()]
        if not parts:
            continue
        try:
            size = int(float(row.get(size_col, 0)))
        except Exception:
            size = 0
        if size <= 0:
            continue
        labels = str(row.get(label_col, '') or '') if label_col else ''
        for part in parts:
            if part not in set_order:
                set_order.append(part)
        rows.append({'sets': parts, 'size': size, 'members': labels})
    set_order = set_order[:max(2, int(max_sets or 12))]
    if len(set_order) < 2 or not rows:
        return None

    intersections = []
    set_sizes = {name: 0 for name in set_order}
    for row in rows:
        sets = [name for name in row['sets'] if name in set_order]
        if not sets:
            continue
        membership = tuple(name in sets for name in set_order)
        for name in sets:
            set_sizes[name] += row['size']
        intersections.append({
            'membership': membership,
            'size': int(row['size']),
            'members': row.get('members', ''),
            'signature': ';'.join(sets),
        })
    intersections = [row for row in intersections if row['size'] > 0]
    if not intersections:
        return None
    return set_order, [set_sizes[name] for name in set_order], intersections


def _upset_intersections_from_sets(set_names, set_values):
    item_to_membership = {}
    for idx, values in enumerate(set_values):
        for item in values:
            item_to_membership.setdefault(item, [False] * len(set_values))
            item_to_membership[item][idx] = True
    buckets = {}
    for item, membership in item_to_membership.items():
        key = tuple(membership)
        if any(key):
            buckets.setdefault(key, []).append(item)
    intersections = []
    for membership, members in buckets.items():
        present = [set_names[i] for i, value in enumerate(membership) if value]
        intersections.append({
            'membership': membership,
            'size': len(members),
            'members': ';'.join(sorted(members)),
            'signature': ';'.join(present),
        })
    set_sizes = [len(values) for values in set_values]
    return set_sizes, intersections


def _upset_table_from_intersections(set_names, intersections):
    rows = []
    for row in intersections:
        record = {
            'set_signature': row.get('signature', ''),
            'intersection_size': int(row.get('size', 0)),
            'members': row.get('members', ''),
        }
        membership = row.get('membership', ())
        for idx, name in enumerate(set_names):
            record[f'in_{name}'] = bool(idx < len(membership) and membership[idx])
        rows.append(record)
    return pd.DataFrame(rows)


def _coerce_plot_color_list(colors, n, fallback_colors):
    if isinstance(colors, str):
        colors = [part.strip() for part in colors.replace(';', ',').split(',') if part.strip()]
    elif isinstance(colors, dict):
        colors = list(colors.values())
    elif colors is None:
        colors = []
    else:
        colors = list(colors)
    fallback = list(fallback_colors or ['#4E79A7'])
    palette = []
    for idx in range(max(1, int(n or 1))):
        color = colors[idx] if idx < len(colors) and str(colors[idx]).strip() else fallback[idx % len(fallback)]
        palette.append(str(color))
    return palette


def _blend_plot_colors(colors, default='#4E79A7', lighten=0.08):
    valid = []
    for color in colors or []:
        try:
            valid.append(np.array(matplotlib.colors.to_rgb(color), dtype=float))
        except Exception:
            pass
    if not valid:
        return default
    rgb = np.mean(valid, axis=0)
    rgb = rgb + (1.0 - rgb) * float(lighten or 0)
    rgb = np.clip(rgb, 0.0, 1.0)
    return matplotlib.colors.to_hex(rgb)


def _shift_plot_color(color, amount=0.0):
    try:
        rgb = np.array(matplotlib.colors.to_rgb(color), dtype=float)
    except Exception:
        return color
    amount = float(amount or 0.0)
    if amount >= 0:
        rgb = rgb + (1.0 - rgb) * amount
    else:
        rgb = rgb * max(0.0, 1.0 + amount)
    return matplotlib.colors.to_hex(np.clip(rgb, 0.0, 1.0))


def _upset_function_color_key(name, index=0):
    import re
    text = str(name or '').strip().lower()
    tokens = re.findall(r'[a-z0-9]+', text)
    if not tokens:
        return f'set_{index}'
    token_set = set(tokens)
    semantic_aliases = (
        ('up', {'up', 'upregulated', 'upregulation', 'increased', 'increase', 'high', 'activated', 'activation'}),
        ('down', {'down', 'downregulated', 'downregulation', 'decreased', 'decrease', 'low', 'repressed', 'suppressed'}),
        ('bp', {'bp', 'biological_process', 'biologicalprocess'}),
        ('cc', {'cc', 'cellular_component', 'cellularcomponent'}),
        ('mf', {'mf', 'molecular_function', 'molecularfunction'}),
        ('kegg', {'kegg', 'pathway', 'pathways'}),
        ('reactome', {'reactome'}),
        ('candidate', {'candidate', 'candidates', 'hub', 'core', 'priority'}),
        ('significant', {'significant', 'sig', 'fdr', 'padj', 'pvalue'}),
    )
    if 'biological' in token_set and 'process' in token_set:
        return 'bp'
    if 'cellular' in token_set and 'component' in token_set:
        return 'cc'
    if 'molecular' in token_set and 'function' in token_set:
        return 'mf'
    for key, aliases in semantic_aliases:
        if token_set.intersection(aliases):
            return key
    noise = {
        'transcriptome', 'transcriptomic', 'rna', 'mrna', 'gene', 'genes',
        'proteome', 'proteomic', 'protein', 'proteins', 'phosphoproteome', 'phospho',
        'metabolome', 'metabolomic', 'metabolite', 'metabolites', 'lipidome', 'lipid',
        'omics', 'multiomics', 'multi', 'feature', 'features', 'set', 'sets',
        'result', 'results', 'table', 'list', 'group', 'comparison', 'vs',
    }
    useful = [token for token in tokens if token not in noise and not token.isdigit()]
    if useful:
        return '_'.join(useful[-3:])
    return tokens[-1]


def _upset_semantic_set_colors(names, set_colors=None, fallback_colors=None):
    semantic_bases = {
        'up': '#E15759',
        'down': '#4E79A7',
        'bp': '#59A14F',
        'cc': '#76B7B2',
        'mf': '#B07AA1',
        'kegg': '#F28E2B',
        'reactome': '#EDC948',
        'candidate': '#8F7BB8',
        'significant': '#D37295',
    }
    keys = [_upset_function_color_key(name, idx) for idx, name in enumerate(names or [])]
    counts = {key: keys.count(key) for key in set(keys)}
    grouped_keys = [
        key if counts.get(key, 0) > 1 or key in semantic_bases else f'unique_{idx}'
        for idx, key in enumerate(keys)
    ]
    group_order = []
    for key in grouped_keys:
        if key not in group_order:
            group_order.append(key)
    group_palette = _coerce_plot_color_list(set_colors, len(group_order), fallback_colors or ['#4E79A7'])
    group_bases = {}
    for idx, key in enumerate(group_order):
        base_key = key.replace('unique_', '')
        group_bases[key] = semantic_bases.get(base_key, group_palette[idx % len(group_palette)])
    variant_offsets = (-0.16, 0.02, 0.18, -0.30, 0.34, -0.42, 0.48)
    group_seen = {key: 0 for key in group_order}
    colors = []
    for key in grouped_keys:
        variant_idx = group_seen.get(key, 0)
        group_seen[key] = variant_idx + 1
        colors.append(_shift_plot_color(group_bases[key], variant_offsets[variant_idx % len(variant_offsets)]))
    return colors


def _upset_log_size_ticks(max_value):
    try:
        max_value = int(max(float(max_value), 1.0))
    except (TypeError, ValueError):
        max_value = 1
    ticks = []
    tick = 10
    while tick < max_value:
        ticks.append(tick)
        tick *= 10
    ticks.append(tick)
    return ticks


def _upset_wrap_full_label(value, width=16):
    """Wrap an UpSet set label without dropping any characters."""
    import re
    import textwrap
    text = str(value or '').strip()
    if not text:
        return text
    width = max(8, int(width or 16))
    breakable = re.sub(r'([_/\\-])', r'\1 ', text)
    wrapped = textwrap.wrap(
        breakable,
        width=width,
        break_long_words=True,
        break_on_hyphens=True,
        replace_whitespace=False,
    )
    if not wrapped:
        return text
    cleaned = [re.sub(r'([_/\\-])\s+', r'\1', line).strip() for line in wrapped]
    return '\n'.join(line for line in cleaned if line)


def plot_upset(data=None, sets=None, set_cols=None, item_col=None, group_col=None,
               set_names=None, output_path=None, custom_title=None,
               mode='auto', signature_col=None, size_col=None, label_col=None,
               max_sets=12, top_n=25, uppercase=False, sort_by='size',
               show_counts=True, bar_color='#4E79A7', set_size_color='#9ECAE1',
               dot_color='#243B53', inactive_color='#D8DEE9',
               connector_color='#52616B', set_colors=None, use_set_colors=True,
               title_fontsize=13, label_fontsize=10, tick_fontsize=9, ax=None):
    """
    Draw an UpSet-style intersection plot from wide set columns, long membership
    tables, direct set lists, or precomputed intersection summaries.
    """
    mode = str(mode or 'auto').strip().lower()
    precomputed = None
    if data is not None and not data.empty and ('precomputed' in mode or 'summary' in mode or 'auto' in mode):
        precomputed = _upset_precomputed_from_dataframe(
            data,
            signature_col=signature_col,
            size_col=size_col,
            label_col=label_col,
            max_sets=max_sets,
        )
    if precomputed is not None and ('wide' not in mode and 'long' not in mode):
        names, set_sizes, intersections = precomputed
    else:
        if sets is not None:
            names, values = _venn_normalize_sets(sets=sets, set_names=set_names, uppercase=uppercase)
            names = names[:max_sets]
            values = values[:max_sets]
        else:
            names, values = _upset_sets_from_dataframe(
                data,
                set_cols=set_cols,
                item_col=item_col,
                group_col=group_col,
                set_names=set_names,
                max_sets=max_sets,
                uppercase=uppercase,
            )
        if len(values) < 2:
            raise ValueError('UpSet Plot requires at least two non-empty sets.')
        set_sizes, intersections = _upset_intersections_from_sets(names, values)

    if len(names) < 2:
        raise ValueError('UpSet Plot requires at least two sets.')
    intersections = [row for row in intersections if int(row.get('size', 0)) > 0]
    if not intersections:
        raise ValueError('No non-empty intersections were detected.')
    if sort_by == 'degree':
        intersections.sort(key=lambda row: (sum(row['membership']), row['size']), reverse=True)
    else:
        intersections.sort(key=lambda row: (row['size'], sum(row['membership'])), reverse=True)
    intersections = intersections[:max(1, int(top_n or 25))]

    n_sets = len(names)
    n_intersections = len(intersections)
    longest_name = max((len(str(name)) for name in names), default=8)
    label_wrap_width = 22 if n_sets <= 8 else 20
    if longest_name >= 36:
        label_wrap_width = min(26, label_wrap_width + 2)
    display_labels = []
    for name, set_size in zip(names, set_sizes):
        text = _upset_wrap_full_label(name, width=label_wrap_width)
        display_labels.append((text, f'n={int(set_size)}'))
    longest_label_line = max(
        (
            max(len(line) for line in f'{name_text}\n{count_text}'.splitlines())
            for name_text, count_text in display_labels
        ),
        default=8,
    )
    max_label_lines = max(
        (len(f'{name_text}\n{count_text}'.splitlines()) for name_text, count_text in display_labels),
        default=2,
    )
    dynamic_label_fontsize = min(
        label_fontsize,
        max(7, label_fontsize - max(0, longest_name - 42) // 12 - max(0, max_label_lines - 4) * 0.5),
    )
    default_set_palette = [
        '#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1',
        '#76B7B2', '#EDC948', '#FF9DA7', '#9C755F', '#BAB0AC',
        '#2F6B5F', '#6B5B95', '#D37295', '#86BCB6', '#B6992D',
        '#499894', '#E17C05', '#79706E', '#D4A6C8', '#8CD17D',
    ]
    row_colors = _upset_semantic_set_colors(names, set_colors, default_set_palette)
    if not use_set_colors:
        row_colors = [set_size_color] * n_sets
    upset_intersection_bar_color = '#3F4752'
    if bar_color and str(bar_color).strip().upper() != '#4E79A7':
        upset_intersection_bar_color = bar_color
    bar_colors = [upset_intersection_bar_color] * n_intersections
    label_char_inches = max(float(dynamic_label_fontsize), 7.0) / 72.0 * 0.64
    label_width = max(3.05, min(6.2, 0.95 + longest_label_line * label_char_inches))
    max_set_size_value = max([int(value) for value in set_sizes] or [1])
    use_log_set_size_axis = max_set_size_value >= 100
    set_size_width = max(2.65, min(4.35, 1.9 + len(str(max_set_size_value)) * 0.24))
    side_total = set_size_width + label_width
    matrix_width = max(7.2, side_total * 2.35)
    width = max(12.5, min(34.0, side_total + matrix_width + max(0, n_intersections - 18) * 0.24))
    row_height = max(0.74, min(1.32, 0.42 + max_label_lines * 0.18))
    height = max(7.4, min(24.0, 3.9 + n_sets * row_height))
    if ax is None:
        fig = plt.figure(figsize=(width, height))
    else:
        fig = ax.get_figure()
        fig.clear()
    fig.patch.set_facecolor('white')
    gs = fig.add_gridspec(
        2, 3,
        width_ratios=[set_size_width, label_width, matrix_width],
        height_ratios=[2.75, max(2.1, n_sets * row_height * 0.75)],
        wspace=0.08,
        hspace=0.10,
    )
    ax_empty = fig.add_subplot(gs[0, 0:2])
    ax_bar = fig.add_subplot(gs[0, 2])
    ax_set = fig.add_subplot(gs[1, 0])
    ax_labels = fig.add_subplot(gs[1, 1])
    ax_matrix = fig.add_subplot(gs[1, 2], sharex=ax_bar)
    ax_empty.axis('off')
    ax_set.set_zorder(1)
    ax_labels.set_zorder(4)
    ax_labels.patch.set_alpha(0)
    ax_matrix.set_zorder(2)

    x = np.arange(n_intersections)
    sizes = np.array([int(row['size']) for row in intersections], dtype=int)
    ax_bar.bar(x, sizes, color=bar_colors, edgecolor='white', linewidth=0.8)
    ax_bar.set_ylabel('Intersection size', fontsize=label_fontsize, fontfamily='Arial')
    ax_bar.set_title(custom_title or 'UpSet Plot', fontsize=title_fontsize, fontweight='bold', fontfamily='Arial', pad=8)
    ax_bar.grid(axis='y', color='#D8DEE9', linestyle='-', linewidth=0.6, alpha=0.65)
    ax_bar.set_axisbelow(True)
    ax_bar.tick_params(axis='both', labelsize=tick_fontsize)
    ax_bar.spines[['top', 'right']].set_visible(False)
    if show_counts:
        for xi, size in zip(x, sizes):
            ax_bar.text(xi, size, str(size), ha='center', va='bottom',
                        fontsize=max(7, tick_fontsize - 1), color='#243B53',
                        fontfamily='Arial')
    ymax = max(sizes) if len(sizes) else 1
    ax_bar.set_ylim(0, ymax * 1.18 + 1)
    ax_bar.set_xticks([])
    _apply_integer_count_axis(ax_bar, axis='y')

    y_positions = np.arange(n_sets)
    set_sizes_arr = np.array(set_sizes, dtype=float)
    if use_log_set_size_axis:
        set_size_plot_values = np.maximum(set_sizes_arr, 1.0)
        set_size_left = np.ones_like(set_size_plot_values, dtype=float)
        set_size_widths = np.maximum(set_size_plot_values - set_size_left, 0.02)
        ax_set.barh(y_positions, set_size_widths, left=set_size_left,
                    height=0.4, color=row_colors, edgecolor='white', linewidth=0.8)
        set_size_ticks = _upset_log_size_ticks(max_set_size_value)
        set_size_upper = max(set_size_ticks[-1], max_set_size_value)
        ax_set.set_xscale('log')
        ax_set.set_xlim(set_size_upper * 1.18, 1)
        ax_set.set_xticks(set_size_ticks)
        ax_set.set_xticklabels([str(int(tick)) for tick in set_size_ticks], rotation=45, ha='right')
        ax_set.tick_params(axis='x', labelsize=tick_fontsize, pad=8)
    else:
        set_size_plot_values = set_sizes_arr
        set_size_ticks = []
        ax_set.barh(y_positions, set_size_plot_values, height=0.4,
                    color=row_colors, edgecolor='white', linewidth=0.8)
        ax_set.invert_xaxis()
        _apply_integer_count_axis(ax_set, axis='x')
    ax_set.set_yticks(y_positions)
    ax_set.set_yticklabels([])
    ax_set.set_xlabel('Set size', fontsize=label_fontsize, fontfamily='Arial')
    if not use_log_set_size_axis:
        ax_set.tick_params(axis='x', labelsize=tick_fontsize)
    ax_set.tick_params(axis='y', left=False, labelleft=False)
    ax_set.grid(axis='x', color='#D8DEE9', linestyle='-', linewidth=0.6, alpha=0.55)
    ax_set.spines[['top', 'right', 'left']].set_visible(False)

    ax_labels.set_xlim(0, 1)
    ax_labels.set_ylim(-0.5, n_sets - 0.5)
    ax_labels.invert_yaxis()
    ax_labels.axis('off')
    label_x = 0.02
    for y, label_parts, row_color in zip(y_positions, display_labels, row_colors):
        name_text, count_text = label_parts
        ax_labels.text(
            label_x,
            y,
            f'{name_text}\n{count_text}',
            transform=ax_labels.get_yaxis_transform(),
            ha='left',
            va='center',
            fontsize=dynamic_label_fontsize,
            color=row_color if use_set_colors else '#111111',
            fontfamily='Arial',
            fontweight='bold' if use_set_colors else 'normal',
            linespacing=1.18,
            multialignment='left',
            clip_on=False,
        )

    ax_matrix.set_xlim(-0.5, n_intersections - 0.5)
    ax_matrix.set_ylim(-0.5, n_sets - 0.5)
    ax_matrix.set_yticks(y_positions)
    ax_matrix.set_yticklabels([])
    ax_matrix.invert_yaxis()
    ax_set.invert_yaxis()
    ax_matrix.set_xticks(x)
    ax_matrix.set_xticklabels([str(i + 1) for i in range(n_intersections)], fontsize=tick_fontsize)
    ax_matrix.tick_params(axis='x', length=0)
    ax_matrix.tick_params(axis='y', length=0)
    for y in y_positions:
        ax_matrix.axhline(y, color='#EEF2F6', linewidth=0.8, zorder=0)
    for xi, row in enumerate(intersections):
        membership = row['membership']
        active_y = [idx for idx, value in enumerate(membership) if value]
        ax_matrix.scatter([xi] * n_sets, y_positions, s=34, color=inactive_color, zorder=2)
        if active_y:
            ax_matrix.plot([xi, xi], [min(active_y), max(active_y)], color=connector_color, linewidth=1.5, zorder=3)
            active_dot_colors = [row_colors[idx] if use_set_colors and idx < len(row_colors) else dot_color for idx in active_y]
            ax_matrix.scatter([xi] * len(active_y), active_y, s=48, color=active_dot_colors,
                              edgecolor='white', linewidth=0.55, zorder=4)
    ax_matrix.spines[['top', 'right', 'bottom', 'left']].set_visible(False)
    ax_matrix.set_xlabel('Intersection rank', fontsize=label_fontsize, fontfamily='Arial')

    table = _upset_table_from_intersections(names, intersections)
    fig._upset_set_names = names
    fig._upset_display_labels = display_labels
    fig._upset_row_colors = row_colors
    fig._upset_layout_main_fraction = matrix_width / (set_size_width + label_width + matrix_width)
    fig._upset_label_wrap_width = label_wrap_width
    fig._upset_label_clip_on = False
    fig._upset_label_anchor = 'left'
    fig._upset_label_axis_width = label_width
    fig._upset_set_size_axis_width = set_size_width
    fig._upset_row_height = row_height
    fig._upset_label_linespacing = 1.18
    fig._upset_set_size_axis = 'log' if use_log_set_size_axis else 'linear'
    fig._upset_set_size_ticks = tuple(set_size_ticks)
    fig._upset_bar_color = upset_intersection_bar_color
    fig._upset_set_size_bar_colors = row_colors
    fig._upset_intersections = intersections
    fig._upset_intersections_table = table
    fig.subplots_adjust(left=0.045, right=0.985, top=0.92, bottom=0.08, wspace=0.08, hspace=0.10)
    if output_path:
        _save_publication_figure(fig, output_path, preferred_dpi=1200, bbox_inches='tight', pad_inches=0.25)
    return fig


def _omics_corr_find_col(df, requested=None, aliases=()):
    columns = list(df.columns)
    lower_to_col = {str(col).strip().lower(): col for col in columns}
    if requested and str(requested).strip() and str(requested).strip().lower() not in ('auto', 'none'):
        key = str(requested).strip().lower()
        if key in lower_to_col:
            return lower_to_col[key]
        if requested in columns:
            return requested
    for alias in aliases:
        key = str(alias).strip().lower()
        if key in lower_to_col:
            return lower_to_col[key]
    return None


def _omics_corr_layer_sort_key(value):
    text = str(value or '').strip().lower()
    order_tokens = (
        ('transcript', 0),
        ('mrna', 0),
        ('rna', 0),
        ('gene_expression', 0),
        ('phosphoproteom', 2),
        ('phospho', 2),
        ('proteom', 1),
        ('protein', 1),
        ('metabol', 3),
        ('compound', 3),
        ('lipid', 4),
    )
    for token, rank in order_tokens:
        if token in text:
            return (rank, text)
    return (99, text)


def _omics_corr_prepare_pairs(data, x_col=None, y_col=None, pair_col=None,
                              label_col=None, omics_col=None, feature_col=None,
                              value_col=None):
    """Prepare pairwise log2FC rows from pair tables or standardized omics rows."""
    df = pd.DataFrame(data).copy()
    if df.empty:
        raise ValueError('Omics Correlation Plot requires a non-empty table.')
    x_col = _omics_corr_find_col(df, x_col, ('log2fc_x', 'evidence_score_x', 'pathway_score_x', 'x_log2fc', 'logfc_x', 'x'))
    y_col = _omics_corr_find_col(df, y_col, ('log2fc_y', 'evidence_score_y', 'pathway_score_y', 'y_log2fc', 'logfc_y', 'y'))
    pair_col = _omics_corr_find_col(df, pair_col, ('omics_pair', 'pair', 'comparison', 'pair_label'))
    label_col = _omics_corr_find_col(df, label_col, ('mechanism_name', 'pathway', 'feature_name', 'feature_label', 'gene_name', 'mechanism_id', 'feature_key', 'gene'))
    if x_col and y_col:
        result = df.copy()
        result['_corr_x'] = pd.to_numeric(result[x_col], errors='coerce')
        result['_corr_y'] = pd.to_numeric(result[y_col], errors='coerce')
        if pair_col:
            result['_corr_pair'] = result[pair_col].fillna('Omics pair').astype(str)
        else:
            omics_x = _omics_corr_find_col(df, None, ('omics_x', 'x_omics', 'layer_x'))
            omics_y = _omics_corr_find_col(df, None, ('omics_y', 'y_omics', 'layer_y'))
            if omics_x and omics_y:
                result['_corr_pair'] = result[omics_x].astype(str) + ' vs ' + result[omics_y].astype(str)
            else:
                result['_corr_pair'] = 'Omics pair'
        result['_corr_label'] = result[label_col].astype(str) if label_col else result.index.astype(str)
        pathway_mode = bool(
            'evidence_score' in str(x_col).lower()
            or 'pathway_score' in str(x_col).lower()
            or 'mechanism_id' in result.columns
            or any(column in result.columns for column in ('pathway_key', 'pathway_id', 'pathway_name'))
        )
        is_nes = 'nes' in str(x_col).casefold() or 'nes' in str(y_col).casefold()
        result['_corr_value_label'] = (
            'Pathway NES' if pathway_mode and is_nes
            else 'Pathway evidence percentile' if pathway_mode
            else 'log2FC'
        )
        result['_corr_item_type'] = 'pathway' if pathway_mode else 'feature'
        return result[result['_corr_x'].notna() & result['_corr_y'].notna()].copy()

    omics_col = _omics_corr_find_col(df, omics_col, ('omics_type', 'omics', 'layer', 'assay'))
    feature_col = _omics_corr_find_col(df, feature_col, ('mechanism_id', 'mechanism_name', 'pathway', 'feature_key', 'feature_name', 'gene_name', 'gene', 'protein', 'metabolite'))
    value_col = _omics_corr_find_col(df, value_col, ('evidence_score', 'pathway_score', 'log2fc', 'log2_fold_change', 'logfc', 'fold_change_log2'))
    if not (omics_col and feature_col and value_col):
        raise ValueError('Omics Correlation Plot needs paired log2FC/evidence-score columns or standardized long rows.')

    label_col = label_col or feature_col
    pathway_mode = bool(
        'evidence_score' in str(value_col).lower()
        or 'pathway_score' in str(value_col).lower()
        or str(feature_col).lower() in ('mechanism_id', 'mechanism_name', 'pathway', 'pathway_key', 'pathway_id', 'pathway_name')
    )
    rows = []
    tmp_cols = [feature_col, omics_col, value_col]
    if label_col in df.columns and label_col not in tmp_cols:
        tmp_cols.append(label_col)
    tmp = df[tmp_cols].copy()
    tmp[value_col] = pd.to_numeric(tmp[value_col], errors='coerce')
    tmp = tmp[tmp[value_col].notna()]
    for feature, sub in tmp.groupby(feature_col, dropna=False):
        feature_text = str(feature or '').strip()
        if not feature_text or feature_text.lower() in ('nan', 'none'):
            continue
        label_values = sub[label_col].dropna().astype(str).tolist() if label_col in sub.columns else []
        label = next((value for value in label_values if value.strip()), feature_text)
        omics_values = []
        for omics, omics_sub in sub.groupby(omics_col, dropna=False):
            omics_text = str(omics or '').strip()
            if not omics_text or omics_text.lower() in ('nan', 'none'):
                continue
            omics_values.append((omics_text, float(omics_sub[value_col].mean(skipna=True))))
        omics_values = sorted(omics_values, key=lambda item: _omics_corr_layer_sort_key(item[0]))
        for i, (omics_x, value_x) in enumerate(omics_values):
            for omics_y, value_y in omics_values[i + 1:]:
                rows.append({
                    'feature_key': feature_text,
                    'feature_name': label,
                    'omics_x': omics_x,
                    'omics_y': omics_y,
                    'omics_pair': f'{omics_x} vs {omics_y}',
                    'log2fc_x': value_x,
                    'log2fc_y': value_y,
                    '_corr_x': value_x,
                    '_corr_y': value_y,
                    '_corr_pair': f'{omics_x} vs {omics_y}',
                    '_corr_label': label,
                    '_corr_value_label': 'Pathway evidence percentile' if pathway_mode else 'log2FC',
                    '_corr_item_type': 'pathway' if pathway_mode else 'feature',
                    'direction_pair': 'same_up' if value_x > 0 and value_y > 0 else ('same_down' if value_x < 0 and value_y < 0 else ('contains_zero' if value_x == 0 or value_y == 0 else 'opposite')),
                })
    result = pd.DataFrame(rows)
    if result.empty:
        raise ValueError('No features were present in at least two omics layers for correlation plotting.')
    return result


def _omics_corr_value_stats(x, y, method='pearson'):
    x = pd.to_numeric(pd.Series(x), errors='coerce')
    y = pd.to_numeric(pd.Series(y), errors='coerce')
    mask = x.notna() & y.notna()
    x = x[mask].astype(float)
    y = y[mask].astype(float)
    if len(x) < 2:
        return np.nan, np.nan
    try:
        from scipy import stats
        method_key = str(method or 'pearson').strip().casefold()
        if method_key == 'spearman':
            r, p = stats.spearmanr(x, y)
        else:
            r, p = stats.pearsonr(x, y)
        return float(r), float(p)
    except Exception:
        if x.std(ddof=0) == 0 or y.std(ddof=0) == 0:
            return np.nan, np.nan
        return float(np.corrcoef(x, y)[0, 1]), np.nan


def _multiomics_heatmap_find_col(df, requested=None, aliases=()):
    columns = list(df.columns)
    lower_to_col = {str(col).strip().lower(): col for col in columns}
    if requested and str(requested).strip() and str(requested).strip().lower() not in ('auto', 'none'):
        key = str(requested).strip().lower()
        if key in lower_to_col:
            return lower_to_col[key]
        if requested in columns:
            return requested
    for alias in aliases:
        key = str(alias).strip().lower()
        if key in lower_to_col:
            return lower_to_col[key]
    return None


def _multiomics_heatmap_bool(value):
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, float)):
        return bool(value)
    text = str(value or '').strip().lower()
    return text in ('1', 'true', 'yes', 'y', 'up', 'down', 'significant', 'candidate')


def _multiomics_heatmap_truncate(value, max_len=36):
    text = str(value or '').strip()
    if len(text) <= max_len:
        return text
    return text[:max(1, max_len - 3)] + '...'


def _clustered_bubble_bool_series(values, index):
    if values is None:
        return pd.Series(False, index=index, dtype=bool)
    series = pd.Series(values, index=index) if not isinstance(values, pd.Series) else values.reindex(index)
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False).astype(bool)
    return series.fillna('').astype(str).str.strip().str.casefold().isin(
        {'1', 'true', 'yes', 'y', 'on', 'significant', 'sig'}
    )


def _clustered_bubble_column(data, requested, candidates, role):
    if requested:
        if requested not in data.columns:
            raise ValueError(f'Clustered bubble matrix {role} column was not found: {requested}')
        return requested
    normalized = {re.sub(r'[^a-z0-9]+', '', str(col).casefold()): col for col in data.columns}
    for candidate in candidates:
        key = re.sub(r'[^a-z0-9]+', '', str(candidate).casefold())
        if key in normalized:
            return normalized[key]
    raise ValueError(
        f'Clustered bubble matrix could not infer {role}. Available columns: '
        + ', '.join(str(col) for col in data.columns)
    )


def plot_multi_dataset_clustered_bubble_matrix(
    data,
    output_path=None,
    label_col=None,
    dataset_col=None,
    effect_col=None,
    significance_col=None,
    significant_col=None,
    annotation_col=None,
    show_annotation=True,
    row_group_col=None,
    dataset_order=None,
    top_n=50,
    selection_strategy='significance',
    significance_threshold=0.05,
    significance_operator='<',
    cluster_rows=True,
    cluster_method='average',
    cluster_metric='euclidean',
    color_limit=None,
    cmap='RdBu_r',
    min_bubble_size=18.0,
    max_bubble_size=180.0,
    max_significance_score=10.0,
    nonsignificant_alpha=0.24,
    custom_title=None,
    effect_label=None,
    significance_label=None,
    show_nonsignificant=True,
    dpi=300,
):
    """Draw a generic clustered bubble matrix for features or pathways.

    Rows are entities, columns are independent datasets, bubble color is a
    signed effect, and bubble area is ``-log10(significance)``.  The function
    never recomputes differential or enrichment statistics; it visualizes the
    supplied long-form audit table and attaches all display decisions to the
    returned figure.
    """
    if data is None or not isinstance(data, pd.DataFrame) or data.empty:
        raise ValueError('Clustered bubble matrix requires a non-empty long-form table.')
    source = data.copy()
    source.columns = [str(col) for col in source.columns]
    label_col = _clustered_bubble_column(
        source, label_col,
        ('feature_name', 'representative_feature', 'mechanism_name', 'Term', 'term',
         'pathway_name', 'feature_key', 'mechanism_id', 'label'),
        'label',
    )
    dataset_col = _clustered_bubble_column(
        source, dataset_col,
        ('dataset_label', 'dataset', 'comparison', 'group', 'omics_type', 'tissue'),
        'dataset',
    )
    effect_col = _clustered_bubble_column(
        source, effect_col,
        ('log2fc', 'NES', 'nes', 'effect', 'effect_size', 'mean_log2fc'),
        'signed effect',
    )
    if significance_col:
        significance_col = _clustered_bubble_column(
            source, significance_col, (significance_col,), 'significance'
        )
    else:
        significance_candidates = (
            ('padj', 'FDR q-val', 'FDR', 'fdr', 'qvalue', 'pvalue')
            if str(effect_col).casefold() == 'nes'
            else ('pvalue', 'significance_value', 'padj', 'FDR', 'fdr')
        )
        significance_col = _clustered_bubble_column(
            source, None, significance_candidates, 'significance'
        )
    if significant_col and significant_col not in source.columns:
        raise ValueError(
            f'Clustered bubble matrix significant flag column was not found: {significant_col}'
        )
    if not significant_col and 'is_significant' in source.columns:
        significant_col = 'is_significant'
    if not bool(show_annotation):
        annotation_col = None
    if annotation_col and annotation_col not in source.columns:
        raise ValueError(
            f'Clustered bubble matrix annotation column was not found: {annotation_col}'
        )
    if bool(show_annotation) and not annotation_col and 'omics_type' in source.columns:
        annotation_col = 'omics_type'
    if row_group_col and row_group_col not in source.columns:
        raise ValueError(
            f'Clustered bubble matrix row group column was not found: {row_group_col}'
        )

    operator = str(significance_operator or '<').strip()
    if operator not in ('<', '<='):
        raise ValueError("significance_operator must be '<' or '<='.")
    threshold = float(significance_threshold)
    work = pd.DataFrame({
        'label': source[label_col].fillna('').astype(str).str.strip(),
        'dataset': source[dataset_col].fillna('').astype(str).str.strip(),
        'effect': pd.to_numeric(source[effect_col], errors='coerce'),
        'significance': pd.to_numeric(source[significance_col], errors='coerce'),
        'annotation': (
            source[annotation_col].fillna('').astype(str).str.strip()
            if annotation_col else ''
        ),
        'row_group_input': (
            source[row_group_col].fillna('').astype(str).str.strip()
            if row_group_col else ''
        ),
        'source_row_index': source.index,
    })
    if significant_col:
        work['is_significant'] = _clustered_bubble_bool_series(
            source[significant_col], source.index
        ).to_numpy()
    else:
        comparison = work['significance'].lt(threshold) if operator == '<' else work['significance'].le(threshold)
        work['is_significant'] = comparison.fillna(False).astype(bool)
    work = work[work['label'].astype(bool) & work['dataset'].astype(bool)].copy()
    if work.empty:
        raise ValueError('Clustered bubble matrix has no rows with both label and dataset values.')
    work['_abs_effect'] = work['effect'].abs()
    work = work.sort_values(
        ['label', 'dataset', 'is_significant', 'significance', '_abs_effect'],
        ascending=[True, True, False, True, False],
        na_position='last',
    ).drop_duplicates(['label', 'dataset'], keep='first')

    if isinstance(dataset_order, str):
        dataset_order = [
            item.strip() for item in re.split(r'[;,|]', dataset_order) if item.strip()
        ]
    observed_datasets = work['dataset'].drop_duplicates().tolist()
    ordered_datasets = [
        str(item).strip() for item in (dataset_order or []) if str(item).strip()
    ]
    ordered_datasets = list(dict.fromkeys(ordered_datasets))
    ordered_datasets.extend(
        item for item in observed_datasets if item not in ordered_datasets
    )
    if len(ordered_datasets) < 2:
        raise ValueError('Clustered bubble matrix requires at least two datasets.')

    row_summary = work.groupby('label', sort=False).agg(
        significant_dataset_count=('is_significant', 'sum'),
        observed_dataset_count=('effect', 'count'),
        minimum_significance=('significance', 'min'),
        mean_abs_effect=('_abs_effect', 'mean'),
        max_abs_effect=('_abs_effect', 'max'),
    ).reset_index()
    normalized_selection = str(selection_strategy or 'significance').strip().casefold()
    if normalized_selection in ('mean_abs_effect', 'effect', 'heatmap'):
        # Match the row-selection rule used by the signed-effect heatmap so a
        # paired heatmap and bubble matrix contain the same feature set.
        row_summary = row_summary.sort_values(
            ['significant_dataset_count', 'observed_dataset_count',
             'mean_abs_effect', 'max_abs_effect', 'label'],
            ascending=[False, False, False, False, True],
            na_position='last',
        )
    else:
        row_summary = row_summary.sort_values(
            ['significant_dataset_count', 'observed_dataset_count', 'minimum_significance',
             'mean_abs_effect', 'label'],
            ascending=[False, False, True, False, True],
            na_position='last',
        )
    if top_n not in (None, '', 0, '0'):
        row_summary = row_summary.head(max(1, int(top_n)))
    selected_labels = row_summary['label'].tolist()
    displayed = work[work['label'].isin(selected_labels)].copy()
    effect_matrix = displayed.pivot(index='label', columns='dataset', values='effect').reindex(
        index=selected_labels, columns=ordered_datasets
    )

    linkage_matrix = None
    ordered_labels = list(effect_matrix.index)
    if bool(cluster_rows) and len(ordered_labels) >= 2:
        from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage

        values = effect_matrix.to_numpy(dtype=float, na_value=np.nan)
        row_means = np.nanmean(values, axis=1)
        row_means = np.where(np.isfinite(row_means), row_means, 0.0)
        for index in range(values.shape[0]):
            values[index, ~np.isfinite(values[index])] = row_means[index]
        row_sd = np.nanstd(values, axis=1)
        row_sd = np.where(row_sd > 0, row_sd, 1.0)
        clustering_values = (values - row_means[:, None]) / row_sd[:, None]
        try:
            linkage_matrix = linkage(
                clustering_values,
                method=str(cluster_method or 'average'),
                metric=str(cluster_metric or 'euclidean'),
                optimal_ordering=True,
            )
            ordered_labels = [ordered_labels[index] for index in leaves_list(linkage_matrix)]
        except Exception:
            linkage_matrix = None
    displayed['label'] = pd.Categorical(
        displayed['label'], categories=ordered_labels, ordered=True
    )
    displayed['dataset'] = pd.Categorical(
        displayed['dataset'], categories=ordered_datasets, ordered=True
    )
    displayed = displayed.sort_values(['label', 'dataset']).reset_index(drop=True)

    direction_rows = []
    for label in ordered_labels:
        subset = displayed[(displayed['label'] == label) & displayed['is_significant']]
        signs = set(np.sign(subset['effect'].dropna()).astype(int).tolist())
        signs.discard(0)
        if signs == {1}:
            direction = 'consistent_up'
        elif signs == {-1}:
            direction = 'consistent_down'
        elif signs == {-1, 1}:
            direction = 'mixed_direction'
        else:
            direction = 'unknown_or_zero'
        supplied = subset['row_group_input'].dropna().astype(str)
        supplied = supplied[supplied.str.strip().astype(bool)]
        direction_rows.append({
            'display_order': len(direction_rows) + 1,
            'label': label,
            'row_group': supplied.iloc[0] if not supplied.empty else direction,
            'direction_consistency': direction,
        })
    row_order_table = pd.DataFrame(direction_rows)
    row_group_lookup = row_order_table.set_index('label')['row_group'].to_dict()

    effect_values = displayed['effect'].replace([np.inf, -np.inf], np.nan).dropna().abs()
    if color_limit in (None, ''):
        abs_limit = float(effect_values.quantile(0.98)) if not effect_values.empty else 1.0
    else:
        abs_limit = abs(float(color_limit))
    abs_limit = max(abs_limit, 1e-9)
    from matplotlib.colors import TwoSlopeNorm
    from scipy.cluster.hierarchy import dendrogram

    norm = TwoSlopeNorm(vmin=-abs_limit, vcenter=0.0, vmax=abs_limit)
    colormap = plt.get_cmap(str(cmap or 'RdBu_r'))
    n_rows = len(ordered_labels)
    n_cols = len(ordered_datasets)
    readable_row_mode = n_rows <= 80
    row_pitch = 0.33 if readable_row_mode else 0.27
    fig_width = max(10.0 if readable_row_mode else 8.5, 5.8 + n_cols * 1.20)
    fig_height = min(
        26.0 if readable_row_mode else 22.0,
        max(6.0, 2.8 + n_rows * row_pitch),
    )
    figure = plt.figure(figsize=(fig_width, fig_height), constrained_layout=False)
    grid = figure.add_gridspec(
        2, 4,
        height_ratios=[1.05, max(4.0, n_rows * row_pitch)],
        width_ratios=[
            1.25 if linkage_matrix is not None else 0.08,
            0.24,
            max(4.1, n_cols * 1.10),
            3.25 if readable_row_mode else 2.8,
        ],
        left=0.035, right=0.985, top=0.92, bottom=0.15,
        wspace=0.025, hspace=0.025,
    )
    ax_top = figure.add_subplot(grid[0, 2])
    ax_main = figure.add_subplot(grid[1, 2])
    ax_dend = figure.add_subplot(grid[1, 0], sharey=ax_main)
    ax_group = figure.add_subplot(grid[1, 1], sharey=ax_main)
    ax_labels = figure.add_subplot(grid[1, 3], sharey=ax_main)

    ax_main.set_xlim(-0.5, n_cols - 0.5)
    ax_main.set_ylim(n_rows - 0.5, -0.5)
    for x in range(n_cols + 1):
        ax_main.axvline(x - 0.5, color='#c9c9c9', lw=0.55, zorder=0)
    for y in range(n_rows + 1):
        ax_main.axhline(y - 0.5, color='#c9c9c9', lw=0.55, zorder=0)

    label_positions = {label: index for index, label in enumerate(ordered_labels)}
    dataset_positions = {dataset: index for index, dataset in enumerate(ordered_datasets)}
    significance_score = -np.log10(
        displayed['significance'].clip(lower=1e-300)
    ).replace([np.inf, -np.inf], float(max_significance_score)).fillna(0.0)
    significance_score = significance_score.clip(0.0, float(max_significance_score))
    size_fraction = np.sqrt(significance_score / max(float(max_significance_score), 1e-9))
    displayed['bubble_size'] = (
        float(min_bubble_size)
        + (float(max_bubble_size) - float(min_bubble_size)) * size_fraction
    )
    displayed['bubble_alpha'] = np.where(
        displayed['is_significant'], 0.96, float(nonsignificant_alpha)
    )
    displayed['display_order'] = displayed['label'].astype(str).map(
        {label: index + 1 for index, label in enumerate(ordered_labels)}
    )
    displayed['row_group'] = displayed['label'].astype(str).map(row_group_lookup)
    plotted_rows = displayed[
        displayed['effect'].notna()
        & (displayed['is_significant'] | bool(show_nonsignificant))
    ].copy()
    xs = plotted_rows['dataset'].astype(str).map(dataset_positions).to_numpy()
    ys = plotted_rows['label'].astype(str).map(label_positions).to_numpy()
    rgba = colormap(norm(
        plotted_rows['effect'].to_numpy(dtype=float, na_value=np.nan)
    ))
    rgba[:, 3] = plotted_rows['bubble_alpha'].to_numpy(dtype=float)
    ax_main.scatter(
        xs, ys,
        s=plotted_rows['bubble_size'].to_numpy(dtype=float),
        c=rgba, edgecolors='none', zorder=2,
    )
    ax_main.set_xticks([])
    ax_main.set_yticks([])
    for spine in ax_main.spines.values():
        spine.set_visible(False)

    ax_labels.set_xlim(0, 1)
    ax_labels.set_ylim(n_rows - 0.5, -0.5)
    ax_labels.axis('off')
    label_fontsize = (
        max(7.0, min(9.0, 480.0 / max(n_rows, 1)))
        if readable_row_mode else
        max(5.0, min(7.0, 300.0 / max(n_rows, 1)))
    )
    for y, label in enumerate(ordered_labels):
        ax_labels.text(0.0, y, str(label), ha='left', va='center', fontsize=label_fontsize)

    group_palette = {
        'consistent_up': '#d73027',
        'consistent_down': '#4575b4',
        'mixed_direction': '#7b3294',
        'unknown_or_zero': '#bdbdbd',
    }
    extra_groups = [group for group in row_order_table['row_group'].drop_duplicates() if group not in group_palette]
    for group, color in zip(extra_groups, sns.color_palette('Set2', n_colors=max(1, len(extra_groups))).as_hex()):
        group_palette[group] = color
    ax_group.set_xlim(0, 1)
    ax_group.set_ylim(n_rows - 0.5, -0.5)
    ax_group.axis('off')
    for y, label in enumerate(ordered_labels):
        group = row_group_lookup.get(label, 'unknown_or_zero')
        ax_group.add_patch(mpatches.Rectangle(
            (0.1, y - 0.48), 0.8, 0.96,
            facecolor=group_palette.get(group, '#bdbdbd'), edgecolor='none'
        ))

    ax_dend.set_xlim(1.05, -0.05)
    ax_dend.set_ylim(n_rows - 0.5, -0.5)
    ax_dend.axis('off')
    if linkage_matrix is not None:
        den = dendrogram(linkage_matrix, no_plot=True)
        max_distance = max((max(values) for values in den['dcoord']), default=1.0) or 1.0
        for icoord, dcoord in zip(den['icoord'], den['dcoord']):
            ax_dend.plot(
                [value / max_distance for value in dcoord],
                [(value - 5.0) / 10.0 for value in icoord],
                color='#333333', lw=0.65, clip_on=False,
            )

    dataset_colors = dict(zip(
        ordered_datasets,
        sns.color_palette('tab10', n_colors=max(1, n_cols)).as_hex(),
    ))
    annotation_lookup = {}
    if annotation_col:
        for dataset, subset in displayed.groupby('dataset', observed=False):
            values = subset['annotation'].dropna().astype(str)
            values = values[values.str.strip().astype(bool)]
            annotation_lookup[str(dataset)] = values.mode().iloc[0] if not values.empty else 'unknown'
    annotation_values = list(dict.fromkeys(annotation_lookup.values()))
    annotation_colors = dict(zip(
        annotation_values,
        sns.color_palette('Set3', n_colors=max(1, len(annotation_values))).as_hex(),
    ))
    track_count = 2 if annotation_col else 1
    ax_top.set_xlim(-0.5, n_cols - 0.5)
    ax_top.set_ylim(track_count + 0.65, -0.65)
    for x, dataset in enumerate(ordered_datasets):
        ax_top.add_patch(mpatches.Rectangle(
            (x - 0.48, 0.15), 0.96, 0.72,
            facecolor=dataset_colors[dataset], edgecolor='white', lw=0.4,
        ))
        if annotation_col:
            annotation = annotation_lookup.get(dataset, 'unknown')
            ax_top.add_patch(mpatches.Rectangle(
                (x - 0.48, 1.05), 0.96, 0.72,
                facecolor=annotation_colors.get(annotation, '#bdbdbd'),
                edgecolor='white', lw=0.4,
            ))
        ax_top.text(x, -0.02, dataset, ha='center', va='bottom', fontsize=8.5, rotation=25)
    ax_top.text(n_cols - 0.35, 0.5, 'Dataset', ha='left', va='center', fontsize=8.5)
    if annotation_col:
        ax_top.text(n_cols - 0.35, 1.4, str(annotation_col), ha='left', va='center', fontsize=8.5)
    ax_top.axis('off')

    observed_row_groups = row_order_table['row_group'].drop_duplicates().tolist()
    row_group_handles = [
        mpatches.Patch(
            facecolor=group_palette.get(group, '#bdbdbd'),
            edgecolor='none',
            label=str(group).replace('_', ' '),
        )
        for group in observed_row_groups
    ]
    if row_group_handles:
        figure.legend(
            handles=row_group_handles,
            title='Row direction',
            loc='lower left',
            bbox_to_anchor=(0.025, 0.025),
            frameon=False,
            fontsize=7.5,
            title_fontsize=8,
            ncol=min(2, len(row_group_handles)),
        )
    if annotation_col and annotation_values:
        annotation_handles = [
            mpatches.Patch(
                facecolor=annotation_colors[value], edgecolor='none', label=str(value)
            )
            for value in annotation_values
        ]
        figure.legend(
            handles=annotation_handles,
            title=str(annotation_col),
            loc='lower left',
            bbox_to_anchor=(0.235, 0.025),
            frameon=False,
            fontsize=7.5,
            title_fontsize=8,
            ncol=min(2, len(annotation_handles)),
        )

    title = custom_title or 'Multi-Dataset Clustered Bubble Matrix'
    figure.suptitle(title, y=0.975, fontsize=14, fontweight='bold')
    colorbar_ax = figure.add_axes([0.43, 0.065, 0.24, 0.018])
    colorbar = figure.colorbar(
        plt.cm.ScalarMappable(norm=norm, cmap=colormap),
        cax=colorbar_ax, orientation='horizontal'
    )
    colorbar.set_label(effect_label or str(effect_col), fontsize=9)
    colorbar.ax.tick_params(labelsize=8)
    colorbar.outline.set_visible(False)

    size_ax = figure.add_axes([0.70, 0.035, 0.27, 0.075])
    size_ax.axis('off')
    size_ax.text(0.0, 0.95, significance_label or f'-log10({significance_col})', fontsize=8.5, va='top')
    legend_pvalues = [threshold, min(threshold / 5.0, 0.01), min(threshold / 50.0, 0.001)]
    legend_pvalues = list(dict.fromkeys(max(value, 1e-300) for value in legend_pvalues))
    for index, pvalue in enumerate(legend_pvalues):
        score = min(-np.log10(pvalue), float(max_significance_score))
        size = float(min_bubble_size) + (
            float(max_bubble_size) - float(min_bubble_size)
        ) * np.sqrt(score / max(float(max_significance_score), 1e-9))
        x = 0.10 + index * 0.28
        size_ax.scatter([x], [0.42], s=size, color='#777777', edgecolors='none')
        size_ax.text(x, 0.02, f'{pvalue:g}', ha='center', va='bottom', fontsize=7.5)
    size_ax.set_xlim(0, 1)
    size_ax.set_ylim(0, 1)

    normalized_audit = work.drop(columns=['_abs_effect']).copy()
    normalized_audit['displayed'] = normalized_audit['label'].isin(ordered_labels)
    normalized_audit['display_order'] = normalized_audit['label'].map(
        {label: index + 1 for index, label in enumerate(ordered_labels)}
    )
    normalized_audit['significance_column'] = significance_col
    normalized_audit['effect_column'] = effect_col
    normalized_audit['significance_threshold'] = threshold
    normalized_audit['significance_operator'] = operator
    manifest = pd.DataFrame([{
        'input_rows': int(len(source)),
        'deduplicated_rows': int(len(work)),
        'displayed_entities': int(len(ordered_labels)),
        'dataset_count': int(n_cols),
        'plotted_bubbles': int(len(plotted_rows)),
        'significant_bubbles': int(plotted_rows['is_significant'].sum()),
        'effect_col': effect_col,
        'significance_col': significance_col,
        'significance_operator': operator,
        'significance_threshold': threshold,
        'selection_strategy': normalized_selection,
        'annotation_track_shown': bool(annotation_col),
        'row_label_fontsize': float(label_fontsize),
        'row_pitch_inches': float(row_pitch),
        'row_clustering_applied': bool(linkage_matrix is not None),
        'cluster_method': str(cluster_method),
        'cluster_metric': str(cluster_metric),
        'color_limit': abs_limit,
    }])
    figure._clustered_bubble_long_table = normalized_audit
    figure._clustered_bubble_displayed_table = displayed.copy()
    figure._clustered_bubble_row_order = row_order_table
    figure._clustered_bubble_render_manifest = manifest
    figure._clustered_bubble_effect_matrix = (
        effect_matrix.reindex(ordered_labels).rename_axis(None, axis=1).reset_index()
    )
    if output_path:
        save_figure_with_editable_text(
            figure, output_path, dpi=int(dpi), bbox_inches='tight'
        )
    return figure


def _prepare_multiomics_evidence_heatmap(data, feature_col=None, label_col=None,
                                         top_n=30, omics_layers=None,
                                         value_suffix=None, significant_suffix='_significant'):
    """Prepare a feature/pathway x omics evidence matrix."""
    df = pd.DataFrame(data).copy()
    if df.empty:
        raise ValueError('Multi-Omics Evidence Heatmap requires a non-empty evidence matrix.')

    feature_col = _multiomics_heatmap_find_col(
        df,
        feature_col,
        ('representative_feature', 'mechanism_name', 'pathway', 'feature_name', 'gene_name', 'gene', 'mechanism_id', 'feature_key', 'protein', 'metabolite'),
    )
    label_col = _multiomics_heatmap_find_col(
        df,
        label_col,
        ('representative_feature', 'mechanism_name', 'pathway', 'feature_name', 'gene_name', 'gene', 'mechanism_id', 'feature_key', 'protein', 'metabolite'),
    ) or feature_col
    if not feature_col:
        raise ValueError('Multi-Omics Evidence Heatmap could not detect a feature column.')

    lower_columns = [str(col).lower() for col in df.columns]
    pathway_table = any(col in lower_columns for col in ('mechanism_id', 'mechanism_name'))
    if not value_suffix:
        if pathway_table and any(col.endswith('_nes') for col in lower_columns):
            value_suffix = '_NES'
        elif pathway_table and any(col.endswith('_mean_log2fc') for col in lower_columns):
            value_suffix = '_mean_log2fc'
        elif pathway_table and any(col.endswith('_evidence_score') for col in lower_columns):
            value_suffix = '_evidence_score'
        elif any(col.endswith('_log2fc') for col in lower_columns):
            value_suffix = '_log2fc'
        elif any(col.endswith('_evidence_score') for col in lower_columns):
            value_suffix = '_evidence_score'
        else:
            value_suffix = '_log2fc'
    value_suffix_lower = str(value_suffix).lower()
    aggregate_log2fc_columns = {
        'abs_log2fc',
        'mean_log2fc',
        'median_log2fc',
        'min_log2fc',
        'max_log2fc',
        'mean_abs_log2fc',
        'median_abs_log2fc',
        'min_abs_log2fc',
        'max_abs_log2fc',
        'mean_gene_layer_log2fc',
    }
    aggregate_layer_names = {
        'abs',
        'mean',
        'median',
        'min',
        'max',
        'mean_abs',
        'median_abs',
        'min_abs',
        'max_abs',
        'mean_gene_layer',
    }
    value_cols = []
    for col in df.columns:
        text = str(col)
        if text.lower().endswith(value_suffix_lower):
            lower_text = text.lower()
            layer = text[:-len(value_suffix)]
            layer_lower = layer.lower()
            if lower_text in aggregate_log2fc_columns or layer_lower in aggregate_layer_names:
                continue
            if layer:
                value_cols.append((layer, col))
    if omics_layers:
        requested_layers = [str(layer).strip() for layer in omics_layers if str(layer).strip()]
        requested_lower = {layer.lower(): index for index, layer in enumerate(requested_layers)}
        filtered = []
        for layer, col in value_cols:
            if layer.lower() in requested_lower or str(col).lower() in requested_lower:
                filtered.append((layer, col))
        value_cols = sorted(
            filtered,
            key=lambda item: requested_lower.get(
                item[0].lower(), requested_lower.get(str(item[1]).lower(), len(requested_lower))
            ),
        )
    else:
        value_cols = sorted(value_cols, key=lambda item: _omics_corr_layer_sort_key(item[0]))
    if not value_cols:
        raise ValueError(
            'Multi-Omics Evidence Heatmap needs per-omics columns ending with '
            '_log2fc, _mean_log2fc, _NES, or _evidence_score.'
        )

    working = df.copy()
    score_cols = []
    for col in (
        'dataset_support_count', 'candidate_omics_count', 'significant_omics_count', 'observed_omics_count',
        'omics_support_count', 'combined_rank_score', 'mechanism_score',
        'mean_abs_log2fc', 'max_abs_log2fc', 'mean_abs_effect', 'max_abs_effect'
    ):
        if col in working.columns:
            working[col] = pd.to_numeric(working[col], errors='coerce')
            score_cols.append(col)
    sort_cols = [
        col for col in (
            'dataset_support_count', 'omics_support_count', 'candidate_omics_count', 'significant_omics_count',
            'mechanism_score', 'combined_rank_score', 'mean_abs_effect', 'max_abs_effect',
            'mean_abs_log2fc', 'max_abs_log2fc'
        ) if col in score_cols
    ]
    if sort_cols:
        working = working.sort_values(sort_cols, ascending=[False] * len(sort_cols), na_position='last')
    if top_n:
        working = working.head(max(1, int(top_n))).copy()

    matrix = pd.DataFrame(index=working.index)
    sig_flags = pd.DataFrame(False, index=working.index, columns=[layer for layer, _ in value_cols])
    for layer, col in value_cols:
        matrix[layer] = pd.to_numeric(working[col], errors='coerce')
        sig_col = _multiomics_heatmap_find_col(working, f'{layer}{significant_suffix}', (f'{layer}_significant', f'{layer}_candidate'))
        if sig_col:
            sig_flags[layer] = working[sig_col].map(_multiomics_heatmap_bool).fillna(False)

    # Agent table loading uses pandas nullable Float64 columns. Their pd.NA
    # values produce an object ndarray, which NumPy isfinite/seaborn cannot
    # consume. Normalize every heatmap cell to a plain float64/NaN matrix.
    matrix = matrix.astype('float64')

    labels = working[label_col].fillna(working[feature_col]).astype(str).tolist()
    labels = [label if label.strip() and label.strip().lower() not in ('nan', 'none') else str(working.loc[idx, feature_col]) for label, idx in zip(labels, working.index)]
    matrix.index = labels
    sig_flags.index = labels
    pathway_mode = pathway_table
    directional_mode = value_suffix_lower.endswith('log2fc') or value_suffix_lower.endswith('nes')
    nes_mode = value_suffix_lower.endswith('nes')
    intersection_mode = 'intersection_mode' in working.columns
    percentile_mode = bool(
        pathway_mode
        and not directional_mode
        and 'evidence_score_method' in working.columns
        and working['evidence_score_method'].astype(str).str.contains('percentile', case=False).any()
    )
    matrix.attrs['value_suffix'] = value_suffix
    matrix.attrs['value_label'] = (
        'GSEA NES' if pathway_mode and nes_mode else
        'Mean log2FC' if pathway_mode and directional_mode else
        'Pathway evidence percentile' if percentile_mode else
        'Pathway evidence score' if pathway_mode else
        'log2FC'
    )
    matrix.attrs['row_label'] = (
        'Intersecting pathway' if pathway_mode and intersection_mode else
        'Pathway mechanism' if pathway_mode else
        'Intersecting feature' if intersection_mode else
        'Candidate feature'
    )
    matrix.attrs['pathway_mode'] = pathway_mode
    matrix.attrs['directional_mode'] = directional_mode
    matrix.attrs['nes_mode'] = nes_mode
    matrix.attrs['intersection_mode'] = intersection_mode

    metadata_cols = [col for col in (
        'feature_key', 'representative_feature', 'priority_class', 'candidate_omics',
        'candidate_omics_count', 'significant_omics_count', 'direction_consistency',
        'combined_rank_score', 'mechanism_id', 'mechanism_name',
        'mechanism_rank', 'mechanism_score', 'mechanism_priority',
        'omics_support', 'omics_support_count', 'is_three_omics_common',
        'evidence_score_method', 'dataset_support_count', 'required_dataset_count',
        'intersection_threshold', 'dataset_support', 'membership_signature',
        'intersection_mode', 'intersection_basis', 'direction_source'
    ) if col in working.columns]
    metadata = working[metadata_cols].copy() if metadata_cols else pd.DataFrame(index=working.index)
    metadata.index = labels
    return matrix, sig_flags, metadata


def plot_multiomics_evidence_heatmap(data, output_path=None, feature_col=None, label_col=None,
                                     top_n=30, omics_layers=None, custom_title=None,
                                     show_values=False, cluster_rows=False, cmap=None,
                                     value_suffix=None,
                                     max_label_length=36, title_fontsize=14,
                                     label_fontsize=10, tick_fontsize=9,
                                     annotation_fontsize=7, ax=None,
                                     show_row_labels=None, cell_linewidth=None):
    """Draw a publication-style multi-omics evidence heatmap from a wide evidence matrix."""
    matrix, sig_flags, metadata = _prepare_multiomics_evidence_heatmap(
        data,
        feature_col=feature_col,
        label_col=label_col,
        top_n=top_n,
        omics_layers=omics_layers,
        value_suffix=value_suffix,
    )
    if matrix.empty:
        raise ValueError('No valid signed effect values were found for the evidence heatmap.')
    matrix_attrs = dict(matrix.attrs)
    matrix = matrix.astype('float64')
    matrix.attrs.update(matrix_attrs)
    pathway_mode = bool(matrix.attrs.get('pathway_mode'))
    directional_mode = bool(matrix.attrs.get('directional_mode'))
    nes_mode = bool(matrix.attrs.get('nes_mode'))
    intersection_mode = bool(matrix.attrs.get('intersection_mode'))
    value_label = matrix.attrs.get('value_label', 'log2FC')
    row_label = matrix.attrs.get('row_label', 'Candidate feature')
    if cmap is None:
        cmap = 'RdBu_r'

    row_linkage = None
    original_row_labels = matrix.index.astype(str).tolist()
    if cluster_rows and matrix.shape[0] > 2:
        try:
            from scipy.cluster.hierarchy import linkage, leaves_list
            values = matrix.astype(float).fillna(0.0).values
            if np.nanstd(values) > 0:
                row_linkage = linkage(values, method='average', metric='euclidean')
                order = leaves_list(row_linkage)
                matrix = matrix.iloc[order]
                sig_flags = sig_flags.iloc[order]
                if not metadata.empty:
                    metadata = metadata.iloc[order]
        except Exception:
            row_linkage = None

    row_count, layer_count = matrix.shape
    # Dense all-feature heatmaps need a different rendering mode from short,
    # labelled heatmaps. A fixed 0.9-point border is taller than an individual
    # row once thousands of genes are drawn and can cover the colour tiles.
    # Hide labels and remove borders automatically for dense matrices while
    # preserving the complete matrix and row dendrogram.
    if show_row_labels is None:
        show_row_labels = row_count <= 200
    else:
        show_row_labels = bool(show_row_labels)
    if cell_linewidth is None:
        if row_count > 200:
            effective_cell_linewidth = 0.0
        elif row_count > 80:
            effective_cell_linewidth = 0.25
        else:
            effective_cell_linewidth = 0.9
    else:
        effective_cell_linewidth = max(float(cell_linewidth), 0.0)
    fig_width = max(7.4, min(15.5, 3.4 + 1.55 * layer_count + 0.12 * max_label_length))
    fig_height = max(4.6, min(17.0, 2.6 + 0.34 * row_count))
    dendrogram_axis = None
    row_label_axis = None
    if ax is None:
        if row_linkage is not None:
            from scipy.cluster.hierarchy import dendrogram
            fig = plt.figure(figsize=(fig_width, fig_height))
            if show_row_labels:
                # Keep the dendrogram, row names, and colour matrix in three
                # independent axes. Heatmap tick labels extend to the left and
                # previously occupied the dendrogram axis, so long pathway
                # names could be crossed by cluster branches.
                row_label_width = max(2.1, min(4.6, 0.105 * max_label_length))
                heatmap_width = max(4.8, 1.45 * layer_count)
                grid = fig.add_gridspec(
                    1, 3,
                    width_ratios=[1.35, row_label_width, heatmap_width],
                    wspace=0.035,
                    left=0.035, right=0.98, bottom=0.08, top=0.94,
                )
                dendrogram_axis = fig.add_subplot(grid[0, 0])
                row_label_axis = fig.add_subplot(grid[0, 1])
                axis = fig.add_subplot(grid[0, 2])
            else:
                grid = fig.add_gridspec(
                    1, 2, width_ratios=[1.25, 8.0], wspace=0.12,
                    left=0.04, right=0.98, bottom=0.08, top=0.94,
                )
                dendrogram_axis = fig.add_subplot(grid[0, 0])
                axis = fig.add_subplot(grid[0, 1])
            dendrogram(
                row_linkage,
                orientation='left',
                ax=dendrogram_axis,
                no_labels=True,
                color_threshold=0,
                above_threshold_color='#4A5568',
                link_color_func=lambda _index: '#4A5568',
            )
            dendrogram_axis.invert_yaxis()
            dendrogram_axis.axis('off')
            # Explicit clipping is a second guard against branches entering
            # the dedicated pathway-name gutter in vector exports.
            for collection in dendrogram_axis.collections:
                collection.set_clip_on(True)
        else:
            fig, axis = plt.subplots(figsize=(fig_width, fig_height))
    else:
        axis = ax
        fig = ax.get_figure()
    fig.patch.set_facecolor('white')
    axis.set_facecolor('#F4F7FA')

    finite_values = matrix.values[np.isfinite(matrix.values)]
    if pathway_mode and not directional_mode:
        if 'percentile' in str(value_label).lower():
            vmin = 0.0
            vmax = 100.0
            center = 50.0
        else:
            vmax = max(float(np.nanmax(finite_values)) if finite_values.size else 1.0, 1.0)
            vmin = 0.0
            center = vmax / 2.0
    else:
        if finite_values.size:
            vmax = float(np.nanpercentile(np.abs(finite_values), 95))
            vmax = max(vmax, float(np.nanmax(np.abs(finite_values))), 1.0)
        else:
            vmax = 1.0
        vmax = min(vmax, 8.0)
        vmin = -vmax
        center = 0

    annotations = None
    if show_values:
        annotations = matrix.copy().astype(object)
        for row in matrix.index:
            for col in matrix.columns:
                value = matrix.loc[row, col]
                if pd.isna(value):
                    annotations.loc[row, col] = ''
                    continue
                text = f'{float(value):+.2g}'
                if bool(sig_flags.loc[row, col]):
                    text += '*'
                annotations.loc[row, col] = text

    if pathway_mode:
        ytick_labels = [
            _wrap_pathway_display_label(label, pathway_type='auto', max_chars=max_label_length)
            for label in matrix.index
        ]
    else:
        ytick_labels = [_multiomics_heatmap_truncate(label, max_label_length) for label in matrix.index]
    xtick_labels = (
        [str(col) for col in matrix.columns]
        if intersection_mode else
        [str(col).replace('_', ' ').title() for col in matrix.columns]
    )
    heatmap = sns.heatmap(
        matrix.astype(float),
        ax=axis,
        cmap=cmap,
        center=center,
        vmin=vmin,
        vmax=vmax,
        mask=matrix.isna(),
        linewidths=effective_cell_linewidth,
        linecolor='white',
        annot=annotations if show_values else False,
        fmt='',
        annot_kws={'fontsize': annotation_fontsize, 'fontfamily': 'Arial', 'fontweight': 'bold'},
        cbar_kws={'label': value_label, 'shrink': 0.72, 'pad': 0.025},
    )
    default_title = (
        'Strict Pathway Intersection NES Heatmap' if pathway_mode and intersection_mode and nes_mode else
        'Strict Pathway Intersection Direction Heatmap' if pathway_mode and intersection_mode else
        'Strict Feature Intersection Direction Heatmap' if intersection_mode else
        'Multi-Omics Pathway log2FC Heatmap' if pathway_mode and directional_mode else
        'Multi-Omics Pathway Evidence Heatmap' if pathway_mode else
        'Multi-Omics Evidence Heatmap'
    )
    display_title = custom_title or default_title
    if row_count > 200 and not re.search(r'\bn\s*=\s*[0-9,]+', str(display_title), flags=re.IGNORECASE):
        display_title = f'{display_title} (n={row_count:,})'
    axis.set_title(display_title, fontsize=title_fontsize, fontweight='bold', fontfamily='Arial', pad=16)
    axis.set_xlabel(
        'Dataset' if intersection_mode else 'Omics layer',
        fontsize=label_fontsize,
        fontfamily='Arial',
        labelpad=10,
    )
    axis.set_ylabel(
        '' if row_linkage is not None else row_label,
        fontsize=label_fontsize,
        fontfamily='Arial',
        labelpad=10,
    )
    axis.set_xticks(np.arange(layer_count, dtype=float) + 0.5)
    axis.set_xticklabels(
        xtick_labels, rotation=28, ha='right',
        fontsize=tick_fontsize, fontfamily='Arial'
    )
    # Seaborn automatically thins ticks for large matrices. Passing every
    # row label to that shortened locator raises a FixedLocator mismatch.
    # Set matched tick positions explicitly and thin only the visible labels.
    max_visible_row_labels = 100 if fig_height >= 16 else 70
    if not show_row_labels:
        visible_row_indices = np.array([], dtype=int)
    elif row_count <= max_visible_row_labels:
        visible_row_indices = np.arange(row_count, dtype=int)
    else:
        visible_row_indices = np.unique(np.linspace(
            0, row_count - 1, max_visible_row_labels, dtype=int
        ))
    if len(visible_row_indices):
        adaptive_row_fontsize = max(
            5.5,
            min(float(tick_fontsize), 540.0 / max(len(visible_row_indices), 1)),
        )
        if row_label_axis is not None:
            axis.set_yticks([])
            axis.set_yticklabels([])
            row_label_axis.set_xlim(0.0, 1.0)
            row_label_axis.set_ylim(float(row_count), 0.0)
            row_label_axis.set_xticks([])
            row_label_axis.set_yticks([])
            row_label_axis.set_facecolor('white')
            for spine in row_label_axis.spines.values():
                spine.set_visible(False)
            for index in visible_row_indices:
                row_label_axis.text(
                    0.98,
                    float(index) + 0.5,
                    ytick_labels[index],
                    ha='right',
                    va='center',
                    fontsize=adaptive_row_fontsize,
                    fontfamily='Arial',
                    linespacing=0.92,
                    clip_on=True,
                )
        else:
            axis.set_yticks(visible_row_indices.astype(float) + 0.5)
            axis.set_yticklabels(
                [ytick_labels[index] for index in visible_row_indices],
                rotation=0, fontsize=adaptive_row_fontsize, fontfamily='Arial'
            )
    else:
        axis.set_yticks([])
        axis.set_yticklabels([])
    axis.tick_params(axis='both', length=0)
    for spine in axis.spines.values():
        spine.set_visible(False)
    cbar = heatmap.collections[0].colorbar if heatmap.collections else None
    if cbar is not None:
        cbar.ax.tick_params(labelsize=max(7, tick_fontsize - 1))
        cbar.set_label(value_label, fontsize=label_fontsize, fontfamily='Arial')
    if pathway_mode and nes_mode and show_values:
        note = 'Cell color/number = GSEA NES; red = positive enrichment, blue = negative enrichment; * = significant pathway in that dataset; blank = unavailable NES.'
    elif pathway_mode and nes_mode:
        note = 'Cell color = GSEA NES; red = positive enrichment, blue = negative enrichment, white = zero; blank = unavailable NES.'
    elif pathway_mode and directional_mode and show_values:
        note = 'Cell color/number = mean log2FC of unique mapped candidates; red = positive, blue = negative; * = significant feature support; blank = no mapped log2FC.'
    elif pathway_mode and directional_mode:
        note = 'Cell color = mean log2FC of unique mapped candidates; red = positive, blue = negative, white = zero; blank = no mapped log2FC.'
    elif pathway_mode and show_values:
        note = 'Cell color/number = within-omics pathway evidence percentile; * = significant feature support in that layer; blank = no mapped pathway evidence.'
    elif pathway_mode:
        note = 'Cell color = within-omics pathway evidence percentile; blank = no mapped pathway evidence. Percentiles are not log2FC or enrichment FDR.'
    elif show_values:
        note = 'Cell color = log2FC; numbers show log2FC; * = significant/candidate in that omics layer; blank cell = not measured, not mapped, or missing log2FC.'
    else:
        note = 'Cell color = log2FC; blank cell = not measured, not mapped, or missing log2FC.'
    if intersection_mode:
        note += ' Rows satisfy the recorded dataset-intersection mode and membership basis; see the selection/member audit tables for exact membership.'
    if row_linkage is not None:
        note += ' Rows are hierarchically clustered with average linkage and Euclidean distance; the left dendrogram records the displayed order.'
    if row_count > 200:
        note += f' All {row_count:,} displayed rows are retained in the colour matrix and clustering.'
    if not metadata.empty and 'priority_class' in metadata.columns:
        priority_count = metadata['priority_class'].dropna().astype(str).nunique()
        if priority_count:
            note += f'  Rows shown: top {row_count} candidates sorted by cross-omics support.'
    fig.text(
        0.5,
        0.018,
        note,
        ha='center',
        va='bottom',
        fontsize=max(7, tick_fontsize - 1),
        fontfamily='Arial',
        color='#4A5568',
        bbox={'boxstyle': 'round,pad=0.28', 'facecolor': '#F8FAFC', 'edgecolor': '#D8E2EC', 'alpha': 0.96},
    )
    fig._multiomics_evidence_heatmap_matrix = matrix
    fig._multiomics_evidence_heatmap_metadata = metadata
    fig._multiomics_evidence_heatmap_show_values = bool(show_values)
    fig._multiomics_evidence_heatmap_row_order = pd.DataFrame({
        'display_order': np.arange(1, len(matrix) + 1, dtype=int),
        'row_label': matrix.index.astype(str),
    })
    dendrogram_bbox = dendrogram_axis.get_position() if dendrogram_axis is not None else None
    row_label_bbox = row_label_axis.get_position() if row_label_axis is not None else None
    heatmap_bbox = axis.get_position()
    fig._multiomics_evidence_heatmap_render_manifest = pd.DataFrame([{
        'displayed_rows': int(len(matrix)),
        'dataset_count': int(matrix.shape[1]),
        'row_clustering_requested': bool(cluster_rows),
        'row_clustering_applied': bool(row_linkage is not None),
        'cluster_method': 'average' if row_linkage is not None else '',
        'cluster_metric': 'euclidean' if row_linkage is not None else '',
        'input_row_count': int(len(original_row_labels)),
        'visible_row_label_count': int(len(visible_row_indices)),
        'row_labels_shown': bool(show_row_labels),
        'cell_linewidth': float(effective_cell_linewidth),
        'row_label_layout': 'dedicated_gutter' if row_label_axis is not None else 'heatmap_ticks',
        'dendrogram_right': float(dendrogram_bbox.x1) if dendrogram_bbox is not None else np.nan,
        'row_label_left': float(row_label_bbox.x0) if row_label_bbox is not None else np.nan,
        'row_label_right': float(row_label_bbox.x1) if row_label_bbox is not None else np.nan,
        'heatmap_left': float(heatmap_bbox.x0),
    }])
    fig._multiomics_evidence_heatmap_dendrogram_axis = dendrogram_axis
    fig._multiomics_evidence_heatmap_row_label_axis = row_label_axis
    fig._vis_skip_auto_layout = True
    if row_linkage is None or ax is not None:
        fig.tight_layout(rect=[0.02, 0.055, 0.98, 0.98])
    if output_path:
        _save_publication_figure(fig, output_path, preferred_dpi=1200, bbox_inches='tight', pad_inches=0.25)
    return fig


def _multiomics_priority_count_from_text(value):
    text = str(value or '').strip()
    if not text or text.lower() in ('nan', 'none', 'null'):
        return 0
    parts = [part.strip() for part in text.replace(',', ';').replace('|', ';').split(';') if part.strip()]
    return len(set(parts))


def _prepare_multiomics_priority_data(data, feature_col=None, score_col=None,
                                      candidate_count_col=None, significant_count_col=None,
                                      priority_col=None, direction_col=None,
                                      top_n=25, sort_by=None):
    df = pd.DataFrame(data).copy()
    if df.empty:
        raise ValueError('Multi-Omics Priority Plot requires a non-empty candidate table.')

    feature_col = _multiomics_heatmap_find_col(
        df,
        feature_col,
        ('representative_feature', 'mechanism_name', 'pathway', 'feature_name', 'gene_name', 'gene', 'mechanism_id', 'feature_key', 'protein', 'metabolite'),
    )
    if not feature_col:
        raise ValueError('Multi-Omics Priority Plot could not detect a feature column.')

    score_col = _multiomics_heatmap_find_col(
        df,
        score_col,
        ('candidate_priority_score', 'combined_rank_score', 'mechanism_score', 'rank_score', 'priority_score', 'score', 'mean_abs_log2fc', 'max_abs_log2fc'),
    )
    candidate_count_col = _multiomics_heatmap_find_col(
        df,
        candidate_count_col,
        ('candidate_omics_count', 'omics_support_count', 'observed_omics_count', 'omics_count', 'support_count'),
    )
    significant_count_col = _multiomics_heatmap_find_col(
        df,
        significant_count_col,
        ('significant_omics_count', 'significant_count', 'sig_omics_count'),
    )
    priority_col = _multiomics_heatmap_find_col(
        df,
        priority_col,
        ('priority_class', 'mechanism_priority', 'priority_tier', 'class', 'category'),
    )
    direction_col = _multiomics_heatmap_find_col(
        df,
        direction_col,
        ('direction_consistency', 'direction', 'consistency'),
    )

    if candidate_count_col:
        df['_priority_candidate_count'] = pd.to_numeric(df[candidate_count_col], errors='coerce').fillna(0)
    elif 'candidate_omics' in df.columns:
        df['_priority_candidate_count'] = df['candidate_omics'].map(_multiomics_priority_count_from_text)
    elif 'observed_omics' in df.columns:
        df['_priority_candidate_count'] = df['observed_omics'].map(_multiomics_priority_count_from_text)
    else:
        df['_priority_candidate_count'] = 1

    if significant_count_col:
        df['_priority_significant_count'] = pd.to_numeric(df[significant_count_col], errors='coerce').fillna(0)
    elif 'significant_omics' in df.columns:
        df['_priority_significant_count'] = df['significant_omics'].map(_multiomics_priority_count_from_text)
    else:
        df['_priority_significant_count'] = 0

    if score_col:
        df['_priority_score'] = pd.to_numeric(df[score_col], errors='coerce')
    else:
        max_abs_col = _multiomics_heatmap_find_col(df, None, ('max_abs_log2fc', 'mean_abs_log2fc'))
        effect = pd.to_numeric(df[max_abs_col], errors='coerce').fillna(0) if max_abs_col else 0
        df['_priority_score'] = (
            df['_priority_candidate_count'].astype(float) * 100.0
            + df['_priority_significant_count'].astype(float) * 25.0
            + pd.Series(effect, index=df.index).astype(float)
        )
        score_col = 'derived_priority_score'

    df['_priority_group'] = (
        df[priority_col].fillna('Unclassified').astype(str)
        if priority_col else pd.Series(['Candidate'] * len(df), index=df.index)
    )
    df['_priority_direction'] = (
        df[direction_col].fillna('unknown').astype(str)
        if direction_col else pd.Series(['unknown'] * len(df), index=df.index)
    )
    df['_priority_feature'] = df[feature_col].fillna('').astype(str)
    df = df[df['_priority_feature'].str.strip().astype(bool)].copy()
    if df.empty:
        raise ValueError('No valid candidate features were found for the priority plot.')

    preferred_sort = sort_by or score_col or 'combined_rank_score'
    pathway_input = 'mechanism_id' in df.columns or 'mechanism_name' in df.columns
    sort_candidates = []
    sort_order = (
        (candidate_count_col, significant_count_col, preferred_sort, 'combined_rank_score', '_priority_score')
        if pathway_input else
        (preferred_sort, 'candidate_omics_count', 'significant_omics_count', 'combined_rank_score', '_priority_score')
    )
    for col in sort_order:
        if not col:
            continue
        actual = _multiomics_heatmap_find_col(df, col, (col,))
        if actual and actual not in sort_candidates:
            sort_candidates.append(actual)
            df[actual] = pd.to_numeric(df[actual], errors='coerce') if actual in df.columns else df[actual]
    if '_priority_score' not in sort_candidates:
        sort_candidates.append('_priority_score')
    sort_candidates = [col for col in sort_candidates if col in df.columns]
    if sort_candidates:
        df = df.sort_values(sort_candidates, ascending=[False] * len(sort_candidates), na_position='last')
    if top_n:
        df = df.head(max(1, int(top_n))).copy()
    return df, {
        'feature_col': feature_col,
        'score_col': score_col,
        'candidate_count_col': candidate_count_col,
        'significant_count_col': significant_count_col,
        'priority_col': priority_col,
        'direction_col': direction_col,
    }


def plot_multiomics_priority_plot(data, output_path=None, feature_col=None, score_col=None,
                                  candidate_count_col=None, significant_count_col=None,
                                  priority_col=None, direction_col=None, top_n=25,
                                  sort_by=None, color_by='priority_class',
                                  custom_title=None, show_counts=True,
                                  show_score_labels=False, title_fontsize=14,
                                  label_fontsize=10, tick_fontsize=9,
                                  legend_fontsize=9, ax=None):
    """Draw a candidate-priority lollipop/bubble plot for integrated multi-omics results."""
    plot_df, column_info = _prepare_multiomics_priority_data(
        data,
        feature_col=feature_col,
        score_col=score_col,
        candidate_count_col=candidate_count_col,
        significant_count_col=significant_count_col,
        priority_col=priority_col,
        direction_col=direction_col,
        top_n=top_n,
        sort_by=sort_by,
    )
    pathway_mode = bool(
        'mechanism_id' in plot_df.columns
        or str(column_info.get('feature_col') or '').lower() in ('mechanism_name', 'pathway')
        or str(column_info.get('score_col') or '').lower() == 'mechanism_score'
    )
    raw_labels = plot_df['_priority_feature'].astype(str).tolist()
    labels = (
        [
            _wrap_pathway_display_label(value, pathway_type='auto', max_chars=40)
            for value in raw_labels
        ]
        if pathway_mode else
        [_multiomics_heatmap_truncate(value, 34) for value in raw_labels]
    )
    n_rows = len(plot_df)
    label_units = _pathway_label_layout_units(labels) if pathway_mode else float(n_rows)
    fig_width = 12.0 if pathway_mode else 10.8
    fig_height = max(4.8, min(20.0, 2.4 + 0.34 * label_units))
    if ax is None:
        fig, axis = plt.subplots(figsize=(fig_width, fig_height))
    else:
        axis = ax
        fig = ax.get_figure()
    fig.patch.set_facecolor('white')
    axis.set_facecolor('white')

    score = pd.to_numeric(plot_df['_priority_score'], errors='coerce').fillna(0.0)
    candidate_counts = pd.to_numeric(plot_df['_priority_candidate_count'], errors='coerce').fillna(0.0)
    significant_counts = pd.to_numeric(plot_df['_priority_significant_count'], errors='coerce').fillna(0.0)
    max_candidate = max(float(candidate_counts.max()), 1.0)
    max_significant = max(float(significant_counts.max()), 1.0)
    sizes = 85 + (candidate_counts / max_candidate) * 270
    edge_widths = 0.9 + (significant_counts / max_significant) * 2.1

    color_key = str(color_by or 'priority_class').strip().lower()
    if color_key in ('direction', 'direction_consistency', 'consistency') and column_info.get('direction_col'):
        groups = plot_df['_priority_direction']
        default_palette = {
            'consistent_up': '#C8463A',
            'consistent_down': '#3A6EA5',
            'mixed_direction': '#8E6BBE',
            'unknown': '#8D99AE',
        }
        legend_title = 'Direction'
    else:
        groups = plot_df['_priority_group']
        default_palette = {
            'core_cross_omics_consistent': '#008B7A',
            'core_cross_omics_mixed': '#D98C21',
            'multi_layer_candidate': '#4E79A7',
            'two_layer_candidate': '#4E79A7',
            'single_layer_followup': '#8D99AE',
            'three_omics_common_pathway': '#008B7A',
            'two_omics_common_pathway': '#4E79A7',
            'single_omics_pathway': '#8D99AE',
            'Unclassified': '#6C757D',
            'Candidate': '#4E79A7',
        }
        legend_title = 'Priority'
    unique_groups = []
    for group in groups.astype(str).tolist():
        if group not in unique_groups:
            unique_groups.append(group)
    fallback_colors = sns.color_palette('Set2', max(3, len(unique_groups))).as_hex()
    color_map = {
        group: default_palette.get(group, fallback_colors[idx % len(fallback_colors)])
        for idx, group in enumerate(unique_groups)
    }

    y_pos = np.arange(n_rows)
    x_min = min(0.0, float(score.min()) if len(score) else 0.0)
    x_max = max(float(score.max()) if len(score) else 1.0, 1.0)
    x_pad = max((x_max - x_min) * 0.12, x_max * 0.05, 1.0)
    for y, value, group in zip(y_pos, score, groups.astype(str)):
        axis.hlines(y, x_min, value, color='#D8E2EC', linewidth=2.0, zorder=1)
        axis.scatter(
            value,
            y,
            s=float(sizes.iloc[y]),
            color=color_map.get(group, '#4E79A7'),
            alpha=0.88,
            edgecolors='white',
            linewidths=float(edge_widths.iloc[y]),
            zorder=3,
        )
    if show_counts:
        count_prefix = 'O' if pathway_mode else 'C'
        for y, value, c_count, s_count in zip(y_pos, score, candidate_counts, significant_counts):
            axis.text(
                value + x_pad * 0.12,
                y,
                f'{count_prefix}{int(c_count)}/S{int(s_count)}',
                va='center',
                ha='left',
                fontsize=max(7, tick_fontsize - 1),
                fontfamily='Arial',
                color='#334E68',
                clip_on=False,
            )
    if show_score_labels:
        for y, value in zip(y_pos, score):
            axis.text(
                value,
                y,
                f'{value:.1f}',
                va='center',
                ha='center',
                fontsize=max(6, tick_fontsize - 2),
                fontfamily='Arial',
                color='white',
                fontweight='bold',
                zorder=4,
            )

    axis.set_yticks(y_pos)
    axis.set_yticklabels(labels, fontsize=tick_fontsize, fontfamily='Arial')
    axis.invert_yaxis()
    axis.set_xlim(x_min - x_pad * 0.12, x_max + x_pad)
    score_name = str(column_info.get('score_col') or '').strip().lower()
    pathway_candidate_axis = pathway_mode and score_name == 'candidate_priority_score'
    if pathway_candidate_axis:
        x_axis_label = 'Mean candidate priority score'
    elif pathway_mode:
        x_axis_label = 'Mechanism priority score'
    else:
        x_axis_label = 'Candidate priority score'
    axis.set_xlabel(x_axis_label, fontsize=label_fontsize, fontfamily='Arial', labelpad=8)
    axis.set_ylabel('Pathway mechanism' if pathway_mode else 'Candidate feature', fontsize=label_fontsize, fontfamily='Arial', labelpad=8)
    default_title = 'Multi-Omics Pathway Priority Plot' if pathway_mode else 'Multi-Omics Candidate Priority Plot'
    axis.set_title(custom_title or default_title, fontsize=title_fontsize, fontweight='bold', fontfamily='Arial', pad=16)
    axis.grid(True, axis='x', color='#E8EDF3', linewidth=0.9, zorder=0)
    axis.grid(False, axis='y')
    axis.tick_params(axis='x', labelsize=tick_fontsize)
    axis.tick_params(axis='y', length=0)
    for tick in axis.get_xticklabels() + axis.get_yticklabels():
        tick.set_fontfamily('Arial')
    for spine in axis.spines.values():
        spine.set_color('#D8E2EC')
        spine.set_linewidth(0.8)
    axis.spines['top'].set_visible(False)
    axis.spines['right'].set_visible(False)

    handles = [
        plt.Line2D([0], [0], marker='o', linestyle='', markersize=8,
                   markerfacecolor=color_map[group], markeredgecolor='white',
                   label=str(group).replace('_', ' '))
        for group in unique_groups[:8]
    ]
    if handles:
        legend = fig.legend(
            handles=handles,
            title=legend_title,
            loc='lower center',
            bbox_to_anchor=(0.5, 0.075),
            ncol=min(4, len(handles)),
            fontsize=legend_fontsize,
            title_fontsize=legend_fontsize,
            frameon=True,
        )
        legend.get_frame().set_edgecolor('#D8E2EC')
        legend.get_frame().set_alpha(0.95)
        try:
            legend.set_draggable(True)
        except Exception:
            pass

    if pathway_mode:
        score_note = 'X-axis = mean priority score across unique mapped candidates; ' if pathway_candidate_axis else ''
        note = score_note + 'bubble size = supporting omics count; ring width = omics layers with significant features; O/S labels = omics/significant-layer support.'
    else:
        note = 'Bubble size = candidate omics count; ring width = significant omics count; C/S labels = candidate/significant omics support.'
    fig.text(
        0.5,
        0.018,
        note,
        ha='center',
        va='bottom',
        fontsize=max(7, tick_fontsize - 1),
        fontfamily='Arial',
        color='#4A5568',
        bbox={'boxstyle': 'round,pad=0.28', 'facecolor': '#F8FAFC', 'edgecolor': '#D8E2EC', 'alpha': 0.96},
    )
    fig._multiomics_priority_plot_data = plot_df
    fig._multiomics_priority_column_info = column_info
    fig._multiomics_priority_pathway_mode = pathway_mode
    fig._vis_skip_auto_layout = True
    fig.tight_layout(rect=[0.02, 0.24, 0.98, 0.97])
    if output_path:
        _save_publication_figure(fig, output_path, preferred_dpi=1200, bbox_inches='tight', pad_inches=0.25)
    return fig


def plot_omics_correlation(data, output_path=None, x_col=None, y_col=None, pair_col=None,
                           label_col=None, color_col=None, omics_col=None, feature_col=None,
                           value_col=None, custom_title=None, top_n_labels=8,
                           max_pairs=6, show_labels=True, show_regression=True,
                           show_grid=True, colors=None, point_size=58,
                           point_alpha=0.82, title_fontsize=14, label_fontsize=11,
                           tick_fontsize=9, legend_fontsize=9,
                           correlation_method='pearson', ax=None):
    """Draw pairwise cross-omics log2FC concordance scatter plots."""
    pairs = _omics_corr_prepare_pairs(
        data,
        x_col=x_col,
        y_col=y_col,
        pair_col=pair_col,
        label_col=label_col,
        omics_col=omics_col,
        feature_col=feature_col,
        value_col=value_col,
    )
    if pairs.empty:
        raise ValueError('No valid cross-omics correlation pairs were found.')
    value_labels = pairs.get('_corr_value_label', pd.Series(['log2FC'])).dropna().astype(str).unique().tolist()
    value_label = value_labels[0] if value_labels else 'log2FC'
    item_types = pairs.get('_corr_item_type', pd.Series(['feature'])).dropna().astype(str).unique().tolist()
    item_type = item_types[0] if item_types else 'feature'
    pathway_mode = item_type == 'pathway' or value_label.lower() != 'log2fc'
    color_col = _omics_corr_find_col(pairs, color_col, ('direction_pair', 'both_candidate', 'both_significant'))
    pair_names = pairs['_corr_pair'].dropna().astype(str).unique().tolist()
    pair_names = pair_names[:max(1, int(max_pairs or 6))]
    pairs = pairs[pairs['_corr_pair'].isin(pair_names)].copy()
    n_pairs = len(pair_names)

    if ax is None:
        if n_pairs == 1:
            ncols = 1
        elif n_pairs <= 4:
            ncols = 2
        else:
            ncols = min(3, n_pairs)
        nrows = int(np.ceil(n_pairs / float(ncols)))
        panel_width = 5.9 if ncols <= 2 else 5.7
        panel_height = 5.25
        fig, axes = plt.subplots(
            nrows,
            ncols,
            figsize=(panel_width * ncols, panel_height * nrows + 0.25),
            squeeze=False,
        )
    else:
        fig = ax.get_figure()
        axes = np.array([[ax]])
        ncols = 1
    fig.patch.set_facecolor('white')

    default_color_map = {
        'same_up': '#D95F5F',
        'same_down': '#4F81BD',
        'opposite': '#7A869A',
        'contains_zero': '#B8B8B8',
        'mixed_direction': '#8E6BBE',
        'unknown': '#8D99AE',
        True: '#00A087',
        False: '#C8CDD3',
    }
    color_map = {**default_color_map, **colors} if isinstance(colors, dict) else default_color_map
    direction_label_map = {
        'same_up': 'Same up',
        'same_down': 'Same down',
        'opposite': 'Opposite',
        'contains_zero': 'Contains zero',
        'mixed_direction': 'Mixed direction',
        'unknown': 'Unknown direction',
        True: 'Both candidates',
        False: 'Not both candidates',
    }
    summary_rows = []
    correlation_method = str(correlation_method or 'pearson').strip().casefold()
    if correlation_method not in ('pearson', 'spearman'):
        raise ValueError('correlation_method must be pearson or spearman.')
    flat_axes = axes.flatten()
    legend_items = {}
    omics_label_connectors_used = False
    for idx, pair_name in enumerate(pair_names):
        axis = flat_axes[idx]
        sub = pairs[pairs['_corr_pair'] == pair_name].copy()
        sub['_corr_abs_mean'] = (sub['_corr_x'].abs() + sub['_corr_y'].abs()) / 2.0
        r, p = _omics_corr_value_stats(
            sub['_corr_x'], sub['_corr_y'], method=correlation_method
        )
        summary_row = {
            'omics_pair': pair_name,
            'n_features': int(len(sub)),
            'item_type': item_type,
            'value_type': value_label,
            'correlation_method': correlation_method,
            'pearson_r': r if correlation_method == 'pearson' else np.nan,
            'pearson_pvalue': p if correlation_method == 'pearson' else np.nan,
            'spearman_rho': r if correlation_method == 'spearman' else np.nan,
            'spearman_pvalue': p if correlation_method == 'spearman' else np.nan,
        }
        summary_rows.append(summary_row)
        axis.set_facecolor('white')
        if color_col and color_col in sub.columns:
            unique_groups = []
            for group in sub[color_col].fillna('NA').tolist():
                if group not in unique_groups:
                    unique_groups.append(group)
            for group in unique_groups:
                mask = sub[color_col].fillna('NA') == group
                color = color_map.get(group, color_map.get(str(group), '#52616B'))
                legend_label = direction_label_map.get(group, direction_label_map.get(str(group), str(group).replace('_', ' ')))
                scatter = axis.scatter(
                    sub.loc[mask, '_corr_x'],
                    sub.loc[mask, '_corr_y'],
                    s=point_size,
                    color=color,
                    alpha=point_alpha,
                    edgecolors='white',
                    linewidths=0.6,
                    label=legend_label,
                    zorder=3,
                )
                if legend_label not in legend_items:
                    legend_items[legend_label] = scatter
        else:
            axis.scatter(
                sub['_corr_x'],
                sub['_corr_y'],
                s=point_size,
                color='#2F80ED',
                alpha=point_alpha,
                edgecolors='white',
                linewidths=0.6,
                zorder=3,
            )
        limit = max(
            abs(float(sub['_corr_x'].min())),
            abs(float(sub['_corr_x'].max())),
            abs(float(sub['_corr_y'].min())),
            abs(float(sub['_corr_y'].max())),
            1.0,
        )
        nonnegative_mode = pathway_mode and bool((sub['_corr_x'] >= 0).all() and (sub['_corr_y'] >= 0).all())
        if nonnegative_mode:
            axis.plot([0, limit], [0, limit], color='#52616B', linewidth=1.0, linestyle=':', zorder=2)
        else:
            axis.axhline(0, color='#9AA5B1', linewidth=0.9, linestyle='--', zorder=1)
            axis.axvline(0, color='#9AA5B1', linewidth=0.9, linestyle='--', zorder=1)
            axis.plot([-limit, limit], [-limit, limit], color='#52616B', linewidth=1.0, linestyle=':', zorder=2)
        if show_regression and len(sub) >= 2 and sub['_corr_x'].std(ddof=0) > 0:
            coef = np.polyfit(sub['_corr_x'], sub['_corr_y'], 1)
            xs = np.linspace(0 if nonnegative_mode else -limit, limit, 80)
            axis.plot(xs, coef[0] * xs + coef[1], color='#111111', linewidth=1.5, alpha=0.72, zorder=2)
        if nonnegative_mode:
            axis.set_xlim(-limit * 0.04, limit * 1.18)
            axis.set_ylim(-limit * 0.04, limit * 1.18)
        else:
            axis.set_xlim(-limit * 1.18, limit * 1.18)
            axis.set_ylim(-limit * 1.18, limit * 1.18)
        axis.set_aspect('equal', adjustable='box')
        title_text = _wrap_plot_text(
            str(pair_name).replace('_', ' '),
            width=25 if ncols >= 3 else 30,
            max_lines=2,
        )
        x_layer = ''
        y_layer = ''
        for candidate in ('omics_x', 'x_omics', 'layer_x'):
            if candidate in sub.columns:
                values = [str(value).strip() for value in sub[candidate].dropna().unique().tolist() if str(value).strip()]
                if len(values) == 1:
                    x_layer = values[0].replace('_', ' ')
                break
        for candidate in ('omics_y', 'y_omics', 'layer_y'):
            if candidate in sub.columns:
                values = [str(value).strip() for value in sub[candidate].dropna().unique().tolist() if str(value).strip()]
                if len(values) == 1:
                    y_layer = values[0].replace('_', ' ')
                break
        axis.set_title(title_text, fontsize=label_fontsize + 1, fontweight='bold', fontfamily='Arial', pad=10)
        x_label = f'{value_label} - {_shorten_plot_text(x_layer, 20)}' if x_layer else f'{value_label} - X omics'
        y_label = f'{value_label} - {_shorten_plot_text(y_layer, 20)}' if y_layer else f'{value_label} - Y omics'
        axis.set_xlabel(x_label, fontsize=label_fontsize, fontfamily='Arial', labelpad=8)
        axis.set_ylabel(y_label, fontsize=label_fontsize, fontfamily='Arial', labelpad=8)
        coefficient_label = 'ρ' if correlation_method == 'spearman' else 'r'
        stats_text = f'n={len(sub)}'
        if not pd.isna(r):
            stats_text += f'\n{coefficient_label}={r:.2f}'
        if not pd.isna(p):
            stats_text += f'\np={p:.2g}'
        axis.text(
            0.96, 0.04, stats_text,
            transform=axis.transAxes,
            ha='right',
            va='bottom',
            fontsize=max(8, legend_fontsize),
            fontfamily='Arial',
            zorder=7,
            bbox={'boxstyle': 'round,pad=0.25', 'facecolor': 'white', 'edgecolor': '#D9E2EC', 'alpha': 0.92},
        )
        if show_grid:
            axis.grid(True, color='#E8EDF3', linewidth=0.8, zorder=0)
        axis.tick_params(axis='both', labelsize=tick_fontsize)
        for tick in axis.get_xticklabels() + axis.get_yticklabels():
            tick.set_fontfamily('Arial')
        for spine in axis.spines.values():
            spine.set_color('#AEB8C2')
            spine.set_linewidth(0.8)
        if show_labels and top_n_labels:
            ranked_label_rows = sub.sort_values('_corr_abs_mean', ascending=False)
            selected_label_rows = []
            min_label_distance = max(limit * 0.105, 0.36)
            for _, candidate_row in ranked_label_rows.head(max(int(top_n_labels) * 3, int(top_n_labels))).iterrows():
                x0 = float(candidate_row['_corr_x'])
                y0 = float(candidate_row['_corr_y'])
                if not selected_label_rows:
                    selected_label_rows.append(candidate_row)
                else:
                    distances = [
                        float(np.linalg.norm(np.array([x0, y0]) - np.array([float(prev['_corr_x']), float(prev['_corr_y'])])))
                        for prev in selected_label_rows
                    ]
                    if min(distances) >= min_label_distance:
                        selected_label_rows.append(candidate_row)
                if len(selected_label_rows) >= int(top_n_labels):
                    break
            label_rows = pd.DataFrame(selected_label_rows)
            label_positions = {}
            label_map = {}
            for _, row in label_rows.iterrows():
                text = str(row.get('_corr_label') or row.get('feature_key') or '')
                if not text:
                    continue
                x0 = float(row['_corr_x'])
                y0 = float(row['_corr_y'])
                label_key = f'{pair_name}_{len(label_positions)}'
                label_positions[label_key] = (x0, y0)
                label_map[label_key] = text
            if label_map:
                _draw_readable_network_labels(
                    axis,
                    label_positions,
                    label_map,
                    font_size=max(6, legend_fontsize - 1),
                    font_family='Arial',
                    font_weight='bold',
                    color='#263238',
                    max_chars=18,
                    offset_fraction=0.140,
                    bbox=True,
                    arrows=True,
                    adjust=True,
                    avoid_positions=list(zip(sub['_corr_x'].astype(float), sub['_corr_y'].astype(float))),
                    connector_lines=True,
                )
                axis._omics_correlation_label_connectors = True
                omics_label_connectors_used = True

    for idx in range(n_pairs, len(flat_axes)):
        flat_axes[idx].axis('off')
    default_title = 'Pathway Omics Evidence Correlation Plot' if pathway_mode else 'Omics Correlation Plot'
    fig.suptitle(custom_title or default_title, fontsize=title_fontsize, fontweight='bold', fontfamily='Arial', y=0.985)
    if legend_items:
        legend = fig.legend(
            handles=list(legend_items.values()),
            labels=list(legend_items.keys()),
            loc='lower center',
            ncol=min(4, len(legend_items)),
            fontsize=legend_fontsize,
            frameon=True,
            bbox_to_anchor=(0.5, 0.060 if pathway_mode else 0.015),
        )
        if legend:
            legend.get_frame().set_edgecolor('#D9E2EC')
            legend.get_frame().set_alpha(0.94)
            try:
                legend.set_draggable(True)
            except Exception:
                pass
    fig._omics_correlation_pairs = pairs
    fig._omics_correlation_summary = pd.DataFrame(summary_rows)
    fig._omics_correlation_label_connectors = omics_label_connectors_used
    fig._omics_correlation_pathway_mode = pathway_mode
    fig._vis_skip_auto_layout = True
    if pathway_mode:
        fig.text(
            0.5, 0.012,
            (
                f'{correlation_method.title()} correlation compares matched pathway NES values across omics; '
                '\nthis is not sample-level pathway activity correlation.'
                if value_label == 'Pathway NES'
                else f'{correlation_method.title()} correlation compares within-omics pathway evidence percentile ranks across pathways; '
                '\nthis is not sample-level pathway activity correlation.'
            ),
            ha='center', va='bottom', multialignment='center', fontsize=max(7, tick_fontsize - 1),
            fontfamily='Arial', color='#4A5568',
        )
        bottom_margin = 0.17 if legend_items else 0.08
    else:
        bottom_margin = 0.13 if legend_items else 0.04
    fig.tight_layout(rect=[0.025, bottom_margin, 0.985, 0.925], h_pad=2.45, w_pad=2.65)
    if output_path:
        _save_publication_figure(fig, output_path, preferred_dpi=1200, bbox_inches='tight', pad_inches=0.25)
    return fig


def plot_line(data, x_col=None, y_col=None, group_col=None, output_path=None,
              colors=None, custom_title=None, show_grid=True, show_points=True,
              line_width=1.8, marker_size=40, marker_edge_width=0.5, title_fontsize=12, label_fontsize=12, tick_fontsize=10, legend_fontsize=10, legend_line_length=2.0):
    """
    Draw a Line Chart with optional grouping.

    Parameters:
    - data: DataFrame
    - x_col: column name for X axis
    - y_col: column name for Y axis
    - group_col: optional column name for grouping (different colors/styles per group)
    - colors: list of colors per group
    - show_points: whether to overlay scatter points on lines (like geom_point in R)
    - show_grid: whether to show grid lines
    """
    default_colors = ['#e04d39', '#5bbad6', '#1e9f86', '#f0a500', '#7b68ee']
    line_styles = ['solid', 'dashed', 'dotted', 'dashdot']
    marker_shapes = ['o', 's', '^', 'D', 'v']

    # --- Auto-detect columns ---
    if x_col is None:
        x_col = data.columns[0]
    if y_col is None:
        y_col = data.columns[1]

    # --- Figure with Stata-style background ---
    fig, ax = plt.subplots(figsize=(10, 8))
    ax.set_facecolor('#e8e8e8')
    fig.patch.set_facecolor('white')

    if group_col and group_col in data.columns:
        groups = data[group_col].unique()
        n_groups = len(groups)
        if colors is None:
            colors = [default_colors[i % len(default_colors)] for i in range(n_groups)]

        for i, grp in enumerate(groups):
            subset = data[data[group_col] == grp].sort_values(by=x_col)
            ls = line_styles[i % len(line_styles)]
            c = colors[i % len(colors)]
            ax.plot(subset[x_col], subset[y_col], color=c, linestyle=ls,
                    linewidth=line_width, label=str(grp), alpha=1.0, zorder=2)
            if show_points:
                mk = marker_shapes[i % len(marker_shapes)]
                ax.scatter(subset[x_col], subset[y_col], color=c, marker=mk,
                           s=marker_size, zorder=3, edgecolors='white', linewidths=marker_edge_width)
    else:
        # Single line
        sorted_data = data.sort_values(by=x_col)
        c = (colors[0] if colors else default_colors[0])
        ax.plot(sorted_data[x_col], sorted_data[y_col], color=c, linestyle='solid',
                linewidth=line_width, alpha=1.0, zorder=2)
        if show_points:
            ax.scatter(sorted_data[x_col], sorted_data[y_col], color=c, marker='o',
                       s=marker_size, zorder=3, edgecolors='white', linewidths=marker_edge_width)

    # Grid
    if show_grid:
        ax.grid(True, color='white', linewidth=0.8, zorder=0)
    else:
        ax.grid(False)

    # Labels and title
    ax.set_xlabel(x_col, fontsize=label_fontsize, fontfamily='Arial')
    ax.set_ylabel(y_col, fontsize=label_fontsize, fontfamily='Arial')
    ax.tick_params(axis='both', labelsize=tick_fontsize)
    for lbl in ax.get_xticklabels() + ax.get_yticklabels():
        lbl.set_fontfamily('Arial')

    title = custom_title if custom_title else 'Line Chart'
    ax.set_title(title, fontsize=title_fontsize, fontfamily='Arial', loc='center', pad=12)

    # Legend
    if group_col and group_col in data.columns:
        ax.legend(loc='center left', bbox_to_anchor=(1.02, 0.5), fontsize=legend_fontsize,
                  frameon=False, prop={'family': 'Arial', 'size': legend_fontsize})

    # Spine styling
    for spine in ax.spines.values():
        spine.set_color('#999999')
        spine.set_linewidth(0.8)

    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)

    return fig


def _resolve_heatmap_sample_columns(config, df):
    """Return configured heatmap sample columns in stable group order."""
    if not config:
        return []

    selected_cols = []
    group_samples = config.get('group_samples') or {}
    if group_samples:
        ordered_groups = config.get('all_groups') or list(group_samples.keys())
        seen_groups = set()
        for group in ordered_groups:
            group_key = str(group)
            seen_groups.add(group_key)
            selected_cols.extend(group_samples.get(group_key, []))
        for group_key, samples in group_samples.items():
            if str(group_key) not in seen_groups:
                selected_cols.extend(samples)
    else:
        selected_cols.extend(config.get('group1_cols', []))
        selected_cols.extend(config.get('group2_cols', []))

    valid_cols = []
    seen_cols = set()
    for col in selected_cols:
        if col in df.columns and col not in seen_cols:
            valid_cols.append(col)
            seen_cols.add(col)
    return valid_cols


def plot_multi_heatmap_sidebyside(datasets, group_configs=None, labels=None,
                                   figsize=None, zscore_range=2.0,
                                   row_cluster=True, col_cluster=False,
                                   col_cluster_mode='within_group',
                                   custom_cmap=None, top_n=None,
                                   regulation_type=None, rank_by='log2fc',
                                   both_top_mode='overall'):
    """
    并排显示多个热图
    
    Parameters:
    -----------
    datasets : list of DataFrames
        每个 DataFrame 为一个数据集（行为基因，列为样本）
    group_configs : list of dict or None
        每个 dict 包含 {'group1_cols': [...], 'group2_cols': [...]}
        如果为 None，则使用所有列
    labels : list of str
        每个数据集的标签/名称
    figsize : tuple or None
        整体图像大小，None 则自动计算
    zscore_range : float
        Z-score 范围限制
    row_cluster : bool
        是否行聚类
    col_cluster : bool
        是否列聚类
    custom_cmap : colormap or None
        自定义色条
    top_n : int or None
        显示 Top N 差异基因
    regulation_type : str or None
        调控类型筛选
    rank_by : str
        Top N 排名指标：log2fc、padj 或 pvalue
    both_top_mode : str
        Both 模式：overall 或 per_direction
    
    Returns:
    --------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    from scipy.cluster.hierarchy import dendrogram, linkage
    from scipy.spatial.distance import pdist
    
    n = len(datasets)
    if n == 0:
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.text(0.5, 0.5, 'No datasets provided', ha='center', va='center')
        return fig
    
    if labels is None:
        labels = [f'Dataset {i+1}' for i in range(n)]
    
    if figsize is None:
        figsize = (6 * n, 8)
    
    # 默认色条
    if custom_cmap is None:
        from matplotlib.colors import LinearSegmentedColormap
        colors = ['#317CB7', '#4994C4', '#6DADD1', '#B6D7E8', '#E9F1F4',
                  '#FBE3D5', '#F6B293', '#DC6D57', '#C9453C', '#B72230']
        custom_cmap = LinearSegmentedColormap.from_list('custom', colors, N=256)
    
    fig, axes = plt.subplots(1, n, figsize=figsize)
    if n == 1:
        axes = [axes]
    
    for i, (df, ax) in enumerate(zip(datasets, axes)):
        # 获取分组列
        current_group_config = group_configs[i] if group_configs and i < len(group_configs) and group_configs[i] else None
        if current_group_config:
            selected_cols = _resolve_heatmap_sample_columns(current_group_config, df)
            # 只保留存在的列
            selected_cols = [c for c in selected_cols if c in df.columns]
            if not selected_cols:
                selected_cols = _select_heatmap_expression_columns(df)
        else:
            # 使用所有数值列
            selected_cols = _select_heatmap_expression_columns(df)
        
        if not selected_cols:
            ax.text(0.5, 0.5, f'{labels[i]}\nNo numeric data', ha='center', va='center')
            ax.set_title(labels[i], fontsize=11, fontweight='bold')
            continue
        
        plot_df = df[selected_cols].copy()
        
        # 移除全零行
        plot_df = plot_df.loc[(plot_df != 0).any(axis=1)]
        
        if plot_df.empty:
            ax.text(0.5, 0.5, f'{labels[i]}\nNo valid data', ha='center', va='center')
            ax.set_title(labels[i], fontsize=11, fontweight='bold')
            continue
        
        # Top N 筛选（优先使用差异统计列）
        if top_n and 'log2fc' in df.columns:
            filtered = _select_top_ranked_rows(
                df,
                top_n=top_n,
                regulation_type=regulation_type or 'Both',
                rank_by=rank_by,
                both_top_mode=both_top_mode,
            )
            plot_df = plot_df.loc[plot_df.index.intersection(filtered.index)]
            if plot_df.empty:
                ax.text(0.5, 0.5, f'{labels[i]}\nNo ranked genes found', ha='center', va='center')
                ax.set_title(labels[i], fontsize=11, fontweight='bold')
                continue
        
        # Z-score 标准化（按行）
        row_means = plot_df.mean(axis=1)
        row_stds = plot_df.std(axis=1)
        row_stds = row_stds.replace(0, 1)  # 避免除零
        zscore_df = plot_df.sub(row_means, axis=0).div(row_stds, axis=0)
        zscore_df = zscore_df.clip(-zscore_range, zscore_range)

        column_groups = _heatmap_groups_from_config(current_group_config, list(zscore_df.columns))
        col_order, _, _ = _order_heatmap_columns(
            zscore_df,
            column_groups,
            col_cluster_mode=col_cluster_mode,
            col_cluster=col_cluster
        )
        zscore_df = zscore_df.iloc[:, col_order]
        selected_cols = list(zscore_df.columns)
        
        # 行聚类排序
        if row_cluster and len(zscore_df) > 1:
            try:
                dist_matrix = pdist(zscore_df.values, metric='euclidean')
                linkage_matrix = linkage(dist_matrix, method='ward')
                dn = dendrogram(linkage_matrix, no_plot=True)
                row_order = dn['leaves']
                zscore_df = zscore_df.iloc[row_order]
            except Exception:
                pass
        
        # 绘制热图
        im = ax.imshow(zscore_df.values, aspect='auto', cmap=custom_cmap,
                      vmin=-zscore_range, vmax=zscore_range, interpolation='nearest')
        
        # 设置标签
        ax.set_title(labels[i], fontsize=11, fontweight='bold')
        
        # X轴标签（样本名）
        if len(selected_cols) <= 20:
            ax.set_xticks(range(len(selected_cols)))
            ax.set_xticklabels(selected_cols, rotation=45, ha='right', fontsize=7)
        else:
            ax.set_xticks([])
        
        # Y轴标签（基因名）
        if len(zscore_df) <= 50:
            ax.set_yticks(range(len(zscore_df)))
            ax.set_yticklabels(zscore_df.index, fontsize=6)
        else:
            ax.set_yticks([])
    
    # 添加色条
    fig.colorbar(im, ax=axes, shrink=0.6, label='Z-score')
    fig.suptitle('Multi-Group Heatmap Comparison', fontsize=13, fontweight='bold', y=0.98)
    fig.tight_layout(rect=[0, 0, 0.95, 0.96])
    return fig


def plot_multi_heatmap_merged(datasets, group_configs=None, labels=None,
                               group_colors=None, figsize=(9.5, 7.2),
                               zscore_range=2.0, row_cluster=True, col_cluster=True,
                               col_cluster_mode='within_group',
                               custom_cmap=None, top_n=None, regulation_type=None,
                               rank_by='log2fc', both_top_mode='overall'):
    """
    合并多组数据为一个热图，用顶部色条标注样本来源组
    
    Parameters:
    -----------
    datasets : list of DataFrames
        每个 DataFrame 为一个数据集
    group_configs : list of dict or None
        每个 dict 包含分组信息
    labels : list of str
        每个数据集的标签
    group_colors : list of str
        每组对应的颜色（用于顶部色条）
    figsize : tuple
        图像大小
    zscore_range : float
        Z-score 范围
    row_cluster : bool
        行聚类
    col_cluster : bool
        列聚类
    custom_cmap : colormap or None
        自定义热图色条
    rank_by : str
        Top N 排名指标：log2fc、padj 或 pvalue
    both_top_mode : str
        Both 模式：overall 或 per_direction
    
    Returns:
    --------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    import numpy as np
    import pandas as pd
    
    if not datasets:
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.text(0.5, 0.5, 'No datasets provided', ha='center', va='center')
        return fig
    
    n = len(datasets)
    if labels is None:
        labels = [f'Dataset {i+1}' for i in range(n)]
    
    # 默认分组颜色（高对比度）
    if group_colors is None:
        group_colors = ['#E74C3C', '#3498DB', '#27AE60', '#9B59B6', '#F39C12',
                       '#1ABC9C', '#E91E63', '#00BCD4']
    
    # 默认色条
    if custom_cmap is None:
        from matplotlib.colors import LinearSegmentedColormap
        colors = ['#317CB7', '#4994C4', '#6DADD1', '#B6D7E8', '#E9F1F4',
                  '#FBE3D5', '#F6B293', '#DC6D57', '#C9453C', '#B72230']
        custom_cmap = LinearSegmentedColormap.from_list('custom', colors, N=256)
    
    # 收集所有样本列和对应的组标签
    all_sample_cols = []
    sample_group_map = {}  # sample_name -> (group_index, color)
    sample_subgroup_map = {}  # sample_name -> (subgroup_name, color)
    subgroup_color_palette = [
        '#4E79A7', '#F28E2B', '#59A14F', '#E15759', '#B07AA1',
        '#76B7B2', '#EDC948', '#FF9DA7', '#9C755F', '#BAB0AC',
        '#86BCB6', '#D37295', '#FABFD2', '#B6992D', '#499894'
    ]
    subgroup_color_map = {}
    merged_dfs = []
    merged_column_groups = []
    has_configured_subgroups = False
    ranking_frames = []
    
    for i, df in enumerate(datasets):
        # 获取分组列
        current_config = group_configs[i] if group_configs and i < len(group_configs) and group_configs[i] else None
        sample_to_subgroup = {}
        ordered_subgroups = []
        if current_config:
            group_samples = current_config.get('group_samples') or {}
            if group_samples:
                ordered_groups = current_config.get('all_groups') or list(group_samples.keys())
                seen_subgroups = set()
                for subgroup in ordered_groups:
                    subgroup_name = str(subgroup)
                    seen_subgroups.add(subgroup_name)
                    ordered_subgroups.append(subgroup_name)
                    for sample in group_samples.get(subgroup_name, []):
                        sample_to_subgroup[str(sample)] = subgroup_name
                for subgroup, samples in group_samples.items():
                    subgroup_name = str(subgroup)
                    if subgroup_name not in seen_subgroups:
                        ordered_subgroups.append(subgroup_name)
                    for sample in samples:
                        sample_to_subgroup[str(sample)] = subgroup_name
                has_configured_subgroups = True

        if current_config:
            selected_cols = _resolve_heatmap_sample_columns(current_config, df)
            selected_cols = [c for c in selected_cols if c in df.columns]
            if not selected_cols:
                selected_cols = _select_heatmap_expression_columns(df)
        else:
            selected_cols = _select_heatmap_expression_columns(df)

        if 'log2fc' in df.columns:
            rank_frame = pd.DataFrame(index=df.index)
            rank_frame['log2fc'] = pd.to_numeric(df['log2fc'], errors='coerce')
            if 'pvalue' in df.columns:
                rank_frame['pvalue'] = pd.to_numeric(df['pvalue'], errors='coerce')
            if 'padj' in df.columns:
                rank_frame['padj'] = pd.to_numeric(df['padj'], errors='coerce')
            ranking_frames.append(rank_frame)
        
        # 为避免列名冲突，如果有重复则添加后缀
        renamed_cols = {}
        dataset_cols = []
        subgroup_blocks = {name: [] for name in ordered_subgroups}
        for col in selected_cols:
            unique_col = f"{col}_{labels[i]}" if col in all_sample_cols else col
            renamed_cols[col] = unique_col
            all_sample_cols.append(unique_col)
            dataset_cols.append(unique_col)
            sample_group_map[unique_col] = (i, group_colors[i % len(group_colors)])
            subgroup_name = sample_to_subgroup.get(str(col))
            if subgroup_name:
                if subgroup_name not in subgroup_color_map:
                    subgroup_color_map[subgroup_name] = subgroup_color_palette[
                        len(subgroup_color_map) % len(subgroup_color_palette)
                    ]
                sample_subgroup_map[unique_col] = (subgroup_name, subgroup_color_map[subgroup_name])
                subgroup_blocks.setdefault(subgroup_name, []).append(unique_col)
        if dataset_cols:
            ordered_blocks = [subgroup_blocks[name] for name in ordered_subgroups if subgroup_blocks.get(name)]
            if ordered_blocks:
                merged_column_groups.extend(ordered_blocks)
            else:
                merged_column_groups.append(dataset_cols)
        
        # 重命名列并保存
        subset = df[selected_cols].rename(columns=renamed_cols)
        merged_dfs.append(subset)
    
    if not merged_dfs:
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.text(0.5, 0.5, 'No valid data to merge', ha='center', va='center')
        return fig
    
    # 合并所有数据集（按基因名/index join）
    merged_df = pd.concat(merged_dfs, axis=1, join='inner')
    
    if merged_df.empty:
        # 如果 inner join 为空，尝试 outer join 并填充0
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.text(0.5, 0.5, 'No overlapping genes found across datasets',
                ha='center', va='center')
        return fig
    
    # 移除全零行
    merged_df = merged_df.loc[(merged_df != 0).any(axis=1)]
    
    if merged_df.empty:
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.text(0.5, 0.5, 'No overlapping genes found', ha='center', va='center')
        return fig
    
    # Top N 筛选：多数据集使用平均 log2FC 与最小 p/padj 聚合排名。
    if top_n:
        aggregated_rank = None
        if ranking_frames:
            combined_rank = pd.concat(ranking_frames, axis=0)
            rank_aggregation = {'log2fc': 'mean'}
            if 'pvalue' in combined_rank.columns:
                rank_aggregation['pvalue'] = 'min'
            if 'padj' in combined_rank.columns:
                rank_aggregation['padj'] = 'min'
            aggregated_rank = combined_rank.groupby(level=0, sort=False).agg(rank_aggregation)
            aggregated_rank = aggregated_rank.loc[
                aggregated_rank.index.intersection(merged_df.index)
            ]

        if aggregated_rank is not None and not aggregated_rank.empty:
            ranked = _select_top_ranked_rows(
                aggregated_rank,
                top_n=top_n,
                regulation_type=regulation_type or 'Both',
                rank_by=rank_by,
                both_top_mode=both_top_mode,
            )
            merged_df = merged_df.loc[merged_df.index.intersection(ranked.index)]
        elif len(merged_df) > top_n:
            variances = merged_df.var(axis=1)
            merged_df = merged_df.loc[variances.nlargest(top_n).index]

    if merged_df.empty:
        fig, ax = plt.subplots(figsize=(8, 6))
        ax.text(0.5, 0.5, 'No ranked genes found', ha='center', va='center')
        return fig
    
    # Z-score 标准化（按行）
    row_means = merged_df.mean(axis=1)
    row_stds = merged_df.std(axis=1).replace(0, 1)
    zscore_df = merged_df.sub(row_means, axis=0).div(row_stds, axis=0)
    zscore_df = zscore_df.clip(-zscore_range, zscore_range)

    effective_col_cluster_mode = _normalize_heatmap_col_cluster_mode(col_cluster_mode, col_cluster)
    col_linkage = None
    col_group_linkages = []
    if effective_col_cluster_mode in ('all', 'within_group'):
        column_groups = [list(zscore_df.columns)] if effective_col_cluster_mode == 'all' else (merged_column_groups or [list(zscore_df.columns)])
        col_order, col_linkage, col_group_linkages = _order_heatmap_columns(
            zscore_df,
            column_groups,
            col_cluster_mode=effective_col_cluster_mode,
            col_cluster=col_cluster
        )
        zscore_df = zscore_df.iloc[:, col_order]

    from scipy.cluster.hierarchy import dendrogram, leaves_list
    from matplotlib.colors import ListedColormap

    row_linkage = _build_heatmap_linkage(zscore_df.values) if row_cluster and len(zscore_df) > 1 else None
    if row_linkage is not None:
        zscore_df = zscore_df.iloc[leaves_list(row_linkage)]

    col_colors = [sample_group_map.get(col, (0, '#CCCCCC'))[1] for col in zscore_df.columns]
    color_to_idx = {color: idx for idx, color in enumerate(dict.fromkeys(col_colors))}
    color_idx = [color_to_idx[color] for color in col_colors]
    group_ids = [sample_group_map.get(col, (None, '#CCCCCC'))[0] for col in zscore_df.columns]
    group_boundaries = [
        idx for idx in range(1, len(group_ids))
        if group_ids[idx] != group_ids[idx - 1]
    ] if effective_col_cluster_mode != 'all' else []
    show_subgroup_bar = has_configured_subgroups and any(col in sample_subgroup_map for col in zscore_df.columns)
    subgroup_colors = [sample_subgroup_map.get(col, ('Unassigned', '#D6D8DB'))[1] for col in zscore_df.columns]
    subgroup_color_to_idx = {color: idx for idx, color in enumerate(dict.fromkeys(subgroup_colors))}
    subgroup_color_idx = [subgroup_color_to_idx[color] for color in subgroup_colors]
    subgroup_ids = [
        sample_subgroup_map.get(col, ('Unassigned', '#D6D8DB'))[0]
        for col in zscore_df.columns
    ]
    subgroup_boundaries = [
        idx for idx in range(1, len(subgroup_ids))
        if subgroup_ids[idx] != subgroup_ids[idx - 1] or group_ids[idx] != group_ids[idx - 1]
    ] if show_subgroup_bar and effective_col_cluster_mode != 'all' else []

    show_col_dendro = col_linkage is not None or bool(col_group_linkages)
    show_row_dendro = row_linkage is not None
    row_dendro_width = 0.42 if len(zscore_df) > 800 else 0.62
    show_gene_labels = len(zscore_df) <= 80
    gene_label_width = 0.82 if show_gene_labels else 0.05
    top_dendro_height = 0.48 if show_col_dendro else 0.06

    fig = plt.figure(figsize=figsize, facecolor='white')
    gs = fig.add_gridspec(
        nrows=4,
        ncols=5,
        width_ratios=[row_dendro_width if show_row_dendro else 0.08, gene_label_width, 7.4, 0.28, 1.05],
        height_ratios=[top_dendro_height, 0.14, 0.14 if show_subgroup_bar else 0.001, 5.0],
        left=0.06,
        right=0.965,
        top=0.91,
        bottom=0.10,
        wspace=0.045,
        hspace=0.025
    )

    ax_col_dendro = fig.add_subplot(gs[0, 2])
    ax_col_bar = fig.add_subplot(gs[1, 2])
    ax_subgroup_bar = fig.add_subplot(gs[2, 2])
    ax_row_dendro = fig.add_subplot(gs[3, 0])
    ax_gene_labels = fig.add_subplot(gs[3, 1])
    ax_heatmap = fig.add_subplot(gs[3, 2])
    ax_cbar = fig.add_subplot(gs[3, 3])
    ax_legend = fig.add_subplot(gs[3, 4])

    if show_col_dendro and col_linkage is not None:
        dendrogram(col_linkage, orientation='top', ax=ax_col_dendro,
                   no_labels=True, color_threshold=0, above_threshold_color='#4a4a4a',
                   link_color_func=lambda _: '#4a4a4a')
        for collection in ax_col_dendro.collections:
            collection.set_linewidth(0.45)
    elif show_col_dendro:
        ax_col_dendro.axis('off')
        bbox = ax_col_dendro.get_position()
        total_cols = max(len(zscore_df.columns), 1)
        for start, width, group_linkage in col_group_linkages:
            if group_linkage is None or width < 2:
                continue
            left = bbox.x0 + bbox.width * (start / total_cols)
            sub_width = bbox.width * (width / total_cols)
            group_ax = fig.add_axes([left, bbox.y0, sub_width, bbox.height])
            dendrogram(group_linkage, orientation='top', ax=group_ax,
                       no_labels=True, color_threshold=0, above_threshold_color='#4a4a4a',
                       link_color_func=lambda _: '#4a4a4a')
            for collection in group_ax.collections:
                collection.set_linewidth(0.45)
            group_ax.set_xticks([])
            group_ax.set_yticks([])
            for spine in group_ax.spines.values():
                spine.set_visible(False)
    else:
        ax_col_dendro.axis('off')

    ax_col_dendro.set_xticks([])
    ax_col_dendro.set_yticks([])
    for spine in ax_col_dendro.spines.values():
        spine.set_visible(False)

    ax_col_bar.imshow([color_idx], aspect='auto',
                      cmap=ListedColormap(list(color_to_idx.keys())),
                      interpolation='nearest')
    ax_col_bar.set_xticks([])
    ax_col_bar.set_yticks([])
    for boundary in group_boundaries:
        ax_col_bar.axvline(boundary - 0.5, color='white', linewidth=1.0)
    for spine in ax_col_bar.spines.values():
        spine.set_visible(False)

    if show_subgroup_bar:
        ax_subgroup_bar.imshow([subgroup_color_idx], aspect='auto',
                               cmap=ListedColormap(list(subgroup_color_to_idx.keys())),
                               interpolation='nearest')
        for boundary in group_boundaries:
            ax_subgroup_bar.axvline(boundary - 0.5, color='white', linewidth=1.0)
        for boundary in subgroup_boundaries:
            ax_subgroup_bar.axvline(boundary - 0.5, color='white', linewidth=0.55)
    else:
        ax_subgroup_bar.axis('off')
    ax_subgroup_bar.set_xticks([])
    ax_subgroup_bar.set_yticks([])
    for spine in ax_subgroup_bar.spines.values():
        spine.set_visible(False)

    if show_row_dendro:
        dendrogram(row_linkage, orientation='left', ax=ax_row_dendro,
                   no_labels=True, color_threshold=0, above_threshold_color='#4a4a4a',
                   link_color_func=lambda _: '#4a4a4a')
        for collection in ax_row_dendro.collections:
            collection.set_linewidth(0.28 if len(zscore_df) > 800 else 0.42)
        ax_row_dendro.invert_yaxis()
    else:
        ax_row_dendro.axis('off')
    ax_row_dendro.set_xticks([])
    ax_row_dendro.set_yticks([])
    for spine in ax_row_dendro.spines.values():
        spine.set_visible(False)

    im = ax_heatmap.imshow(
        zscore_df.values,
        aspect='auto',
        cmap=custom_cmap,
        vmin=-zscore_range,
        vmax=zscore_range,
        interpolation='nearest',
        rasterized=True
    )
    for boundary in group_boundaries:
        ax_heatmap.axvline(boundary - 0.5, color='white', linewidth=0.9)

    ax_heatmap.set_ylabel('')
    ax_heatmap.set_xlabel('Samples', fontsize=9, fontfamily='Arial')
    ax_heatmap.tick_params(axis='both', length=0)
    if len(zscore_df.columns) <= 30:
        ax_heatmap.set_xticks(np.arange(len(zscore_df.columns)))
        ax_heatmap.set_xticklabels(zscore_df.columns, rotation=90, fontsize=6, fontfamily='Arial')
    else:
        ax_heatmap.set_xticks([])
    ax_heatmap.set_yticks([])
    for spine in ax_heatmap.spines.values():
        spine.set_visible(False)

    ax_gene_labels.set_xlim(0, 1)
    ax_gene_labels.set_ylim(ax_heatmap.get_ylim())
    ax_gene_labels.set_xticks([])
    ax_gene_labels.set_yticks([])
    if show_gene_labels:
        label_fontsize = 6.5 if len(zscore_df) <= 60 else 5.5
        for y_pos, gene_name in enumerate(zscore_df.index):
            ax_gene_labels.text(
                0.98,
                y_pos,
                str(gene_name),
                ha='right',
                va='center',
                fontsize=label_fontsize,
                fontfamily='Arial',
                clip_on=True
            )
    for spine in ax_gene_labels.spines.values():
        spine.set_visible(False)

    cbar = fig.colorbar(im, cax=ax_cbar)
    cbar.set_label('Row Z-score', fontsize=9, fontfamily='Arial')
    cbar.ax.tick_params(labelsize=8, length=2, width=0.6)
    cbar.outline.set_linewidth(0.6)
    ax_cbar._vis_auxiliary_legend_axis = True

    ax_legend.axis('off')
    seen_labels = {}
    legend_patches = []
    for i, label in enumerate(labels):
        label_text = str(label)
        seen_labels[label_text] = seen_labels.get(label_text, 0) + 1
        if labels.count(label) > 1:
            label_text = f'G{i + 1}: {label_text}'
        legend_patches.append(mpatches.Patch(color=group_colors[i % len(group_colors)], label=label_text))
    data_legend = ax_legend.legend(
        handles=legend_patches,
        loc='upper left',
        bbox_to_anchor=(0, 1),
        frameon=False,
        title='Data Source',
        title_fontsize=9,
        fontsize=8,
        borderaxespad=0
    )
    data_legend.set_draggable(True)

    if show_subgroup_bar:
        subgroup_patches = [
            mpatches.Patch(color=color, label=str(name))
            for name, color in subgroup_color_map.items()
        ]
        if subgroup_patches:
            ax_legend.add_artist(data_legend)
            subgroup_legend = ax_legend.legend(
                handles=subgroup_patches,
                loc='lower left',
                bbox_to_anchor=(0, 0),
                frameon=False,
                title='Sample Group',
                title_fontsize=9,
                fontsize=8,
                borderaxespad=0
            )
            subgroup_legend.set_draggable(True)

    fig.suptitle('Multi-Group Expression Heatmap', fontsize=13, fontweight='bold',
                 fontfamily='Arial', y=0.965)
    return fig


# ============================================================
# 多组数据比较 - 通用包装器
# ============================================================

def create_patchwork(plot_func, datasets, grid=None, titles=None, 
                     share_axes=False, figsize=None, **kwargs):
    """
    拼图模式：将多个图表排列在网格中
    
    Parameters
    ----------
    plot_func : callable
        绘图函数，必须支持 ax 参数
    datasets : list of dict
        每个元素是传给 plot_func 的参数字典
    grid : tuple (rows, cols), optional
        网格大小。默认自动计算
    titles : list of str, optional
        每个子图的标题
    share_axes : bool
        是否共享坐标轴范围
    figsize : tuple, optional
        整体图形大小
    **kwargs : 
        传递给每个 plot_func 的公共参数
    
    Returns
    -------
    matplotlib.figure.Figure
    """
    import math
    
    n = len(datasets)
    if n == 0:
        return None
    
    # 自动计算网格
    if grid is None:
        cols = min(3, n)
        rows = math.ceil(n / cols)
    else:
        rows, cols = grid
    
    if figsize is None:
        figsize = (5 * cols, 4 * rows)
    
    fig, axes = plt.subplots(rows, cols, figsize=figsize, squeeze=False)
    
    for i, dataset_params in enumerate(datasets):
        row_idx = i // cols
        col_idx = i % cols
        ax = axes[row_idx][col_idx]
        
        # 合并公共参数和数据集特定参数
        params = {**kwargs, **dataset_params, 'ax': ax}
        try:
            plot_func(**params)
        except Exception as e:
            ax.text(0.5, 0.5, f'Error: {str(e)[:50]}', 
                   ha='center', va='center', transform=ax.transAxes)
        
        # 设置标题
        if titles and i < len(titles):
            ax.set_title(titles[i], fontsize=11, fontweight='bold')
    
    # 隐藏多余的子图
    for i in range(n, rows * cols):
        row_idx = i // cols
        col_idx = i % cols
        axes[row_idx][col_idx].set_visible(False)
    
    fig.tight_layout(pad=2.0)
    return fig


def _resolve_overlay_group_labels(datasets, labels):
    """Prefer concise omics names over duplicated result-file stems."""
    resolved = [
        str(labels[idx]).strip() if idx < len(labels) and str(labels[idx]).strip()
        else f'Group {idx + 1}'
        for idx in range(len(datasets))
    ]
    normalized = [label.casefold() for label in resolved]
    duplicate_counts = {
        value: normalized.count(value) for value in set(normalized)
    }
    generic_stems = {
        'differential_all_results', 'differential_significant_results',
        'pvalue_results', 'significant_pvalue_results', 'volcano_plot_data',
    }
    for idx, df in enumerate(datasets):
        current_key = resolved[idx].casefold()
        should_replace = (
            duplicate_counts.get(current_key, 0) > 1
            or current_key in generic_stems
        )
        if not should_replace:
            continue
        omics_col = next(
            (col for col in df.columns if str(col).strip().lower() == 'omics_type'),
            None,
        )
        if omics_col is not None:
            omics_values = [
                str(value).strip()
                for value in df[omics_col].dropna().unique()
                if str(value).strip().casefold() not in {'', 'nan', 'none', 'null'}
            ]
            if len(omics_values) == 1:
                resolved[idx] = omics_values[0].replace('_', ' ').title()
                continue
        if duplicate_counts.get(current_key, 0) > 1:
            resolved[idx] = f'Group {idx + 1}'
    return resolved


def _select_overlay_intersection_top_keys(
        datasets, pval_col, pvalue_threshold, log2fc_threshold, top_n,
        regulation_type='Both', rank_by='log2fc', both_top_mode='overall'):
    """Select conservative Top N keys that are significant in every dataset.

    Effect-size ranking uses the smallest absolute log2FC across groups. P-value
    ranking uses the largest (least favorable) value across groups. This keeps
    one exceptionally strong omics layer from masking a weak layer.
    """
    significant_frames = []
    for df in datasets:
        if pval_col not in df.columns or 'log2fc' not in df.columns:
            return set()
        significant = df[
            (df[pval_col] < pvalue_threshold)
            & (df['log2fc'].abs() > log2fc_threshold)
        ].copy()
        significant_frames.append(significant)

    if not significant_frames:
        return set()
    common_keys = set(significant_frames[0]['_overlay_gene_key'].astype(str))
    for frame in significant_frames[1:]:
        common_keys &= set(frame['_overlay_gene_key'].astype(str))
    if not common_keys:
        return set()

    summary_rows = []
    for gene_key in sorted(common_keys):
        group_rows = []
        for frame in significant_frames:
            matches = frame[frame['_overlay_gene_key'].astype(str) == gene_key]
            if matches.empty:
                group_rows = []
                break
            group_rows.append(matches.sort_values(pval_col, kind='mergesort').iloc[0])
        if not group_rows:
            continue

        fold_changes = [float(row['log2fc']) for row in group_rows]
        all_up = all(value > 0 for value in fold_changes)
        all_down = all(value < 0 for value in fold_changes)
        regulation = str(regulation_type or 'Both')
        if regulation == 'Up-regulated' and not all_up:
            continue
        if regulation == 'Down-regulated' and not all_down:
            continue
        if (
            regulation == 'Both'
            and _normalize_both_top_mode(both_top_mode) == 'per_direction'
            and not (all_up or all_down)
        ):
            continue

        conservative_effect = min(abs(value) for value in fold_changes)
        if all_down:
            conservative_effect *= -1
        elif not all_up:
            conservative_effect *= 1 if fold_changes[0] >= 0 else -1

        row_data = {
            '_overlay_gene_key': gene_key,
            'log2fc': conservative_effect,
            '_intersection_direction': (
                'up' if all_up else 'down' if all_down else 'discordant'
            ),
        }
        for metric in ('padj', 'pvalue'):
            values = []
            for row in group_rows:
                try:
                    value = float(row.get(metric, np.nan))
                except (TypeError, ValueError):
                    value = np.nan
                values.append(value)
            row_data[metric] = max(values) if all(np.isfinite(values)) else np.nan
        summary_rows.append(row_data)

    if not summary_rows:
        return set()
    summary = pd.DataFrame(summary_rows)
    effective_rank = _normalize_top_rank_metric(rank_by)
    if effective_rank in {'padj', 'pvalue'} and not summary[effective_rank].notna().all():
        summary = summary.drop(columns=[effective_rank])
        effective_rank = 'log2fc'
    selected = _select_top_ranked_rows(
        summary,
        top_n=top_n,
        regulation_type=regulation_type,
        rank_by=effective_rank,
        both_top_mode=both_top_mode,
    )
    return set(selected['_overlay_gene_key'].astype(str))


def create_overlay(datasets, labels=None, figsize=(10, 8), 
                   plot_type='volcano', identifier_column=None,
                   pvalue_threshold=0.05, log2fc_threshold=1.0,
                   group_colors=None, down_colors=None, overlap_color=None,
                   significance_col='padj', plot_method='Default', top_n=10,
                   selected_genes=None, regulation_type='Both',
                   rank_by='log2fc', both_top_mode='overall',
                   top_n_scope='each_group', **kwargs):
    """
    多组数据叠加显示：用不同颜色区分各组独有和共有的数据点
    
    Parameters
    ----------
    datasets : list of DataFrame
        每个元素是一个数据集（DataFrame）
    labels : list of str, optional
        每组数据的标签名
    figsize : tuple
        图形大小
    plot_type : str
        图表类型：'volcano', 'heatmap', 'box', 'bar'
    identifier_column : str, optional
        用于识别元素身份的列名。如果为 None，自动识别基因/特征列或文本索引
    pvalue_threshold : float
        p值阈值
    log2fc_threshold : float
        log2FC阈值
    plot_method : str
        标注模式：'Default'、'Specific Genes Volcano' 或 'Top N Genes'
    top_n : int
        Top N 模式下每个数据集标注的显著基因数量
    selected_genes : list of str, optional
        Specific Genes 模式下需要标注的基因
    top_n_scope : str
        Top N 来源：'each_group'、'intersection' 或 'group:<index>'
    **kwargs :
        其他绘图参数
    
    Returns
    -------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    import numpy as np
    
    n = len(datasets)
    if n == 0:
        return None
    if labels is None:
        labels = [f'Group {i+1}' for i in range(n)]
    
    # 默认颜色方案：各组独有 + 共有
    # 2组: A独有=红, B独有=蓝, AB共有=黄
    # 3组: A=红, B=蓝, C=绿, AB=黄, AC=橙, BC=紫, ABC=灰
    if group_colors is None:
        group_colors = ['#E74C3C', '#3498DB', '#27AE60', '#9B59B6', '#F39C12']
    if overlap_color is None:
        overlap_color = '#F1C40F'  # 共有元素颜色（金黄）
    
    if plot_type == 'volcano':
        return _overlay_volcano(datasets, labels, figsize, identifier_column,
                               group_colors, down_colors, overlap_color,
                               pvalue_threshold, log2fc_threshold,
                               significance_col=significance_col,
                               plot_method=plot_method, top_n=top_n,
                               selected_genes=selected_genes,
                               regulation_type=regulation_type,
                               rank_by=rank_by, both_top_mode=both_top_mode,
                               top_n_scope=top_n_scope,
                               **kwargs)
    else:
        # 其他图表类型暂用简单叠加
        fig, ax = plt.subplots(figsize=figsize)
        ax.text(0.5, 0.5, f'Multi-group {plot_type} not yet implemented',
                ha='center', va='center', transform=ax.transAxes)
        raise NotImplementedError(f"Multi-group {plot_type} is not implemented.")


def _overlay_volcano(datasets, labels, figsize, identifier_column,
                     group_colors, down_colors, overlap_color,
                     pvalue_threshold=0.05, log2fc_threshold=1.0,
                     significance_col='padj', plot_method='Default', top_n=10,
                     selected_genes=None, regulation_type='Both',
                     rank_by='log2fc', both_top_mode='overall',
                     top_n_scope='each_group',
                     highlight_point_size=50, gene_label_fontsize=9, **kwargs):
    """
    多组火山图叠加：不同组用不同颜色，共有基因按交集组合用不同颜色，
    区分上调（log2fc > threshold）和下调（log2fc < -threshold）基因
    """
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    import numpy as np

    fig, ax = plt.subplots(figsize=figsize)
    n = len(datasets)
    labels = _resolve_overlay_group_labels(datasets, labels)
    group_tags = [f'G{idx + 1}' for idx in range(n)]

    # CSV/Excel files are loaded with a RangeIndex, so using the row number as
    # the identifier would create false overlaps. Resolve a readable feature
    # column first and keep a case-insensitive key for matching and annotation.
    prepared_datasets = []
    invalid_identifiers = {'', 'nan', 'none', 'null', '<na>'}
    for dataset_idx, source_df in enumerate(datasets):
        detected_label_column = _volcano_gene_label_column(source_df)
        has_text_index = (
            source_df.index.dtype == 'object'
            or source_df.index.dtype.name == 'string'
        )
        df = _ensure_volcano_gene_name_column(source_df.copy())
        if identifier_column and identifier_column in df.columns:
            identities = df[identifier_column].astype(str).str.strip()
            fallback = df['gene_name'].astype(str).str.strip()
            invalid_mask = identities.str.lower().isin(invalid_identifiers)
            identities = identities.where(~invalid_mask, fallback)
        else:
            identities = df['gene_name'].astype(str).str.strip()
        df['_overlay_gene_label'] = identities
        if not identifier_column and detected_label_column is None and not has_text_index:
            # Generated Feature_1 labels are local row labels, not biological
            # identifiers, and therefore must never imply cross-file overlap.
            df['_overlay_gene_key'] = [
                f'{dataset_idx}::{identity.casefold()}' for identity in identities
            ]
        else:
            df['_overlay_gene_key'] = identities.str.casefold()
        if 'log2fc' in df.columns:
            df['log2fc'] = pd.to_numeric(df['log2fc'], errors='coerce')
        prepared_datasets.append(df)
    datasets = prepared_datasets
    
    # 默认下调颜色（对比度较高的冷色系）
    if down_colors is None:
        down_colors = ['#2980B9', '#16A085', '#8E44AD', '#D35400', '#2C3E50', '#C0392B', '#7D3C98', '#1A5276']
    
    # 生成交集颜色调色板（高对比度，暖色系为主）
    overlap_palette = [
        '#F39C12', '#E74C3C', '#9B59B6', '#1ABC9C', 
        '#E91E63', '#FF5722', '#00BCD4', '#8BC34A',
        '#FF9800', '#673AB7', '#009688', '#CDDC39'
    ]
    
    # 获取每组的基因集合
    gene_sets = []
    for df in datasets:
        genes = set(df['_overlay_gene_key'])
        gene_sets.append(genes)
    
    # 确定每个基因属于哪些组（用 frozenset 表示成员关系）
    all_genes = set()
    for gs in gene_sets:
        all_genes |= gs
    
    gene_membership = {}
    for gene in all_genes:
        membership = frozenset(i for i, gs in enumerate(gene_sets) if gene in gs)
        gene_membership[gene] = membership
    
    # 收集所有出现的交集组合（只保留 len > 1 的）
    overlap_combinations = set()
    for gene, mem in gene_membership.items():
        if len(mem) > 1:
            overlap_combinations.add(mem)
    
    # 为每种交集组合分配颜色，按组合大小和字典序排列
    sorted_overlaps = sorted(overlap_combinations, key=lambda x: (len(x), sorted(x)))
    overlap_color_map = {}
    for idx, combo in enumerate(sorted_overlaps):
        if len(sorted_overlaps) == 1:
            # 只有一种交集组合，使用用户指定的 overlap_color
            overlap_color_map[combo] = overlap_color if overlap_color else '#F1C40F'
        else:
            overlap_color_map[combo] = overlap_palette[idx % len(overlap_palette)]
    
    # 按组绘制散点图
    legend_handles = []
    
    # 先收集独有基因（只属于一组的）
    unique_genes_per_group = []
    for i in range(n):
        unique = {gene for gene, mem in gene_membership.items() if mem == frozenset([i])}
        unique_genes_per_group.append(unique)
    
    # Use the significance metric selected on the visualization page.
    pval_col = _normalize_volcano_significance_column(significance_col)
    for df in datasets:
        if pval_col in df.columns:
            df[pval_col] = pd.to_numeric(df[pval_col], errors='coerce')

    significant_gene_sets = []
    for df in datasets:
        if pval_col not in df.columns or 'log2fc' not in df.columns:
            significant_gene_sets.append(set())
            continue
        significant_mask = (
            (df[pval_col] < pvalue_threshold)
            & (df['log2fc'].abs() > log2fc_threshold)
        )
        significant_gene_sets.append(
            set(df.loc[significant_mask, '_overlay_gene_key'].astype(str))
        )

    # Keep each group's actual coordinates. A shared biological identifier can
    # have very different effects across omics layers and must not be collapsed
    # to whichever dataset happens to appear first.
    plotted_gene_points = {}

    def remember_drawn_points(frame, group_idx):
        if frame is None or frame.empty:
            return
        for _, row in frame.iterrows():
            key = str(row.get('_overlay_gene_key', '')).strip().casefold()
            try:
                fold_change = float(row.get('log2fc', np.nan))
                significance = float(row.get(pval_col, np.nan))
            except (TypeError, ValueError):
                continue
            if not key or not (np.isfinite(fold_change) and np.isfinite(significance)):
                continue
            plotted_gene_points.setdefault((key, group_idx), {
                'x': fold_change,
                'y': -np.log10(max(significance, 1e-300)),
                'label': str(row.get('_overlay_gene_label', key)).strip(),
                'group_idx': group_idx,
            })
    
    # 为每组绘制独有基因
    for i, df in enumerate(datasets):
        gene_col = df['_overlay_gene_key']
        
        # 确保有必要的列
        if pval_col not in df.columns or 'log2fc' not in df.columns:
            continue
        
        # 独有基因
        mask_unique = gene_col.isin(unique_genes_per_group[i])
        df_unique = df[mask_unique.values] if hasattr(mask_unique, 'values') else df[mask_unique]
        remember_drawn_points(df_unique, i)
        
        if len(df_unique) > 0:
            neg_log10p = -np.log10(df_unique[pval_col].clip(lower=1e-300))
            
            # Not significant genes
            ns_mask = (df_unique[pval_col] >= pvalue_threshold) | (df_unique['log2fc'].abs() <= log2fc_threshold)
            if ns_mask.sum() > 0:
                ax.scatter(df_unique.loc[ns_mask, 'log2fc'], neg_log10p[ns_mask],
                          c='#CCCCCC', alpha=0.4, s=15, edgecolors='none')
            
            # Up-regulated genes
            up_mask = (df_unique[pval_col] < pvalue_threshold) & (df_unique['log2fc'] > log2fc_threshold)
            if up_mask.sum() > 0:
                up_color = group_colors[i % len(group_colors)] if group_colors else '#E74C3C'
                ax.scatter(df_unique.loc[up_mask, 'log2fc'], neg_log10p[up_mask],
                          c=up_color, alpha=0.6, s=20, edgecolors='none',
                          label=f'{labels[i]} Up')
            
            # Down-regulated genes
            down_mask = (df_unique[pval_col] < pvalue_threshold) & (df_unique['log2fc'] < -log2fc_threshold)
            if down_mask.sum() > 0:
                dn_color = down_colors[i % len(down_colors)] if down_colors else '#3498DB'
                ax.scatter(df_unique.loc[down_mask, 'log2fc'], neg_log10p[down_mask],
                          c=dn_color, alpha=0.6, s=20, edgecolors='none',
                          label=f'{labels[i]} Down')
        
        # 图例条目
        up_color = group_colors[i % len(group_colors)] if group_colors else '#E74C3C'
        dn_color = down_colors[i % len(down_colors)] if down_colors else '#3498DB'
        legend_handles.append(mpatches.Patch(
            color=up_color, label=f'{group_tags[i]} {labels[i]} Up'
        ))
        legend_handles.append(mpatches.Patch(
            color=dn_color, label=f'{group_tags[i]} {labels[i]} Down'
        ))
    
    # 绘制各交集组合的基因
    significant_intersection_keys = set()
    partial_significant_points = set()
    for combo in sorted_overlaps:
        combo_color = overlap_color_map[combo]
        # 获取属于该交集组合的基因
        combo_genes = {gene for gene, mem in gene_membership.items() if mem == combo}
        fully_significant_genes = {
            gene for gene in combo_genes
            if all(gene in significant_gene_sets[idx] for idx in combo)
        }
        significant_intersection_keys.update(fully_significant_genes)
        for group_idx in combo:
            partial_significant_points.update(
                (gene, group_idx)
                for gene in combo_genes - fully_significant_genes
                if gene in significant_gene_sets[group_idx]
            )
        
        if not combo_genes:
            continue
        
        # Represent each shared gene once, using the first participating group
        # as the coordinate and base-color reference.
        coordinate_group_idx = min(combo)
        df_ref = datasets[coordinate_group_idx]
        if pval_col not in df_ref.columns or 'log2fc' not in df_ref.columns:
            continue
        gene_col = df_ref['_overlay_gene_key']
        mask_combo = gene_col.isin(combo_genes)
        df_combo = df_ref[mask_combo.values] if hasattr(mask_combo, 'values') else df_ref[mask_combo]
        remember_drawn_points(df_combo, coordinate_group_idx)

        if len(df_combo) == 0:
            continue
        neg_log10p_combo = -np.log10(df_combo[pval_col].clip(lower=1e-300))
        combo_gene_keys = df_combo['_overlay_gene_key'].astype(str)
        ns_combo_mask = (
            (df_combo[pval_col] >= pvalue_threshold)
            | (df_combo['log2fc'].abs() <= log2fc_threshold)
        )
        if ns_combo_mask.sum() > 0:
            ax.scatter(
                df_combo.loc[ns_combo_mask, 'log2fc'],
                neg_log10p_combo[ns_combo_mask],
                c='#CCCCCC', alpha=0.3, s=15, edgecolors='none'
            )
        fully_sig_combo_mask = (
            ~ns_combo_mask & combo_gene_keys.isin(fully_significant_genes)
        )
        if fully_sig_combo_mask.sum() > 0:
            ax.scatter(
                df_combo.loc[fully_sig_combo_mask, 'log2fc'],
                neg_log10p_combo[fully_sig_combo_mask],
                c=combo_color, alpha=0.7, s=25, edgecolors='none', zorder=5
            )

        partial_sig_mask = ~ns_combo_mask & ~fully_sig_combo_mask
        partial_up_mask = partial_sig_mask & (
            df_combo['log2fc'] > log2fc_threshold
        )
        partial_down_mask = partial_sig_mask & (
            df_combo['log2fc'] < -log2fc_threshold
        )
        if partial_up_mask.sum() > 0:
            ax.scatter(
                df_combo.loc[partial_up_mask, 'log2fc'],
                neg_log10p_combo[partial_up_mask],
                c=group_colors[coordinate_group_idx % len(group_colors)],
                alpha=0.6, s=20, edgecolors='none', zorder=4,
            )
        if partial_down_mask.sum() > 0:
            ax.scatter(
                df_combo.loc[partial_down_mask, 'log2fc'],
                neg_log10p_combo[partial_down_mask],
                c=down_colors[coordinate_group_idx % len(down_colors)],
                alpha=0.6, s=20, edgecolors='none', zorder=4,
            )
        
        if fully_significant_genes:
            combo_tags = [group_tags[idx] for idx in sorted(combo)]
            legend_label = 'Significant intersection: ' + ' ∩ '.join(combo_tags)
            legend_handles.append(mpatches.Patch(
                color=combo_color, label=legend_label
            ))

    # Resolve requested labels after all scatter layers are built. Specific
    # genes may be non-significant. Ranking can still come from a chosen group,
    # while shared-gene coordinates are deliberately resolved to the first
    # participating group so every biological identifier is drawn only once.
    label_points = set()
    normalized_method = str(plot_method or 'Default').strip()
    if normalized_method == 'Specific Genes Volcano':
        requested_keys = {
            str(gene).strip().casefold()
            for gene in (selected_genes or [])
            if str(gene).strip()
        }
        alias_names = {
            'gene_name', 'gene', 'gene_id', 'geneid', 'gene symbol',
            'gene_symbol', 'genesymbol', 'symbol', 'feature_name',
            'feature_id', 'protein', 'protein_name', 'metabolite',
            'metabolite_name',
        }
        for group_idx, df in enumerate(datasets):
            alias_columns = [
                col for col in df.columns
                if str(col).strip().lower() in alias_names
            ]
            for _, row in df.iterrows():
                aliases = {
                    str(row.get('_overlay_gene_label', '')).strip().casefold(),
                    str(row.get('_overlay_gene_key', '')).strip().casefold(),
                }
                aliases.update(
                    str(row.get(col, '')).strip().casefold()
                    for col in alias_columns
                )
                if aliases & requested_keys:
                    label_points.add((
                        str(row['_overlay_gene_key']).casefold(),
                        group_idx,
                    ))
    elif normalized_method == 'Top N Genes':
        normalized_scope = str(top_n_scope or 'each_group').strip().lower()
        if normalized_scope == 'intersection':
            selected_keys = _select_overlay_intersection_top_keys(
                datasets,
                pval_col=pval_col,
                pvalue_threshold=pvalue_threshold,
                log2fc_threshold=log2fc_threshold,
                top_n=top_n,
                regulation_type=regulation_type,
                rank_by=rank_by,
                both_top_mode=both_top_mode,
            )
            for gene_key in selected_keys:
                for group_idx in range(len(datasets)):
                    label_points.add((gene_key, group_idx))
        else:
            selected_group_indices = list(range(len(datasets)))
            if normalized_scope.startswith('group:'):
                try:
                    selected_idx = int(normalized_scope.split(':', 1)[1])
                except (TypeError, ValueError):
                    selected_idx = -1
                selected_group_indices = (
                    [selected_idx] if 0 <= selected_idx < len(datasets) else []
                )
            for group_idx in selected_group_indices:
                df = datasets[group_idx]
                if pval_col not in df.columns or 'log2fc' not in df.columns:
                    continue
                significant = df[
                    (df[pval_col] < pvalue_threshold)
                    & (df['log2fc'].abs() > log2fc_threshold)
                ].copy()
                selected = _select_top_ranked_rows(
                    significant,
                    top_n=top_n,
                    regulation_type=regulation_type,
                    rank_by=rank_by,
                    both_top_mode=both_top_mode,
                )
                label_points.update(
                    (str(key).casefold(), group_idx)
                    for key in selected['_overlay_gene_key']
                )

    annotation_records = []
    if label_points:
        annotation_targets = {}
        for gene_key, source_group_idx in label_points:
            membership = gene_membership.get(
                gene_key, frozenset([source_group_idx])
            )
            coordinate_group_idx = (
                min(membership) if len(membership) > 1 else source_group_idx
            )
            annotation_targets.setdefault(
                (gene_key, coordinate_group_idx), set()
            ).add(source_group_idx)
        specific_mode = normalized_method == 'Specific Genes Volcano'
        for (gene_key, group_idx), source_group_indices in sorted(
                annotation_targets.items()):
            point = plotted_gene_points.get((gene_key, group_idx))
            if point is None:
                continue
            display_label = point['label']
            if point['x'] > log2fc_threshold:
                outline_color = group_colors[group_idx % len(group_colors)]
            elif point['x'] < -log2fc_threshold:
                outline_color = down_colors[group_idx % len(down_colors)]
            else:
                outline_color = '#555555'
            ax.scatter(
                [point['x']], [point['y']], s=highlight_point_size,
                facecolors='none', edgecolors=outline_color, linewidths=1.2,
                zorder=7,
            )
            annotation = ax.annotate(
                display_label,
                xy=(point['x'], point['y']),
                xytext=(5, 5), textcoords='offset points',
                fontsize=gene_label_fontsize,
                fontweight='bold' if specific_mode else 'normal',
                bbox=dict(
                    boxstyle='round,pad=0.3',
                    facecolor='yellow' if specific_mode else 'white',
                    edgecolor=outline_color,
                    alpha=0.7,
                ),
                zorder=8,
            )
            annotation_records.append({
                'gene': point['label'],
                'group': labels[group_idx],
                'group_idx': group_idx,
                'source_group_indices': sorted(source_group_indices),
                'x': point['x'],
                'y': point['y'],
                'text': annotation.get_text(),
            })
    
    # Not significant 图例
    legend_handles.append(mpatches.Patch(color='#CCCCCC', label='Not Significant'))
    
    # 添加阈值线
    ax.axhline(y=-np.log10(pvalue_threshold), color='gray', 
              linestyle='--', linewidth=0.8, alpha=0.5)
    ax.axvline(x=log2fc_threshold, color='gray',
              linestyle='--', linewidth=0.8, alpha=0.5)
    ax.axvline(x=-log2fc_threshold, color='gray',
              linestyle='--', linewidth=0.8, alpha=0.5)
    
    # 设置标签和标题
    ax.set_xlabel('log2(Fold Change)', fontsize=11)
    significance_label = 'raw p-value' if pval_col == 'pvalue' else 'adjusted p-value'
    ax.set_ylabel(f'-log10({significance_label})', fontsize=11)
    plot_title = 'Multi-Group Volcano Plot'
    normalized_scope = str(top_n_scope or 'each_group').strip().lower()
    if normalized_method == 'Top N Genes':
        if normalized_scope == 'intersection':
            plot_title += f' - Top {top_n} Significant Intersection'
        elif normalized_scope.startswith('group:'):
            try:
                title_group_idx = int(normalized_scope.split(':', 1)[1])
            except (TypeError, ValueError):
                title_group_idx = -1
            if 0 <= title_group_idx < len(labels):
                plot_title += f' - Top {top_n} ({labels[title_group_idx]})'
        else:
            plot_title += f' - Top {top_n} per Group'
    elif normalized_method == 'Specific Genes Volcano':
        plot_title += ' - Specific Genes'
    ax.set_title(plot_title, fontsize=13, fontweight='bold')
    
    # 图例
    ax.legend(handles=legend_handles, loc='upper right', fontsize=9, framealpha=0.9)
    legend = ax.get_legend()
    if legend:
        legend.set_draggable(True)

    fig._multi_group_volcano_annotations = annotation_records
    fig._multi_group_volcano_top_n_scope = str(top_n_scope or 'each_group')
    fig._multi_group_volcano_coordinate_policy = 'first_group'
    fig._multi_group_volcano_group_labels = list(labels)
    fig._multi_group_volcano_significant_intersection_keys = set(
        significant_intersection_keys
    )
    fig._multi_group_volcano_partial_significant_points = set(
        partial_significant_points
    )
    
    fig.tight_layout(pad=1.5)
    return fig


def create_facet(plot_func, datasets, ncols=3, titles=None,
                 share_x=True, share_y=True, figsize=None, **kwargs):
    """
    分面模式：同类型小图重复排列，每组一个，共享坐标轴
    
    Parameters
    ----------
    plot_func : callable
        绘图函数，必须支持 ax 参数
    datasets : list of dict
        每个元素是传给 plot_func 的参数字典
    ncols : int
        每行显示多少列
    titles : list of str, optional
        每个分面的标题
    share_x : bool
        是否共享 x 轴
    share_y : bool
        是否共享 y 轴
    figsize : tuple, optional
        整体图形大小
    **kwargs :
        传递给每个 plot_func 的公共参数
    
    Returns
    -------
    matplotlib.figure.Figure
    """
    import math
    
    n = len(datasets)
    if n == 0:
        return None
    
    rows = math.ceil(n / ncols)
    
    if figsize is None:
        figsize = (4 * ncols, 3.5 * rows)
    
    fig, axes = plt.subplots(rows, ncols, figsize=figsize, squeeze=False,
                             sharex=share_x, sharey=share_y)
    
    for i, dataset_params in enumerate(datasets):
        row_idx = i // ncols
        col_idx = i % ncols
        ax = axes[row_idx][col_idx]
        
        params = {**kwargs, **dataset_params, 'ax': ax}
        try:
            plot_func(**params)
        except Exception as e:
            ax.text(0.5, 0.5, f'Error: {str(e)[:50]}',
                   ha='center', va='center', transform=ax.transAxes, fontsize=8)
        
        if titles and i < len(titles):
            ax.set_title(titles[i], fontsize=10, fontweight='bold')
    
    # 隐藏多余子图
    for i in range(n, rows * ncols):
        row_idx = i // ncols
        col_idx = i % ncols
        axes[row_idx][col_idx].set_visible(False)
    
    fig.tight_layout(pad=1.5)
    return fig


def _scale_panel_rect(relative_rect, panel_rect):
    rel_left, rel_bottom, rel_width, rel_height = relative_rect
    panel_left, panel_bottom, panel_width, panel_height = panel_rect
    return (
        panel_left + rel_left * panel_width,
        panel_bottom + rel_bottom * panel_height,
        rel_width * panel_width,
        rel_height * panel_height,
    )


def _scale_panel_point(relative_point, panel_rect):
    rel_x, rel_y = relative_point
    panel_left, panel_bottom, panel_width, panel_height = panel_rect
    return panel_left + rel_x * panel_width, panel_bottom + rel_y * panel_height


def _fit_composer_content_rect(target_fig, panel_rect, source_aspect):
    """Fit a source figure into a panel using one uniform physical scale."""
    try:
        source_aspect = float(source_aspect)
        fig_width, fig_height = (float(value) for value in target_fig.get_size_inches())
        left, bottom, width, height = (float(value) for value in panel_rect)
    except Exception:
        return tuple(panel_rect)
    if source_aspect <= 0 or fig_width <= 0 or fig_height <= 0 or width <= 0 or height <= 0:
        return tuple(panel_rect)

    panel_aspect = (width * fig_width) / (height * fig_height)
    if panel_aspect > source_aspect:
        fitted_width = height * fig_height * source_aspect / fig_width
        return (left + (width - fitted_width) / 2.0, bottom, fitted_width, height)
    fitted_height = width * fig_width / source_aspect / fig_height
    return (left, bottom + (height - fitted_height) / 2.0, width, fitted_height)


def _composer_source_aspect(source_fig):
    try:
        width, height = (float(value) for value in source_fig.get_size_inches())
        if width > 0 and height > 0:
            return width / height
    except Exception:
        pass
    return 1.0


def _reparent_composer_axis(source_ax, target_fig, source_fig=None):
    """Move an Axes to *target_fig* without retaining source-canvas transforms.

    Matplotlib does not officially support moving an existing Axes between
    figures.  Assigning ``ax.figure`` is enough for ``Figure.add_axes`` to
    accept the Axes, but its display bbox still points at the old figure's
    ``transSubfigure``.  The normalized position then looks correct while the
    artists are rendered in the old canvas' pixel coordinate system (usually
    below or outside their composer panel).

    Preserve the Axes' existing transform graph, because all of its artists
    already reference it, and retarget the root display bbox to the composer
    figure.  Artist figure references are updated as well for DPI-dependent
    drawing code and interactive editing.
    """
    if source_fig is None:
        source_fig = source_ax.get_figure()
    if source_fig is None:
        try:
            source_fig = next(
                artist.figure for artist in source_ax.findobj()
                if artist is not source_ax and getattr(artist, 'figure', None) is not None
            )
        except Exception:
            source_fig = None
    target_transform = getattr(target_fig, 'transSubfigure', target_fig.transFigure)

    bbox = getattr(source_ax, 'bbox', None)
    if bbox is not None and hasattr(bbox, '_bbox') and hasattr(bbox, '_transform'):
        try:
            bbox._transform = target_transform
            bbox.set_children(bbox._bbox, target_transform)
            bbox.invalidate()
        except Exception:
            pass

    try:
        source_ax.set_axes_locator(None)
    except Exception:
        pass

    source_ax.figure = target_fig
    try:
        artists = source_ax.findobj()
    except Exception:
        artists = source_ax.get_children()
    for artist in artists:
        if artist is source_ax:
            continue
        try:
            if getattr(artist, 'figure', None) is source_fig:
                artist.figure = target_fig
        except Exception:
            pass


def _text_linespacing(text_obj):
    getter = getattr(text_obj, 'get_linespacing', None)
    if callable(getter):
        try:
            return getter()
        except Exception:
            pass
    return getattr(text_obj, '_linespacing', 1.2)


def _pdf_component_panel_scale(fig, panel_rect, source_ax):
    try:
        fig_width, fig_height = fig.get_size_inches()
        x0, x1 = source_ax.get_xlim()
        y0, y1 = source_ax.get_ylim()
        x_range = abs(float(x1) - float(x0))
        y_range = abs(float(y1) - float(y0))
        if x_range <= 0 or y_range <= 0:
            return 1.0
        panel_width_points = float(fig_width) * 72.0 * abs(float(panel_rect[2]))
        panel_height_points = float(fig_height) * 72.0 * abs(float(panel_rect[3]))
        if panel_width_points <= 0 or panel_height_points <= 0:
            return 1.0
        return max(min(panel_width_points / x_range, panel_height_points / y_range), 0.01)
    except Exception:
        return 1.0


def _update_pdf_component_artist_sizes(fig, ax, panel_rect):
    if not getattr(ax, '_vis_pdf_component_axis', False):
        return
    scale = _pdf_component_panel_scale(fig, panel_rect, ax)
    ax._vis_pdf_component_scale = scale
    for text in getattr(ax, 'texts', []):
        if not getattr(text, '_vis_pdf_component', False):
            continue
        base_size = getattr(text, '_vis_pdf_base_fontsize', None)
        if base_size is None:
            base_size = text.get_fontsize() / max(getattr(ax, '_vis_pdf_component_previous_scale', 1.0), 0.01)
            text._vis_pdf_base_fontsize = base_size
        text.set_fontsize(max(float(base_size) * scale, 1.0))
    for patch in getattr(ax, 'patches', []):
        if not getattr(patch, '_vis_pdf_component', False):
            continue
        base_width = getattr(patch, '_vis_pdf_base_linewidth', None)
        if base_width is None:
            base_width = patch.get_linewidth() / max(getattr(ax, '_vis_pdf_component_previous_scale', 1.0), 0.01)
            patch._vis_pdf_base_linewidth = base_width
        patch.set_linewidth(max(float(base_width) * scale, 0.05))
    ax._vis_pdf_component_previous_scale = scale


def _copy_figure_text_to_panel(target_fig, source_text, panel_rect, panel_index):
    rel_pos = source_text.get_position()
    x, y = _scale_panel_point(rel_pos, panel_rect)
    text_kwargs = {
        'fontsize': source_text.get_fontsize(),
        'fontweight': source_text.get_fontweight(),
        'fontstyle': source_text.get_fontstyle(),
        'fontfamily': source_text.get_fontfamily(),
        'color': source_text.get_color(),
        'alpha': source_text.get_alpha(),
        'ha': source_text.get_ha(),
        'va': source_text.get_va(),
        'rotation': source_text.get_rotation(),
        'linespacing': _text_linespacing(source_text),
    }
    text_obj = target_fig.text(x, y, source_text.get_text(), **text_kwargs)
    text_obj._vis_composer_source_index = panel_index
    text_obj._vis_composer_relative_pos = rel_pos
    return text_obj


def _legend_handle_list(legend):
    handles = getattr(legend, 'legend_handles', None)
    if handles is None:
        handles = getattr(legend, 'legendHandles', None)
    return list(handles or [])


def _legend_ncols(legend):
    return int(getattr(legend, '_ncols', getattr(legend, '_ncol', 1)) or 1)


def _mark_composer_legend(legend, panel_index):
    if legend is None:
        return
    try:
        legend._vis_composer_source_index = panel_index
        legend.set_in_layout(False)
        legend.set_draggable(True)
    except Exception:
        pass


def _copy_figure_legend_to_panel(target_fig, source_fig, source_legend, panel_rect, panel_index):
    handles = _legend_handle_list(source_legend)
    labels = [text.get_text() for text in source_legend.get_texts()]
    if not handles or not labels:
        return None, None
    try:
        source_bbox = source_legend.get_bbox_to_anchor().transformed(source_fig.transFigure.inverted()).bounds
    except Exception:
        source_bbox = (0.72, 0.84, 0.2, 0.12)
    target_bbox = _scale_panel_rect(source_bbox, panel_rect)
    text_sizes = [text.get_fontsize() for text in source_legend.get_texts()]
    fontsize = text_sizes[0] if text_sizes else 10
    title_obj = source_legend.get_title()
    title_text = title_obj.get_text() if title_obj is not None else ''
    title_fontsize = title_obj.get_fontsize() if title_obj is not None and title_text else None
    try:
        legend = target_fig.legend(
            handles,
            labels,
            loc=getattr(source_legend, '_loc', 'best'),
            bbox_to_anchor=target_bbox,
            bbox_transform=target_fig.transFigure,
            ncol=_legend_ncols(source_legend),
            fontsize=fontsize,
            title=title_text or None,
            title_fontsize=title_fontsize,
            frameon=source_legend.get_frame_on(),
            fancybox=getattr(source_legend, 'get_fancybox', lambda: False)(),
            shadow=getattr(source_legend, 'shadow', False),
            borderpad=getattr(source_legend, 'borderpad', None),
            labelspacing=getattr(source_legend, 'labelspacing', None),
            handlelength=getattr(source_legend, 'handlelength', None),
            handletextpad=getattr(source_legend, 'handletextpad', None),
            borderaxespad=getattr(source_legend, 'borderaxespad', None),
            columnspacing=getattr(source_legend, 'columnspacing', None),
        )
    except TypeError:
        legend = target_fig.legend(
            handles,
            labels,
            loc=getattr(source_legend, '_loc', 'best'),
            bbox_to_anchor=target_bbox,
            bbox_transform=target_fig.transFigure,
            ncol=_legend_ncols(source_legend),
            fontsize=fontsize,
            title=title_text or None,
            title_fontsize=title_fontsize,
            frameon=source_legend.get_frame_on(),
        )
    try:
        source_frame = source_legend.get_frame()
        frame = legend.get_frame()
        frame.set_alpha(source_frame.get_alpha())
        frame.set_facecolor(source_frame.get_facecolor())
        frame.set_edgecolor(source_frame.get_edgecolor())
        frame.set_linewidth(source_frame.get_linewidth())
    except Exception:
        pass
    try:
        legend.set_visible(source_legend.get_visible())
        legend.set_in_layout(False)
        legend.set_draggable(True)
    except Exception:
        pass
    _mark_composer_legend(legend, panel_index)
    legend._vis_composer_relative_bbox = source_bbox
    return legend, source_bbox


def _add_composer_panel_background(ax, color='white'):
    from matplotlib.patches import Rectangle

    background = Rectangle(
        (0, 0), 1, 1,
        transform=ax.transAxes,
        facecolor=color,
        edgecolor='none',
        linewidth=0,
        zorder=-1000,
        clip_on=False,
    )
    background._vis_composer_panel_background = True
    ax.add_patch(background)
    return background


def _add_composer_panel_background_axis(target_fig, panel_rect, panel_index, color='white'):
    bg_ax = target_fig.add_axes(panel_rect, zorder=-900)
    bg_ax.patch.set_visible(True)
    bg_ax.patch.set_facecolor(color)
    bg_ax.patch.set_alpha(1.0)
    bg_ax.set_xticks([])
    bg_ax.set_yticks([])
    for spine in bg_ax.spines.values():
        spine.set_visible(False)
    bg_ax.set_in_layout(False)
    bg_ax._vis_composer_source_index = panel_index
    bg_ax._vis_composer_relative_rect = (0.0, 0.0, 1.0, 1.0)
    bg_ax._vis_composer_panel_background_axis = True
    return bg_ax


def _copy_pdf_component_axis_to_panel(target_fig, source_ax, panel_rect, panel_index):
    from matplotlib.patches import PathPatch

    new_ax = target_fig.add_axes(panel_rect)
    new_ax.set_xlim(source_ax.get_xlim())
    new_ax.set_ylim(source_ax.get_ylim())
    try:
        new_ax.set_aspect(source_ax.get_aspect(), adjustable='box')
    except Exception:
        new_ax.set_aspect('equal', adjustable='box')
    new_ax.set_anchor('C')
    new_ax.axis('off')
    new_ax.patch.set_visible(True)
    new_ax.patch.set_facecolor('white')
    new_ax.patch.set_alpha(1.0)
    _add_composer_panel_background(new_ax, 'white')
    new_ax.set_in_layout(False)
    new_ax._vis_composer_source_index = panel_index
    new_ax._vis_composer_relative_rect = tuple(source_ax.get_position().bounds)
    new_ax._vis_pdf_component_axis = True
    panel_scale = _pdf_component_panel_scale(target_fig, panel_rect, source_ax)
    new_ax._vis_pdf_component_scale = panel_scale
    new_ax._vis_pdf_component_previous_scale = panel_scale
    pending_linked_images = []
    copied_text_by_proxy_id = {}

    for image in getattr(source_ax, 'images', []):
        if not (getattr(image, '_vis_pdf_component', False) or getattr(image, '_vis_pdf_background_image', False)):
            continue
        try:
            copied = new_ax.imshow(
                image.get_array(),
                extent=image.get_extent(),
                origin=image.origin,
                interpolation=image.get_interpolation(),
                zorder=image.get_zorder(),
                clip_on=True,
            )
            if getattr(image, '_vis_pdf_background_image', False):
                copied._vis_pdf_background_image = True
            else:
                copied._vis_pdf_component = True
                if getattr(image, '_vis_pdf_raster_component', False):
                    copied._vis_pdf_raster_component = True
                if getattr(image, '_vis_pdf_text_visual_component', False):
                    copied._vis_pdf_text_visual_component = True
                copied._vis_pdf_base_extent = tuple(getattr(image, '_vis_pdf_base_extent', copied.get_extent()))
                copied._vis_pdf_base_fontsize = getattr(image, '_vis_pdf_base_fontsize', None)
                copied._vis_pdf_current_fontsize = getattr(image, '_vis_pdf_current_fontsize', None)
                copied._vis_pdf_component_role = getattr(image, '_vis_pdf_component_role', None)
                copied._vis_pdf_text_lines = getattr(image, '_vis_pdf_text_lines', tuple())
                if getattr(image, '_vis_pdf_legend_component', False):
                    copied._vis_pdf_legend_component = True
                    copied._vis_legend_like = True
                    copied._vis_legend_title = getattr(image, '_vis_legend_title', 'Released Legend')
                proxy_ids = tuple(getattr(image, '_vis_pdf_linked_text_proxy_ids', tuple()) or tuple())
                if proxy_ids:
                    copied._vis_pdf_linked_text_proxy_ids = proxy_ids
                    pending_linked_images.append(copied)
                proxy_id = getattr(image, '_vis_pdf_linked_text_proxy_id', None)
                if proxy_id:
                    copied._vis_pdf_linked_text_proxy_id = proxy_id
                    if copied not in pending_linked_images:
                        pending_linked_images.append(copied)
        except Exception:
            pass

    for patch in getattr(source_ax, 'patches', []):
        if not getattr(patch, '_vis_pdf_component', False):
            continue
        try:
            facecolor = patch.get_facecolor()
            if facecolor is not None and len(facecolor) >= 4 and facecolor[3] == 0:
                facecolor = 'none'
            copied = PathPatch(
                patch.get_path(),
                transform=new_ax.transData,
                facecolor=facecolor,
                edgecolor=patch.get_edgecolor(),
                linewidth=max(patch.get_linewidth() * panel_scale, 0.05),
                joinstyle='round',
                capstyle='round',
                zorder=patch.get_zorder(),
                clip_on=True,
            )
            copied._vis_pdf_component = True
            copied._vis_pdf_base_linewidth = patch.get_linewidth()
            new_ax.add_patch(copied)
        except Exception:
            pass

    for text in getattr(source_ax, 'texts', []):
        if not getattr(text, '_vis_pdf_component', False):
            continue
        try:
            copied = new_ax.text(
                text.get_position()[0],
                text.get_position()[1],
                text.get_text(),
                fontsize=max(text.get_fontsize() * panel_scale, 1.0),
                fontweight=text.get_fontweight(),
                fontstyle=text.get_fontstyle(),
                fontfamily=text.get_fontfamily(),
                color=text.get_color(),
                alpha=text.get_alpha(),
                ha=text.get_ha(),
                va=text.get_va(),
                rotation=text.get_rotation(),
                linespacing=_text_linespacing(text),
                clip_on=True,
                zorder=text.get_zorder(),
            )
            copied._vis_pdf_component = True
            if getattr(text, '_vis_pdf_text_component', False):
                copied._vis_pdf_text_component = True
                if getattr(text, '_vis_pdf_text_proxy', False):
                    copied._vis_pdf_text_proxy = True
                    copied._vis_pdf_original_bbox = getattr(text, '_vis_pdf_original_bbox', None)
                    if getattr(text, '_vis_pdf_stable_overlay_proxy', False):
                        copied._vis_pdf_stable_overlay_proxy = True
                    proxy_id = getattr(text, '_vis_pdf_text_proxy_id', None)
                if proxy_id:
                    copied._vis_pdf_text_proxy_id = proxy_id
                    copied_text_by_proxy_id[proxy_id] = copied
            copied._vis_pdf_base_fontsize = text.get_fontsize()
        except Exception:
            pass

    for image in pending_linked_images:
        proxy_ids = list(getattr(image, '_vis_pdf_linked_text_proxy_ids', tuple()) or tuple())
        proxy_id = getattr(image, '_vis_pdf_linked_text_proxy_id', None)
        if proxy_id and proxy_id not in proxy_ids:
            proxy_ids.insert(0, proxy_id)
        proxies = [copied_text_by_proxy_id[pid] for pid in proxy_ids if pid in copied_text_by_proxy_id]
        if proxies:
            image._vis_pdf_linked_text_proxy = proxies[0]
            image._vis_pdf_linked_text_proxy_id = getattr(proxies[0], '_vis_pdf_text_proxy_id', None)
            image._vis_pdf_linked_text_proxies = tuple(proxies)
            image._vis_pdf_linked_text_proxy_ids = tuple(
                getattr(proxy, '_vis_pdf_text_proxy_id', '') for proxy in proxies
            )
            for proxy in proxies:
                proxy._vis_pdf_text_visual_artist = image

    new_ax._vis_pdf_component_patch_count = len([p for p in new_ax.patches if getattr(p, '_vis_pdf_component', False)])
    return new_ax


def _add_figure_to_panel(target_fig, source_fig, panel_rect, panel_index):
    child_axes = []
    child_texts = []
    child_legends = []
    source_aspect = _composer_source_aspect(source_fig)
    content_rect = _fit_composer_content_rect(target_fig, panel_rect, source_aspect)
    child_axes.append((_add_composer_panel_background_axis(target_fig, panel_rect, panel_index), (0.0, 0.0, 1.0, 1.0)))

    for source_ax in list(source_fig.get_axes()):
        rel_rect = tuple(source_ax.get_position().bounds)
        new_rect = _scale_panel_rect(rel_rect, content_rect)
        if getattr(source_fig, '_vis_pdf_component_source', None):
            new_ax = _copy_pdf_component_axis_to_panel(target_fig, source_ax, new_rect, panel_index)
            child_axes.append((new_ax, rel_rect))
            continue
        original_fig = source_ax.get_figure()
        try:
            source_ax.remove()
        except Exception:
            pass
        _reparent_composer_axis(source_ax, target_fig, source_fig=original_fig)
        target_fig.add_axes(source_ax)
        source_ax.set_position(new_rect)
        try:
            facecolor = source_ax.get_facecolor()
            if facecolor is None or len(facecolor) < 4 or facecolor[3] == 0:
                facecolor = 'white'
            source_ax.patch.set_visible(True)
            source_ax.patch.set_facecolor(facecolor)
            source_ax.patch.set_alpha(1.0)
            _add_composer_panel_background(source_ax, facecolor)
        except Exception:
            pass
        source_ax.set_in_layout(False)
        source_ax._vis_composer_source_index = panel_index
        source_ax._vis_composer_relative_rect = rel_rect
        try:
            from matplotlib.legend import Legend
            _mark_composer_legend(source_ax.get_legend(), panel_index)
            for artist in source_ax.get_children():
                if isinstance(artist, Legend):
                    _mark_composer_legend(artist, panel_index)
        except Exception:
            pass
        try:
            from matplotlib.text import Text
            from matplotlib.image import AxesImage
            from matplotlib.patches import Patch
            for artist in source_ax.get_children():
                if not getattr(artist, '_vis_pdf_component', False):
                    continue
                if isinstance(artist, (Text, AxesImage, Patch)):
                    artist.set_transform(source_ax.transData)
        except Exception:
            pass
        child_axes.append((source_ax, rel_rect))

    for source_text in list(getattr(source_fig, 'texts', [])):
        if not source_text.get_text():
            continue
        try:
            child_texts.append((_copy_figure_text_to_panel(target_fig, source_text, content_rect, panel_index),
                                source_text.get_position()))
        except Exception:
            pass

    for source_legend in list(getattr(source_fig, 'legends', [])):
        try:
            copied_legend, rel_bbox = _copy_figure_legend_to_panel(target_fig, source_fig, source_legend, content_rect, panel_index)
            if copied_legend is not None and rel_bbox is not None:
                child_legends.append((copied_legend, rel_bbox))
        except Exception:
            pass

    return {
        'axes': child_axes,
        'texts': child_texts,
        'legends': child_legends,
        'source_aspect': source_aspect,
    }


def update_composer_panel_children(fig, panel_index, panel_rect):
    """Move editable source-figure children when their composer panel moves."""
    children_by_panel = getattr(fig, '_vis_composer_panel_children', {})
    children = children_by_panel.get(panel_index)
    if not children:
        return
    content_rect = _fit_composer_content_rect(
        fig,
        panel_rect,
        children.get('source_aspect', 1.0),
    )
    for ax, rel_rect in children.get('axes', []):
        try:
            base_rect = panel_rect if getattr(ax, '_vis_composer_panel_background_axis', False) else content_rect
            child_rect = _scale_panel_rect(rel_rect, base_rect)
            ax.set_position(child_rect)
            _update_pdf_component_artist_sizes(fig, ax, child_rect)
        except Exception:
            pass
    for text_obj, rel_pos in children.get('texts', []):
        try:
            text_obj.set_position(_scale_panel_point(rel_pos, content_rect))
        except Exception:
            pass
    for legend, rel_bbox in children.get('legends', []):
        try:
            legend.set_bbox_to_anchor(_scale_panel_rect(rel_bbox, content_rect), transform=fig.transFigure)
        except Exception:
            pass


def _pdf_color_to_mpl(color, default=None):
    if color is None:
        return default
    try:
        if isinstance(color, (int, np.integer)):
            r = ((int(color) >> 16) & 255) / 255.0
            g = ((int(color) >> 8) & 255) / 255.0
            b = (int(color) & 255) / 255.0
            return (r, g, b)
        values = tuple(float(v) for v in color)
        if len(values) >= 3:
            return values[:3]
        if len(values) == 1:
            return (values[0], values[0], values[0])
    except Exception:
        pass
    return default


def _pdf_point_xy(point):
    if hasattr(point, 'x') and hasattr(point, 'y'):
        return float(point.x), float(point.y)
    return float(point[0]), float(point[1])


def _pdf_rect_xy(rect):
    if hasattr(rect, 'x0'):
        return float(rect.x0), float(rect.y0), float(rect.x1), float(rect.y1)
    return float(rect[0]), float(rect[1]), float(rect[2]), float(rect[3])


def _pdf_add_drawing_path(ax, drawing):
    from matplotlib.path import Path
    from matplotlib.patches import PathPatch

    vertices = []
    codes = []
    current = None

    def move_to(point):
        nonlocal current
        xy = _pdf_point_xy(point)
        vertices.append(xy)
        codes.append(Path.MOVETO)
        current = xy

    def line_to(point):
        nonlocal current
        xy = _pdf_point_xy(point)
        vertices.append(xy)
        codes.append(Path.LINETO)
        current = xy

    for item in drawing.get('items', []):
        if not item:
            continue
        op = item[0]
        try:
            if op == 'l':
                p1, p2 = item[1], item[2]
                if current != _pdf_point_xy(p1):
                    move_to(p1)
                line_to(p2)
            elif op == 'c':
                p1, p2, p3, p4 = item[1], item[2], item[3], item[4]
                if current != _pdf_point_xy(p1):
                    move_to(p1)
                vertices.extend([_pdf_point_xy(p2), _pdf_point_xy(p3), _pdf_point_xy(p4)])
                codes.extend([Path.CURVE4, Path.CURVE4, Path.CURVE4])
                current = _pdf_point_xy(p4)
            elif op == 're':
                x0, y0, x1, y1 = _pdf_rect_xy(item[1])
                vertices.extend([(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)])
                codes.extend([Path.MOVETO, Path.LINETO, Path.LINETO, Path.LINETO, Path.CLOSEPOLY])
                current = (x0, y0)
            elif op == 'qu':
                quad = item[1]
                points = []
                for attr in ('ul', 'ur', 'lr', 'll'):
                    if hasattr(quad, attr):
                        points.append(_pdf_point_xy(getattr(quad, attr)))
                if len(points) == 4:
                    vertices.extend([points[0], points[1], points[2], points[3], points[0]])
                    codes.extend([Path.MOVETO, Path.LINETO, Path.LINETO, Path.LINETO, Path.CLOSEPOLY])
                    current = points[0]
        except Exception:
            continue

    if not vertices:
        return None

    if drawing.get('closePath') and codes[-1] != Path.CLOSEPOLY:
        vertices.append(vertices[0])
        codes.append(Path.CLOSEPOLY)

    stroke = _pdf_color_to_mpl(drawing.get('color'), default='none')
    fill = _pdf_color_to_mpl(drawing.get('fill'), default='none')
    if (
        (stroke is None or stroke == 'none')
        and isinstance(fill, tuple)
        and len(fill) >= 3
        and all(channel >= 0.98 for channel in fill[:3])
    ):
        return None
    linewidth = drawing.get('width', 1.0)
    try:
        linewidth = max(float(linewidth), 0.0)
    except Exception:
        linewidth = 1.0

    patch = PathPatch(
        Path(vertices, codes),
        transform=ax.transData,
        facecolor=fill if fill is not None else 'none',
        edgecolor=stroke if stroke is not None else 'none',
        linewidth=linewidth,
        alpha=drawing.get('stroke_opacity', drawing.get('fill_opacity', 1.0)),
        joinstyle='round',
        capstyle='round',
    )
    patch._vis_pdf_component = True
    ax.add_patch(patch)
    return patch


def _pdf_expand_bounds(bounds, candidate):
    if candidate is None:
        return bounds
    x0, y0, x1, y1 = candidate
    if x1 < x0:
        x0, x1 = x1, x0
    if y1 < y0:
        y0, y1 = y1, y0
    if bounds is None:
        return [x0, y0, x1, y1]
    bounds[0] = min(bounds[0], x0)
    bounds[1] = min(bounds[1], y0)
    bounds[2] = max(bounds[2], x1)
    bounds[3] = max(bounds[3], y1)
    return bounds


def _pdf_patch_bounds(patch):
    try:
        vertices = patch.get_path().vertices
        if vertices is None or len(vertices) == 0:
            return None
        return float(np.min(vertices[:, 0])), float(np.min(vertices[:, 1])), float(np.max(vertices[:, 0])), float(np.max(vertices[:, 1]))
    except Exception:
        return None


def _apply_pdf_component_content_view(ax, bounds, page_width, page_height):
    if not bounds:
        ax.set_xlim(0, page_width)
        ax.set_ylim(page_height, 0)
        return
    x0, y0, x1, y1 = bounds
    if x1 <= x0 or y1 <= y0:
        ax.set_xlim(0, page_width)
        ax.set_ylim(page_height, 0)
        return

    pad_x = max((x1 - x0) * 0.025, page_width * 0.006, 2.0)
    pad_y = max((y1 - y0) * 0.025, page_height * 0.006, 2.0)
    left = max(0.0, x0 - pad_x)
    right = min(page_width, x1 + pad_x)
    top = max(0.0, y0 - pad_y)
    bottom = min(page_height, y1 + pad_y)
    ax.set_xlim(left, right)
    ax.set_ylim(bottom, top)


def _pdf_page_text_spans(page):
    import math

    spans = []
    text_dict = page.get_text('dict')
    for block in text_dict.get('blocks', []):
        if block.get('type') != 0:
            continue
        for line in block.get('lines', []):
            direction = line.get('dir', (1, 0))
            try:
                rotation = math.degrees(math.atan2(float(direction[1]), float(direction[0])))
            except Exception:
                rotation = 0
            line_spans = []
            for span in line.get('spans', []):
                text = span.get('text', '')
                if not text:
                    continue
                try:
                    x0, y0, x1, y1 = _pdf_rect_xy(span.get('bbox'))
                    line_spans.append({
                        'text': text,
                        'bbox': (x0, y0, x1, y1),
                        'rotation': rotation,
                        'fontsize': float(span.get('size', 10)),
                        'color': _pdf_color_to_mpl(span.get('color'), default='#222222'),
                    })
                except Exception:
                    continue
            if not line_spans:
                continue
            text = ''.join(span.get('text', '') for span in line_spans).strip()
            if not text:
                continue
            x0 = min(span['bbox'][0] for span in line_spans)
            y0 = min(span['bbox'][1] for span in line_spans)
            x1 = max(span['bbox'][2] for span in line_spans)
            y1 = max(span['bbox'][3] for span in line_spans)
            spans.append({
                'text': text,
                'bbox': (x0, y0, x1, y1),
                'rotation': rotation,
                'fontsize': max(span.get('fontsize', 10) for span in line_spans),
                'color': next((span.get('color') for span in line_spans if span.get('color')), '#222222'),
                'spans': line_spans,
            })
    return spans


def _pdf_needs_hybrid_import(drawings, text_spans, max_path_components):
    reasons = []
    if max_path_components is not None and len(drawings) > int(max_path_components):
        reasons.append('many_paths')
    if text_spans:
        sizes = [span.get('fontsize', 10) for span in text_spans]
        rotated_small = [
            span for span in text_spans
            if abs(span.get('rotation', 0)) > 5 and span.get('fontsize', 10) < 7.5
        ]
        if len(rotated_small) >= 40:
            reasons.append('dense_rotated_small_text')
        if len(text_spans) >= 120 and float(np.median(sizes)) < 7.5:
            reasons.append('dense_small_text')
    return reasons


def _pdf_hybrid_text_candidates(text_spans, reasons):
    if not reasons:
        return list(text_spans)
    if 'dense_rotated_small_text' in reasons or 'dense_small_text' in reasons:
        return [
            span for span in text_spans
            if span.get('fontsize', 10) >= 7.5 or abs(span.get('rotation', 0)) <= 3
        ]
    return [span for span in text_spans if span.get('fontsize', 10) >= 5.5]


def _pdf_clip_rect(rect, page_width, page_height, pad=0.0):
    x0, y0, x1, y1 = _pdf_rect_xy(rect)
    if x1 < x0:
        x0, x1 = x1, x0
    if y1 < y0:
        y0, y1 = y1, y0
    x0 = max(0.0, x0 - pad)
    y0 = max(0.0, y0 - pad)
    x1 = min(page_width, x1 + pad)
    y1 = min(page_height, y1 + pad)
    if x1 <= x0 or y1 <= y0:
        return None
    return (x0, y0, x1, y1)


def _pdf_rects_touch(a, b, gap=1.5):
    return not (
        a[2] + gap < b[0]
        or b[2] + gap < a[0]
        or a[3] + gap < b[1]
        or b[3] + gap < a[1]
    )


def _pdf_union_rect(a, b):
    return (min(a[0], b[0]), min(a[1], b[1]), max(a[2], b[2]), max(a[3], b[3]))


def _pdf_rect_area(rect):
    if rect is None:
        return 0.0
    return max(float(rect[2]) - float(rect[0]), 0.0) * max(float(rect[3]) - float(rect[1]), 0.0)


def _pdf_rect_intersection(a, b):
    if a is None or b is None:
        return None
    x0 = max(float(a[0]), float(b[0]))
    y0 = max(float(a[1]), float(b[1]))
    x1 = min(float(a[2]), float(b[2]))
    y1 = min(float(a[3]), float(b[3]))
    if x1 <= x0 or y1 <= y0:
        return None
    return (x0, y0, x1, y1)


def _pdf_rect_mostly_overlaps(rect, others, fraction=0.50):
    area = _pdf_rect_area(rect)
    if area <= 0:
        return False
    for other in others or []:
        overlap = _pdf_rect_area(_pdf_rect_intersection(rect, other))
        if overlap / area >= fraction:
            return True
    return False


def _pdf_cluster_rects(rects, page_width, page_height, gap=1.5, max_components=80):
    clusters = []
    for rect in rects:
        if rect is None:
            continue
        current = rect
        merged = True
        while merged:
            merged = False
            remaining = []
            for cluster in clusters:
                if _pdf_rects_touch(current, cluster, gap=gap):
                    current = _pdf_union_rect(current, cluster)
                    merged = True
                else:
                    remaining.append(cluster)
            clusters = remaining
        clusters.append(current)

    if not clusters:
        return [(0, 0, page_width, page_height)]

    clusters = sorted(clusters, key=lambda r: (r[2] - r[0]) * (r[3] - r[1]), reverse=True)
    while len(clusters) > max_components:
        smallest = clusters.pop()
        best_index = min(
            range(len(clusters)),
            key=lambda i: abs((clusters[i][0] + clusters[i][2]) / 2 - (smallest[0] + smallest[2]) / 2)
            + abs((clusters[i][1] + clusters[i][3]) / 2 - (smallest[1] + smallest[3]) / 2),
        )
        clusters[best_index] = _pdf_union_rect(clusters[best_index], smallest)
    return clusters


def _pdf_raster_component_rects(page, drawings, text_spans, page_width, page_height,
                                gap=6.0, max_components=90, exclude_rects=None):
    rects = []
    page_area = max(page_width * page_height, 1.0)
    for drawing in drawings:
        rect = drawing.get('rect')
        if rect is None:
            continue
        clipped = _pdf_clip_rect(rect, page_width, page_height, pad=2.0)
        if clipped:
            rect_area = _pdf_rect_area(clipped)
            rect_width = clipped[2] - clipped[0]
            rect_height = clipped[3] - clipped[1]
            if rect_area > page_area * 0.88:
                continue
            if rect_width > page_width * 0.82 and rect_height > page_height * 0.70:
                continue
            if _pdf_rect_mostly_overlaps(clipped, exclude_rects, fraction=0.45):
                continue
            rects.append(clipped)
    text_dict = page.get_text('dict')
    for block in text_dict.get('blocks', []):
        if block.get('type') == 1 and block.get('bbox'):
            clipped = _pdf_clip_rect(block.get('bbox'), page_width, page_height, pad=2.0)
            if clipped:
                if _pdf_rect_mostly_overlaps(clipped, exclude_rects, fraction=0.45):
                    continue
                rects.append(clipped)
    for span in text_spans:
        clipped = _pdf_clip_rect(span['bbox'], page_width, page_height, pad=1.0)
        if clipped:
            if _pdf_rect_mostly_overlaps(clipped, exclude_rects, fraction=0.45):
                continue
            rects.append(clipped)
    return _pdf_cluster_rects(rects, page_width, page_height,
                              gap=gap, max_components=max_components)


def _pdf_render_page_image(page, fitz, text_spans_to_remove=None, zoom=2.0):
    from PIL import Image

    if text_spans_to_remove:
        try:
            for span in text_spans_to_remove:
                x0, y0, x1, y1 = span['bbox']
                rect = fitz.Rect(x0, y0, x1, y1)
                page.add_redact_annot(rect, fill=(1, 1, 1), cross_out=False)
            page.apply_redactions(
                images=getattr(fitz, 'PDF_REDACT_IMAGE_NONE', 0),
                graphics=getattr(fitz, 'PDF_REDACT_LINE_ART_NONE', 0),
                text=getattr(fitz, 'PDF_REDACT_TEXT_REMOVE', 0),
            )
        except Exception:
            pass
    pix = page.get_pixmap(matrix=fitz.Matrix(zoom, zoom), alpha=False)
    return Image.frombytes('RGB', [pix.width, pix.height], pix.samples)


def _pdf_render_clip_image(page, fitz, rect, zoom=3.0, alpha=True):
    from PIL import Image

    clip = fitz.Rect(rect[0], rect[1], rect[2], rect[3])
    pix = page.get_pixmap(matrix=fitz.Matrix(zoom, zoom), clip=clip, alpha=bool(alpha))
    mode = 'RGBA' if alpha else 'RGB'
    return Image.frombytes(mode, [pix.width, pix.height], pix.samples)


def _rgba_visible_mask(arr, alpha_threshold=8, white_threshold=248):
    if arr is None or arr.ndim < 3 or arr.shape[2] < 3:
        return None, False
    if arr.shape[2] >= 4:
        alpha = arr[..., 3]
        alpha_mask = alpha > alpha_threshold
        if np.any(alpha_mask) and np.count_nonzero(alpha_mask) < alpha_mask.size * 0.995:
            return alpha_mask, True
    rgb = arr[..., :3].astype(np.int16, copy=False)
    return np.any(rgb < white_threshold, axis=2), False


def _crop_rgba_visible_piece(arr, mask, bbox, pad_pixels=2):
    from PIL import Image

    height, width = mask.shape
    x0, y0, x1, y1 = bbox
    x0 = max(0, int(x0) - pad_pixels)
    y0 = max(0, int(y0) - pad_pixels)
    x1 = min(width, int(x1) + pad_pixels)
    y1 = min(height, int(y1) + pad_pixels)
    if x1 <= x0 or y1 <= y0:
        return None, None
    crop = np.array(arr[y0:y1, x0:x1], copy=True)
    crop_mask = mask[y0:y1, x0:x1]
    if crop.ndim != 3 or crop.shape[2] < 4:
        return None, None
    crop[..., 3] = np.where(crop_mask, crop[..., 3], 0).astype(crop.dtype)
    if np.max(crop[..., 3]) == 0:
        return None, None
    return Image.fromarray(crop, mode='RGBA'), (x0, y0, x1, y1)


def _trim_rgba_image_to_visible(image, rect, alpha_threshold=8, white_threshold=248, pad_pixels=2):
    arr = np.asarray(image.convert('RGBA'))
    mask, alpha_is_meaningful = _rgba_visible_mask(arr, alpha_threshold=alpha_threshold,
                                                   white_threshold=white_threshold)
    if mask is None or not np.any(mask):
        return None, None
    if not alpha_is_meaningful:
        arr = np.array(arr, copy=True)
        arr[..., 3] = np.where(mask, 255, 0).astype(arr.dtype)
    ys, xs = np.nonzero(mask)
    cropped, pixel_bbox = _crop_rgba_visible_piece(
        arr, mask, (int(xs.min()), int(ys.min()), int(xs.max()) + 1, int(ys.max()) + 1),
        pad_pixels=pad_pixels,
    )
    if cropped is None:
        return None, None
    px0, py0, px1, py1 = pixel_bbox
    scale_x = (rect[2] - rect[0]) / max(arr.shape[1], 1)
    scale_y = (rect[3] - rect[1]) / max(arr.shape[0], 1)
    clipped_rect = (
        rect[0] + px0 * scale_x,
        rect[1] + py0 * scale_y,
        rect[0] + px1 * scale_x,
        rect[1] + py1 * scale_y,
    )
    return cropped, clipped_rect


def _pdf_text_lines_in_rect(rect, text_spans, pad=0.8):
    if rect is None:
        return []
    rx0, ry0, rx1, ry1 = rect
    result = []
    for span in text_spans:
        try:
            sx0, sy0, sx1, sy1 = span['bbox']
        except Exception:
            continue
        if sx1 < rx0 - pad or sx0 > rx1 + pad or sy1 < ry0 - pad or sy0 > ry1 + pad:
            continue
        result.append(span)
    return result


def _pdf_component_looks_like_legend(rect, text_lines, page_width, page_height):
    if rect is None or len(text_lines or []) < 2:
        return False
    try:
        x0, y0, x1, y1 = rect
        width = max(x1 - x0, 0.0)
        height = max(y1 - y0, 0.0)
        page_area = max(page_width * page_height, 1.0)
        compact = width * height <= page_area * 0.35
        not_axis_band = width <= page_width * 0.60 and height <= page_height * 0.55
        side_region = (
            x0 >= page_width * 0.50
            or x1 <= page_width * 0.50
            or y0 <= page_height * 0.32
            or y1 >= page_height * 0.68
        )
        labels = [str(span.get('text', '')).strip() for span in text_lines if str(span.get('text', '')).strip()]
        short_labels = labels and np.median([len(label) for label in labels]) <= 36
        informative_labels = []
        for label in labels:
            numeric_text = label.replace(',', '').replace('%', '').strip()
            try:
                float(numeric_text)
                numeric_like = True
            except Exception:
                numeric_like = False
            if not numeric_like:
                informative_labels.append(label)
        return bool(compact and not_axis_band and side_region and short_labels and len(informative_labels) >= 2)
    except Exception:
        return False


def _pdf_legend_candidate_rects(drawings, text_spans, page_width, page_height):
    text_rects = [
        _pdf_clip_rect(span.get('bbox'), page_width, page_height, pad=0.0)
        for span in text_spans
        if span.get('bbox') is not None
    ]
    text_rects = [rect for rect in text_rects if rect is not None]
    if not text_rects:
        return []
    text_clusters = _pdf_cluster_rects(
        text_rects,
        page_width,
        page_height,
        gap=max(3.0, max(page_width, page_height) * 0.015),
        max_components=60,
    )
    page_area = max(page_width * page_height, 1.0)
    legend_rects = []
    for cluster in text_clusters:
        text_lines = _pdf_text_lines_in_rect(cluster, text_spans, pad=2.0)
        if not _pdf_component_looks_like_legend(cluster, text_lines, page_width, page_height):
            continue
        rect = _pdf_clip_rect(cluster, page_width, page_height, pad=4.0)
        if not rect:
            continue
        search_rect = _pdf_clip_rect(
            (
                rect[0] - max(36.0, page_width * 0.14),
                rect[1] - 4.0,
                rect[2] + 6.0,
                rect[3] + 4.0,
            ),
            page_width,
            page_height,
            pad=0.0,
        )
        matched_legend_drawing = False
        for drawing in drawings or []:
            drawing_rect = _pdf_clip_rect(drawing.get('rect'), page_width, page_height, pad=2.0)
            if not drawing_rect:
                continue
            drawing_width = drawing_rect[2] - drawing_rect[0]
            drawing_height = drawing_rect[3] - drawing_rect[1]
            if drawing_width > page_width * 0.45 and drawing_height < page_height * 0.04:
                continue
            if drawing_height > page_height * 0.45 and drawing_width < page_width * 0.04:
                continue
            if drawing_rect[1] > rect[3] + 0.5 or drawing_rect[3] < rect[1] - 0.5:
                continue
            if _pdf_rect_area(drawing_rect) > page_area * 0.25:
                continue
            if _pdf_rect_intersection(drawing_rect, search_rect):
                surrounds_text = (
                    drawing_rect[0] <= cluster[0] - 1.0
                    and drawing_rect[1] <= cluster[1] - 1.0
                    and drawing_rect[2] >= cluster[2] + 1.0
                    and drawing_rect[3] >= cluster[3] + 1.0
                )
                left_handle = drawing_rect[2] <= cluster[0] + 2.0
                if not (surrounds_text or left_handle):
                    continue
                matched_legend_drawing = True
                rect = _pdf_union_rect(rect, drawing_rect)
        if matched_legend_drawing:
            legend_rects.append(_pdf_clip_rect(rect, page_width, page_height, pad=1.0))
    legend_rects = [rect for rect in legend_rects if rect is not None]
    if not legend_rects:
        return []
    return _pdf_cluster_rects(legend_rects, page_width, page_height, gap=2.0, max_components=12)


def _pdf_subtract_rects_from_image(image, rect, subtract_rects):
    if not subtract_rects:
        return image
    from PIL import Image

    arr = np.array(image.convert('RGBA'), copy=True)
    height, width = arr.shape[:2]
    rect_width = max(rect[2] - rect[0], 1e-6)
    rect_height = max(rect[3] - rect[1], 1e-6)
    changed = False
    for subtract_rect in subtract_rects:
        overlap = _pdf_rect_intersection(rect, subtract_rect)
        if not overlap:
            continue
        px0 = int(np.floor((overlap[0] - rect[0]) / rect_width * width))
        py0 = int(np.floor((overlap[1] - rect[1]) / rect_height * height))
        px1 = int(np.ceil((overlap[2] - rect[0]) / rect_width * width))
        py1 = int(np.ceil((overlap[3] - rect[1]) / rect_height * height))
        px0 = max(0, min(width, px0))
        px1 = max(0, min(width, px1))
        py0 = max(0, min(height, py0))
        py1 = max(0, min(height, py1))
        if px1 > px0 and py1 > py0:
            arr[py0:py1, px0:px1, 3] = 0
            changed = True
    return Image.fromarray(arr, mode='RGBA') if changed else image


def _pdf_semantic_raster_components(page, fitz, drawings, text_spans, page_width, page_height,
                                    zoom=3.0):
    legend_rects = _pdf_legend_candidate_rects(drawings, text_spans, page_width, page_height)
    legend_text_ids = {
        id(span)
        for legend_rect in legend_rects
        for span in _pdf_text_lines_in_rect(legend_rect, text_spans, pad=2.0)
    }
    non_legend_text_spans = [span for span in text_spans if id(span) not in legend_text_ids]
    text_rects = [
        _pdf_clip_rect(span.get('bbox'), page_width, page_height, pad=1.2)
        for span in non_legend_text_spans
        if span.get('bbox') is not None
    ]
    text_rects = [rect for rect in text_rects if rect is not None]
    rects = _pdf_raster_component_rects(
        page,
        drawings,
        [],
        page_width,
        page_height,
        gap=max(page_width, page_height) * 0.010,
        max_components=90,
        exclude_rects=legend_rects + text_rects,
    )
    components = []
    text_components = []
    legend_components = []
    for legend_rect in legend_rects:
        clipped = _pdf_clip_rect(legend_rect, page_width, page_height, pad=1.0)
        if not clipped:
            continue
        try:
            image = _pdf_render_clip_image(page, fitz, clipped, zoom=zoom, alpha=False)
            image, visible_rect = _trim_rgba_image_to_visible(image, clipped, pad_pixels=2)
        except Exception:
            image, visible_rect = None, None
        if image is None or visible_rect is None:
            continue
        text_lines = _pdf_text_lines_in_rect(visible_rect, text_spans)
        legend_components.append((image, visible_rect, text_lines, 'legend'))

    for span in non_legend_text_spans:
        clipped = _pdf_clip_rect(span.get('bbox'), page_width, page_height, pad=1.2)
        if not clipped:
            continue
        try:
            image = _pdf_render_clip_image(page, fitz, clipped, zoom=zoom, alpha=False)
            image, visible_rect = _trim_rgba_image_to_visible(image, clipped, pad_pixels=1)
        except Exception:
            image, visible_rect = None, None
        if image is None or visible_rect is None:
            continue
        text_components.append((image, visible_rect, [span], 'text'))

    for rect in rects:
        clipped = _pdf_clip_rect(rect, page_width, page_height, pad=1.0)
        if not clipped:
            continue
        try:
            image = _pdf_render_clip_image(page, fitz, clipped, zoom=zoom, alpha=False)
            image = _pdf_subtract_rects_from_image(image, clipped, legend_rects + text_rects)
            image, visible_rect = _trim_rgba_image_to_visible(image, clipped, pad_pixels=2)
        except Exception:
            image, visible_rect = None, None
        if image is None or visible_rect is None:
            continue
        components.append((image, visible_rect, [], None))
    return components + text_components + legend_components


def _split_sparse_visible_bbox(mask, bbox, min_pixels=18, max_sparse_span=190, depth=0):
    x0, y0, x1, y1 = bbox
    width = x1 - x0
    height = y1 - y0
    if width <= 0 or height <= 0:
        return []
    sub = mask[y0:y1, x0:x1]
    visible = int(np.count_nonzero(sub))
    if visible < min_pixels:
        return []
    sparse = visible / max(width * height, 1)
    if depth >= 4 or max(width, height) <= max_sparse_span or sparse >= 0.16:
        return [bbox]

    split_vertical = width >= height
    projection = sub.sum(axis=0 if split_vertical else 1)
    if projection.size < 12:
        return [bbox]
    lo = max(3, int(projection.size * 0.18))
    hi = min(projection.size - 3, int(projection.size * 0.82))
    if hi <= lo:
        return [bbox]
    interior = projection[lo:hi]
    positive = interior[interior > 0]
    if positive.size:
        low_limit = max(2, float(np.percentile(positive, 20)))
    else:
        low_limit = 0
    candidates = np.where(interior <= low_limit)[0] + lo
    center = projection.size / 2.0

    best_cut = None
    best_score = None
    for cut in candidates:
        if split_vertical:
            left = int(np.count_nonzero(sub[:, :cut]))
            right = int(np.count_nonzero(sub[:, cut:]))
        else:
            left = int(np.count_nonzero(sub[:cut, :]))
            right = int(np.count_nonzero(sub[cut:, :]))
        if left < min_pixels or right < min_pixels:
            continue
        score = (projection[cut], abs(cut - center))
        if best_score is None or score < best_score:
            best_score = score
            best_cut = int(cut)

    if best_cut is None:
        return [bbox]

    if split_vertical:
        first = (x0, y0, x0 + best_cut, y1)
        second = (x0 + best_cut, y0, x1, y1)
    else:
        first = (x0, y0, x1, y0 + best_cut)
        second = (x0, y0 + best_cut, x1, y1)
    return (
        _split_sparse_visible_bbox(mask, first, min_pixels=min_pixels,
                                   max_sparse_span=max_sparse_span, depth=depth + 1)
        + _split_sparse_visible_bbox(mask, second, min_pixels=min_pixels,
                                     max_sparse_span=max_sparse_span, depth=depth + 1)
    )


def split_rgba_visible_components(image, max_components=180, min_pixels=14,
                                  alpha_threshold=8, white_threshold=248,
                                  pad_pixels=2, max_sparse_span=190):
    """Split a rendered page/image into trimmed visible RGBA chunks."""
    rgba = image.convert('RGBA')
    arr = np.asarray(rgba)
    mask, alpha_is_meaningful = _rgba_visible_mask(arr, alpha_threshold=alpha_threshold,
                                                   white_threshold=white_threshold)
    if mask is None or not np.any(mask):
        return [(rgba, (0, 0, rgba.width, rgba.height))]
    if not alpha_is_meaningful:
        arr = np.array(arr, copy=True)
        arr[..., 3] = np.where(mask, 255, 0).astype(arr.dtype)

    try:
        from scipy import ndimage
        labels, count = ndimage.label(mask)
        objects = ndimage.find_objects(labels)
    except Exception:
        labels, count, objects = None, 1, [None]

    pieces = []
    if labels is None:
        ys, xs = np.nonzero(mask)
        objects = [(slice(int(ys.min()), int(ys.max()) + 1), slice(int(xs.min()), int(xs.max()) + 1))]
        labels = np.ones(mask.shape, dtype=np.int16)

    for label_index, slices in enumerate(objects, start=1):
        if slices is None:
            continue
        component_mask = (labels == label_index) & mask
        area = int(np.count_nonzero(component_mask))
        if area < min_pixels:
            continue
        ys, xs = np.nonzero(component_mask)
        base_bbox = (int(xs.min()), int(ys.min()), int(xs.max()) + 1, int(ys.max()) + 1)
        sub_bboxes = _split_sparse_visible_bbox(
            component_mask,
            base_bbox,
            min_pixels=min_pixels,
            max_sparse_span=max_sparse_span,
        )
        for sub_bbox in sub_bboxes:
            sx0, sy0, sx1, sy1 = sub_bbox
            sub_mask = np.zeros_like(mask, dtype=bool)
            sub_mask[sy0:sy1, sx0:sx1] = component_mask[sy0:sy1, sx0:sx1]
            sub_area = int(np.count_nonzero(sub_mask))
            if sub_area < min_pixels:
                continue
            ys2, xs2 = np.nonzero(sub_mask)
            visible_bbox = (int(xs2.min()), int(ys2.min()), int(xs2.max()) + 1, int(ys2.max()) + 1)
            cropped, pixel_bbox = _crop_rgba_visible_piece(arr, sub_mask, visible_bbox,
                                                           pad_pixels=pad_pixels)
            if cropped is not None:
                pieces.append((cropped, pixel_bbox, sub_area))

    if not pieces:
        return [(rgba, (0, 0, rgba.width, rgba.height))]
    if len(pieces) > max_components:
        pieces = sorted(pieces, key=lambda item: item[2], reverse=True)[:max_components]
    pieces = sorted(pieces, key=lambda item: (item[1][1], item[1][0]))
    return [(image_piece, pixel_bbox) for image_piece, pixel_bbox, _ in pieces]


def split_rgba_layout_groups(image, max_components=120, min_pixels=14,
                             alpha_threshold=8, white_threshold=248,
                             pad_pixels=2, group_gap=16):
    """Split an image into nearby layout groups instead of isolated strokes."""
    rgba = image.convert('RGBA')
    arr = np.asarray(rgba)
    mask, alpha_is_meaningful = _rgba_visible_mask(arr, alpha_threshold=alpha_threshold,
                                                   white_threshold=white_threshold)
    if mask is None or not np.any(mask):
        return [(rgba, (0, 0, rgba.width, rgba.height))]
    if not alpha_is_meaningful:
        arr = np.array(arr, copy=True)
        arr[..., 3] = np.where(mask, 255, 0).astype(arr.dtype)

    rects = []
    try:
        from scipy import ndimage
        labels, count = ndimage.label(mask)
        objects = ndimage.find_objects(labels)
        for label_index, slices in enumerate(objects, start=1):
            if slices is None:
                continue
            component_mask = (labels == label_index) & mask
            if int(np.count_nonzero(component_mask)) < min_pixels:
                continue
            ys, xs = np.nonzero(component_mask)
            rects.append((int(xs.min()), int(ys.min()), int(xs.max()) + 1, int(ys.max()) + 1))
    except Exception:
        ys, xs = np.nonzero(mask)
        rects.append((int(xs.min()), int(ys.min()), int(xs.max()) + 1, int(ys.max()) + 1))

    if not rects:
        return [(rgba, (0, 0, rgba.width, rgba.height))]

    clusters = _pdf_cluster_rects(rects, rgba.width, rgba.height,
                                  gap=group_gap, max_components=max_components)
    pieces = []
    for cluster in clusters:
        x0 = max(0, int(cluster[0]))
        y0 = max(0, int(cluster[1]))
        x1 = min(rgba.width, int(cluster[2]))
        y1 = min(rgba.height, int(cluster[3]))
        if x1 <= x0 or y1 <= y0:
            continue
        sub_mask = np.zeros_like(mask, dtype=bool)
        sub_mask[y0:y1, x0:x1] = mask[y0:y1, x0:x1]
        area = int(np.count_nonzero(sub_mask))
        if area < min_pixels:
            continue
        ys, xs = np.nonzero(sub_mask)
        visible_bbox = (int(xs.min()), int(ys.min()), int(xs.max()) + 1, int(ys.max()) + 1)
        cropped, pixel_bbox = _crop_rgba_visible_piece(arr, sub_mask, visible_bbox,
                                                       pad_pixels=pad_pixels)
        if cropped is not None:
            pieces.append((cropped, pixel_bbox, area))

    if not pieces:
        return [(rgba, (0, 0, rgba.width, rgba.height))]
    pieces = sorted(pieces, key=lambda item: (item[1][1], item[1][0]))
    return [(image_piece, pixel_bbox) for image_piece, pixel_bbox, _ in pieces]


def _pdf_visible_raster_components(page, fitz, page_width, page_height, zoom=3.0,
                                   max_components=180):
    from PIL import Image

    pix = page.get_pixmap(matrix=fitz.Matrix(zoom, zoom), alpha=True)
    page_image = Image.frombytes('RGBA', [pix.width, pix.height], pix.samples)
    components = []
    for image_piece, pixel_bbox in split_rgba_visible_components(page_image, max_components=max_components):
        px0, py0, px1, py1 = pixel_bbox
        rect = (
            px0 / zoom,
            py0 / zoom,
            px1 / zoom,
            py1 / zoom,
        )
        clipped = _pdf_clip_rect(rect, page_width, page_height, pad=0.0)
        if clipped:
            components.append((image_piece, clipped))
    return components


def _pdf_add_image_component(ax, image, rect, zorder=1, role=None, text_lines=None):
    artist = ax.imshow(image, extent=(rect[0], rect[2], rect[3], rect[1]),
                       zorder=zorder, clip_on=True, interpolation='none', resample=False)
    artist._vis_pdf_component = True
    artist._vis_pdf_raster_component = True
    artist._vis_pdf_base_extent = tuple(artist.get_extent())
    if text_lines:
        artist._vis_pdf_text_lines = tuple(text_lines)
    if role:
        artist._vis_pdf_component_role = role
    if role == 'text':
        artist._vis_pdf_text_visual_component = True
    if role == 'legend':
        artist._vis_pdf_legend_component = True
        artist._vis_legend_like = True
        labels = [
            str(span.get('text', '')).strip()
            for span in (text_lines or [])
            if str(span.get('text', '')).strip()
        ]
        artist._vis_legend_title = ', '.join(labels[:3]) if labels else 'Released Legend'
    return artist


def _pdf_add_text_visual_component(ax, page, fitz, span, page_width, page_height,
                                   proxy_index, zorder=8):
    bbox = _pdf_clip_rect(span['bbox'], page_width, page_height, pad=1.2)
    if not bbox:
        return None, None
    image = _pdf_render_clip_image(page, fitz, bbox, zoom=3.0)
    image, rect = _trim_rgba_image_to_visible(image, bbox, pad_pixels=1)
    if image is None or rect is None:
        return None, None
    visual = _pdf_add_image_component(ax, image, rect, zorder=zorder)
    text_obj = _pdf_add_text_component(ax, span, zorder=zorder + 2)
    text_obj.set_alpha(0.0)
    text_obj._vis_pdf_text_proxy = True
    text_obj._vis_pdf_original_bbox = tuple(rect)
    proxy_id = f'pdf-text-proxy-{proxy_index}'
    text_obj._vis_pdf_text_proxy_id = proxy_id
    visual._vis_pdf_linked_text_proxy_id = proxy_id
    visual._vis_pdf_linked_text_proxy = text_obj
    text_obj._vis_pdf_text_visual_artist = visual
    visual._vis_pdf_text_visual_component = True
    visual._vis_pdf_base_fontsize = text_obj.get_fontsize()
    visual._vis_pdf_current_fontsize = text_obj.get_fontsize()
    return visual, text_obj


def _pdf_skip_unstable_image_block(block, drawings, page_width, page_height):
    try:
        x0, y0, x1, y1 = _pdf_rect_xy(block.get('bbox'))
    except Exception:
        return True
    clipped = _pdf_clip_rect((x0, y0, x1, y1), page_width, page_height, pad=0.0)
    if not clipped:
        return True
    if not drawings:
        return False
    reversed_bbox = x1 < x0 or y1 < y0
    area = (clipped[2] - clipped[0]) * (clipped[3] - clipped[1])
    page_area = max(page_width * page_height, 1.0)
    has_mask = bool(block.get('mask'))
    return reversed_bbox or (has_mask and area > page_area * 0.20)


def _pdf_should_use_visible_raster_release(page):
    """Prefer visible-pixel release when PDF image blocks may carry clipped fills/patterns."""
    try:
        text_dict = page.get_text('dict')
        return any(block.get('type') == 1 and block.get('bbox') for block in text_dict.get('blocks', []))
    except Exception:
        return False


def _pdf_add_text_component(ax, span, zorder=10):
    x0, y0, x1, y1 = span['bbox']
    text_obj = ax.text(
        x0,
        y0,
        span.get('text', ''),
        fontsize=span.get('fontsize', 10),
        color=span.get('color', '#222222'),
        ha='left',
        va='top',
        rotation=span.get('rotation', 0),
        clip_on=True,
        zorder=zorder,
    )
    text_obj._vis_pdf_component = True
    text_obj._vis_pdf_text_component = True
    return text_obj


def create_pdf_component_figure(pdf_path, page_number=0, trim_to_content=False,
                                max_path_components=12000, prefer_stable_overlay=False,
                                rasterize_components=False):
    """Convert one PDF page into editable Matplotlib text/path/image components."""
    try:
        import pymupdf as fitz
    except Exception as e:
        try:
            import fitz
        except Exception:
            raise RuntimeError('PDF component import requires PyMuPDF. Install package: PyMuPDF') from e

    import io
    from PIL import Image

    doc = fitz.open(pdf_path)
    if doc.page_count == 0:
        raise RuntimeError('The PDF has no pages.')
    page_index = max(0, min(int(page_number), doc.page_count - 1))
    page = doc.load_page(page_index)
    page_rect = page.rect
    width = float(page_rect.width)
    height = float(page_rect.height)
    if width <= 0 or height <= 0:
        raise RuntimeError('The PDF page size is invalid.')

    fig = plt.figure(figsize=(width / 72.0, height / 72.0), dpi=144, facecolor='white')
    fig._vis_preserve_size = True
    fig._vis_skip_auto_layout = True
    fig._vis_pdf_component_source = pdf_path
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)
    ax.set_aspect('equal', adjustable='box')
    ax.set_anchor('C')
    ax.axis('off')
    ax._vis_pdf_component_axis = True

    component_counts = {'text': 0, 'path': 0, 'image': 0}
    component_bounds = None
    drawings = []
    text_spans = _pdf_page_text_spans(page)

    try:
        drawings = page.get_drawings()
        if rasterize_components:
            for component_index, (image, rect, text_lines, role) in enumerate(
                    _pdf_semantic_raster_components(page, fitz, drawings, text_spans, width, height, zoom=3.0)):
                try:
                    visual = _pdf_add_image_component(
                        ax,
                        image,
                        rect,
                        zorder=1 + component_index * 0.001,
                        role=role,
                        text_lines=text_lines,
                    )
                    component_bounds = _pdf_expand_bounds(component_bounds, rect)
                    component_counts['image'] += 1
                    linked_proxy_ids = []
                    linked_proxies = []
                    for line_index, span in enumerate(text_lines or []):
                        text_obj = _pdf_add_text_component(ax, span, zorder=10 + component_index * 0.001)
                        text_obj.set_alpha(0.0)
                        text_obj._vis_pdf_text_proxy = True
                        text_obj._vis_pdf_original_bbox = span['bbox']
                        proxy_id = f'pdf-text-proxy-{component_index}-{line_index}'
                        text_obj._vis_pdf_text_proxy_id = proxy_id
                        text_obj._vis_pdf_text_visual_artist = visual
                        text_obj._vis_pdf_base_fontsize = text_obj.get_fontsize()
                        linked_proxy_ids.append(proxy_id)
                        linked_proxies.append(text_obj)
                        component_bounds = _pdf_expand_bounds(component_bounds, span['bbox'])
                        component_counts['text'] += 1
                    if linked_proxies:
                        visual._vis_pdf_linked_text_proxy = linked_proxies[0]
                        visual._vis_pdf_linked_text_proxy_id = linked_proxy_ids[0]
                        visual._vis_pdf_linked_text_proxies = tuple(linked_proxies)
                        visual._vis_pdf_linked_text_proxy_ids = tuple(linked_proxy_ids)
                        sizes = [text_obj.get_fontsize() for text_obj in linked_proxies]
                        visual._vis_pdf_base_fontsize = float(np.median(sizes))
                        visual._vis_pdf_current_fontsize = visual._vis_pdf_base_fontsize
                except Exception:
                    continue
            ax._vis_pdf_component_patch_count = 0
            fig._vis_pdf_component_mode = 'semantic_raster_released'
            fig._vis_pdf_component_counts = component_counts
            fig._vis_pdf_component_bounds = tuple(component_bounds) if component_bounds else None
            if component_bounds:
                _apply_pdf_component_content_view(ax, component_bounds, width, height)
            else:
                ax.set_xlim(0, width)
                ax.set_ylim(height, 0)
            ax.set_aspect('equal', adjustable='box')
            ax.set_anchor('C')
            return fig
        hybrid_reasons = _pdf_needs_hybrid_import(drawings, text_spans, max_path_components)
        if prefer_stable_overlay and 'stable_page_overlay' not in hybrid_reasons:
            hybrid_reasons.append('stable_page_overlay')
        if hybrid_reasons:
            text_candidates = _pdf_hybrid_text_candidates(text_spans, hybrid_reasons)
            redact_text = not prefer_stable_overlay
            background = _pdf_render_page_image(page, fitz, text_candidates if redact_text else None, zoom=2.0)
            image_artist = ax.imshow(background, extent=(0, width, height, 0), zorder=0, clip_on=True)
            image_artist._vis_pdf_background_image = True
            component_counts['image'] = 1
            for span in text_candidates:
                text_obj = _pdf_add_text_component(ax, span, zorder=10)
                if prefer_stable_overlay:
                    text_obj.set_alpha(0.0)
                    text_obj._vis_pdf_text_proxy = True
                    text_obj._vis_pdf_stable_overlay_proxy = True
                    text_obj._vis_pdf_original_bbox = span['bbox']
                component_bounds = _pdf_expand_bounds(component_bounds, span['bbox'])
                component_counts['text'] += 1
            ax._vis_pdf_component_patch_count = 0
            fig._vis_pdf_component_mode = 'hybrid'
            fig._vis_pdf_component_hybrid_reasons = tuple(hybrid_reasons)
            if not component_bounds:
                component_bounds = [0, 0, width, height]
            if trim_to_content:
                _apply_pdf_component_content_view(ax, component_bounds, width, height)
            else:
                ax.set_xlim(0, width)
                ax.set_ylim(height, 0)
            ax.set_aspect('equal', adjustable='box')
            ax.set_anchor('C')
            fig._vis_pdf_component_counts = component_counts
            fig._vis_pdf_component_bounds = tuple(component_bounds) if component_bounds else None
            return fig
        for drawing in drawings:
            patch = _pdf_add_drawing_path(ax, drawing)
            if patch is not None:
                component_bounds = _pdf_expand_bounds(component_bounds, _pdf_patch_bounds(patch))
                component_counts['path'] += 1
    except Exception:
        pass

    text_dict = page.get_text('dict')
    for block in text_dict.get('blocks', []):
        block_type = block.get('type')
        if block_type == 1 and block.get('image'):
            try:
                if _pdf_skip_unstable_image_block(block, drawings, width, height):
                    continue
                image_rect = _pdf_clip_rect(block.get('bbox'), width, height, pad=0.0)
                if not image_rect:
                    continue
                image = _pdf_render_clip_image(page, fitz, image_rect, zoom=3.0)
                image, image_rect = _trim_rgba_image_to_visible(image, image_rect)
                if image is None or image_rect is None:
                    continue
                _pdf_add_image_component(ax, image, image_rect, zorder=1)
                component_bounds = _pdf_expand_bounds(component_bounds, image_rect)
                component_counts['image'] += 1
            except Exception:
                pass
            continue
        if block_type != 0:
            continue
    for span in text_spans:
        try:
            _pdf_add_text_component(ax, span, zorder=10)
            component_bounds = _pdf_expand_bounds(component_bounds, span['bbox'])
            component_counts['text'] += 1
        except Exception:
            continue

    if trim_to_content:
        _apply_pdf_component_content_view(ax, component_bounds, width, height)
    else:
        ax.set_xlim(0, width)
        ax.set_ylim(height, 0)
    ax.set_aspect('equal', adjustable='box')
    ax.set_anchor('C')
    fig._vis_pdf_component_counts = component_counts
    fig._vis_pdf_component_bounds = tuple(component_bounds) if component_bounds else None
    ax._vis_pdf_component_patch_count = component_counts['path']
    return fig


def compose_image_panels(images, grid=None, panel_labels=None, panel_titles=None,
                         figure_title=None, footer_text=None, figsize=None,
                         show_panel_labels=True, panel_label_fontsize=16,
                         panel_title_fontsize=11, figure_title_fontsize=16,
                         footer_fontsize=10, horizontal_spacing=0.08,
                         vertical_spacing=0.12, background_color='white',
                         panel_rects=None, panel_label_positions=None,
                         panel_figures=None):
    """Compose already-rendered figure images into a single editable layout."""
    import math

    images = list(images or [])
    panel_figures = list(panel_figures or [])
    panel_count = max(len(images), len(panel_figures))
    if panel_count == 0:
        return None

    if len(images) < panel_count:
        images.extend([None] * (panel_count - len(images)))
    if len(panel_figures) < panel_count:
        panel_figures.extend([None] * (panel_count - len(panel_figures)))

    if grid is None:
        cols = min(3, panel_count)
        rows = math.ceil(panel_count / cols)
    else:
        rows, cols = grid

    if figsize is None:
        figsize = (5.2 * cols, 4.2 * rows)

    use_manual_rects = bool(panel_rects) and len(panel_rects) >= panel_count
    if use_manual_rects:
        fig = plt.figure(figsize=figsize)
        axes = []
    else:
        fig, axes = plt.subplots(rows, cols, figsize=figsize, squeeze=False)
    fig.patch.set_facecolor(background_color)
    fig._vis_preserve_size = False
    fig._vis_fill_preview = True
    fig._vis_skip_auto_layout = True
    fig._vis_is_composer_figure = True
    fig._vis_composer_axes = []
    fig._vis_composer_panel_children = {}

    for idx, image in enumerate(images):
        if use_manual_rects:
            left, bottom, width, height = panel_rects[idx]
            ax = fig.add_axes([left, bottom, width, height])
        else:
            ax = axes[idx // cols][idx % cols]
        panel_rect = tuple(ax.get_position().bounds)
        source_fig = panel_figures[idx] if idx < len(panel_figures) else None
        if source_fig is not None:
            ax.patch.set_alpha(0)
            ax.set_zorder(20)
            fig._vis_composer_panel_children[idx] = _add_figure_to_panel(fig, source_fig, panel_rect, idx)
        elif image is not None:
            ax.patch.set_visible(True)
            ax.patch.set_facecolor('white')
            ax.patch.set_alpha(1.0)
            _add_composer_panel_background(ax, 'white')
            ax.imshow(image, aspect='equal')
            # Preserve the panel rectangle.  With the default ``adjustable='box'``
            # Matplotlib silently shrinks portrait/landscape image axes during a
            # draw; storing that active position makes repeated composer builds
            # shrink the panel again.  Expanding the data limits keeps the image
            # undistorted while the panel itself remains stable.
            ax.set_adjustable('datalim')
        ax.set_anchor('C')
        ax.axis('off')
        ax._vis_composer_index = idx
        fig._vis_composer_axes.append(ax)

        if show_panel_labels:
            label = panel_labels[idx] if panel_labels and idx < len(panel_labels) else chr(65 + idx)
            if label:
                label_x, label_y = 0.01, 0.99
                if panel_label_positions and idx < len(panel_label_positions) and panel_label_positions[idx]:
                    try:
                        label_x, label_y = panel_label_positions[idx]
                        label_x = float(label_x)
                        label_y = float(label_y)
                    except Exception:
                        label_x, label_y = 0.01, 0.99
                label_text = ax.text(
                    label_x,
                    label_y,
                    str(label),
                    transform=ax.transAxes,
                    ha='left',
                    va='top',
                    fontsize=panel_label_fontsize,
                    fontweight='bold',
                    color='#222222',
                    bbox=dict(boxstyle='round,pad=0.18', facecolor='white', edgecolor='none', alpha=0.82),
                )
                label_text._vis_composer_panel_label = True
                label_text._vis_composer_index = idx

        if panel_titles and idx < len(panel_titles) and panel_titles[idx]:
            ax.set_title(panel_titles[idx], fontsize=panel_title_fontsize, fontweight='bold', pad=8)

    if not use_manual_rects:
        for idx in range(panel_count, rows * cols):
            axes[idx // cols][idx % cols].set_visible(False)

    if figure_title:
        fig.suptitle(figure_title, fontsize=figure_title_fontsize, fontweight='bold')
    if footer_text:
        fig.text(0.5, 0.01, footer_text, ha='center', va='bottom', fontsize=footer_fontsize)

    if not use_manual_rects:
        top = 0.92 if figure_title else 0.98
        bottom = 0.06 if footer_text else 0.03
        fig.subplots_adjust(
            left=0.03,
            right=0.97,
            top=top,
            bottom=bottom,
            wspace=horizontal_spacing,
            hspace=vertical_spacing,
        )
        for ax in fig._vis_composer_axes:
            idx = getattr(ax, '_vis_composer_index', None)
            if idx is not None:
                update_composer_panel_children(fig, idx, tuple(ax.get_position().bounds))
    fig._vis_composer_rects = [tuple(ax.get_position().bounds) for ax in fig._vis_composer_axes]
    return fig


def plot_bar(data, x_col=None, y_col=None, group_col=None, output_path=None,
             colors=None, custom_title=None, show_grid=True, show_values=True,
             orientation='vertical', ax=None,
             bar_width=0.8, bar_edge_width=0.5, value_label_fontsize=9, title_fontsize=12, label_fontsize=12, tick_fontsize=10, legend_fontsize=10, legend_width=None):
    """
    Draw a Bar Chart.

    Parameters:
    - data: DataFrame
    - x_col: column name for categories (X axis)
    - y_col: column name for values (Y axis)
    - group_col: optional column for grouped bars
    - colors: list of colors
    - show_values: whether to show value labels on top of bars
    - orientation: 'vertical' or 'horizontal'
    - show_grid: whether to show grid lines
    """
    default_colors = ['#E64B35', '#4DBBD5', '#00A087', '#3C5488', '#F39B7F',
                       '#8491B4', '#91D1C2', '#DC0000', '#7E6148', '#B09C85']

    # --- Auto-detect columns ---
    if x_col is None:
        x_col = data.columns[0]
    if y_col is None:
        y_col = data.columns[1]

    # --- Figure with Stata-style background ---
    if ax is None:
        fig, ax = plt.subplots(figsize=(10, 8))
    else:
        fig = ax.get_figure()
    ax.set_facecolor('#e8e8e8')
    fig.patch.set_facecolor('white')

    raw_categories = data[x_col].astype(str).tolist()
    categories = _ordered_union([raw_categories]) if group_col and group_col in data.columns else raw_categories
    values = data[y_col].tolist()
    numeric_values = pd.to_numeric(pd.Series(values), errors='coerce').fillna(0).astype(float).tolist()
    min_value = min(numeric_values + [0.0])
    max_value = max(numeric_values + [1.0])
    value_span = max(max_value - min_value, 1.0)
    value_pad = max(0.20, value_span * 0.045)
    x_pos = np.arange(len(categories))

    if group_col and group_col in data.columns:
        # --- Grouped bar chart ---
        groups = data[group_col].unique()
        n_groups = len(groups)
        if colors is None:
            colors = [default_colors[i % len(default_colors)] for i in range(n_groups)]

        bar_width_calc = bar_width / n_groups

        for i, grp in enumerate(groups):
            subset = data[data[group_col] == grp]
            # Align subset categories with global category order
            grp_values = []
            for cat in categories:
                match = subset[subset[x_col].astype(str) == cat]
                grp_values.append(match[y_col].values[0] if len(match) > 0 else 0)

            offset = (i - n_groups / 2 + 0.5) * bar_width_calc
            c = colors[i % len(colors)]

            if orientation == 'horizontal':
                bars = ax.barh(x_pos + offset, grp_values, height=bar_width_calc * 0.9,
                               color=c, label=str(grp), edgecolor='white',
                               linewidth=0.5, zorder=2)
                if show_values:
                    for bar in bars:
                        w = bar.get_width()
                        ax.text(w + value_pad, bar.get_y() + bar.get_height() / 2,
                                f'{w:.1f}' if isinstance(w, float) else str(int(w)),
                                va='center', ha='left', fontsize=value_label_fontsize, fontfamily='Arial',
                                clip_on=False)
            else:
                bars = ax.bar(x_pos + offset, grp_values, width=bar_width_calc * 0.9,
                              color=c, label=str(grp), edgecolor='white',
                              linewidth=0.5, zorder=2)
                if show_values:
                    for bar in bars:
                        h = bar.get_height()
                        ax.text(bar.get_x() + bar.get_width() / 2, h + value_pad,
                                f'{h:.1f}' if isinstance(h, float) else str(int(h)),
                                ha='center', va='bottom', fontsize=value_label_fontsize, fontfamily='Arial',
                                clip_on=False)

        ax.legend(loc='center left', bbox_to_anchor=(1.02, 0.5), fontsize=legend_fontsize,
                  frameon=False, prop={'family': 'Arial', 'size': legend_fontsize})
    else:
        # --- Simple bar chart: each category a different color ---
        n = len(categories)
        if colors is None:
            colors = [default_colors[i % len(default_colors)] for i in range(n)]

        if orientation == 'horizontal':
            bars = ax.barh(x_pos, values, color=colors[:n], edgecolor='white',
                           linewidth=0.5, zorder=2)
            if show_values:
                for bar in bars:
                    w = bar.get_width()
                    ax.text(w + value_pad, bar.get_y() + bar.get_height() / 2,
                            f'{w:.1f}' if isinstance(w, float) else str(int(w)),
                            va='center', ha='left', fontsize=value_label_fontsize, fontfamily='Arial',
                            clip_on=False)
        else:
            bars = ax.bar(x_pos, values, color=colors[:n], edgecolor='white',
                          linewidth=0.5, zorder=2)
            if show_values:
                for bar in bars:
                    h = bar.get_height()
                    ax.text(bar.get_x() + bar.get_width() / 2, h + value_pad,
                            f'{h:.1f}' if isinstance(h, float) else str(int(h)),
                            ha='center', va='bottom', fontsize=value_label_fontsize, fontfamily='Arial',
                            clip_on=False)

    # Axis labels
    if orientation == 'horizontal':
        ax.set_xlim(min(0.0, min_value) - value_pad * 0.8, max(0.0, max_value) + value_pad * 4.2)
        ax.set_yticks(x_pos)
        ax.set_yticklabels(categories)
        ax.set_xlabel(y_col, fontsize=label_fontsize, fontfamily='Arial')
        ax.set_ylabel(x_col, fontsize=label_fontsize, fontfamily='Arial')
    else:
        ax.set_ylim(min(0.0, min_value) - value_pad * 0.8, max(0.0, max_value) + value_pad * 4.2)
        ax.set_xticks(x_pos)
        ax.set_xticklabels(categories, rotation=45 if len(categories) > 6 else 0, ha='right')
        ax.set_xlabel(x_col, fontsize=label_fontsize, fontfamily='Arial')
        ax.set_ylabel(y_col, fontsize=label_fontsize, fontfamily='Arial')

    ax.tick_params(axis='both', labelsize=tick_fontsize)
    for lbl in ax.get_xticklabels() + ax.get_yticklabels():
        lbl.set_fontfamily('Arial')

    # Grid
    if show_grid:
        if orientation == 'horizontal':
            ax.grid(True, axis='x', color='white', linewidth=0.8, zorder=0)
        else:
            ax.grid(True, axis='y', color='white', linewidth=0.8, zorder=0)
    else:
        ax.grid(False)

    # Title
    title = custom_title if custom_title else 'Bar Chart'
    ax.set_title(title, fontsize=title_fontsize, fontfamily='Arial', loc='center', pad=12)

    # Spine styling
    for spine in ax.spines.values():
        spine.set_color('#999999')
        spine.set_linewidth(0.8)

    plt.tight_layout()

    if output_path:
        fig.savefig(output_path, dpi=1200, bbox_inches='tight', pad_inches=0.3)

    return fig
