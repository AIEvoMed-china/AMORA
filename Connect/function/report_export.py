import os
import re
import textwrap


def _read_text(path, text=None):
    if text is not None:
        return str(text)
    with open(path, 'r', encoding='utf-8') as handle:
        return handle.read()


def markdown_to_plain_text(markdown_text):
    """Convert a readable Markdown report into plain text for non-Markdown users."""
    text = str(markdown_text or '')
    text = re.sub(r'!\[([^\]]*)\]\(([^)]+)\)', r'[Image: \1] \2', text)
    text = re.sub(r'\[([^\]]+)\]\(([^)]+)\)', r'\1 (\2)', text)
    text = re.sub(r'^#{1,6}\s*', '', text, flags=re.MULTILINE)
    text = text.replace('**', '').replace('__', '').replace('`', '')
    text = re.sub(r'^\s*[-*+]\s+', '- ', text, flags=re.MULTILINE)
    text = re.sub(r'\n{3,}', '\n\n', text)
    return text.strip() + '\n'


def _find_report_font():
    candidates = [
        r'C:\Windows\Fonts\NotoSansSC-VF.ttf',
        r'C:\Windows\Fonts\msyh.ttc',
        r'C:\Windows\Fonts\simhei.ttf',
        r'C:\Windows\Fonts\simsun.ttc',
        r'C:\Windows\Fonts\Deng.ttf',
    ]
    for path in candidates:
        if os.path.exists(path):
            return path
    return None


def _resolve_image_path(image_path, base_dir):
    path = str(image_path or '').strip().strip('"').strip("'")
    if not path:
        return ''
    path = path.replace('file:///', '').replace('file://', '')
    if re.match(r'^[A-Za-z]:/', path):
        path = path.replace('/', os.sep)
    if os.path.isabs(path) and os.path.exists(path):
        return path
    candidate = os.path.abspath(os.path.join(base_dir, path))
    return candidate if os.path.exists(candidate) else ''


def _wrap_text_for_pdf(text, max_chars):
    if not text:
        return ['']
    wrapped = []
    for raw_line in str(text).splitlines() or ['']:
        if not raw_line.strip():
            wrapped.append('')
            continue
        wrapped.extend(textwrap.wrap(raw_line, width=max_chars, break_long_words=False, replace_whitespace=False) or [raw_line])
    return wrapped


def write_markdown_pdf(markdown_path, pdf_path=None, markdown_text=None, title=None):
    """Write a simple, self-contained PDF companion for a Markdown report.

    The implementation intentionally uses Matplotlib instead of optional
    document-conversion dependencies, because the application already ships with
    Matplotlib for scientific plotting.
    """
    from PIL import Image
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.figure import Figure
    from matplotlib.font_manager import FontProperties

    markdown_path = os.path.abspath(str(markdown_path))
    base_dir = os.path.dirname(markdown_path)
    pdf_path = pdf_path or os.path.splitext(markdown_path)[0] + '.pdf'
    markdown_text = _read_text(markdown_path, markdown_text)

    font_path = _find_report_font()
    font = FontProperties(fname=font_path) if font_path else FontProperties(family='DejaVu Sans')
    bold_font = FontProperties(fname=font_path, weight='bold') if font_path else FontProperties(family='DejaVu Sans', weight='bold')

    page_w, page_h = 8.27, 11.69
    left, right, top, bottom = 0.62, 0.62, 0.62, 0.62
    body_size = 9.5
    line_h = 0.205
    max_chars = 92

    pdf = PdfPages(pdf_path)
    fig = None
    y = None
    page_no = 0

    def new_page():
        nonlocal fig, y, page_no
        if fig is not None:
            fig.text(0.5, 0.025, str(page_no), ha='center', va='bottom', fontsize=8, fontproperties=font, color='#66707A')
            pdf.savefig(fig, bbox_inches='tight')
        page_no += 1
        fig = Figure(figsize=(page_w, page_h), dpi=160, facecolor='white')
        y = page_h - top
        if page_no == 1 and title:
            fig.text(left / page_w, y / page_h, str(title), ha='left', va='top',
                     fontsize=16, fontproperties=bold_font, color='#1F2D3D')
            y -= 0.42

    def ensure_space(required_h):
        nonlocal y
        if y - required_h < bottom:
            new_page()

    def add_text_line(text, size=body_size, weight='normal', color='#1F2D3D', indent=0.0):
        nonlocal y
        ensure_space(line_h * max(1.0, size / body_size) + 0.02)
        prop = bold_font if weight == 'bold' else font
        fig.text((left + indent) / page_w, y / page_h, text, ha='left', va='top',
                 fontsize=size, fontproperties=prop, color=color)
        y -= line_h * max(1.0, size / body_size)

    def add_paragraph(text, size=body_size, weight='normal', color='#1F2D3D', indent=0.0, max_line_chars=max_chars):
        for line in _wrap_text_for_pdf(text, max_line_chars):
            add_text_line(line, size=size, weight=weight, color=color, indent=indent)

    def add_image(path, caption=''):
        nonlocal y
        path = _resolve_image_path(path, base_dir)
        if not path:
            add_paragraph(f'[Missing image] {caption}', color='#A94442')
            return
        try:
            with Image.open(path) as image:
                width_px, height_px = image.size
        except Exception as exc:
            add_paragraph(f'[Unreadable image] {path}: {exc}', color='#A94442')
            return
        if caption:
            add_paragraph(caption, size=8.8, weight='bold', color='#34495E')
        max_w = page_w - left - right
        max_h = min(4.6, page_h - top - bottom - 0.9)
        aspect = width_px / max(float(height_px), 1.0)
        img_w = min(max_w, max_h * aspect)
        img_h = img_w / max(aspect, 0.01)
        if img_h > max_h:
            img_h = max_h
            img_w = img_h * aspect
        ensure_space(img_h + 0.28)
        ax = fig.add_axes([left / page_w, (y - img_h) / page_h, img_w / page_w, img_h / page_h])
        ax.imshow(Image.open(path))
        ax.axis('off')
        y -= img_h + 0.28

    new_page()
    in_code = False
    for raw_line in markdown_text.splitlines():
        line = raw_line.rstrip()
        stripped = line.strip()
        if stripped.startswith('```'):
            in_code = not in_code
            continue
        image_match = re.match(r'!\[([^\]]*)\]\(([^)]+)\)', stripped)
        if image_match:
            add_image(image_match.group(2), caption=image_match.group(1))
            continue
        if not stripped:
            y -= 0.11
            if y < bottom:
                new_page()
            continue
        heading = re.match(r'^(#{1,6})\s+(.*)', stripped)
        if heading and not in_code:
            level = len(heading.group(1))
            text = heading.group(2).strip()
            size = 15 if level == 1 else 12.8 if level == 2 else 11.2
            y -= 0.08
            add_paragraph(text, size=size, weight='bold', color='#1F2D3D', max_line_chars=66)
            y -= 0.05
            continue
        if stripped.startswith('|') and stripped.endswith('|'):
            add_paragraph(stripped, size=7.4, color='#263238', max_line_chars=118)
            continue
        bullet = re.match(r'^([-*+])\s+(.*)', stripped)
        if bullet and not in_code:
            add_paragraph('- ' + bullet.group(2), indent=0.12, max_line_chars=88)
            continue
        ordered = re.match(r'^(\d+)\.\s+(.*)', stripped)
        if ordered and not in_code:
            add_paragraph(f'{ordered.group(1)}. {ordered.group(2)}', indent=0.12, max_line_chars=88)
            continue
        add_paragraph(stripped, size=8.5 if in_code else body_size, color='#263238' if in_code else '#1F2D3D')

    if fig is not None:
        fig.text(0.5, 0.025, str(page_no), ha='center', va='bottom', fontsize=8, fontproperties=font, color='#66707A')
        pdf.savefig(fig, bbox_inches='tight')
    pdf.close()
    return pdf_path


def write_markdown_companion_exports(markdown_path, markdown_text=None, title=None, make_pdf=True):
    """Create .txt and, when possible, .pdf companions next to a Markdown file."""
    markdown_path = os.path.abspath(str(markdown_path))
    markdown_text = _read_text(markdown_path, markdown_text)
    txt_path = os.path.splitext(markdown_path)[0] + '.txt'
    with open(txt_path, 'w', encoding='utf-8') as handle:
        handle.write(markdown_to_plain_text(markdown_text))
    pdf_path = ''
    if make_pdf:
        try:
            pdf_path = write_markdown_pdf(markdown_path, markdown_text=markdown_text, title=title)
        except Exception:
            pdf_path = ''
    return {'txt': txt_path, 'pdf': pdf_path}
