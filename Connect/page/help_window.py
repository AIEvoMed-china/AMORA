from PyQt5.QtWidgets import QWidget, QVBoxLayout, QHBoxLayout, QLabel, QTextBrowser, QPushButton
from PyQt5.QtCore import Qt
from page.help_content import build_help_html


class HelpWindow(QWidget):
    """Help window for page tutorials stored in translations.py."""

    def __init__(self, page_name, parent=None):
        super().__init__(parent)
        self.page_name = page_name
        self.initUI()

    def _tr(self, key):
        parent = self.parent()
        if parent is not None and hasattr(parent, '_tr'):
            return parent._tr(key)
        return key

    def _page_key(self, page_name):
        return {
            'Complete Workflow': 'workflow',
            '完整分析流程': 'workflow',
            'Raw Data Analysis': 'raw_data',
            'Data Matrix Analysis': 'raw_data',
            'Gene List Query': 'gene_list',
            'Gene Set Annotation': 'gene_list',
            'Single Gene Search': 'single_gene',
            'Single-Gene Association': 'single_gene',
            'Pathway Set Analysis': 'pathway',
            'Gene Set Enrichment': 'pathway',
            'Gene Set Enrichment Analysis': 'pathway',
            'Visualization Plotting': 'vis',
            'Scientific Visualization': 'vis',
            'AI Assistant': 'ai_assistant',
        }.get(page_name)

    def _localized_page_name(self):
        key = self._page_key(self.page_name)
        if key:
            label = self._tr(f'help_{key}')
            if label != f'help_{key}':
                return label
        return self.page_name

    def initUI(self):
        page_label = self._localized_page_name()
        title_text = self._tr('help_window_title')
        if title_text == 'help_window_title':
            title_text = f'How to use {page_label}'
        else:
            title_text = title_text.format(page=page_label)
        self.setWindowTitle(title_text)
        self.setGeometry(200, 200, 600, 500)
        self.setWindowFlags(Qt.Window | Qt.WindowCloseButtonHint | Qt.WindowMinimizeButtonHint | Qt.WindowMaximizeButtonHint)
        self.setAttribute(Qt.WA_DeleteOnClose)

        layout = QVBoxLayout(self)

        title_label = QLabel(title_text)
        title_label.setStyleSheet("""
            QLabel {
                font-size: 18px;
                font-weight: bold;
                color: #303133;
                padding: 10px;
                border-bottom: 2px solid #409eff;
                margin-bottom: 15px;
            }
        """)
        title_label.setAlignment(Qt.AlignCenter)
        layout.addWidget(title_label)

        self.help_text = QTextBrowser()
        self.help_text.setReadOnly(True)
        self.help_text.setOpenExternalLinks(False)
        self.help_text.setOpenLinks(False)
        self.help_text.anchorClicked.connect(self._on_help_link_clicked)
        self.help_text.setStyleSheet("""
            QTextBrowser {
                font-size: 20px;
                line-height: 1.5;
                padding: 15px;
                background-color: #ffffff;
                border: 1px solid #dcdfe6;
                border-radius: 4px;
            }
        """)

        self.help_text.setHtml(self.get_help_content(self.page_name))
        layout.addWidget(self.help_text)

        close_button = QPushButton(self._tr('btn_close'))
        close_button.setStyleSheet("""
            QPushButton {
                background-color: #409eff;
                color: white;
                border: none;
                padding: 10px 25px;
                border-radius: 4px;
                font-size: 14px;
                font-weight: bold;
                min-width: 100px;
            }
            QPushButton:hover {
                background-color: #66b1ff;
            }
            QPushButton:pressed {
                background-color: #3a8ee6;
            }
        """)
        close_button.clicked.connect(self.close)

        button_layout = QHBoxLayout()
        button_layout.addStretch()
        button_layout.addWidget(close_button)
        button_layout.addStretch()
        layout.addLayout(button_layout)

    def _on_help_link_clicked(self, url):
        parent = self.parent()
        if parent is not None and hasattr(parent, '_on_help_link_clicked'):
            parent._on_help_link_clicked(url)
            self.close()

    def get_help_content(self, page_name):
        """Get localized help HTML from translations.py."""
        key = self._page_key(page_name)
        if key:
            parent = self.parent()
            resource_path_func = getattr(parent, '_help_resource_path', None)
            if resource_path_func is None:
                resource_path_func = lambda relative: relative
            lang = getattr(parent, '_current_lang', 'en') if parent is not None else 'en'
            if key == 'workflow':
                return build_help_html('help_workflow_html', '', resource_path_func, lang)
            translated = self._tr(f'help_{key}_html')
            if translated != f'help_{key}_html':
                return build_help_html(f'help_{key}_html', translated, resource_path_func, lang)
        page_label = self._localized_page_name()
        return f'<h3>{page_label}</h3><p>{self._tr("help_content_missing")}</p>'
