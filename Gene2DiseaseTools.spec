# -*- mode: python ; coding: utf-8 -*-

from PyInstaller.utils.hooks import collect_data_files, collect_submodules, copy_metadata


datas = []
hiddenimports = []


def add_metadata(package_name):
    try:
        datas.extend(copy_metadata(package_name))
    except Exception:
        pass


for package in (
    'biothings_client',
    'mygene',
    'numpy',
    'pandas',
    'gseapy',
    'pydeseq2',
    'PyMuPDF',
):
    add_metadata(package)

try:
    datas += collect_data_files('gseapy')
except Exception:
    pass

# Runtime data read directly by the application.  Do not add generated caches,
# test files, or development-only source directories here.
datas += [
    ('Connect/function/hsa00001_parsed.txt.gz', 'function'),
    ('Connect/function/KEGG.txt', 'function'),
    ('Connect/function/GeneInfo.xlsx', 'function'),
    ('Connect/function/StatOutcome.csv', 'function'),
    ('Connect/sql/species_registry.json', 'sql'),
    ('Connect/sql/gn.txt', 'sql'),
    ('Connect/sql/mmu00001.keg', 'sql'),
    ('Connect/sql/ptr00001.keg', 'sql'),
    ('Connect/sql/pps00001.keg', 'sql'),
    ('Connect/ai/system_prompt.md', 'ai'),
    ('Connect/ai/knowledge_base.md', 'ai'),
    ('Connect/ai/chart_formats.json', 'ai'),
    ('Connect/ai/agent_tools.md', 'ai'),
    ('Connect/ai/custom_plot_sandbox.md', 'ai'),
    ('Connect/ai/external_agent_access.md', 'ai'),
    ('Connect/ai/workflow_faq.md', 'ai'),
    ('Connect/assets/app_icon_lightbridge.ico', 'assets'),
    ('Connect/assets/combo_arrow_down.svg', 'assets'),
    ('Connect/assets/help/*.png', 'assets/help'),
]

hiddenimports += [
    'biothings_client',
    'pandas._libs.interval',
    'importlib.metadata',
    'function.GetInfo',
    'function.statis',
    'statis',
    'function.getdisease',
    'function.species_config',
    'function.species_manager',
    'function.multi_data_manager',
    'function.multiomics',
    'function.report_export',
    'function.vis',
    'function.gene_id_converter',
    'agent',
    'agent.cli',
    'agent.headless',
    'agent.mcp_server',
    'agent.schemas',
    'agent.task_solver',
    'agent.task_understanding',
    'function.pca_variance',
    'fitz',
    'pymupdf',
]
hiddenimports += collect_submodules('mygene')
hiddenimports += collect_submodules('biothings_client')

try:
    hiddenimports += collect_submodules('fitz')
except Exception:
    pass
try:
    hiddenimports += collect_submodules('pymupdf')
except Exception:
    pass


a = Analysis(
    ['Connect\\page\\MainWindow.py'],
    pathex=['Connect', 'Connect/function'],
    binaries=[],
    datas=datas,
    hiddenimports=hiddenimports,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[],
    noarchive=False,
    optimize=0,
)
pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name='Gene2DiseaseTools',
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
    icon='Connect/assets/app_icon_lightbridge.ico',
)
coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=True,
    upx_exclude=[],
    name='Gene2DiseaseTools',
)
