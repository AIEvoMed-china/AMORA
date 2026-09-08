"""
物种配置模块 - 定义各物种的数据库和映射文件路径

当前状态：
- Human: 完全支持
- Mouse: 需要以下文件（待补充）
  - mmu00001_parsed.txt.gz (KEGG Mouse pathways)
    来源: https://www.genome.jp/kegg-bin/download_htext?htext=mmu00001&format=htext
  - mouse_gene_info.xlsx (Mouse gene ID mapping)
    来源: https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Mus_musculus.gene_info.gz
  - 或使用 Ensembl BioMart: https://www.ensembl.org/biomart/martview
    选择 Mouse genes (GRCm39) → Attributes: Gene stable ID, Gene name
- Microorganism: 需要以下文件（待补充）
  - 基因注释: 取决于具体物种，通常从 NCBI/UniProt 获取
  - KEGG通路: https://www.genome.jp/kegg/catalog/org_list.html 选择对应物种代码
"""

SPECIES_CONFIG = {
    'Human': {
        'code': 'hsa',
        'mygene_species': 'human',
        'taxid': '9606',
        'ensembl_prefix': 'ENSG',
        'kegg_file': 'hsa00001_parsed.txt.gz',
        'gene_info_file': 'GeneInfo.xlsx',
        'id_mapping_file': 'StatOutcome.csv',
        'supported': True,
    },
    'Mus musculus': {
        'code': 'mmu',
        'mygene_species': 'mouse',
        'taxid': '10090',
        'ensembl_prefix': 'ENSMUSG',
        'kegg_file': 'mmu00001.keg',  # 原始 KEGG 格式，使用 read_kegg_keg_file() 解析
        'gene_info_file': 'mouse_gene_info.xlsx',  # 需要准备
        'id_mapping_file': 'mouse_id_mapping.csv',  # 需要准备
        'supported': True,  # KEGG通路查询已支持
    },
    'Rattus norvegicus': {
        'code': 'rno',
        'mygene_species': 'rat',
        'taxid': '10116',
        'ensembl_prefix': 'ENSRNOG',
        'kegg_file': 'rno00001.keg',
        'gene_info_file': None,
        'id_mapping_file': None,
        'supported': True,
    },
    'rat': {
        'code': 'rno',
        'mygene_species': 'rat',
        'taxid': '10116',
        'ensembl_prefix': 'ENSRNOG',
        'kegg_file': 'rno00001.keg',
        'gene_info_file': None,
        'id_mapping_file': None,
        'supported': True,
    },
    'Microorganism': {
        'code': None,  # 需要用户指定具体物种
        'mygene_species': None,
        'taxid': None,
        'ensembl_prefix': None,
        'kegg_file': None,
        'gene_info_file': None,
        'id_mapping_file': None,
        'supported': False,
    },
    'Numeric Only': {
        'code': None,
        'mygene_species': None,
        'taxid': None,
        'ensembl_prefix': None,
        'kegg_file': None,
        'gene_info_file': None,
        'id_mapping_file': None,
        'supported': True,  # 纯数值不需要映射文件
    },
}


def get_species_config(species_name):
    """获取指定物种的配置"""
    try:
        from .species_support import species_profile
    except ImportError:
        try:
            from function.species_support import species_profile
        except ImportError:
            species_profile = None
    if species_profile is not None:
        try:
            canonical = species_profile(species_name).canonical_name
            lookup_name = 'Human' if canonical == 'Homo sapiens' else canonical
            return SPECIES_CONFIG.get(lookup_name, SPECIES_CONFIG['Human'])
        except ValueError:
            pass
    return SPECIES_CONFIG.get(species_name, SPECIES_CONFIG['Human'])


def is_species_supported(species_name):
    """检查物种是否完全支持"""
    config = SPECIES_CONFIG.get(species_name)
    return config is not None and config.get('supported', False)
