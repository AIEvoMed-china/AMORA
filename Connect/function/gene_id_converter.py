import pandas as pd

try:
    from .resource_paths import get_resource_path
except ImportError:
    from resource_paths import get_resource_path

try:
    from .statis import GeneCompInfo, GetName
except ImportError:
    from statis import GeneCompInfo, GetName


class gene_id_converter:
    @staticmethod
    def convert_ensg_to_gene_names(ensg_ids, **kwargs):
        return convert_ensg_to_gene_names(ensg_ids, **kwargs)


def convert_ensg_to_gene_names(ensg_ids, *, use_mygene_fallback=True, cancel_check=None):
    """Map identifiers in order, with an explicit offline bulk-analysis mode."""
    if cancel_check:
        cancel_check()
    if not use_mygene_fallback:
        # Automatic bulk workflows cannot launch an unbounded request per ID.
        # Keep unresolved identifiers and export the mapping audit upstream.
        import re
        data = GeneCompInfo()
        symbols = data['Gene name'].copy()
        symbols.index = symbols.index.astype(str).str.replace(r'\.\d+$', '', regex=True)
        symbols = symbols[~symbols.index.duplicated(keep='first')]
        symbols = symbols.dropna().astype(str).str.strip()
        symbols = symbols[~symbols.str.lower().isin(['', 'nan', 'none', 'unknown'])]
        lookup = symbols.to_dict()
        converted = []
        for index, identifier in enumerate(ensg_ids):
            if cancel_check and index % 1000 == 0:
                cancel_check()
            key = re.sub(r'\.\d+$', '', str(identifier).strip())
            converted.append(lookup.get(key, identifier))
        if cancel_check:
            cancel_check()
        return converted
    try:
        gene_info = GeneCompInfo()
        return [GetName(identifier, gene_info) or identifier for identifier in ensg_ids]
    except Exception as exc:
        print(f'Gene ID conversion failed: {exc}')
        return ensg_ids


def convert_gene_names_to_ensg(gene_names):
    """
    将基因名称列表转换为ENSG ID
    
    参数:
        gene_names: list - 基因名称列表
        
    返回:
        converted_ensg_ids: list - 转换后的ENSG ID列表
    """
    try:
        import os
        import pandas as pd
        
        # 读取StatOutcome.csv文件
        file_path = get_resource_path('function/StatOutcome.csv')
        df = pd.read_csv(file_path)
        
        # 构建基因名到ENSG ID的映射
        gene_to_ensg = {}
        for _, row in df.iterrows():
            gene_name = row['Gene name']
            ensg_id = row['Gene_ID']
            if pd.notna(gene_name) and pd.notna(ensg_id):
                gene_to_ensg[gene_name.strip().upper()] = ensg_id.strip()
        
        converted_ensg_ids = []
        
        # 处理输入的基因名列表
        for gene_name in gene_names:
            upper_gene = gene_name.strip().upper()
            if upper_gene in gene_to_ensg:
                converted_ensg_ids.append(gene_to_ensg[upper_gene])
        
        return converted_ensg_ids
        
    except Exception:
        return []
