import mygene
import pandas as pd

# 导入statis.py中的函数用于获取基因名称
from statis import GeneCompInfo, GetName

class gene_id_converter:
    """
    基因ID转换器类，提供各种基因ID之间的转换功能
    """
    
    @staticmethod
    def convert_ensg_to_gene_names(ensg_ids):
        """
        将ENSG ID列表转换为基因名称
        
        参数:
            ensg_ids: list - ENSG ID列表
            
        返回:
            list - 对应的基因名称列表
        """
        return convert_ensg_to_gene_names(ensg_ids)


def convert_ensg_to_gene_names(ensg_ids):
    """
    将ENSG ID列表转换为基因名称
    
    参数:
        ensg_ids: list - ENSG ID列表
        
    返回:
        list - 对应的基因名称列表
    """
    try:
        # 获取GeneInfo数据
        gene_info = GeneCompInfo()
        gene_names = []
        
        for ensg_id in ensg_ids:
            gene_name = GetName(ensg_id, gene_info)
            if gene_name:
                gene_names.append(gene_name)
            else:
                # 如果找不到名称，返回原始ID
                gene_names.append(ensg_id)
        
        return gene_names
    except Exception as e:
        print(f"转换ENSG ID到基因名称时出错: {str(e)}")
        # 出错时返回原始ID列表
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
        file_path = os.path.join(os.path.dirname(__file__), 'StatOutcome.csv')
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
