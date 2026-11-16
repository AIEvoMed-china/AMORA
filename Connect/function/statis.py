import pandas as pd
import numpy as np
import os
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

try:
    from .resource_paths import get_resource_path
except ImportError:
    from resource_paths import get_resource_path

def _resource_path(filename):
    return get_resource_path(os.path.join('function', filename))

def GeneCompInfo(): #读入总基因   
    data=pd.read_excel(_resource_path("GeneInfo.xlsx"),header=0,index_col=0)
    return data

def GTypeG(data):#整理排序基因，并导出至桌面StatOutcome.csv
    gene_type=data['Gene type']

    counts=gene_type.value_counts()
    #print(counts)
    NeedOrder=['protein_coding', 'lncRNA']
    OType=[t for t in counts.index if t not in NeedOrder]
    Outcome=NeedOrder+OType

    data_sorted=data[[ 'Gene name', 'Gene type']].copy()
    data_sorted['Gene type']=pd.Categorical(
        data_sorted['Gene type'],
        categories=Outcome,
        ordered=True
    )
    data_sorted=data_sorted.sort_values('Gene type')
    data_sorted.to_csv(r"C:\Users\ren_s\Desktop\StatOutcome.csv")

def CSV_Read(datafile): #读入CSV文件
    data=pd.read_csv(datafile,sep=',',index_col=0)
    return data

def GetName(Gene_ID, data, use_mygene_fallback=True):#根据Gene_ID获取Gene name，支持mygene回退搜索
    """
    根据Gene_ID获取Gene name
    
    参数:
        Gene_ID: 基因ID（如ENSG ID）
        data: GeneInfo数据DataFrame
        use_mygene_fallback: 是否使用mygene作为回退搜索（默认True）
    
    返回:
        基因名称字符串，如果找不到则返回None
    """
    #print(data)
    #print("所有列名:", [col for col in data.columns])
    #print(data.index)
    
    # 首先尝试在本地数据中查找
    if Gene_ID in data.index:
        gene_info = data.loc[Gene_ID]
        # 如果匹配到多行，取第一行
        if isinstance(gene_info, pd.DataFrame):
            gene_info = gene_info.iloc[0]
        gene_name = gene_info['Gene name']
        # 统一转为标量字符串再判断
        gene_name_str = str(gene_name).strip() if gene_name is not None and str(gene_name).lower() not in ('nan', 'none') else ''
        if gene_name_str and gene_name_str.lower() != 'unknown':
            return gene_name_str
    
    # 如果本地查找失败且允许使用mygene回退
    if use_mygene_fallback and Gene_ID and str(Gene_ID).strip():
        try:
            # 使用mygene库搜索ENSG ID对应的基因名
            import mygene
            mg = mygene.MyGeneInfo()
            
            # 查询基因信息
            result = mg.getgene(Gene_ID, fields='symbol')
            
            if result and 'symbol' in result:
                gene_name = result['symbol']
                if gene_name and str(gene_name).strip():
                    return str(gene_name).strip()
                    
        except Exception as e:
            # mygene查询失败，记录错误但不中断程序
            print(f"Warning: MyGene search failed for {Gene_ID}: {str(e)}")
            pass
    
    # 如果所有方法都失败，返回None
    return None


def GetNameWithCache(Gene_ID, data, name_cache=None, use_mygene_fallback=True):
    """
    带缓存的基因名查找函数，避免重复查询
    
    参数:
        Gene_ID: 基因ID
        data: GeneInfo数据DataFrame
        name_cache: 缓存字典（可选）
        use_mygene_fallback: 是否使用mygene回退
    
    返回:
        基因名称字符串
    """
    if name_cache is not None and Gene_ID in name_cache:
        return name_cache[Gene_ID]
    
    gene_name = GetName(Gene_ID, data, use_mygene_fallback)
    
    if name_cache is not None:
        name_cache[Gene_ID] = gene_name if gene_name else Gene_ID
    
    return gene_name if gene_name else Gene_ID



if __name__ == '__main__':
    file=r"C:\MyWork\Connect\function\StatOutcome.csv"
    a=CSV_Read(file)
    ID='ENSG00000172156'
    name=GetName(ID,a)
    print(name)
