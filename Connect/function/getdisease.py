# 1. 必要的导入
import requests
import json
import argparse
from typing import Dict, List
import mygene

import time

class AdvancedGraphQLClient:
    """基础的GraphQL客户端实现，包含重试机制"""
    def __init__(self, url=None, timeout=30, max_retries=3):
        # 如果url为None，使用默认值
        if url is None:
            url = "https://api.platform.opentargets.org/api/v4/graphql"
        
        # 验证URL格式
        if not url.startswith(('http://', 'https://')):
            raise ValueError(f"无效的URL格式: {url}。URL必须以http://或https://开头。")
        
        self.url = url
        self.timeout = timeout
        self.max_retries = max_retries
        self.headers = {
            "Content-Type": "application/json"
        }
    
    def execute_query(self, query: str, variables: Dict = None) -> Dict:
        """执行GraphQL查询，带重试机制"""
        payload = {
            "query": query,
            "variables": variables or {}
        }
        
        last_exception = None
        for attempt in range(self.max_retries):
            try:
                response = requests.post(self.url, headers=self.headers, json=payload, timeout=self.timeout)
                
                if response.status_code != 200:
                    # 打印完整的响应内容，以便调试
                    print(f"服务器响应状态码: {response.status_code}")
                    print(f"服务器响应内容: {response.text}")
                    response.raise_for_status()  # 抛出HTTP错误
                
                return response.json()
            except requests.exceptions.MissingSchema:
                raise ValueError(f"无效的URL格式: {self.url}。URL必须包含完整的协议前缀(http://或https://)。")
            except (requests.exceptions.ConnectionError, requests.exceptions.Timeout) as e:
                last_exception = e
                if attempt < self.max_retries - 1:
                    # 等待后重试，递增等待时间
                    time.sleep(2 * (attempt + 1))
                    continue
            except requests.exceptions.HTTPError as e:
                raise Exception(f"GraphQL服务器返回错误: {e}\n响应内容: {response.text if 'response' in locals() else '无'}")
            except Exception as e:
                raise Exception(f"执行GraphQL查询时发生错误: {str(e)}")
        
        # 所有重试都失败后抛出最后一个异常
        if isinstance(last_exception, requests.exceptions.Timeout):
            raise TimeoutError(f"连接到GraphQL服务器超时(已重试{self.max_retries}次): {self.url}")
        elif isinstance(last_exception, requests.exceptions.ConnectionError):
            raise ConnectionError(f"无法连接到GraphQL服务器(已重试{self.max_retries}次): {self.url}")
        raise Exception(f"查询失败: {str(last_exception)}")

class ResilientGraphQLClient:
    def __init__(self, url: str = None):
        self.client = AdvancedGraphQLClient(url=url)
    
    def query_with_retry(self, query: str, variables: Dict = None) -> Dict:
        """执行GraphQL查询（不使用重试机制）"""
        return self.client.execute_query(query, variables)

# 2. 查询构建器模式
class QueryBuilder:
    def __init__(self, operation: str = "query"):
        self.operation = operation
        self.name = None
        self.variables = {}
        self.fields = []
        self.fragments = {}
    
    def set_name(self, name: str):
        self.name = name
        return self
    
    def add_variable(self, name: str, type: str):
        self.variables[name] = type
        return self
    
    def add_fragment(self, name: str, on_type: str, fields: List[str]):
        self.fragments[name] = {
            "on": on_type,
            "fields": fields
        }
        return self
    
    def add_field(self, field: str):
        self.fields.append(field)
        return self
    
    def build(self) -> str:
        # 构建查询字符串
        parts = [self.operation]
        
        if self.name:
            parts.append(self.name)
        
        if self.variables:
            var_str = ", ".join([f"${k}: {v}" for k, v in self.variables.items()])
            parts.append(f"({var_str})")
        
        parts.append("{")
        
        # 添加字段
        for field in self.fields:
            parts.append(f"  {field}")
        
        parts.append("}")
        
        return "\n".join(parts)

# 使用示例 - 针对Open Targets Platform API的查询
# 添加疾病相关字段
query = """
query GetGeneInfo($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    approvedName
    associatedDiseases {
      rows {
        disease {
          id
          name
        }
        score
      }
    }
  }
}
"""

# 批量查询多个基因的GraphQL查询
batch_query_template = """
query GetGeneInfoBatch($ensemblIds: [String!]!) {{
  targets(ensemblIds: $ensemblIds) {{
    id
    approvedSymbol
    approvedName
    associatedDiseases {{
      rows {{
        disease {{
          id
          name
        }}
        score
      }}
    }}
  }}
}}
"""


def get_gene_diseases(gene_symbol: str, url: str = None, species: str = 'human') -> Dict:
    """获取指定基因对应的疾病信息"""
    # 使用mygene库将基因名称转换为Ensembl ID
    mg = mygene.MyGeneInfo()
    
    try:
        # 查询基因信息，获取ensembl.gene字段
        query_species = species if species else 'human'
        result = mg.query(gene_symbol, scopes='symbol', fields='ensembl.gene', species=query_species)
        
        ensembl_id = None
        if result and 'hits' in result and len(result['hits']) > 0:
            hit = result['hits'][0]
            if 'ensembl' in hit:
                ensembl_data = hit['ensembl']
                # ensembl可能是列表或字典
                if isinstance(ensembl_data, list):
                    ensembl_id = ensembl_data[0].get('gene') if ensembl_data else None
                elif isinstance(ensembl_data, dict):
                    ensembl_id = ensembl_data.get('gene')
        
        if not ensembl_id:
            # 如果无法通过mygene获取，返回空结果
            return {"data": {"target": None}}
            
    except Exception as e:
        # mygene查询失败，返回空结果
        return {"data": {"target": None}}
    
    # 创建GraphQL客户端
    client = AdvancedGraphQLClient(url=url)
    
    # 执行查询
    variables = {"ensemblId": ensembl_id}
    result = client.execute_query(query, variables)
    
    return result


def get_gene_diseases_batch(gene_symbols: list, url: str = None, species: str = 'human') -> Dict:
    """批量获取多个基因对应的疾病信息（优化性能）"""
    # 使用mygene库将基因名称转换为Ensembl ID
    mg = mygene.MyGeneInfo()
    
    try:
        # 批量查询基因信息
        query_species = species if species else 'human'
        results = mg.query(gene_symbols, scopes='symbol', fields='ensembl.gene', species=query_species)
        
        # 收集所有Ensembl ID
        ensembl_ids = []
        for result in results:
            if result and 'hits' in result and len(result['hits']) > 0:
                hit = result['hits'][0]
                if 'ensembl' in hit:
                    ensembl_data = hit['ensembl']
                    # ensembl可能是列表或字典
                    if isinstance(ensembl_data, list):
                        ensembl_id = ensembl_data[0].get('gene') if ensembl_data else None
                    elif isinstance(ensembl_data, dict):
                        ensembl_id = ensembl_data.get('gene')
                    
                    if ensembl_id:
                        ensembl_ids.append(ensembl_id)
        
        if not ensembl_ids:
            # 如果无法通过mygene获取，返回空结果
            return {"data": {"targets": []}}
        
        # 创建GraphQL客户端
        client = AdvancedGraphQLClient(url=url)
        
        # 执行批量查询
        variables = {"ensemblIds": ensembl_ids}
        result = client.execute_query(batch_query_template, variables)
        
        return result
        
    except Exception as e:
        # 查询失败，返回空结果
        print(f"批量查询失败: {str(e)}")
        return {"data": {"targets": []}}


def display_gene_diseases(gene_symbol: str, url: str = None):
    """获取并显示指定基因对应的疾病信息"""
    print(f"\n=== 查询基因 '{gene_symbol}' 的疾病信息 ===")
    
    # 直接使用已知的Ensembl ID进行测试
    gene_to_ensembl = {
        "BRCA1": "ENSG00000012048",
        "TP53": "ENSG00000141510",
        "EGFR": "ENSG00000146648"
    }
    
    ensembl_id = gene_to_ensembl.get(gene_symbol, gene_symbol)
    print(f"使用Ensembl ID: {ensembl_id}")
    
    try:
        # 直接创建GraphQL客户端，不使用重试机制，以便查看详细错误
        client = AdvancedGraphQLClient(url=url)
        
        # 查询语句
        query = """
        query GetGeneInfo($ensemblId: String!) {
          target(ensemblId: $ensemblId) {
            id
            approvedSymbol
            approvedName
            associatedDiseases {
              rows {
                disease {
                  id
                  name
                }
                score
              }
            }
          }
        }
        """
        
        # 执行查询
        variables = {"ensemblId": ensembl_id}
        result = client.execute_query(query, variables)
        
        # 显示完整的查询结果，以便调试
        print(f"查询结果: {result}")
        
        # 解析结果
        if "data" in result:
            # 检查当前的结果结构
            if "target" in result["data"]:
                gene_data = result["data"]["target"]
                
                if gene_data:
                    print(f"基因ID: {gene_data.get('id', 'N/A')}")
                    print(f"基因符号: {gene_data.get('approvedSymbol', 'N/A')}")
                    print(f"基因名称: {gene_data.get('approvedName', 'N/A')}")
                    
                    # 检查是否有疾病相关信息
                    if 'associatedDiseases' in gene_data:
                        associated_diseases = gene_data['associatedDiseases']
                        if associated_diseases and 'rows' in associated_diseases:
                            diseases = associated_diseases['rows']
                            if diseases:
                                print(f"\n相关疾病 ({len(diseases)}个):")
                                print("-" * 60)
                                print(f"{'疾病名称':<40} {'关联分数':<10}")
                                print("-" * 60)
                                
                                for disease in diseases:
                                    disease_info = disease.get('disease', {})
                                    disease_name = disease_info.get('name', 'N/A')
                                    score = disease.get('score', 'N/A')
                                    print(f"{disease_name:<40} {score:<10}")
                            else:
                                print("\n未找到相关疾病信息")
                        else:
                            print("\n未找到相关疾病信息")
                    elif 'diseases' in gene_data:
                        diseases = gene_data['diseases']
                        if diseases:
                            print(f"\n相关疾病 ({len(diseases)}个):")
                            print("-" * 60)
                            print(f"{'疾病名称':<40} {'关联分数':<10}")
                            print("-" * 60)
                            
                            for disease in diseases:
                                disease_name = disease.get('name', 'N/A')
                                score = disease.get('confidenceScore', 'N/A')
                                print(f"{disease_name:<40} {score:<10}")
                        else:
                            print("\n未找到相关疾病信息")
                    else:
                        print("\n未找到相关疾病信息")
                else:
                    print(f"未找到基因 '{gene_symbol}'")
            else:
                print(f"查询结果中未找到基因信息")
        elif "errors" in result:
            print(f"GraphQL查询出错: {result['errors']}")
        else:
            print(f"查询结果格式错误: {result}")
            
    except Exception as e:
        print(f"查询失败: {str(e)}")
        print(f"错误类型: {type(e).__name__}")
        import traceback
        traceback.print_exc()


def test_gene_mapping():
    """测试基因映射功能"""
    import pandas as pd
    import os
    
    print("开始测试基因映射功能...")
    
    # 获取statoutcome.csv文件路径
    statoutcome_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'StatOutcome.csv')
    print(f"文件路径: {statoutcome_path}")
    
    # 检查文件是否存在
    if os.path.exists(statoutcome_path):
        print("文件存在！")
        
        # 读取文件
        df = pd.read_csv(statoutcome_path)
        print(f"文件读取成功！包含 {len(df)} 行数据")
        
        # 创建基因名称到Ensembl ID的映射字典
        gene_to_ensembl = {}
        for _, row in df.iterrows():
            gene_name = row['Gene name']
            gene_id = row['Gene_ID']
            if pd.notna(gene_name) and gene_name.strip():
                gene_to_ensembl[gene_name.strip()] = gene_id
        
        print(f"创建映射字典成功！包含 {len(gene_to_ensembl)} 个基因映射")
        
        # 测试几个已知基因
        test_genes = ["TP53", "BRCA1", "EGFR"]
        
        for gene in test_genes:
            if gene in gene_to_ensembl:
                print(f"基因 {gene} 对应的Ensembl ID: {gene_to_ensembl[gene]}")
            else:
                print(f"未找到基因 {gene} 的映射")
    else:
        print("文件不存在！")

# 主程序入口
if __name__ == "__main__":
    # 创建命令行参数解析器
    parser = argparse.ArgumentParser(description="获取指定基因对应的疾病信息")
    parser.add_argument("--genes", nargs="+", default=["BRCA1", "TP53", "EGFR"], help="要查询的基因符号列表")
    parser.add_argument("--url", type=str, default=None, help="GraphQL服务器地址")
    parser.add_argument("--test-mapping", action="store_true", help="测试基因映射功能")
    
    # 解析命令行参数
    args = parser.parse_args()
    
    if args.test_mapping:
        # 测试基因映射功能
        test_gene_mapping()
    else:
        # 使用用户指定的基因符号和服务器地址
        genes_to_query = args.genes
        graphql_url = args.url
        
        print(f"使用GraphQL服务器: {graphql_url or '默认服务器'}")
        
        # 查询每个基因的疾病信息
        for gene in genes_to_query:
            display_gene_diseases(gene, graphql_url)