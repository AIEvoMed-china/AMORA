"""
多组数据管理模块
支持多数据源加载、管理和按条件分组，为多组数据比较可视化提供数据支撑。
"""
import pandas as pd
import os


class MultiDataManager:
    """管理多个数据集，支持添加/删除/分组操作"""
    
    def __init__(self):
        self._datasets = {}  # {name: DataFrame}
    
    def add_dataset(self, name, dataframe):
        """添加数据集"""
        if not isinstance(dataframe, pd.DataFrame):
            raise ValueError("dataframe must be a pandas DataFrame")
        self._datasets[name] = dataframe
        return True
    
    def add_dataset_from_file(self, file_path, name=None):
        """从文件加载并添加数据集"""
        if name is None:
            name = os.path.splitext(os.path.basename(file_path))[0]
        
        ext = os.path.splitext(file_path)[1].lower()
        if ext == '.csv':
            df = pd.read_csv(file_path, index_col=0)
        elif ext in ['.xlsx', '.xls']:
            df = pd.read_excel(file_path, index_col=0)
        elif ext == '.tsv':
            df = pd.read_csv(file_path, sep='\t', index_col=0)
        elif ext == '.txt':
            # 自动检测分隔符：先尝试 tab，再尝试逗号
            try:
                df = pd.read_csv(file_path, sep='\t', index_col=0)
                if len(df.columns) == 0:
                    df = pd.read_csv(file_path, sep=',', index_col=0)
            except Exception:
                df = pd.read_csv(file_path, sep=',', index_col=0)
        else:
            raise ValueError(f"Unsupported file format: {ext}. Supported: .csv, .tsv, .txt, .xlsx, .xls")
        
        # 避免重名
        base_name = name
        counter = 1
        while name in self._datasets:
            name = f"{base_name}_{counter}"
            counter += 1
        
        self._datasets[name] = df
        return name
    
    def remove_dataset(self, name):
        """删除数据集"""
        if name in self._datasets:
            del self._datasets[name]
            return True
        return False
    
    def get_dataset(self, name):
        """获取指定数据集"""
        return self._datasets.get(name, None)
    
    def get_all_names(self):
        """获取所有数据集名称"""
        return list(self._datasets.keys())
    
    def get_dataset_count(self):
        """获取数据集数量"""
        return len(self._datasets)
    
    def split_by_column(self, dataset_name, column):
        """按指定列的值将数据集拆分为多组"""
        df = self._datasets.get(dataset_name)
        if df is None:
            return {}
        if column not in df.columns:
            return {}
        
        groups = {}
        for value in df[column].unique():
            group_name = f"{dataset_name}_{value}"
            groups[group_name] = df[df[column] == value]
        return groups
    
    def clear_all(self):
        """清空所有数据集"""
        self._datasets.clear()
