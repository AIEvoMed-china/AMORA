"""
物种持久化配置管理模块

提供物种注册表的增删改查功能，支持：
- 加载/保存物种配置到 JSON 文件
- 添加新物种（复制 .keg 文件并注册）
- 删除非内置物种
- 重命名物种
- 查询物种信息
"""

import os
import sys
import json
import re
import shutil

try:
    from .resource_paths import resource_root
except ImportError:
    from resource_paths import resource_root


_IS_FROZEN = getattr(sys, 'frozen', False)


def _get_user_data_dir():
    """Return a writable per-user data directory for packaged installs."""
    base_dir = os.environ.get('LOCALAPPDATA') or os.path.join(
        os.path.expanduser('~'), 'AppData', 'Local'
    )
    data_dir = os.path.join(base_dir, 'AMORA')
    legacy_dir = os.path.join(base_dir, 'Gene2DiseaseTools')
    registry = os.path.join('sql', 'species_registry.json')
    if not os.path.isfile(os.path.join(data_dir, registry)) and os.path.isfile(
        os.path.join(legacy_dir, registry)
    ):
        return legacy_dir
    return data_dir


def _get_base_path():
    """获取项目基础路径，支持 PyInstaller 打包环境"""
    return str(resource_root())


def get_resource_path(relative_path):
    """获取资源文件的正确路径，支持 PyInstaller 打包环境"""
    base_path = _get_base_path()
    return os.path.join(base_path, relative_path)


# 默认物种配置（当配置文件不存在时使用）
_DEFAULT_SPECIES = [
    {
        "name": "Human",
        "code": "hsa",
        "kegg_file": "hsa00001_parsed.txt.gz",
        "builtin": True
    },
    {
        "name": "Mus musculus",
        "code": "mmu",
        "kegg_file": "mmu00001.keg",
        "builtin": False
    },
    {
        "name": "Rattus norvegicus",
        "code": "rno",
        "kegg_file": "rno00001.keg",
        "builtin": False
    }
]


class SpeciesManager:
    """物种配置管理器，负责物种注册表的持久化和管理操作"""

    def __init__(self, config_path=None):
        """
        初始化物种管理器

        Parameters
        ----------
        config_path : str, optional
            配置文件路径。默认为 Connect/sql/species_registry.json
        """
        bundled_config_path = get_resource_path(os.path.join('sql', 'species_registry.json'))
        if config_path is None:
            if _IS_FROZEN:
                self.config_path = os.path.join(
                    _get_user_data_dir(), 'sql', 'species_registry.json'
                )
                self.bundled_config_path = bundled_config_path
            else:
                self.config_path = bundled_config_path
                self.bundled_config_path = bundled_config_path
        else:
            self.config_path = config_path
            self.bundled_config_path = bundled_config_path

        # sql 目录路径（用于存放 .keg 文件）
        self.sql_dir = os.path.dirname(self.config_path)
        self.bundled_sql_dir = os.path.dirname(self.bundled_config_path)

    def load_registry(self) -> list:
        """Load species registry, using bundled defaults when user config is absent."""
        for path in (self.config_path, self.bundled_config_path):
            try:
                if not path or not os.path.exists(path):
                    continue

                with open(path, 'r', encoding='utf-8') as f:
                    data = json.load(f)

                species_list = data.get('species', [])
                if species_list:
                    return self._merge_new_bundled_species(species_list, source_path=path)

            except (json.JSONDecodeError, IOError, OSError) as e:
                print(f"[SpeciesManager] load registry failed: {e}; trying fallback")

        return [item.copy() for item in _DEFAULT_SPECIES]

    def _merge_new_bundled_species(self, species_list, *, source_path):
        """Expose newly shipped resources without overwriting user registry rows."""
        result = [dict(item) for item in species_list if isinstance(item, dict)]
        if os.path.normcase(os.path.abspath(source_path)) == os.path.normcase(
            os.path.abspath(self.bundled_config_path)
        ):
            return result
        try:
            with open(self.bundled_config_path, 'r', encoding='utf-8') as handle:
                bundled = json.load(handle).get('species', [])
        except (json.JSONDecodeError, IOError, OSError, AttributeError):
            bundled = _DEFAULT_SPECIES
        existing_codes = {
            str(item.get('code') or '').strip().casefold() for item in result
        }
        for item in bundled:
            code = str(item.get('code') or '').strip().casefold()
            if code and code not in existing_codes:
                result.append(dict(item))
                existing_codes.add(code)
        return result

    def save_registry(self, species_list):
        """
        保存物种列表到 JSON 配置文件

        Parameters
        ----------
        species_list : list
            物种配置列表
        """
        try:
            os.makedirs(os.path.dirname(self.config_path), exist_ok=True)

            data = {"species": species_list}
            with open(self.config_path, 'w', encoding='utf-8') as f:
                json.dump(data, f, ensure_ascii=False, indent=2)

        except (IOError, OSError) as e:
            raise IOError(f"保存配置文件失败: {e}")

    def add_species(self, name, keg_file_source_path) -> tuple:
        """
        添加新物种

        Parameters
        ----------
        name : str
            物种显示名称
        keg_file_source_path : str
            .keg 文件的源路径

        Returns
        -------
        tuple(bool, str)
            (成功与否, 提示信息)
        """
        try:
            # 加载现有配置
            species_list = self.load_registry()

            # 检查名称是否已存在
            existing_names = [s['name'].lower() for s in species_list]
            if name.lower() in existing_names:
                return (False, f"物种 '{name}' 已存在，请使用其他名称")

            # 检查源文件是否存在
            if not os.path.exists(keg_file_source_path):
                return (False, f"源文件不存在: {keg_file_source_path}")

            # 从文件名中提取 code（如 rno00001.keg → code='rno'）
            filename = os.path.basename(keg_file_source_path)
            match = re.match(r'^([a-zA-Z]+)\d+\.keg$', filename)
            if not match:
                return (False, f"无法从文件名 '{filename}' 中提取物种代码，"
                        f"文件名应为类似 'rno00001.keg' 的格式")
            code = match.group(1).lower()

            # 复制 .keg 文件到 sql/ 目录
            dest_path = os.path.join(self.sql_dir, filename)
            os.makedirs(self.sql_dir, exist_ok=True)
            shutil.copy2(keg_file_source_path, dest_path)

            # 添加到配置列表
            new_species = {
                "name": name,
                "code": code,
                "kegg_file": filename,
                "builtin": False
            }
            species_list.append(new_species)

            # 保存配置
            self.save_registry(species_list)

            return (True, f"物种 '{name}' (code={code}) 添加成功")

        except Exception as e:
            return (False, f"添加物种失败: {e}")

    def remove_species(self, name) -> tuple:
        """
        删除物种

        Parameters
        ----------
        name : str
            要删除的物种名称

        Returns
        -------
        tuple(bool, str)
            (成功与否, 提示信息)
        """
        try:
            species_list = self.load_registry()

            # 查找目标物种
            target = None
            target_idx = None
            for idx, s in enumerate(species_list):
                if s['name'].lower() == name.lower():
                    target = s
                    target_idx = idx
                    break

            if target is None:
                return (False, f"物种 '{name}' 不存在")

            # 检查是否为内置物种
            if target.get('builtin', False):
                return (False, f"内置物种 '{name}' 不可删除")

            # 删除对应的 .keg 文件
            kegg_file = target.get('kegg_file', '')
            if kegg_file:
                kegg_path = os.path.join(self.sql_dir, kegg_file)
                if os.path.exists(kegg_path):
                    try:
                        os.remove(kegg_path)
                    except OSError as e:
                        print(f"[SpeciesManager] 删除文件 {kegg_path} 失败: {e}")

            # 从配置列表中移除
            species_list.pop(target_idx)

            # 保存配置
            self.save_registry(species_list)

            return (True, f"物种 '{name}' 已删除")

        except Exception as e:
            return (False, f"删除物种失败: {e}")

    def rename_species(self, old_name, new_name) -> tuple:
        """
        重命名物种

        Parameters
        ----------
        old_name : str
            当前物种名称
        new_name : str
            新物种名称

        Returns
        -------
        tuple(bool, str)
            (成功与否, 提示信息)
        """
        try:
            species_list = self.load_registry()

            # 查找目标物种
            target = None
            for s in species_list:
                if s['name'].lower() == old_name.lower():
                    target = s
                    break

            if target is None:
                return (False, f"物种 '{old_name}' 不存在")

            # 检查是否为内置物种
            if target.get('builtin', False):
                return (False, f"内置物种 '{old_name}' 不可重命名")

            # 检查新名称是否已存在
            existing_names = [s['name'].lower() for s in species_list]
            if new_name.lower() in existing_names:
                return (False, f"物种名称 '{new_name}' 已存在")

            # 更新名称
            target['name'] = new_name

            # 保存配置
            self.save_registry(species_list)

            return (True, f"物种 '{old_name}' 已重命名为 '{new_name}'")

        except Exception as e:
            return (False, f"重命名物种失败: {e}")

    def get_species_names(self) -> list:
        """
        获取所有物种名称列表

        Returns
        -------
        list
            物种名称字符串列表
        """
        species_list = self.load_registry()
        return [s['name'] for s in species_list]

    def get_kegg_file(self, name) -> str:
        """
        获取指定物种的 .keg 文件绝对路径

        Parameters
        ----------
        name : str
            物种名称

        Returns
        -------
        str
            .keg 文件的绝对路径，如果物种不存在则返回空字符串
        """
        species_list = self.load_registry()
        for s in species_list:
            if self._species_names_match(s.get('name', ''), name):
                kegg_file = s.get('kegg_file', '')
                if kegg_file:
                    candidates = [
                        os.path.join(self.sql_dir, kegg_file),
                        os.path.join(self.bundled_sql_dir, kegg_file),
                        get_resource_path(os.path.join('function', kegg_file)),
                    ]
                    for candidate in candidates:
                        if os.path.exists(candidate):
                            return candidate
                    return candidates[0]
                return ''
        return ''

    def get_species_info(self, name) -> dict:
        """
        获取指定物种的完整信息

        Parameters
        ----------
        name : str
            物种名称

        Returns
        -------
        dict
            物种信息字典，如果不存在则返回空字典
        """
        species_list = self.load_registry()
        for s in species_list:
            if self._species_names_match(s.get('name', ''), name):
                return s.copy()
        return {}

    @staticmethod
    def _species_names_match(left, right) -> bool:
        """Match registry names across canonical and legacy species aliases."""
        if str(left or '').strip().casefold() == str(right or '').strip().casefold():
            return True
        try:
            from .species_support import species_profile
            return species_profile(left).taxid == species_profile(right).taxid
        except (ImportError, ValueError, AttributeError):
            return False
