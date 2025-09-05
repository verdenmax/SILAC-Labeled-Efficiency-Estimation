from pyteomics import mass
import logging


class ModificationParser:
    # INFO: 这里不需要考虑这么多
    # 因为只有修饰 'Carbamidomethyl[C]', 'Oxidation[M]', 'Acetyl[ProteinN-term]'
    # 其中遇到修饰 1_13C[Any] 和 2_13C[Any] 应该报错

    """
    示例用法：
    parser = ModificationParser("modifications.txt")
    print(parser.get_composition("Acetyl[K]"))
    print(parser.get_all_mods())
    """

    def __init__(self, filepath):
        logging.info("加载修饰文件 {}".format(filepath))
        self.modifications = {}  # {mod_name: mass}
        self._parse_file(filepath)

    def _parse_file(self, filepath):
        with open(filepath, 'r', encoding='utf-8') as file:
            lines = file.readlines()

        # 解析每一行
        for line in lines:
            line = line.strip()
            mod_name, mass_shift, formula = line.split(' ', 2)
            self.modifications[mod_name] = {
                "mass_shift": mass_shift,
                "formula": formula
            }

    def get_comopsition(self, mod_name):
        """返回这个修饰名的Composition"""
        return mass.Composition(
            formula=self.modifications.get(mod_name, {}).get("formula", ""))

    def get_mass_shift(self, mod_name):
        """返回某个修饰的质量增益"""
        return self.modifications.get(mod_name, {}).get("mass_shift")

    def have_modify(self, mod_name):
        return mod_name in self.modifications

    def get_all_mods(self):
        """返回所有修饰名 + mass_shift + neutral_loss 的三元组列表"""
        return [
            (name, data["mass_shift"], data["formula"])
            for name, data in self.modifications.items()
            if data is not None
        ]
