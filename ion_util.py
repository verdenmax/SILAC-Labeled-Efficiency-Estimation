from pyteomics import mass
import pandas as pd
import copy
import logging


def parse_mods(mod_string, modification_map, mass_data):
    """解析修饰字符串为位置:质量字典"""
    mod_dict = {}
    if pd.isna(mod_string):
        return mod_dict
    for mod in mod_string.strip(";").split(";"):
        try:
            pos_str, mod_name = mod.split(",", 1)
            pos = int(pos_str)
            # 修饰质量从 mod_parser 查表

            mass_shift = 0
            # NOTE: 一共就这三种，手动添加上即可
            if mod_name == "Acetyl[ProteinN-term]":
                composition, _ = mass.most_probable_isotopic_composition(
                    formula="H2C2O1", mass_data=mass_data)
            elif mod_name == "Carbamidomethyl[C]":
                composition = mass.Composition(formula="H3C2N1O1")
            elif mod_name == "Oxidation[M]":
                composition = mass.Composition(formula="O1")
            elif mod_name in modification_map:
                composition = modification_map[mod_name]

            mod_dict.setdefault(pos, mass.Composition(formula=""))
            mod_dict[pos] += composition
        except Exception:
            continue
    return mod_dict


def light_mass_calc(comp):
    return comp['C[13]'] * 1.003355


def calc_b_y_ions(sequence: str, mod_string: str, modification_map, best_abundance: float, charge):
    """返回两个列表：b_ions, y_ions"""

    h2o_mass = 18.0105646837  # mass.calculate_mass(formula='H2O')
    protonmass = 1.00727646677
    # 设置好 mass_data
    mass_data = copy.deepcopy(mass.nist_mass)

    # 取出c12和c13的丰度
    c12_mass, c12_abundance = mass_data['C'][12]
    c13_mass, c13_abundance = mass_data['C'][13]

    # 修改丰度，设置C13丰度是之前计算好的最好丰度
    c12_abundance = (c12_abundance + c13_abundance - best_abundance)
    c13_abundance = best_abundance

    # mass_data['C'][0] = c12_mass * c12_abundance + c13_mass * c13_abundance
    mass_data['C'][12] = (c12_mass, c12_abundance)
    mass_data['C'][13] = (c13_mass, c13_abundance)

    # 进行解析修饰，其中只有Acetyl修饰需要考虑丰度
    mods = parse_mods(mod_string, modification_map, mass_data=mass_data)

    b_ions = []
    y_ions = []

    n = len(sequence)
    # 遍历所有长度，得到所有b,y离子
    for i in range(1, n):
        # 先获得b离子的最可能的同位素composition
        b_composition, _ = mass.most_probable_isotopic_composition(
            sequence=sequence[0:i], mass_data=mass_data)
        # b_mass = mass.fast_mass(sequence[0:i], ion_type='b')
        for pos in range(1, i + 1):
            if pos in mods:
                b_composition += mods[pos]

        b_mass = b_composition.mass() - h2o_mass
        b_light_mass = light_mass_calc(b_composition)
        b_ions.append((b_mass, b_light_mass))  # b 离子加质子

        # 获得 y 离子最可能的同位素 composition
        y_composition, _ = mass.most_probable_isotopic_composition(
            sequence=sequence[-i:], mass_data=mass_data)
        # y_mass = mass.fast_mass(sequence[-i:], ion_type='y')
        for pos in range(n-i+1, n+1):
            if pos in mods:
                y_composition += mods[pos]

        y_mass = y_composition.mass()
        y_light_mass = light_mass_calc(y_composition)
        y_ions.append((y_mass, y_light_mass))

    b_ans = [("b", i+1, mass) for i, mass in enumerate(b_ions)]
    y_ans = [("y", i+1, mass) for i, mass in enumerate(y_ions)]
    return b_ans, y_ans
