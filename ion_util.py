from pyteomics import mass
import pandas as pd
import copy
import logging


def parse_mods(mod_string, modification_map):
    """解析修饰字符串为位置:质量字典"""
    mod_dict = {}
    if pd.isna(mod_string):
        return mod_dict
    for mod in mod_string.strip(";").split(";"):
        try:
            pos_str, mod_name = mod.split(",", 1)
            pos = int(pos_str)
            # 修饰质量从 mod_parser 查表

            composition = modification_map[mod_name]

            mod_dict.setdefault(pos, mass.Composition(formula=""))
            mod_dict[pos] += composition
        except Exception:
            continue
    return mod_dict


def silac_add(seq):
    ans = 0

    for amino_acid in seq:
        if amino_acid == 'K':  # 赖氨酸 6.020132 C(-6)13C(6)
            ans += 6.020132
        elif amino_acid == 'R':  # 精氨酸 10.008275  C(-6)N(-4)13C(6)15N(4)
            ans += 10.008275

    return ans


def calc_b_y_ions(
    sequence: str,
    mod_string: str,
    modification_map,
    best_abundance: int,
    charge,
    is_light: bool,
):
    """返回两个列表：b_ions, y_ions"""

    h2o_mass = 18.0105646837  # mass.calculate_mass(formula='H2O')

    # 进行解析修饰，其中只有Acetyl修饰需要考虑丰度
    mods = parse_mods(mod_string, modification_map)

    b_ions = []
    y_ions = []

    n = len(sequence)
    # 遍历所有长度，得到所有b,y离子
    for i in range(1, n):
        # 先获得b离子的最可能的同位素composition
        b_composition = mass.Composition(sequence[0:i])
        # b_mass = mass.fast_mass(sequence[0:i], ion_type='b')
        for pos in range(1, i + 1):
            if pos in mods:
                b_composition += mods[pos]

        b_mass = b_composition.mass() - h2o_mass

        if not is_light:
            b_mass += silac_add(sequence[0:i])

        p_count = sequence[0:i].count('P')
        b_ions.append(("b", i, b_mass, True))  # b 离子加质子
        for i in range(0, p_count):
            b_mass += 6.013813
            if best_abundance > i:
                b_ions.append(("b", i, b_mass, True))  # b 离子加质子
            else:
                b_ions.append(("b", i, b_mass, False))  # b 离子加质子

        # 获得 y 离子最可能的同位素 composition
        y_composition = mass.Composition(sequence[-i:])
        # y_mass = mass.fast_mass(sequence[-i:], ion_type='y')
        for pos in range(n-i+1, n+1):
            if pos in mods:
                y_composition += mods[pos]

        y_mass = y_composition.mass()

        if not is_light:
            y_mass += silac_add(sequence[0:i])

        p_count = sequence[-i:].count('P')
        y_ions.append(("y", i, y_mass, True))
        for i in range(0, p_count):
            y_mass += 6.013813

            if best_abundance > i:
                y_ions.append(("y", i, y_mass, True))
            else:
                y_ions.append(("y", i, y_mass, False))

    return b_ions, y_ions
