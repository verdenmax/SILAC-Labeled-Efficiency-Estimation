from pyteomics import mass
import pandas as pd


def parse_mods(mod_string, modification_map):
    """解析修饰字符串为位置:质量字典"""
    mod_dict = {}
    if pd.isna(mod_string):
        return mod_dict
    for mod in mod_string.strip(";").split(";"):
        if not mod:
            continue
        pos_str, _mod_name = mod.split(",", 1)
        pos = int(pos_str)
        # modification_map 由 spec_util.modification_to_compositon_map 生成，
        # key 是完整的 "pos,mod_name" 字符串，因此这里也用完整字符串查找
        if mod not in modification_map:
            raise KeyError(
                f"未在 modification_map 中找到修饰 {mod!r}，"
                "请确认 modification 文件已正确加载")
        mod_dict.setdefault(pos, mass.Composition(formula=""))
        mod_dict[pos] += modification_map[mod]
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
        # pos=0 是 N 端修饰（如 Acetyl[ProteinN-term]），所有 b 离子都包含 N 端，
        # 因此从 0 开始遍历
        for pos in range(0, i + 1):
            if pos in mods:
                b_composition += mods[pos]

        b_mass = b_composition.mass() - h2o_mass

        if not is_light:
            b_mass += silac_add(sequence[0:i])

        p_count = sequence[0:i].count('P')
        b_ions.append(("b", i, b_mass, True))  # b 离子加质子
        for j in range(0, p_count):
            # P 重标 6.013813 C(-5)N(-1)13C(5)15N(1)
            b_mass += 6.013813
            if best_abundance > j:
                b_ions.append(("b", i, b_mass, True))  # b 离子加质子
            else:
                b_ions.append(("b", i, b_mass, False))  # b 离子加质子

        # 获得 y 离子最可能的同位素 composition
        y_composition = mass.Composition(sequence[-i:])
        # y_mass = mass.fast_mass(sequence[-i:], ion_type='y')
        # 残基位置 n-i+1..n 在 y_i 范围内；pos = n+1 是 C 端修饰，所有 y 离子都包含 C 端
        for pos in range(n-i+1, n+2):
            if pos in mods:
                y_composition += mods[pos]

        y_mass = y_composition.mass()

        if not is_light:
            y_mass += silac_add(sequence[-i:])

        p_count = sequence[-i:].count('P')
        y_ions.append(("y", i, y_mass, True))
        for j in range(0, p_count):
            # P 重标 6.013813 C(-5)N(-1)13C(5)15N(1)
            y_mass += 6.013813

            if best_abundance > j:
                y_ions.append(("y", i, y_mass, True))
            else:
                y_ions.append(("y", i, y_mass, False))

    return b_ions, y_ions
