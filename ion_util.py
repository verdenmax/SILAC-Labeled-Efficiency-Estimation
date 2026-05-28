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
    charge,
    is_light: bool,
):
    """返回两个列表：b_ions, y_ions

    每个 b/y 离子位置只发出一根理论 m/z:
      - light (is_light=True):  无 SILAC 偏移 (K/R/P 全无重标)
      - heavy (is_light=False): 全 K + R + P 重标 (silac_add + p_count_local * 6.013813)

    ishave 字段始终为 True (没有 "可能存在 / 不存在" 的二态了),
    保留是为了不改动下游 ms2_match_util.extract_experimental_peaks 的签名.
    """

    h2o_mass = 18.0105646837  # mass.calculate_mass(formula='H2O')

    # 进行解析修饰，其中只有Acetyl修饰需要考虑丰度
    mods = parse_mods(mod_string, modification_map)

    b_ions = []
    y_ions = []

    n = len(sequence)
    # 遍历所有长度，得到所有b,y离子
    for i in range(1, n):
        # ── b 离子 ────────────────────────────────────────────────
        b_composition = mass.Composition(sequence[0:i])
        # pos=0 是 N 端修饰（如 Acetyl[ProteinN-term]）, 所有 b 离子都包含 N 端
        for pos in range(0, i + 1):
            if pos in mods:
                b_composition += mods[pos]
        b_mass = b_composition.mass() - h2o_mass

        if not is_light:
            # 全 K + R 重标
            b_mass += silac_add(sequence[0:i])
            # 全 P 重标 (5C + 1N) ×6.013813 per P
            b_mass += sequence[0:i].count('P') * 6.013813

        b_ions.append(("b", i, b_mass, True))

        # ── y 离子 ────────────────────────────────────────────────
        y_composition = mass.Composition(sequence[-i:])
        # 残基位置 n-i+1..n 在 y_i 范围内; pos = n+1 是 C 端修饰, 所有 y 离子都包含 C 端
        for pos in range(n - i + 1, n + 2):
            if pos in mods:
                y_composition += mods[pos]
        y_mass = y_composition.mass()

        if not is_light:
            y_mass += silac_add(sequence[-i:])
            y_mass += sequence[-i:].count('P') * 6.013813

        y_ions.append(("y", i, y_mass, True))

    return b_ions, y_ions
