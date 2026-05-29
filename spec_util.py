from pyteomics import mass
import pandas as pd
import IsoSpecPy
import logging


def filter_label_light(df):
    # 筛选 Label 列包含 1| 的行，即轻标
    filtered_df = df[df['Label'].str.contains(r'1\|', na=False)]
    return filtered_df


# 将pfind-filtered 文件中的File_Name 转化为 scanid和 specfilename 的格式
def pFind_Filtered_FileName_to_scanid_filename(fileName):
    specfilename, scanid, *_c = fileName.split('.')
    return specfilename, scanid


# 如果找到了不支持的修饰，返回True
def check_modify(modification, modificationParser):
    if not pd.isna(modification):
        for x in modification.split(';')[:-1]:
            if not modificationParser.have_modify(x.split(',')[1]):
                return True

    return False


# 将修饰字符串，根据modificationParser 中记录，转化为 Compostion 类
def modification_to_compositon(modification, modificationParser):
    ans = mass.Composition(formula="")
    if not pd.isna(modification):
        for x in modification.split(';')[:-1]:
            ans += modificationParser.get_comopsition(x.split(',')[1])

    return ans


# 将修饰字符串，根据modificationParser 中记录，转化为 Compostion 类
def modification_to_compositon_map(modification, modificationParser):
    ans = {}
    if not pd.isna(modification):
        for x in modification.split(';')[:-1]:
            ans[x] = modificationParser.get_comopsition(x.split(',')[1])

    return ans


# 将修饰质量转化为质荷比
# 其中 mass.calculate_mass(formula='H+') 就是 1.00727646677
def mass_to_mz(mz, charge):
    return (mz + 1.00727646677 * charge) / charge


# 将compositon 转化为 formula 字符串
def composition_to_formula(comp):
    # 按照 Hill 顺序：C, H, 然后其余按字母
    elements = list(comp.keys())
    formula = ''
    for elem in elements:
        count = comp[elem]
        formula += f'{elem}{count}'

    return formula


# 将接近的mz合并，并且保留丰度最大的那个
def merge_close_mz(mz_abundance_pairs, threshold=0.01):
    """
    合并接近的 m/z 值

    参数:
        mz_abundance_pairs: 包含 (mz, abundance) 元组的列表
        threshold: 合并阈值 (Da)

    返回:
        合并后的 (mz, abundance) 列表，按 mz 排序
    """
    if not mz_abundance_pairs:
        return []

    # 按 m/z 排序
    sorted_pairs = sorted(mz_abundance_pairs, key=lambda x: x[0])

    merged = []
    current_mz, current_abundance = sorted_pairs[0]

    for mz, abundance in sorted_pairs[1:]:
        if mz - current_mz < threshold:
            # 合并到当前峰，保留丰度较大的
            if abundance > current_abundance:
                current_mz = mz
                current_abundance = abundance
        else:
            # 添加当前峰到结果，开始新的峰
            merged.append((current_mz, current_abundance))
            current_mz = mz
            current_abundance = abundance

    # 添加最后一个峰
    merged.append((current_mz, current_abundance))

    # 2. 按丰度降序排序
    merged.sort(key=lambda x: -x[1])  # 按丰度降序排序

    # NOTE: 这里修改为了返回 (mz, abundance)
    return merged


# 计算出同位素分布质荷比
# FIXME: 现在使用库pyteomics 来计算同位素分布，较慢
# 之后应该修改为IsoSpecPy
def calc_isotopic_mz(isotopic, charge, modified_mass):

    # 创建 (mz, abundance) 对的列表
    mz_abundance_pairs = [(mass_to_mz(mz + modified_mass, charge), abundance)
                          for mz, abundance in isotopic]

    # 合并接近的峰
    merged_peaks = merge_close_mz(mz_abundance_pairs, threshold=0.01)

    return merged_peaks


def calc_isotopic_mz_ref(composition, abundance_threshold):
    # 根据compositon，获得所有门槛大于abundance_threshold的composition

    formula = composition_to_formula(composition)

    iso = IsoSpecPy.IsoTotalProb(formula=formula,
                                 prob_to_cover=abundance_threshold,
                                 get_confs=False)

    # distribution = mass.mass.isotopologues(
    #     composition=composition,
    #     overall_threshold=abundance_threshold,
    #     report_abundance=True
    # )
    #
    # tot_isotopic = []
    # # 根据distribution的每个comp计算出质荷比
    # for (comp, abundance) in distribution:
    #     tot_isotopic.append({comp.mass(), abundance})
    #
    return iso


# 会返回不同丰度对应的同位素峰簇
def calc_peptide_isotopic_mass(sequence, modification,
                               charge, abundance_threshold,
                               modification_composition,
                               include_p_shift: bool = True):
    """
        计算出一个序列的所有同位素质量
        按照给定的同位素分布

        include_p_shift:
            True  → fullP: K + R + 全部 P 都重标 (现有行为)
            False → zeroP: 只重标 K + R, P 完全不偏移
    """
    # 先根据序列，获得组成成分
    composition = mass.Composition(sequence)

    # composition 添加 修饰的组成成分
    composition += modification_composition

    # 轻标母离子同位素分布
    base_iso = calc_isotopic_mz_ref(
        composition, abundance_threshold=abundance_threshold)

    # 记录这个C13_abundance对应的所有同位素峰
    result = {}

    # 整条肽段的 SILAC 偏移
    #   fullP (include_p_shift=True):  K + R + 全 P 重标
    #   zeroP (include_p_shift=False): K + R 重标, P 不动
    modified_mass = 0.0
    for amino_acid in sequence:
        if amino_acid == 'K':  # 赖氨酸重标 6.020132 C(-6)13C(6)
            modified_mass += 6.020132
        elif amino_acid == 'R':  # 精氨酸重标 10.008275  C(-6)N(-4)13C(6)15N(4)
            modified_mass += 10.008275
        elif amino_acid == 'P' and include_p_shift:
            # 脯氨酸全 P 重标 6.013813 C(-5)N(-1)13C(5)15N(1)
            modified_mass += 6.013813

    # 返回 dict 形态是为了兼容 match_isotopic_pattern 的接口
    # (它会遍历 dict.items()).
    # 这里 dict 里只放唯一一条 (P 重标个数 ∈ {0, p_count}, 对应 zeroP / fullP)
    if include_p_shift:
        key = sequence.count('P')   # fullP
    else:
        key = 0                     # zeroP
    result[key] = calc_isotopic_mz(base_iso, charge, modified_mass)

    return result


carbon_counts = {
    'A': 3,  # Ala
    'R': 6,  # Arg
    'N': 4,  # Asn
    'D': 4,  # Asp
    'C': 3,  # Cys
    'E': 5,  # Glu
    'Q': 5,  # Gln
    'G': 2,  # Gly
    'H': 6,  # His
    'I': 6,  # Ile
    'L': 6,  # Leu
    'K': 6,  # Lys
    'M': 5,  # Met
    'F': 9,  # Phe
    'P': 5,  # Pro
    'S': 3,  # Ser
    'T': 4,  # Thr
    'W': 11,  # Trp
    'Y': 9,  # Tyr
    'V': 5,  # Val
    'X': 6,
}


def count_carbons(sequence: str) -> int:
    total_carbons = 0
    for aa in sequence.upper():
        if aa in carbon_counts:
            total_carbons += carbon_counts[aa]
        else:
            raise ValueError(f"Unknown amino acid: {aa}")
    return total_carbons
