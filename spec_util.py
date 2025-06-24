from pyteomics import mass
import pandas as pd
import logging


def filter_label_light(df):
    # 筛选 Label 列包含 1| 的行，即轻标
    filtered_df = df[df['Label'].str.contains(r'1\|', na=False)]
    return filtered_df


# 将pfind-filtered 文件中的File_Name 转化为 scanid和 specfilename 的格式
def pFind_Filtered_FileName_to_scanid_filename(fileName):
    specfilename, scanid, *_c = fileName.split('.')
    return specfilename, scanid


# 将修饰字符串，根据modificationParser 中记录，转化为 Compostion 类
def modification_to_compositon(modification, modificationParser):
    ans = mass.Composition(formula="")
    if not pd.isna(modification):
        for x in modification.split(';')[:-1]:
            ans += modificationParser.get_comopsition(x.split(',')[1])

    return ans


# 计算出同位素分布质荷比
# FIXME: 现在使用库pyteomics 来计算同位素分布，较慢
# 之后应该修改为IsoSpecPy
def calc_isotopic_mz(composition, mass_data, abundance_threshold, charge):
    # 根据compositon，获得所有门槛大于abundance_threshold的composition
    distribution = mass.mass.isotopologues(
        composition=composition, mass_data=mass_data,
        overall_threshold=abundance_threshold)

    tot_isotopic = []
    # 根据distribution的每个comp计算出质荷比
    for comp in distribution:
        tot_isotopic.append(comp.mass(charge=charge))
        print(f'Composition: {comp} {comp.mass()} {charge} {
              comp.mass(charge=charge)}')

    return tot_isotopic


# 会返回不同丰度对应的同位素峰簇
def calc_peptide_isotopic_mass(sequence, modification,
                               charge, abundance_threshold,
                               heavy_step, modificationParser):
    """
        计算出一个序列的所有同位素质量
        按照给定的同位素分布
    """
    # 先根据序列，获得组成成分
    composition = mass.Composition(sequence)

    # 将修饰转化为composition
    composition += modification_to_compositon(modification, modificationParser)

    # 每个于元素的同位素分布字典
    mass_data = dict(mass.nist_mass)

    base_isotopic = calc_isotopic_mz(
        composition, mass_data, abundance_threshold, charge)

    # 取出c12和c13的丰度
    c12_mass, c12_abundance = mass_data['C'][12]
    c13_mass, c13_abundance = mass_data['C'][13]

    # 记录这个C13_abundance对应的所有同位素峰
    result = {}

    while c12_abundance > 0:
        # 步长和最后一次取min，防止c12减少到最小
        delta = min(heavy_step, c12_abundance)

        # c12 丰度减少delta，c13 丰度增加delta
        c12_abundance -= delta
        c13_abundance += delta

        # 重新设置丰度
        mass_data['C'][12] = (c12_mass, c12_abundance)
        mass_data['C'][13] = (c13_mass, c13_abundance)

        # 存储c13_abundance 对应的所有同位素峰簇的m/z
        result[c13_abundance] = calc_isotopic_mz(
            composition, mass_data, abundance_threshold, charge)

    return base_isotopic, result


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
