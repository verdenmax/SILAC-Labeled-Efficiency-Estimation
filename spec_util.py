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
