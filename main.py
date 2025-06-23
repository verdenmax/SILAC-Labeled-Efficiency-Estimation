import argparse
import configparser
import pandas as pd
import copy

import spec_util

from pyteomics import mass
import pyteomics.parser

# 主要思路
# 先过滤出所有的轻标肽段
# 计算出这个轻标肽段有多少个C原子
# 枚举轻标肽段C原子重标个数
# 这样就生成了所有的轻标和对应的重标信息了


def filter_label_light(df):

    # 筛选 Label 列包含 1| 的行，即轻标
    filtered_df = df[df['Label'].str.contains(r'1\|', na=False)]

    return filtered_df


def handle_peptide(file_path):
    # 读取文件
    df = pd.read_csv(file_path, sep='\t')

    # 筛选出重标的行
    df = filter_label_light(df)

    results = []

    # 遍历每一行数据，提取序列、母离子质量和修饰，进行计算
    for _, row in df.iterrows():
        sequence = row['Sequence']
        exp_mass = row['Exp.MH+']
        # modification = row['Modification']

        # 先存储轻标
        results.append(copy.deepcopy(row))

        c_number = spec_util.count_carbons(sequence)
        delta = 1.003355
        # 后面都是重标
        row['Label'] = "2|"
        for shift in range(1, c_number + 1):
            heavy_mass = exp_mass + shift * delta
            row['Exp.MH+'] = heavy_mass
            results.append(copy.deepcopy(row))

    results_df = pd.DataFrame(results)

    return results_df


def main():

    seq = 'PEPTIDEK'
    ps = pyteomics.parser.parse(seq, show_unmodified_termini=True)
    print(ps)

    print(mass.calculate_mass(parsed_sequence=ps))

    composition = mass.Composition(seq)
    distribution = mass.mass.isotopologues(
        composition=composition, overall_threshold=0.01)

    for comp in distribution:
        print(f'Composition: {comp}')

    exit(0)

    # 设置程序参数， --configpath 来设置配置文件路径
    parser = argparse.ArgumentParser(description='处理重标肽段')
    parser.add_argument(
        '--configpath', help='config.ini 文件路径', default="./config.ini")
    args = parser.parse_args()

    # 解析配置文件
    config = configparser.ConfigParser()
    config.read(args.configpath)

    # 希望处理的文件路径
    pfind_filered_path = config['config']['pfind_filered_path']

    # 输出文件路径
    outfile_path = config['config']['outfile']

    # 进行处理肽段
    results_df = handle_peptide(pfind_filered_path)

    results_df = results_df.rename(columns={
        'File_Name': 'Title',
        'Exp.MH+': 'Peptide_Mass'
    })

    # 将结果写入文件
    results_df.to_csv(outfile_path, sep=',', index=False)
    print(f"结果已保存到 {outfile_path}")


if __name__ == "__main__":
    main()
