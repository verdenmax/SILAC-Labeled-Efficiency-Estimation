import numpy as np
import logging
import math
import matplotlib.pyplot as plt


def extract_experimental_peaks(mz_array, intensity_array, theo_ions, tol_ppm=20):
    """ 从实验mz_array和intensity_array中提取与理论m/z相匹配的实验强度 """

    extracted_intensities = []
    matched_mass_shift = []
    protonmass = 1.00727646677  # mass.calculate_mass(formula='H+')

    for ion_type, ion_number, (neutral_mass, light_mass) in theo_ions:
        for z in range(1, 6):
            theo_mz = (neutral_mass + z * protonmass) / z

            delta = theo_mz * tol_ppm * 1e-6

            idx = np.where(np.abs(mz_array - theo_mz) <= delta)[0]
            if len(idx) > 0:
                best_idx = idx[np.argmax(intensity_array[idx])]

                extracted_intensities.append(
                    intensity_array[best_idx])
                matched_mass_shift.append(
                    (np.abs(mz_array[best_idx] - theo_mz) * 1e6 / theo_mz)
                    / tol_ppm)

    return extracted_intensities, matched_mass_shift


def extract_experimental_peaks_plot(mz_array, intensity_array, mass_mz, theo_ions,
                                    tol_ppm=20):
    """
    从实验mz_array和intensity_array中提取与理论m/z相匹配的实验强度
    专门为画图设计
    """
    extracted_intensities = []
    protonmass = 1.00727646677  # mass.calculate_mass(formula='H+')

    matched_light_mz = []
    matched_light_intensity = []
    for ion_type, ion_number, (neutral_mass, light_mass) in theo_ions:
        for z in range(1, 6):
            theo_mz = (neutral_mass + z * protonmass) / z

            delta = theo_mz * tol_ppm * 1e-6

            idx = np.where(np.abs(mz_array - theo_mz) <= delta)[0]
            if len(idx) > 0:
                best_idx = idx[np.argmax(intensity_array[idx])]

                if intensity_array[best_idx] > 0:
                    matched_light_mz.append(
                        mz_array[best_idx] - light_mass / z)
                    matched_light_intensity.append(intensity_array[best_idx])

                extracted_intensities.append(
                    (ion_type, ion_number, z, theo_mz, intensity_array[best_idx]))

    return extracted_intensities, matched_light_mz, matched_light_intensity


def plot_matched_spectrum(mz_array, intensity_array, mass_mz, matches,
                          theo_labels=None, title="Spectrum Match"):
    """
    画谱图并标注匹配的 b/y 离子

    参数:
        mz_array: 谱图的 m/z 数组
        intensity_array: 强度数组
        matches: [(theo_mz, exp_mz, intensity), ...]
        theo_labels: 对应离子的标签（如 b3, y5），可为 None
        title: 图标题
    """
    plt.figure(figsize=(12, 6))
    plt.title(title)
    plt.xlabel("m/z")
    plt.ylabel("Intensity")

    # 所有谱峰（灰色）
    plt.vlines(mz_array, 0, intensity_array, color='lightgray', linewidth=1)

    # 匹配的离子（红色）+ 标注
    for ion_type, ion_number, charge, theo_mz, intensity in matches:
        label = f"{ion_type}{ion_number}{'+' * charge}"

        color = 'red'
        if ion_type == 'b':
            color = 'green'

        plt.vlines(float(theo_mz), 0, float(
            intensity), color=color, linewidth=1.5)
        plt.text(float(theo_mz), (float(intensity) + 25), str(label), color=color,
                 rotation=90, fontsize=12, ha='center')

    # plt.xlim(np.min(mz_array) - 10, np.max(mz_array) + 10)
    # plt.ylim(0, np.max(intensity_array) * 1.2)

    plt.tight_layout()
    plt.show()


# 计算BM25 打分
def bm25_calc(norm_intensity, matched_mass_shift, param_K):
    score = 0

    for intensity, mass_error in zip(norm_intensity, matched_mass_shift):
        # logging.info("--> {} {}".format(intensity, math.cos(mass_error)))
        score += ((intensity * (param_K + 1)) /
                  (intensity + param_K)) * math.cos(mass_error)

    return score


def match_ms2_pattern(theo_ions, candidate_array,
                      tol_ppm=20, param_K=0.8):
    """
    主函数：对所有的理论同位素分布做匹配，返回最佳匹配结果
    """

    best_spec_id = None
    best_score = -np.inf

    for spec_id, (mz_array, intensity_array, exp_mz) in candidate_array.items():
        # 提取实验峰
        exp_intensity, matched_mass_shift = extract_experimental_peaks(
            mz_array, intensity_array, theo_ions,
            tol_ppm=tol_ppm)

        # NOTE: 计算BM_25 打分
        # BM25 打分是对每一个峰来说的
        # 每一个峰需要参数 mass_errror  这个是实验离子与理论离子质量偏差绝对值
        # 然后 intensity(p_i) 就是第i根匹配上S的峰的相对强度
        # 这里由于没有候选肽段，或者说候选肽段长度一致，所以 len(P) = avrg_length
        # 所以下面是公式
        # Score(S,P) = \sum 1/mass_error (intensity(p_i) * (K + 1) / (intensity(p_i) + K))
        # 这里的intensity 是需要计算出强度差的

        # 计算绝对强度相似性(比较总强度)
        norm_intensity = np.array(exp_intensity) / np.max(intensity_array)

        # BM25打分
        total_score = bm25_calc(
            norm_intensity, matched_mass_shift, param_K)

        # 更新最佳匹配
        if total_score > best_score:
            best_score = total_score
            best_spec_id = spec_id

    # 对打分最高的进行画图
    # logging.info(f"最强匹配谱图号：{best_spec_id},  {best_score}")
    exp_intensity, light_mz, light_inten = extract_experimental_peaks_plot(
        *candidate_array[best_spec_id], theo_ions, tol_ppm=tol_ppm)
    # plot_matched_spectrum(*candidate_array[best_spec_id], exp_intensity)

    return best_score, (best_spec_id, light_mz, light_inten)
