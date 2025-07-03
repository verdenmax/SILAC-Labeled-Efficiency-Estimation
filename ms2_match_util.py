import numpy as np
from pyteomics import mass
import logging
import matplotlib.pyplot as plt


def extract_experimental_peaks(mz_array, intensity_array, theo_ions, charge,
                               tol_ppm=20):
    """
    从实验mz_array和intensity_array中提取与理论m/z相匹配的实验强度
    """
    extracted_intensities = []
    matched_peaks = 0
    protonmass = 1.00727646677  # mass.calculate_mass(formula='H+')

    for ion_type, ion_number, neutral_mass in theo_ions:
        for z in range(1, charge+1):
            theo_mz = (neutral_mass + z * protonmass) / z

            delta = theo_mz * tol_ppm * 1e-6

            idx = np.where(np.abs(mz_array - theo_mz) <= delta)[0]
            if len(idx) > 0:
                best_idx = idx[np.argmax(intensity_array[idx])]

                extracted_intensities.append(intensity_array[best_idx])

                if intensity_array[best_idx] > 0:
                    matched_peaks += 1

            else:
                extracted_intensities.append(0.0)

    return extracted_intensities, matched_peaks


def extract_experimental_peaks_plot(mz_array, intensity_array, theo_ions, charge,
                                    tol_ppm=20):
    """
    从实验mz_array和intensity_array中提取与理论m/z相匹配的实验强度
    专门为画图设计
    """
    extracted_intensities = []
    protonmass = 1.00727646677  # mass.calculate_mass(formula='H+')

    for ion_type, ion_number, neutral_mass in theo_ions:
        for z in range(1, charge+1):
            theo_mz = (neutral_mass + z * protonmass) / z

            delta = theo_mz * tol_ppm * 1e-6

            idx = np.where(np.abs(mz_array - theo_mz) <= delta)[0]
            if len(idx) > 0:
                best_idx = idx[np.argmax(intensity_array[idx])]

                extracted_intensities.append(
                    (ion_type, ion_number, z, theo_mz, intensity_array[best_idx]))

    return extracted_intensities


def cosine_similarity(a, b):
    dot_product = np.sum(a * b)
    norm_a = np.sqrt(np.sum(a**2))
    norm_b = np.sqrt(np.sum(b**2))

    if norm_a == 0 or norm_b == 0:
        return 0.0

    return dot_product / (norm_a * norm_b)


def i2_normalize(intensity_array):
    # 检查输入是否为非空数组
    if len(intensity_array) == 0:
        raise ValueError("输入强度数组不能为空！")

    # 计算平方强度
    squared_intensity = intensity_array ** 2

    # 计算总平方强度（分母）
    total_squared = np.sum(squared_intensity)

    # 避免除以零（如果所有强度为零，则返回均匀分布）
    if total_squared == 0:
        return np.ones_like(intensity_array) / len(intensity_array)

    # 归一化
    normalized = squared_intensity / total_squared
    return normalized


def plot_matched_spectrum(mz_array, intensity_array, matches,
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


def match_ms2_pattern(theo_ions, candidate_array, charge,
                      tol_ppm=20, shape_weight=0.5):
    """
    主函数：对所有的理论同位素分布做匹配，返回最佳匹配结果
    """

    best_spec_id = None
    best_score = -np.inf
    score_info = (0.0, 0.0, 0.0)

    for spec_id, (mz_array, intensity_array) in candidate_array.items():
        # 提取实验峰
        exp_intensity, matched_peaks = extract_experimental_peaks(
            mz_array, intensity_array, theo_ions, charge,
            tol_ppm=tol_ppm)

        # 计算绝对强度相似性(比较总强度)
        exp_total_intensity = np.sum(exp_intensity)

        # 如果没有任何匹配峰，跳过
        if exp_total_intensity <= 0 or matched_peaks == 0:
            continue

        # 1. 匹配峰数量分数 (绝对数量和比例)
        total_peaks = len(theo_ions)
        peak_count_score = (matched_peaks / total_peaks) * \
            (1 + np.log1p(matched_peaks))

        # 2. 强度分数 (考虑总强度和相对强度)
        total_spectrum_intensity = np.sum(intensity_array)
        intensity_score = np.log1p(exp_total_intensity)
        relative_intensity_score = exp_total_intensity / total_spectrum_intensity

        # 3. 干扰峰惩罚 (未匹配的高强度峰)
        unmatched_intensity = total_spectrum_intensity - exp_total_intensity
        interference_penalty = 1 - \
            (unmatched_intensity / total_spectrum_intensity)**0.5

        # 4. 相关性分数 (可选，如果需要更精确的匹配)
        # 需要理论离子的预期强度分布
        # correlation_score = calculate_intensity_correlation(exp_intensity, theo_ions_intensity)

        # 综合评分
        total_score = (
            0.3 * peak_count_score +
            0.3 * intensity_score +
            0.2 * relative_intensity_score +
            0.2 * interference_penalty
            # + 0.2 * correlation_score (如果可用)
        )

        # 更新最佳匹配
        if total_score > best_score:
            best_score = total_score
            best_spec_id = spec_id
            score_info = (peak_count_score, intensity_score,
                          interference_penalty)

    # 对打分最高的进行画图
    # logging.info(f"最强匹配谱图号：{best_spec_id},  {best_score}")
    # exp_intensity = extract_experimental_peaks_plot(
    #     *candidate_array[best_spec_id], theo_ions, charge, tol_ppm=tol_ppm)
    # plot_matched_spectrum(*candidate_array[best_spec_id], exp_intensity)

    return best_spec_id, best_score, score_info
