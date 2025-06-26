import numpy as np
import logging
import matplotlib.pyplot as plt


def fix_length(arr, target_length):
    arr = np.asarray(arr)
    if len(arr) > target_length:
        return arr[:target_length]  # 截断
    elif len(arr) < target_length:
        # 补零
        return np.pad(arr, (0, target_length - len(arr)), constant_values=0)
    else:
        return arr  # 已经是目标长度


def extract_experimental_peaks(mz_array, intensity_array, theo_mz,
                               tol_ppm=20, target_len=5):
    """
    从实验mz_array和intensity_array中提取与理论m/z相匹配的实验强度
    """
    extracted_intensities = []
    for mz in theo_mz:
        delta = mz * tol_ppm * 1e-6
        idx = np.where(np.abs(mz_array - mz) <= delta)[0]
        if len(idx) > 0:
            # best_idx = idx[np.argmax(intensity_array[idx])]
            #
            # extracted_intensities.append(
            #     (mz_array[best_idx], np.sum(intensity_array[idx])))
            extracted_intensities.append(np.sum(intensity_array[idx]))
        else:
            extracted_intensities.append(0.0)

    extracted_intensities = fix_length(extracted_intensities, target_len)
    return np.array(extracted_intensities)


def normalize(array):
    """
    简单的强度归一化
    """
    total = np.sum(array)
    if total == 0:
        return array
    return array / total


def cosine_similarity(a, b):
    """
    计算余弦相似度
    """
    a = a.flatten()  # 或 a = a.reshape(-1,)
    b = b.flatten()
    if np.linalg.norm(a) == 0 or np.linalg.norm(b) == 0:
        return 0.0
    return np.dot(a, b) / (np.linalg.norm(a) * np.linalg.norm(b))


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
    for exp_mz, inten in matches:
        label = "i"

        color = 'red'

        plt.vlines(exp_mz, 0, inten, color=color, linewidth=1.5)
        plt.text(exp_mz, inten + 5, label, color=color,
                 rotation=90, fontsize=8, ha='center')

    plt.tight_layout()
    plt.show()


def match_isotopic_pattern(mz_array, intensity_array, base_isotopic,
                           all_abundance_isotopic, tol_ppm=20, shape_weight=0.5):
    """
    主函数：对所有的理论同位素分布做匹配，返回最佳匹配结果
    """
    results = {}

    target_len = len(base_isotopic)
    base_intensity = extract_experimental_peaks(
        mz_array, intensity_array, base_isotopic,
        tol_ppm=tol_ppm, target_len=target_len)

    # plot_matched_spectrum(mz_array, intensity_array, base_intensity)
    theo_norm = normalize(base_intensity)

    # 计算基线同位素的总强度(用于绝对强度比较)
    base_total_intensity = np.sum(base_intensity)

    # logging.info("base:{}".format(theo_norm))
    for c13_abundance, theo_mz_array in all_abundance_isotopic.items():
        # 提取实验峰
        exp_intensity = extract_experimental_peaks(
            mz_array, intensity_array, theo_mz_array,
            tol_ppm=tol_ppm, target_len=target_len)

        # 计算形状相似性(使用归一化后的向量)
        exp_norm = normalize(exp_intensity)
        shape_score = cosine_similarity(exp_norm, theo_norm)

        # 计算绝对强度相似性(比较总强度)
        exp_total_intensity = np.sum(exp_intensity)

        if exp_total_intensity > 0:
            # 使用对数比例来比较强度，避免线性比例的不对称性
            intensity_score = 10 * np.log1p(
                exp_total_intensity)
        else:
            intensity_score = 0.0

        # 组合两个分数
        combined_score = shape_weight * shape_score + \
            (1 - shape_weight) * intensity_score
        results[c13_abundance] = combined_score

    # 找出最佳匹配
    best_c13_abundance = max(results, key=results.get)
    return best_c13_abundance
