import numpy as np
import matplotlib.pyplot as plt


def extract_experimental_peaks(mz_array, intensity_array, theo_ions, tol_ppm=20):
    """从实验 mz_array / intensity_array 中按理论 m/z 提取实测强度.

    对每个理论 (ion, z) 位置:
      - 在 ±tol_ppm 窗口内找到峰: 取强度最大那根, 强度入向量
      - 没找到: 该位置以 0 入向量

    返回:
        extracted_intensities: list, 长度 = len(theo_ions) * 2 (z=1,2 各一项)
        matched_mass_shift:    实际匹配上那些位置的 ppm 误差 (相对 tol_ppm 归一)
    """

    extracted_intensities = []
    matched_mass_shift = []
    protonmass = 1.00727646677  # mass.calculate_mass(formula='H+')

    for ion_type, ion_number, neutral_mass, _ishave in theo_ions:
        for z in range(1, 3):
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
            else:
                extracted_intensities.append(0)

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
    for ion_type, ion_number, neutral_mass, ishave in theo_ions:
        for z in range(1, 3):
            theo_mz = (neutral_mass + z * protonmass) / z

            delta = theo_mz * tol_ppm * 1e-6

            idx = np.where(np.abs(mz_array - theo_mz) <= delta)[0]
            if len(idx) > 0:
                best_idx = idx[np.argmax(intensity_array[idx])]

                if intensity_array[best_idx] > 0:
                    # matched_light_mz.append(
                    #     mz_array[best_idx] - light_mass / z)
                    matched_light_intensity.append(
                        intensity_array[best_idx])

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
    total_squared = np.sqrt(np.sum(squared_intensity))

    # 避免除以零
    if np.all(intensity_array == 0):
        return np.zeros_like(intensity_array)

    # 归一化
    normalized = intensity_array / total_squared
    return normalized


def match_ms2_pattern(light_theo_ions, theo_ions, light_spec_array,
                      candidate_array, tol_ppm=20, param_K=0.8):
    """
    对所有重标候选谱图分别打 ms2 cosine 分, 返回按分数降序的完整列表.

    cosine = sum(L * H) / (||L|| * ||H||)
       L[i]: 第 i 个理论 (b/y ion, z) 在轻标谱图中的实测强度, 没匹配上则 0
       H[i]: 第 i 个理论 (b/y ion, z) 在重标候选谱图中的实测强度, 没匹配上则 0
       i 遍历全部理论 b/y 离子 × z=1,2

    candidate_array: dict[scan_id, (mz_array, intensity_array, exp_mz, charge)]
        — 4-tuple, 最后一项是候选 charge (本函数内仅 unpack 但不使用,
          candidate.charge 由 main 端在 Da 窗口过滤时用).

    返回:
        light_match_len: int — 轻标侧实际匹配上的 (ion, z) 数 (只算一次)
        candidate_results: list[dict] — 每个候选谱图一条, 按 ms2_cos 降序:
            [{'spec_id': str, 'ms2_cos': float, 'heavy_match_len': int}, ...]

        早过滤 (对称):
        1. light_match_len < 4 → 整体跳过, 返回 (n, []), 下游 n_candidates=0.
        2. 单个候选 heavy_match_len < 4 → 该候选不入 candidate_results
           (与 light 阈值对称, 防止匹配信号过差的候选混入排序).
    """

    (light_mz_array, light_intensity_array, light_exp_mz) = light_spec_array

    light_match_intensity, matched_mass_shift = extract_experimental_peaks(
        light_mz_array, light_intensity_array, light_theo_ions,
        tol_ppm=tol_ppm)

    light_match_len = len(matched_mass_shift)

    if light_match_len < 4:
        return light_match_len, []

    light_match_arr = np.array(light_match_intensity, dtype=float)

    candidate_results = []
    for spec_id, (mz_array, intensity_array, exp_mz, _charge) in \
            candidate_array.items():
        exp_intensity, matched_mass_shift = extract_experimental_peaks(
            mz_array, intensity_array, theo_ions,
            tol_ppm=tol_ppm)

        heavy_match_len = len(matched_mass_shift)
        # 与 light_match_len < 4 对称剪枝: 候选自身匹配的 b/y < 4 直接剔除
        if heavy_match_len < 4:
            continue

        heavy_arr = np.array(exp_intensity, dtype=float)
        total_score = cosine_similarity(light_match_arr, heavy_arr)

        candidate_results.append({
            'spec_id': spec_id,
            'ms2_cos': float(total_score),
            'heavy_match_len': heavy_match_len,
        })

    candidate_results.sort(key=lambda r: r['ms2_cos'], reverse=True)
    return light_match_len, candidate_results

