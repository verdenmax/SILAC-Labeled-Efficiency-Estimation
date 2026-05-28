import numpy as np
import matplotlib.pyplot as plt


def extract_experimental_peaks(mz_array, intensity_array, theo_ions, tol_ppm=20):
    """从实验mz_array和intensity_array中提取与理论m/z相匹配的实验强度

    返回:
        extracted_intensities: 每个 (ion, z) 对应的实验强度 (ishave=False 处恒为 0)
        matched_mass_shift:    实际匹配上的 ppm 误差 (相对 tol_ppm 归一)
        ishave_mask:           与 extracted_intensities 同长度的布尔列表,
                               True 表示该位置在该 best_abundance 下应当出现.
                               调用方据此对齐 light/heavy cosine 的有效位置.
    """

    extracted_intensities = []
    matched_mass_shift = []
    ishave_mask = []
    protonmass = 1.00727646677  # mass.calculate_mass(formula='H+')

    for ion_type, ion_number, neutral_mass, ishave in theo_ions:
        for z in range(1, 3):
            theo_mz = (neutral_mass + z * protonmass) / z

            delta = theo_mz * tol_ppm * 1e-6

            idx = np.where(np.abs(mz_array - theo_mz) <= delta)[0]
            if len(idx) > 0 and ishave:
                best_idx = idx[np.argmax(intensity_array[idx])]

                extracted_intensities.append(
                    intensity_array[best_idx])
                matched_mass_shift.append(
                    (np.abs(mz_array[best_idx] - theo_mz) * 1e6 / theo_mz)
                    / tol_ppm)
            else:
                extracted_intensities.append(0)
            ishave_mask.append(bool(ishave))

    return extracted_intensities, matched_mass_shift, ishave_mask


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

    返回:
        light_match_len: int — 轻标 b/y 离子在轻标谱图中匹配到的数量 (只算一次)
        candidate_results: list[dict] — 每个候选谱图一条, 按 ms2_cos 降序排序:
            [
              {'spec_id': str, 'ms2_cos': float, 'heavy_match_len': int},
              ...
            ]

    两项不同性质的过滤 / 计算规则:
      1. 信号太差时整条肽段直接丢弃: light_match_len < 4 (轻标侧匹配上的 b/y
         不足 4 根) 时返回空候选列表 -> top1/top2 全部 None.
         这是 "信号差到打分无意义" 的肽段层面早过滤.
      2. 通过上面早过滤后, 每张候选谱图都算 cosine — 不论该位置是否有信号,
         只要 light_ishave AND heavy_ishave = True 就进入向量 (匹配不上则填 0).
         cosine 衡量的是 "理论 b/y 形状 vs 实测信号", 而不是 "已命中峰之间的形状".
    """

    (light_mz_array, light_intensity_array, light_exp_mz) = light_spec_array

    light_match_intensity, matched_mass_shift, light_mask = (
        extract_experimental_peaks(
            light_mz_array, light_intensity_array, light_theo_ions))

    light_match_len = len(matched_mass_shift)

    if light_match_len < 4:
        return light_match_len, []

    light_match_arr = np.array(light_match_intensity, dtype=float)
    light_mask_arr = np.array(light_mask, dtype=bool)

    candidate_results = []
    for spec_id, (mz_array, intensity_array, exp_mz) in candidate_array.items():
        exp_intensity, matched_mass_shift, heavy_mask = extract_experimental_peaks(
            mz_array, intensity_array, theo_ions,
            tol_ppm=tol_ppm)

        # 按 ion identity 对齐: 取理论 ishave=True 的位置进入 cosine.
        # 未匹配上信号的位置以 0 进入向量, 参与 cosine 计算 (这样 cosine 才能
        # 反映 "形状贴合度" 而不是 "命中峰之间的形状").
        heavy_mask_arr = np.array(heavy_mask, dtype=bool)
        valid = light_mask_arr & heavy_mask_arr
        if not np.any(valid):
            candidate_results.append({
                'spec_id': spec_id,
                'ms2_cos': 0.0,
                'heavy_match_len': len(matched_mass_shift),
            })
            continue

        exp_intensity_arr = np.array(exp_intensity, dtype=float)
        light_vec = light_match_arr[valid]
        heavy_vec = exp_intensity_arr[valid]

        light_norm = i2_normalize(light_vec)
        heavy_norm = i2_normalize(heavy_vec)
        total_score = cosine_similarity(light_norm, heavy_norm)

        candidate_results.append({
            'spec_id': spec_id,
            'ms2_cos': total_score,
            'heavy_match_len': len(matched_mass_shift),
        })

    # 按 ms2_cos 降序
    candidate_results.sort(key=lambda r: r['ms2_cos'], reverse=True)
    return light_match_len, candidate_results
