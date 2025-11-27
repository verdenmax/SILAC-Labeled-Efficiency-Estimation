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


def extract_experimental_peaks(mz_array, intensity_array, theo_array,
                               tol_ppm=20):
    """
    从实验mz_array和intensity_array中提取与理论m/z相匹配的实验强度
    """
    extracted_intensities = []
    matched_peaks = 0

    ppm_errors = []

    for mz, abundance in theo_array:
        delta = mz * tol_ppm * 1e-6
        idx = np.where(np.abs(mz_array - mz) <= delta)[0]
        if len(idx) > 0:
            best_idx = idx[np.argmax(intensity_array[idx])]
            extracted_intensities.append(intensity_array[best_idx])

            # 计算ppm误差
            ppm_error = abs((mz_array[best_idx] - mz) / mz * 1e6)
            ppm_errors.append(ppm_error)

            if intensity_array[best_idx] > 0:
                matched_peaks += 1
        else:
            extracted_intensities.append(0.0)
            ppm_errors.append(tol_ppm * 2)  # 如果没有匹配，给一个较大的误差值

    # 计算平均ppm误差（只考虑匹配的峰）
    matched_ppm_errors = [err for err, intensity in zip(
        ppm_errors, extracted_intensities) if intensity > 0]
    avg_ppm_error = np.mean(
        matched_ppm_errors) if matched_ppm_errors else tol_ppm * 2

    return np.array(extracted_intensities), matched_peaks, avg_ppm_error, ppm_errors


def filter_top_unique_abundance(all_abundance_score, top_n=5, abundance_threshold=0.03):
    """
    根据total_score排序后选择前top_n个，并去除c13_abundance接近的重复项

    参数:
    all_abundance_score: 包含(c13_abundance, total_score, shape_score)的列表
    top_n: 需要保留的最高分数量
    abundance_threshold: c13_abundance接近的阈值

    返回:
    过滤后的列表
    """
    # 1. 根据total_score降序排序
    sorted_list = sorted(all_abundance_score, key=lambda x: x[1], reverse=True)

    # 2. 初始化结果列表和已选中的abundance集合
    result = []
    selected_abundances = []

    # 3. 遍历排序后的列表
    for item in sorted_list:
        c13_abundance, total_score, shape_score = item

        # 检查当前abundance是否与已选中的abundance接近
        is_close = False
        for selected_abundance in selected_abundances:
            if abs(c13_abundance - selected_abundance) <= abundance_threshold:
                is_close = True
                break

        # 如果不接近，则添加到结果中
        if not is_close:
            result.append(item)
            selected_abundances.append(c13_abundance)

            # 如果已经收集到足够的数量，则停止
            if len(result) >= top_n:
                break

    return result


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

    # 避免除以零（如果所有强度为零，则返回均匀分布）
    if np.all(intensity_array == 0):
        return np.zeros_like(intensity_array)

    # 归一化
    normalized = intensity_array / total_squared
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
    for exp_mz, inten in matches:
        label = "i"

        color = 'red'

        plt.vlines(exp_mz, 0, inten, color=color, linewidth=1.5)
        plt.text(exp_mz, inten + 5, label, color=color,
                 rotation=90, fontsize=8, ha='center')

    plt.tight_layout()
    plt.show()


def plot_abundance_scores(all_abundance_score):
    """
    绘制C13丰度与评分的关系图
    参数：
        all_abundance_score: 包含元组(c13_abundance, total_score, shape_score)的列表
    """
    # 解压数据到三个独立列表
    c13_abundance = [item[0] for item in all_abundance_score]
    total_score = [item[1] for item in all_abundance_score]
    shape_score = [item[2] for item in all_abundance_score]

    # 创建画布和坐标轴
    plt.figure(figsize=(10, 6))

    # 绘制两条折线
    plt.plot(c13_abundance, total_score, 'o-',
             label='Total Score', linewidth=2, markersize=8)
    plt.plot(c13_abundance, shape_score, 's--',
             label='ms1 cosine', linewidth=2, markersize=8)

    logging.info(shape_score)

    # 设置坐标轴标签和标题
    plt.xlabel('C13 Abundance', fontsize=12)
    plt.ylabel('Score Value', fontsize=12)

    # 设置横坐标范围（0.5到1.0）
    plt.xlim(0.5, 1.0)
    # plt.ylim(0, 1.0)

    # 添加网格和图例
    plt.grid(True, linestyle='--', alpha=0.7)
    plt.legend(fontsize=10)

    # 自动调整布局并显示
    plt.tight_layout()
    plt.show()


def match_isotopic_pattern(mz_array, intensity_array,
                           all_abundance_isotopic, tol_ppm=20, shape_weight=0.5):
    """
    主函数：对所有的理论同位素分布做匹配，返回最佳匹配结果
    """

    # 计算整个谱图的总强度作为参考
    total_spectrum_intensity = np.sum(intensity_array)
    # NOTE: 不需要记录base

    # 不同丰度的分数，利用这个丰度分数来进行画图
    all_abundance_score = []

    all_abundance_score.append((0, -np.inf, 0))

    # plot_matched_spectrum(mz_array, intensity_array, base_intensity)
    for c13_abundance, theo_array in all_abundance_isotopic.items():
        # 提取实验峰
        exp_intensity, matched_peaks, avg_ppm_error, ppm_errors = (
            extract_experimental_peaks(
                mz_array, intensity_array, theo_array,
                tol_ppm=tol_ppm))

        # 计算绝对强度相似性(比较总强度)
        exp_total_intensity = np.sum(exp_intensity)

        # 如果没有任何匹配峰，跳过
        if exp_total_intensity <= 0 or matched_peaks == 0:
            continue

        # 理论的丰度
        theo_abundance = np.array([abundance for mz, abundance in theo_array])

        # 计算形状相似性（使用归一化后的向量）
        # 只考虑有匹配峰的位置
        exp_norm = i2_normalize(exp_intensity)
        theo_norm = i2_normalize(theo_abundance)

        shape_score = cosine_similarity(exp_norm, theo_norm)

        # 计算强度分数 - 使用对数变换防止大值主导
        # 添加1避免log(0)问题
        intensity_score = np.log1p(exp_total_intensity)

        # 计算匹配峰比例分数
        peak_ratio = matched_peaks / len(theo_array)

        # 计算误差分数 - 误差越小分数越高
        # 将ppm误差转换为0-1的分数，误差为0时得1分，误差为tol_ppm时得0.5分
        error_score = max(0, 1 - (avg_ppm_error / (tol_ppm * 2)))

        # logging.info(
        #     "打分: shape_score: {} intensity_score: {} peak_ratio: {}".format(
        #         shape_score, intensity_score, peak_ratio))

        # 计算相对强度分数（匹配峰总强度占整个谱图的比例）
        relative_intensity = exp_total_intensity / total_spectrum_intensity

        # 综合打分：形状相似性（40%权重） + 强度分数（30%权重） + 匹配峰比例（20%权重）+ error_score(10%)
        total_score = (0.4 * shape_score +
                       0.3 * intensity_score +
                       0.2 * peak_ratio +
                       0.1 * error_score)

        # logging.info(
        #     f"total_score : {total_score}, shape_score :{shape_score},intensity_score :{intensity_score} , peak_ratio: {peak_ratio}, error_score:{error_score}")

        # 添加相对强度作为额外考量（不直接计入总分）
        if relative_intensity > 0.1:  # 如果匹配峰强度足够显著
            total_score *= 1.2
        elif relative_intensity < 0.01:  # 如果匹配峰强度很弱
            total_score *= 0.8

        all_abundance_score.append((c13_abundance, total_score, shape_score))

    # NOTE: 画图
    # plot_abundance_scores(all_abundance_score)

    result_abundance = filter_top_unique_abundance(all_abundance_score)
    return result_abundance
