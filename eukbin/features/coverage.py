"""
coverage.py — 多样本覆盖度计算与标准化模块

真核 binning 中覆盖度的重要性：
  - 同一基因组的 contig 在多个样本中应有相似的相对丰度
  - 覆盖度是区分不同物种的关键信号
  - 真核特殊挑战：线粒体/叶绿体覆盖度远高于核基因组（高拷贝）

支持输入格式：
  1. JGI 格式（MetaBAT2 生成）：TSV，含 mean 和 var 列
  2. samtools depth 格式
  3. 预计算的简单覆盖度 TSV
"""

import numpy as np
import pandas as pd
import logging
from pathlib import Path
from typing import List, Optional, Tuple

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# 读取覆盖度文件
# ──────────────────────────────────────────────────────────────

def read_jgi_coverage(
    depth_file: str,
    sample_names: Optional[List[str]] = None
) -> Tuple[List[str], np.ndarray, Optional[np.ndarray]]:
    """
    读取 jgi_summarize_bam_contig_depths 格式的覆盖度文件。

    文件格式（TSV）：
      contigName  contigLen  totalAvgDepth  sample1.bam  sample1.bam-var ...

    Args:
        depth_file:   覆盖度文件路径
        sample_names: 指定要使用的样本列（None 则自动检测所有）

    Returns:
        contig_ids:  contig ID 列表
        cov_matrix:  shape=(n_contigs, n_samples) 覆盖度矩阵（mean）
        var_matrix:  shape=(n_contigs, n_samples) 方差矩阵（可能为 None）
    """
    df = pd.read_csv(depth_file, sep='\t')
    contig_ids = df['contigName'].tolist()

    # 自动检测覆盖度列（排除 -var 列和元数据列）
    meta_cols = {'contigName', 'contigLen', 'totalAvgDepth'}
    if sample_names is None:
        cov_cols = [c for c in df.columns
                    if c not in meta_cols and not c.endswith('-var')]
    else:
        cov_cols = sample_names

    var_cols = [c + '-var' for c in cov_cols if c + '-var' in df.columns]

    cov_matrix = df[cov_cols].values.astype(np.float32)
    var_matrix = df[var_cols].values.astype(np.float32) if var_cols else None

    logger.info(
        f"读取覆盖度文件：{len(contig_ids)} 个 contig，"
        f"{len(cov_cols)} 个样本"
    )
    return contig_ids, cov_matrix, var_matrix


def read_simple_coverage(
    depth_file: str,
    sep: str = '\t'
) -> Tuple[List[str], np.ndarray]:
    """
    读取简单的覆盖度 TSV：第一列为 contig ID，其余列为各样本覆盖度。

    Args:
        depth_file: 文件路径
        sep:        分隔符（默认 Tab）

    Returns:
        contig_ids: contig ID 列表
        cov_matrix: shape=(n_contigs, n_samples)
    """
    df = pd.read_csv(depth_file, sep=sep, index_col=0, header=0)
    contig_ids = df.index.tolist()
    cov_matrix = df.values.astype(np.float32)

    logger.info(f"读取覆盖度：{len(contig_ids)} contigs × {cov_matrix.shape[1]} 样本")
    return contig_ids, cov_matrix


# ──────────────────────────────────────────────────────────────
# 覆盖度标准化
# ──────────────────────────────────────────────────────────────

def normalize_coverage(
    cov_matrix: np.ndarray,
    method: str = "clr",
    pseudocount: float = 0.1
) -> np.ndarray:
    """
    对覆盖度矩阵进行标准化。

    Args:
        cov_matrix:   shape=(n_contigs, n_samples)
        method:       标准化方法
                      - "clr":    Centered Log-Ratio（推荐，适合组成数据）
                      - "log":    log(x + pseudocount)
                      - "rpkm":   按样本总深度归一化
                      - "zscore": 样本内 z-score
        pseudocount:  加在原始值上避免 log(0)

    Returns:
        norm_matrix: shape=(n_contigs, n_samples)
    """
    X = cov_matrix.copy().astype(np.float64)

    if method == "clr":
        # CLR 变换（每行是一个 contig 在多个样本中的覆盖度）
        X = X + pseudocount
        log_X = np.log(X)
        # 几何均值（沿样本轴）
        geom_mean = log_X.mean(axis=1, keepdims=True)
        norm = log_X - geom_mean

    elif method == "log":
        norm = np.log(X + pseudocount)

    elif method == "rpkm":
        # 按列（样本）归一化：除以样本总覆盖度
        col_sums = X.sum(axis=0, keepdims=True)
        col_sums[col_sums == 0] = 1.0
        norm = X / col_sums * 1e6

    elif method == "zscore":
        # 按列（样本）z-score
        col_mean = X.mean(axis=0, keepdims=True)
        col_std = X.std(axis=0, keepdims=True)
        col_std[col_std == 0] = 1.0
        norm = (X - col_mean) / col_std

    else:
        raise ValueError(f"未知标准化方法：{method}")

    return norm.astype(np.float32)


# ──────────────────────────────────────────────────────────────
# 真核专用：覆盖度异常检测（细胞器候选）
# ──────────────────────────────────────────────────────────────

def detect_high_coverage_outliers(
    contig_ids: List[str],
    cov_matrix: np.ndarray,
    outlier_factor: float = 10.0,
    min_coverage: float = 1.0
) -> List[str]:
    """
    检测覆盖度异常高的 contig（线粒体/叶绿体候选）。

    细胞器特征：
      - 线粒体/叶绿体以高拷贝存在（通常 10–100x 核基因组覆盖度）
      - 跨样本覆盖度模式相对稳定

    Args:
        contig_ids:    contig ID 列表
        cov_matrix:    shape=(n_contigs, n_samples)
        outlier_factor: 中位数的多少倍认为是异常高（默认 10x）
        min_coverage:  最低覆盖度阈值（避免误判零覆盖）

    Returns:
        outlier_ids: 疑似细胞器的 contig ID 列表
    """
    # 使用各 contig 的平均覆盖度（跨样本）
    mean_cov = cov_matrix.mean(axis=1)

    # 过滤低覆盖度 contig
    valid_mask = mean_cov >= min_coverage
    if valid_mask.sum() == 0:
        return []

    valid_cov = mean_cov[valid_mask]
    median_cov = np.median(valid_cov)

    if median_cov < 1e-6:
        return []

    threshold = median_cov * outlier_factor
    outlier_mask = mean_cov >= threshold

    outlier_ids = [cid for cid, is_out in zip(contig_ids, outlier_mask)
                   if is_out]

    logger.info(
        f"覆盖度异常检测：中位数={median_cov:.2f}x，"
        f"阈值={threshold:.2f}x，"
        f"疑似细胞器 contig 数={len(outlier_ids)}"
    )
    return outlier_ids


# ──────────────────────────────────────────────────────────────
# 覆盖度方差特征（用于倍性检测）
# ──────────────────────────────────────────────────────────────

def coverage_variance_features(
    cov_matrix: np.ndarray,
    var_matrix: Optional[np.ndarray] = None
) -> np.ndarray:
    """
    计算覆盖度方差相关特征，用于下游倍性感知模块。

    Features:
      - 跨样本覆盖度的变异系数（CV = std/mean）
      - 覆盖度偏度（skewness）
      - 如有方差矩阵：平均覆盖度方差

    Args:
        cov_matrix: shape=(n_contigs, n_samples)
        var_matrix: shape=(n_contigs, n_samples)，可选

    Returns:
        var_features: shape=(n_contigs, n_features)
    """
    features = []

    # 跨样本均值和标准差
    mean_cov = cov_matrix.mean(axis=1)
    std_cov = cov_matrix.std(axis=1)

    # 变异系数（CV）：相对离散程度
    cv = np.where(mean_cov > 1e-6, std_cov / mean_cov, 0.0)
    features.append(mean_cov.reshape(-1, 1))
    features.append(std_cov.reshape(-1, 1))
    features.append(cv.reshape(-1, 1))

    # 覆盖度偏度（简化计算）
    if cov_matrix.shape[1] >= 3:
        skew = _skewness(cov_matrix, axis=1)
        features.append(skew.reshape(-1, 1))

    # 如果有 BAM 内部方差（来自 JGI 格式）
    if var_matrix is not None:
        mean_var = var_matrix.mean(axis=1)
        features.append(mean_var.reshape(-1, 1))

    return np.hstack(features).astype(np.float32)


def _skewness(X: np.ndarray, axis: int = 1) -> np.ndarray:
    """计算沿指定轴的简单偏度。"""
    mean = X.mean(axis=axis, keepdims=True)
    std = X.std(axis=axis, keepdims=True)
    std[std < 1e-10] = 1.0
    skew = ((X - mean) ** 3).mean(axis=axis) / (std.squeeze() ** 3)
    return skew


# ──────────────────────────────────────────────────────────────
# 对齐工具（确保覆盖度矩阵和 TNF 矩阵的 contig 顺序一致）
# ──────────────────────────────────────────────────────────────

def align_coverage_to_contigs(
    tnf_contig_ids: List[str],
    cov_contig_ids: List[str],
    cov_matrix: np.ndarray,
    fill_value: float = 0.0
) -> np.ndarray:
    """
    将覆盖度矩阵重新排列，使其与 TNF 矩阵的 contig 顺序一致。

    Args:
        tnf_contig_ids: TNF 矩阵对应的 contig ID（目标顺序）
        cov_contig_ids: 覆盖度矩阵对应的 contig ID
        cov_matrix:     shape=(len(cov_contig_ids), n_samples)
        fill_value:     对于没有覆盖度数据的 contig 用此值填充

    Returns:
        aligned_cov: shape=(len(tnf_contig_ids), n_samples)
    """
    cov_idx = {cid: i for i, cid in enumerate(cov_contig_ids)}
    n_samples = cov_matrix.shape[1]
    aligned = np.full((len(tnf_contig_ids), n_samples),
                      fill_value, dtype=np.float32)

    missing = 0
    for i, cid in enumerate(tnf_contig_ids):
        if cid in cov_idx:
            aligned[i] = cov_matrix[cov_idx[cid]]
        else:
            missing += 1

    if missing > 0:
        logger.warning(f"{missing} 个 contig 无覆盖度数据，填充 {fill_value}")

    return aligned
