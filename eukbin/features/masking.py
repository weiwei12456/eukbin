"""
masking.py — 低复杂度序列掩蔽模块

真核 binning 的关键预处理步骤：
  - 真核基因组 20–80% 为重复/低复杂度序列
  - 这些区域的 k-mer 在不同物种间高度相似
  - 若不掩蔽，会将不同物种的 contig 错误聚在一起

实现：DUST 算法（NCBI BLAST 使用的标准低复杂度过滤器）
  + 滑窗香农熵过滤
"""

import numpy as np
from typing import Tuple
import logging

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# DUST 算法
# ──────────────────────────────────────────────────────────────

def dust_score(seq: str, window: int = 64) -> np.ndarray:
    """
    计算序列每个碱基的 DUST 分数。

    DUST 原理：
      在长度 W 的窗口内，统计所有三联体（3-mer）的出现次数 c_i
      score = sum(c_i * (c_i - 1) / 2) / (W - 3)
      分数越高 = 越低复杂度（重复越多）

    Args:
        seq:    DNA 序列字符串（大写）
        window: 滑窗大小，默认 64 bp（NCBI BLAST 默认值）

    Returns:
        scores: shape=(len(seq),) 的浮点数组，每个位置的 DUST 分数
    """
    seq = seq.upper()
    n = len(seq)
    scores = np.zeros(n, dtype=np.float32)

    if n < window:
        # 序列太短：对整条序列计算一个分数
        score = _dust_window_score(seq)
        scores[:] = score
        return scores

    # 滑窗计算，步长 = window // 2（50% 重叠）
    step = max(1, window // 2)
    for start in range(0, n - window + 1, step):
        end = start + window
        score = _dust_window_score(seq[start:end])
        scores[start:end] = np.maximum(scores[start:end], score)

    # 末尾窗口
    if n > window:
        score = _dust_window_score(seq[n - window:])
        scores[n - window:] = np.maximum(scores[n - window:], score)

    return scores


def _dust_window_score(seq: str) -> float:
    """计算单个窗口的 DUST 分数。"""
    if len(seq) < 3:
        return 0.0

    # 统计三联体
    counts: dict = {}
    for i in range(len(seq) - 2):
        tri = seq[i:i + 3]
        if 'N' not in tri:
            counts[tri] = counts.get(tri, 0) + 1

    if not counts:
        return 0.0

    total = sum(counts.values())
    if total < 2:
        return 0.0

    # DUST 公式
    score = sum(c * (c - 1) / 2 for c in counts.values()) / (total - 1)
    return float(score)


# ──────────────────────────────────────────────────────────────
# 香农熵过滤（补充方法）
# ──────────────────────────────────────────────────────────────

def shannon_entropy(seq: str, k: int = 2) -> float:
    """
    计算序列 k-mer 组成的香农熵。

    熵越低 = 多样性越低 = 越可能是重复序列
    完全随机序列熵值 ≈ log2(4^k)
    完全重复序列（如 AAAA...）熵值 = 0

    Args:
        seq: DNA 序列
        k:   k-mer 长度（默认 2）

    Returns:
        entropy: 香农熵值
    """
    seq = seq.upper()
    counts: dict = {}
    total = 0
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i + k]
        if 'N' not in kmer:
            counts[kmer] = counts.get(kmer, 0) + 1
            total += 1

    if total == 0:
        return 0.0

    entropy = 0.0
    for c in counts.values():
        p = c / total
        if p > 0:
            entropy -= p * np.log2(p)
    return entropy


# ──────────────────────────────────────────────────────────────
# 主掩蔽函数
# ──────────────────────────────────────────────────────────────

def mask_low_complexity(
    seq: str,
    dust_threshold: float = 2.0,
    entropy_threshold: float = 1.0,
    window: int = 64,
    entropy_k: int = 2,
    entropy_window: int = 32,
    method: str = "dust"
) -> Tuple[str, np.ndarray]:
    """
    对序列进行低复杂度掩蔽，返回掩蔽后序列和掩蔽 mask。

    Args:
        seq:               原始 DNA 序列
        dust_threshold:    DUST 分数阈值（>= 此值则掩蔽，默认 2.0）
        entropy_threshold: 香农熵阈值（<= 此值则掩蔽，默认 1.0）
        window:            DUST 滑窗大小
        entropy_k:         香农熵 k-mer 长度
        entropy_window:    香农熵滑窗大小
        method:            "dust" | "entropy" | "both"

    Returns:
        masked_seq: 低复杂度区域替换为 'N' 的序列
        mask:       bool 数组，True = 保留（高复杂度），False = 掩蔽
    """
    seq_upper = seq.upper()
    n = len(seq_upper)
    mask = np.ones(n, dtype=bool)  # 初始全部保留

    if method in ("dust", "both"):
        scores = dust_score(seq_upper, window=window)
        mask &= (scores < dust_threshold)

    if method in ("entropy", "both"):
        ent_mask = _entropy_mask(seq_upper, entropy_k, entropy_window,
                                  entropy_threshold)
        mask &= ent_mask

    # N 碱基始终掩蔽
    for i, base in enumerate(seq_upper):
        if base == 'N':
            mask[i] = False

    # 构建掩蔽后序列
    masked_chars = list(seq_upper)
    for i in range(n):
        if not mask[i]:
            masked_chars[i] = 'N'
    masked_seq = ''.join(masked_chars)

    return masked_seq, mask


def _entropy_mask(seq: str, k: int, window: int,
                  threshold: float) -> np.ndarray:
    """基于香农熵的滑窗掩蔽，返回 True=保留 的 mask。"""
    n = len(seq)
    keep = np.ones(n, dtype=bool)

    if n < window:
        ent = shannon_entropy(seq, k)
        if ent <= threshold:
            keep[:] = False
        return keep

    step = max(1, window // 2)
    for start in range(0, n - window + 1, step):
        end = start + window
        ent = shannon_entropy(seq[start:end], k)
        if ent <= threshold:
            keep[start:end] = False

    return keep


# ──────────────────────────────────────────────────────────────
# 统计工具
# ──────────────────────────────────────────────────────────────

def masking_stats(seq: str, mask: np.ndarray) -> dict:
    """
    返回掩蔽统计信息。

    Returns:
        dict with keys:
          - total_length:    序列总长度
          - masked_length:   被掩蔽的碱基数
          - retained_length: 保留的高复杂度碱基数
          - masked_fraction: 掩蔽比例 [0, 1]
          - usable:          是否有足够的高复杂度区域（>= min_retained_fraction）
    """
    total = len(seq)
    retained = int(mask.sum())
    masked = total - retained
    fraction = masked / total if total > 0 else 1.0

    return {
        "total_length": total,
        "masked_length": masked,
        "retained_length": retained,
        "masked_fraction": round(fraction, 4),
        "usable": fraction < 0.95,  # 95% 以上被掩蔽则认为此 contig 不可用
    }
