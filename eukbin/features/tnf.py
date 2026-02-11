"""
tnf.py — 重复掩蔽四核苷酸频率（TNF）计算模块

EukBin 核心创新点之一：
  传统 TNF：对全序列计算 4-mer 频率（含重复区噪声）
  EukBin TNF：仅对高复杂度区域（非重复区）计算 4-mer 频率

4-mer（四核苷酸）：
  - 4^4 = 256 种可能
  - 考虑反向互补配对后：136 种规范化 4-mer
  - 规范化：每对 (k-mer, reverse_complement) 取字典序较小者
"""

import numpy as np
from itertools import product
from typing import Optional
import logging

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# 规范化 4-mer 索引（全局预计算，136 个）
# ──────────────────────────────────────────────────────────────

_BASES = "ACGT"
_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _reverse_complement(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _build_canonical_kmers(k: int = 4) -> tuple:
    """
    构建规范化 k-mer 列表和查找字典。

    Returns:
        canonical_list: 136 个规范化 4-mer（有序列表）
        kmer_to_idx:    4-mer → canonical index 的字典
    """
    canonical_set = []
    seen = set()
    kmer_to_idx = {}

    for bases in product(_BASES, repeat=k):
        kmer = ''.join(bases)
        rc = _reverse_complement(kmer)
        canonical = min(kmer, rc)  # 取字典序较小者

        if canonical not in seen:
            seen.add(canonical)
            idx = len(canonical_set)
            canonical_set.append(canonical)
        else:
            idx = canonical_set.index(canonical)

        kmer_to_idx[kmer] = idx

    return tuple(canonical_set), kmer_to_idx


# 模块加载时预计算（避免重复计算）
CANONICAL_4MERS, _KMER4_TO_IDX = _build_canonical_kmers(4)
N_TNF = len(CANONICAL_4MERS)  # = 136


# ──────────────────────────────────────────────────────────────
# TNF 计算
# ──────────────────────────────────────────────────────────────

def compute_tnf(
    seq: str,
    mask: Optional[np.ndarray] = None,
    min_valid_bases: int = 200,
    normalize: bool = True
) -> Optional[np.ndarray]:
    """
    计算（掩蔽后的）四核苷酸频率向量。

    Args:
        seq:             DNA 序列（大写）
        mask:            bool 数组，True = 高复杂度（可用）位置
                         如果为 None，使用全序列
        min_valid_bases: 有效碱基最少数量（不足则返回 None）
        normalize:       是否归一化为频率（除以总计数）

    Returns:
        tnf: shape=(136,) 的浮点数组，或 None（序列太短/全被掩蔽）
    """
    seq_upper = seq.upper()
    n = len(seq_upper)

    if mask is not None:
        # 提取高复杂度区域的子序列
        # 注意：需要保持连续片段，不能把不连续碱基拼接起来
        valid_seq = _extract_valid_regions(seq_upper, mask, min_gap=10)
    else:
        valid_seq = [seq_upper]

    # 统计所有有效位置的 4-mer
    counts = np.zeros(N_TNF, dtype=np.float64)
    total = 0

    for region in valid_seq:
        if len(region) < 4:
            continue
        for i in range(len(region) - 3):
            kmer = region[i:i + 4]
            if 'N' not in kmer:
                idx = _KMER4_TO_IDX.get(kmer)
                if idx is not None:
                    counts[idx] += 1
                    total += 1

    if total < min_valid_bases:
        logger.debug(f"有效 4-mer 计数不足 ({total} < {min_valid_bases})，跳过此 contig")
        return None

    if normalize:
        counts = counts / total

    return counts.astype(np.float32)


def _extract_valid_regions(seq: str, mask: np.ndarray,
                            min_gap: int = 10) -> list:
    """
    从掩蔽 mask 中提取连续的高复杂度区域列表。

    只有当两个有效区域之间的 N 区域 >= min_gap 时才分割，
    避免因为单个 N 碱基而切断 4-mer 计算。

    Returns:
        regions: list of str，每个元素是一个连续的高复杂度子序列
    """
    regions = []
    n = len(seq)
    in_region = False
    start = 0

    # 对短序列直接处理
    if n < min_gap * 2:
        valid = ''.join(seq[i] if mask[i] else 'N' for i in range(n))
        if any(c != 'N' for c in valid):
            regions.append(valid)
        return regions

    i = 0
    while i < n:
        if mask[i]:
            if not in_region:
                start = i
                in_region = True
        else:
            if in_region:
                # 检查这个 N 区域有多长
                j = i
                while j < n and not mask[j]:
                    j += 1
                gap_len = j - i
                if gap_len >= min_gap:
                    # 真正的间隔：结束当前区域
                    regions.append(seq[start:i])
                    in_region = False
                    i = j
                    continue
                # 小间隔：保持当前区域，用 N 替换
                # （不分割，继续计算）
        i += 1

    if in_region:
        regions.append(seq[start:])

    return regions if regions else [seq]


# ──────────────────────────────────────────────────────────────
# 批量计算（针对 contig 集合）
# ──────────────────────────────────────────────────────────────

def compute_tnf_matrix(
    contigs: dict,
    masks: Optional[dict] = None,
    min_contig_len: int = 1000,
    min_valid_bases: int = 200,
) -> tuple:
    """
    对所有 contig 批量计算 TNF，返回特征矩阵。

    Args:
        contigs:         {contig_id: sequence} 字典
        masks:           {contig_id: mask_array} 字典（可选）
        min_contig_len:  最小 contig 长度（过短的跳过）
        min_valid_bases: 最少有效 4-mer 数

    Returns:
        contig_ids:  通过过滤的 contig ID 列表
        tnf_matrix:  shape=(n_contigs, 136) 的 TNF 特征矩阵
        stats:       统计信息字典
    """
    contig_ids = []
    tnf_list = []
    skipped_short = 0
    skipped_masked = 0

    for cid, seq in contigs.items():
        if len(seq) < min_contig_len:
            skipped_short += 1
            continue

        mask = masks.get(cid) if masks else None
        tnf = compute_tnf(seq, mask=mask, min_valid_bases=min_valid_bases)

        if tnf is None:
            skipped_masked += 1
            continue

        contig_ids.append(cid)
        tnf_list.append(tnf)

    if not tnf_list:
        logger.warning("没有 contig 通过 TNF 计算过滤！")
        return [], np.zeros((0, N_TNF), dtype=np.float32), {}

    tnf_matrix = np.vstack(tnf_list)

    stats = {
        "total_contigs": len(contigs),
        "passed_contigs": len(contig_ids),
        "skipped_short": skipped_short,
        "skipped_masked": skipped_masked,
        "tnf_shape": tnf_matrix.shape,
    }

    logger.info(
        f"TNF 计算完成：{len(contig_ids)}/{len(contigs)} 个 contig "
        f"（跳过过短: {skipped_short}，跳过全掩蔽: {skipped_masked}）"
    )

    return contig_ids, tnf_matrix, stats


# ──────────────────────────────────────────────────────────────
# CLR 变换（Centered Log-Ratio）—— 处理组成数据的标准变换
# ──────────────────────────────────────────────────────────────

def clr_transform(tnf_matrix: np.ndarray,
                  pseudocount: float = 1e-5) -> np.ndarray:
    """
    对 TNF 矩阵施加 CLR 变换。

    TNF 是组成数据（各维度和为1），直接用欧式距离会产生
    "组成偏差"（Aitchison simplex problem）。
    CLR 变换将其映射到实数空间，消除组成约束。

    CLR(x_i) = log(x_i / geometric_mean(x))

    Args:
        tnf_matrix:   shape=(n, 136)
        pseudocount:  避免 log(0) 的平滑值

    Returns:
        clr_matrix: shape=(n, 136)
    """
    X = tnf_matrix + pseudocount
    # 几何均值 = exp(mean(log(x)))
    log_X = np.log(X)
    geom_mean = log_X.mean(axis=1, keepdims=True)
    return (log_X - geom_mean).astype(np.float32)
