"""
gc_features.py — 真核专用 GC 组成特征模块

真核基因组具有 Isochore 结构（GC 等势区）：
  - 不同区域 GC 含量差异显著（40% ~ 70%）
  - 同一基因组内部 GC 方差较大
  - 与原核生物（GC 相对均匀）形成区别

本模块提取：
  1. 全局 GC 含量（基础特征）
  2. 滑窗 GC 含量标准差（Isochore 程度）
  3. 非掩蔽区域 GC 含量（更准确的编码区 GC）
  4. GC 偏斜（GC skew = (G-C)/(G+C)，与复制方向相关）
"""

import numpy as np
from typing import Optional
import logging

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# 基础 GC 计算
# ──────────────────────────────────────────────────────────────

def gc_content(seq: str, mask: Optional[np.ndarray] = None) -> float:
    """
    计算序列 GC 含量。

    Args:
        seq:  DNA 序列
        mask: bool 数组，True = 有效碱基（可选）

    Returns:
        gc: GC 含量 [0, 1]，如无有效碱基返回 0.5（中性值）
    """
    seq_upper = seq.upper()

    if mask is not None:
        bases = [seq_upper[i] for i in range(len(seq_upper)) if mask[i]]
    else:
        bases = list(seq_upper)

    total = sum(1 for b in bases if b in 'ACGT')
    gc = sum(1 for b in bases if b in 'GC')

    return gc / total if total > 0 else 0.5


def gc_skew(seq: str, window: int = 1000,
            mask: Optional[np.ndarray] = None) -> float:
    """
    计算 GC 偏斜的全局平均值。

    GC skew = (G - C) / (G + C)
      正值：G > C（通常在 leading strand）
      负值：C > G（通常在 lagging strand）

    Args:
        seq:    DNA 序列
        window: 计算滑窗大小
        mask:   有效位置 mask

    Returns:
        mean_skew: 全序列平均 GC 偏斜
    """
    seq_upper = seq.upper()
    n = len(seq_upper)

    if n < window:
        return _window_gc_skew(seq_upper, mask[:n] if mask is not None else None)

    skews = []
    step = window // 2
    for start in range(0, n - window + 1, step):
        end = start + window
        sub_mask = mask[start:end] if mask is not None else None
        skew = _window_gc_skew(seq_upper[start:end], sub_mask)
        if skew is not None:
            skews.append(skew)

    return float(np.mean(skews)) if skews else 0.0


def _window_gc_skew(seq: str, mask: Optional[np.ndarray]) -> Optional[float]:
    """计算单个窗口的 GC 偏斜。"""
    if mask is not None:
        bases = [seq[i] for i in range(len(seq)) if mask[i]]
    else:
        bases = list(seq)

    g = sum(1 for b in bases if b == 'G')
    c = sum(1 for b in bases if b == 'C')
    denom = g + c

    if denom == 0:
        return None
    return (g - c) / denom


# ──────────────────────────────────────────────────────────────
# Isochore 结构特征（真核专用）
# ──────────────────────────────────────────────────────────────

def gc_variance_features(
    seq: str,
    mask: Optional[np.ndarray] = None,
    windows: tuple = (100, 500, 2000)
) -> np.ndarray:
    """
    计算多尺度 GC 方差，捕捉 Isochore 结构。

    对不同窗口大小分别计算滑窗 GC 含量的标准差：
      - 小窗口（100bp）：捕捉局部 GC 变化
      - 中窗口（500bp）：捕捉基因尺度变化
      - 大窗口（2000bp）：捕捉 Isochore 尺度变化

    Args:
        seq:     DNA 序列
        mask:    有效位置 mask（可选）
        windows: 滑窗大小的元组

    Returns:
        features: shape=(len(windows) * 2,)
                  包含各尺度的 GC 均值和标准差
    """
    seq_upper = seq.upper()
    n = len(seq_upper)
    result = []

    for w in windows:
        if n < w:
            # 序列短于窗口：直接用全序列
            gc = gc_content(seq_upper, mask)
            result.extend([gc, 0.0])  # 标准差为 0（无窗口变化）
            continue

        window_gcs = []
        step = max(1, w // 2)
        for start in range(0, n - w + 1, step):
            end = start + w
            sub_mask = mask[start:end] if mask is not None else None
            gc = gc_content(seq_upper[start:end], sub_mask)
            window_gcs.append(gc)

        if window_gcs:
            result.extend([
                float(np.mean(window_gcs)),
                float(np.std(window_gcs))
            ])
        else:
            result.extend([0.5, 0.0])

    return np.array(result, dtype=np.float32)


# ──────────────────────────────────────────────────────────────
# 完整 GC 特征向量
# ──────────────────────────────────────────────────────────────

def compute_gc_features(
    seq: str,
    mask: Optional[np.ndarray] = None
) -> np.ndarray:
    """
    计算完整的 GC 相关特征向量。

    输出维度（共 9 个特征）：
      [0]   全局 GC 含量
      [1]   非重复区 GC 含量（使用 mask）
      [2]   GC 偏斜（全局平均）
      [3]   GC 均值（窗口=100bp）
      [4]   GC 标准差（窗口=100bp）
      [5]   GC 均值（窗口=500bp）
      [6]   GC 标准差（窗口=500bp）
      [7]   GC 均值（窗口=2000bp）
      [8]   GC 标准差（窗口=2000bp）

    Args:
        seq:  DNA 序列
        mask: 低复杂度掩蔽 mask（可选）

    Returns:
        features: shape=(9,) 的 float32 数组
    """
    features = []

    # 全局 GC（不使用 mask）
    features.append(gc_content(seq))

    # 非重复区 GC（使用 mask）
    if mask is not None:
        features.append(gc_content(seq, mask))
    else:
        features.append(gc_content(seq))

    # GC 偏斜
    features.append(gc_skew(seq, mask=mask))

    # 多尺度 GC 方差
    var_feats = gc_variance_features(seq, mask=mask)
    features.extend(var_feats.tolist())

    return np.array(features, dtype=np.float32)


def compute_gc_matrix(
    contigs: dict,
    masks: Optional[dict] = None
) -> tuple:
    """
    对所有 contig 批量计算 GC 特征矩阵。

    Args:
        contigs: {contig_id: sequence}
        masks:   {contig_id: mask_array}（可选）

    Returns:
        contig_ids:  contig ID 列表
        gc_matrix:   shape=(n_contigs, 9)
    """
    contig_ids = []
    gc_list = []

    for cid, seq in contigs.items():
        mask = masks.get(cid) if masks else None
        feats = compute_gc_features(seq, mask=mask)
        contig_ids.append(cid)
        gc_list.append(feats)

    if not gc_list:
        return [], np.zeros((0, 9), dtype=np.float32)

    gc_matrix = np.vstack(gc_list)
    logger.info(f"GC 特征计算完成：{len(contig_ids)} 个 contig，特征维度={gc_matrix.shape[1]}")

    return contig_ids, gc_matrix
