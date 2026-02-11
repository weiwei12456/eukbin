"""
gene_density.py — 基因密度特征模块

真核基因组的基因密度是重要的分箱特征：
  - 编码区密度（基因/kb）在同一物种内相对一致
  - 不同真核类群基因密度差异显著：
    真菌（高密度）> 动物 > 植物/藻类（低密度）
  - 可从 Prodigal / Augustus / MetaEuk 预测结果中提取

支持的输入格式：
  - GFF3/GFF2（标准基因预测输出）
  - Prodigal 的 .gff 格式
  - 简单的 BED 格式
"""

import numpy as np
import re
import logging
from typing import Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# GFF 解析
# ──────────────────────────────────────────────────────────────

def parse_gff(gff_file: str,
              feature_type: str = "CDS") -> Dict[str, List[Tuple[int, int]]]:
    """
    解析 GFF3/GFF2 文件，提取各 contig 上的基因区间。

    Args:
        gff_file:     GFF 文件路径
        feature_type: 要提取的特征类型（"CDS", "gene", "mRNA"）

    Returns:
        contig_genes: {contig_id: [(start, end), ...]} 字典
                      坐标为 0-based，左闭右开
    """
    contig_genes: Dict[str, List[Tuple[int, int]]] = {}
    n_parsed = 0

    with open(gff_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            parts = line.split('\t')
            if len(parts) < 9:
                continue

            seqname, source, ftype, start, end = (
                parts[0], parts[1], parts[2], parts[3], parts[4]
            )

            if ftype != feature_type:
                continue

            try:
                start_0 = int(start) - 1  # GFF 是 1-based，转为 0-based
                end_0 = int(end)           # end 在 GFF 是包含的，转为不含
            except ValueError:
                continue

            if seqname not in contig_genes:
                contig_genes[seqname] = []
            contig_genes[seqname].append((start_0, end_0))
            n_parsed += 1

    logger.info(f"解析 GFF：{n_parsed} 个 {feature_type} 特征，"
                f"涉及 {len(contig_genes)} 个 contig")
    return contig_genes


def parse_prodigal_gff(gff_file: str) -> Dict[str, List[Tuple[int, int]]]:
    """
    解析 Prodigal 输出的 GFF 格式（CDS 特征）。
    Prodigal 用于预测原核基因，在真核分析中仅作为辅助
    （实际应使用 MetaEuk 或 Augustus）。

    Returns:
        同 parse_gff 格式
    """
    return parse_gff(gff_file, feature_type="CDS")


# ──────────────────────────────────────────────────────────────
# 基因密度计算
# ──────────────────────────────────────────────────────────────

def compute_gene_density(
    contig_id: str,
    contig_len: int,
    gene_intervals: List[Tuple[int, int]],
    mask: Optional[np.ndarray] = None
) -> Dict[str, float]:
    """
    计算单个 contig 的基因密度特征。

    Args:
        contig_id:      contig 标识符
        contig_len:     contig 长度（bp）
        gene_intervals: [(start, end), ...] 基因坐标列表
        mask:           有效（非重复）区域 mask（可选）

    Returns:
        dict with keys:
          - gene_count:          基因数量
          - gene_density:        基因数 / kb
          - coding_fraction:     编码区占比 [0, 1]
          - mean_gene_len:       平均基因长度
          - coding_in_nonrepeat: 非重复区中编码区比例（如有 mask）
    """
    if not gene_intervals:
        return {
            "gene_count": 0,
            "gene_density": 0.0,
            "coding_fraction": 0.0,
            "mean_gene_len": 0.0,
            "coding_in_nonrepeat": 0.0,
        }

    # 合并重叠基因区间（避免重复计数）
    merged = _merge_intervals(gene_intervals)

    gene_count = len(gene_intervals)
    total_coding = sum(e - s for s, e in merged)
    coding_fraction = total_coding / contig_len if contig_len > 0 else 0.0
    gene_density = gene_count / (contig_len / 1000) if contig_len > 0 else 0.0
    mean_gene_len = np.mean([e - s for s, e in gene_intervals])

    # 非重复区中编码区比例
    coding_in_nonrepeat = 0.0
    if mask is not None and mask.sum() > 0:
        coding_mask = np.zeros(contig_len, dtype=bool)
        for s, e in merged:
            s_clip = max(0, s)
            e_clip = min(contig_len, e)
            coding_mask[s_clip:e_clip] = True
        # 非重复区中有多少是编码区
        nonrepeat_coding = (coding_mask & mask).sum()
        nonrepeat_total = mask.sum()
        coding_in_nonrepeat = float(nonrepeat_coding / nonrepeat_total)

    return {
        "gene_count": gene_count,
        "gene_density": float(gene_density),
        "coding_fraction": float(coding_fraction),
        "mean_gene_len": float(mean_gene_len),
        "coding_in_nonrepeat": coding_in_nonrepeat,
    }


def _merge_intervals(intervals: List[Tuple[int, int]]) -> List[Tuple[int, int]]:
    """合并重叠的区间。"""
    if not intervals:
        return []
    sorted_intervals = sorted(intervals, key=lambda x: x[0])
    merged = [sorted_intervals[0]]
    for start, end in sorted_intervals[1:]:
        if start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(merged[-1][1], end))
        else:
            merged.append((start, end))
    return merged


# ──────────────────────────────────────────────────────────────
# 批量计算基因密度特征矩阵
# ──────────────────────────────────────────────────────────────

def compute_gene_density_matrix(
    contig_ids: List[str],
    contig_lengths: Dict[str, int],
    contig_genes: Dict[str, List[Tuple[int, int]]],
    masks: Optional[Dict[str, np.ndarray]] = None
) -> Tuple[List[str], np.ndarray]:
    """
    批量计算基因密度特征矩阵。

    特征维度（5个）：
      [0] gene_count          基因数量
      [1] gene_density         基因数/kb
      [2] coding_fraction      编码区占比
      [3] mean_gene_len        平均基因长度（log10 变换）
      [4] coding_in_nonrepeat  非重复区编码密度

    Args:
        contig_ids:     目标 contig ID 列表
        contig_lengths: {contig_id: length}
        contig_genes:   {contig_id: [(start, end), ...]}（来自 GFF 解析）
        masks:          {contig_id: mask_array}（可选）

    Returns:
        valid_ids:    有基因预测数据的 contig ID 列表
        gene_matrix:  shape=(n_contigs, 5)
    """
    feature_list = []
    valid_ids = []

    for cid in contig_ids:
        clen = contig_lengths.get(cid, 0)
        if clen == 0:
            continue

        genes = contig_genes.get(cid, [])
        mask = masks.get(cid) if masks else None

        feats = compute_gene_density(cid, clen, genes, mask)

        # 对均值基因长度做 log10 变换（数量级差异大）
        mean_len = feats["mean_gene_len"]
        feats_vec = np.array([
            feats["gene_count"],
            feats["gene_density"],
            feats["coding_fraction"],
            np.log10(mean_len + 1),   # +1 避免 log(0)
            feats["coding_in_nonrepeat"],
        ], dtype=np.float32)

        valid_ids.append(cid)
        feature_list.append(feats_vec)

    if not feature_list:
        return [], np.zeros((0, 5), dtype=np.float32)

    gene_matrix = np.vstack(feature_list)
    n_with_genes = sum(1 for cid in valid_ids if contig_genes.get(cid))
    logger.info(
        f"基因密度特征：{len(valid_ids)} 个 contig，"
        f"其中 {n_with_genes} 个有基因预测"
    )

    return valid_ids, gene_matrix
