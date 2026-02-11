"""
extractor.py — EukBin 主特征提取器

整合所有特征模块，输出统一的特征矩阵用于下游 VAE 训练。

输出特征维度汇总：
  - TNF（重复掩蔽）:  136 维
  - 覆盖度（标准化）:  N_samples 维（通常 1–20）
  - GC 特征:           9 维
  - 基因密度（可选）:  5 维
  总计:               150 + N_samples（+ 5）维

使用示例：
  extractor = EukBinExtractor(min_contig_len=2000)
  features = extractor.extract(
      fasta_file="contigs.fa",
      depth_file="coverage.tsv",
      tiara_file="tiara_output.txt",   # 可选：细胞器分离
      gff_file="genes.gff",             # 可选：基因密度
  )
  features.save("eukbin_features.npz")
"""

import numpy as np
import logging
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

from .masking import mask_low_complexity, masking_stats
from .tnf import compute_tnf_matrix, clr_transform, N_TNF
from .coverage import (read_jgi_coverage, read_simple_coverage,
                        normalize_coverage, align_coverage_to_contigs,
                        detect_high_coverage_outliers)
from .gc_features import compute_gc_matrix
from .gene_density import parse_gff, compute_gene_density_matrix

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# 数据类：特征提取结果
# ──────────────────────────────────────────────────────────────

@dataclass
class EukBinFeatures:
    """特征提取结果容器。"""

    contig_ids: List[str]              # 通过过滤的 contig ID 列表
    contig_lengths: Dict[str, int]     # contig 长度字典

    # 各特征矩阵（按 contig_ids 顺序排列）
    tnf: np.ndarray                    # shape=(N, 136)  重复掩蔽 TNF
    coverage: np.ndarray               # shape=(N, S)    标准化覆盖度
    gc: np.ndarray                     # shape=(N, 9)    GC 特征
    gene_density: Optional[np.ndarray] # shape=(N, 5)    基因密度（可选）

    # 掩蔽统计
    mask_stats: Dict[str, dict] = field(default_factory=dict)

    # 细胞器候选（被移除的 contig）
    organelle_candidates: List[str] = field(default_factory=list)

    # 元数据
    n_samples: int = 0
    extraction_log: Dict = field(default_factory=dict)

    @property
    def combined_features(self) -> np.ndarray:
        """
        合并所有特征为单一矩阵（用于 VAE 输入）。

        Returns:
            shape=(N, 136 + S + 9) 或 (N, 136 + S + 9 + 5)
        """
        parts = [self.tnf, self.coverage, self.gc]
        if self.gene_density is not None:
            parts.append(self.gene_density)
        return np.hstack(parts).astype(np.float32)

    @property
    def feature_dim(self) -> int:
        return self.combined_features.shape[1]

    @property
    def n_contigs(self) -> int:
        return len(self.contig_ids)

    def save(self, output_path: str):
        """保存特征矩阵到 .npz 文件。"""
        save_dict = {
            "contig_ids": np.array(self.contig_ids, dtype=str),
            "tnf": self.tnf,
            "coverage": self.coverage,
            "gc": self.gc,
            "combined": self.combined_features,
        }
        if self.gene_density is not None:
            save_dict["gene_density"] = self.gene_density

        np.savez_compressed(output_path, **save_dict)
        logger.info(f"特征已保存到 {output_path}.npz")

    def save_tsv(self, output_path: str):
        """保存特征矩阵为可读的 TSV 文件（用于调试）。"""
        import pandas as pd

        # 构建列名
        tnf_cols = [f"TNF_{i}" for i in range(self.tnf.shape[1])]
        cov_cols = [f"COV_{i}" for i in range(self.coverage.shape[1])]
        gc_cols = [
            "GC_global", "GC_nonrepeat", "GC_skew",
            "GC_mean_100", "GC_std_100",
            "GC_mean_500", "GC_std_500",
            "GC_mean_2000", "GC_std_2000"
        ]
        cols = tnf_cols + cov_cols + gc_cols

        if self.gene_density is not None:
            gene_cols = [
                "gene_count", "gene_density_per_kb",
                "coding_fraction", "mean_gene_len_log10",
                "coding_in_nonrepeat"
            ]
            cols += gene_cols

        df = pd.DataFrame(self.combined_features, index=self.contig_ids,
                           columns=cols)
        df.to_csv(output_path, sep='\t')
        logger.info(f"特征 TSV 已保存到 {output_path}")


# ──────────────────────────────────────────────────────────────
# FASTA 读取工具
# ──────────────────────────────────────────────────────────────

def read_fasta(fasta_file: str,
               min_len: int = 0) -> Tuple[Dict[str, str], Dict[str, int]]:
    """
    读取 FASTA 文件。

    Args:
        fasta_file: FASTA 文件路径
        min_len:    最小序列长度（过滤短序列）

    Returns:
        seqs:    {contig_id: sequence}
        lengths: {contig_id: length}
    """
    seqs = {}
    lengths = {}
    current_id = None
    current_seq = []

    with open(fasta_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                if current_id is not None:
                    seq = ''.join(current_seq).upper()
                    if len(seq) >= min_len:
                        seqs[current_id] = seq
                        lengths[current_id] = len(seq)
                # 取第一个空格前的部分作为 ID
                current_id = line[1:].split()[0]
                current_seq = []
            else:
                current_seq.append(line)

    # 最后一条序列
    if current_id is not None:
        seq = ''.join(current_seq).upper()
        if len(seq) >= min_len:
            seqs[current_id] = seq
            lengths[current_id] = len(seq)

    logger.info(f"读取 FASTA：{len(seqs)} 条序列（过滤后，min_len={min_len}）")
    return seqs, lengths


def parse_tiara_output(tiara_file: str) -> Dict[str, str]:
    """
    解析 Tiara 主结果文件（main_result.txt）。

    格式：
      sequence_id  class_fst_stage  class_snd_stage

    Returns:
        {contig_id: classification}
        classification 可能为：
          'euk', 'bac', 'arc', 'mit', 'pla', 'unk', 'uni'
    """
    classifications = {}
    with open(tiara_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('sequence_id'):
                continue
            parts = line.split()
            if len(parts) >= 2:
                cid = parts[0]
                # 优先使用第二阶段分类
                cls = parts[2] if len(parts) > 2 and parts[2] != 'n/a' else parts[1]
                classifications[cid] = cls.lower()

    n_euk = sum(1 for v in classifications.values() if v == 'euk')
    n_org = sum(1 for v in classifications.values() if v in ('mit', 'pla'))
    logger.info(
        f"Tiara 分类：总计 {len(classifications)} 条，"
        f"真核={n_euk}，细胞器={n_org}"
    )
    return classifications


# ──────────────────────────────────────────────────────────────
# 主特征提取器
# ──────────────────────────────────────────────────────────────

class EukBinExtractor:
    """
    EukBin 特征提取主类。

    流程：
      1. 读取 FASTA，过滤短序列
      2. （可选）用 Tiara 结果过滤非真核 contig
      3. 低复杂度掩蔽（DUST 算法）
      4. 计算重复掩蔽 TNF（136 维）
      5. 读取并标准化覆盖度
      6. 计算 GC 特征（9 维）
      7. （可选）计算基因密度特征（5 维）
      8. 整合所有特征输出
    """

    def __init__(
        self,
        min_contig_len: int = 2000,
        dust_threshold: float = 2.0,
        mask_method: str = "dust",
        coverage_norm: str = "clr",
        organelle_cov_factor: float = 10.0,
        use_tiara_filter: bool = True,
        tiara_classes_to_keep: tuple = ("euk",),
        tiara_organelle_classes: tuple = ("mit", "pla"),
        min_valid_tnf_bases: int = 200,
    ):
        """
        Args:
            min_contig_len:          最小 contig 长度（bp）
            dust_threshold:          DUST 掩蔽阈值
            mask_method:             掩蔽方法（"dust"/"entropy"/"both"）
            coverage_norm:           覆盖度标准化方法
            organelle_cov_factor:    覆盖度倍数阈值，超过则标记为细胞器候选
            use_tiara_filter:        是否使用 Tiara 结果过滤非真核序列
            tiara_classes_to_keep:   保留的 Tiara 分类（默认仅保留 "euk"）
            tiara_organelle_classes: 细胞器类别（从 Tiara 结果中分离）
            min_valid_tnf_bases:     有效 4-mer 最少数量
        """
        self.min_contig_len = min_contig_len
        self.dust_threshold = dust_threshold
        self.mask_method = mask_method
        self.coverage_norm = coverage_norm
        self.organelle_cov_factor = organelle_cov_factor
        self.use_tiara_filter = use_tiara_filter
        self.tiara_classes_to_keep = set(tiara_classes_to_keep)
        self.tiara_organelle_classes = set(tiara_organelle_classes)
        self.min_valid_tnf_bases = min_valid_tnf_bases

    def extract(
        self,
        fasta_file: str,
        depth_file: str,
        tiara_file: Optional[str] = None,
        gff_file: Optional[str] = None,
        depth_format: str = "jgi",
    ) -> EukBinFeatures:
        """
        主特征提取入口。

        Args:
            fasta_file:   组装 contig FASTA 文件
            depth_file:   覆盖度文件（JGI 或简单 TSV 格式）
            tiara_file:   Tiara 分类结果文件（可选）
            gff_file:     基因预测 GFF 文件（可选，MetaEuk/Prodigal 输出）
            depth_format: "jgi" 或 "simple"

        Returns:
            EukBinFeatures 对象
        """
        t0 = time.time()
        log = {}

        # ── Step 1: 读取 FASTA ──────────────────────────────
        logger.info("Step 1: 读取 FASTA 序列...")
        seqs, lengths = read_fasta(fasta_file, min_len=self.min_contig_len)
        log["n_contigs_raw"] = len(seqs)

        # ── Step 2: Tiara 过滤（真核 contig 提取）─────────────
        organelle_ids = []
        if tiara_file and self.use_tiara_filter:
            logger.info("Step 2: 应用 Tiara 分类过滤...")
            classifications = parse_tiara_output(tiara_file)
            seqs, organelle_ids = self._filter_by_tiara(seqs, classifications)
            log["n_contigs_after_tiara"] = len(seqs)
            log["n_organelle_tiara"] = len(organelle_ids)
        else:
            logger.info("Step 2: 跳过 Tiara 过滤（未提供分类文件）")

        if not seqs:
            raise ValueError(
                "Tiara 过滤后无真核 contig！"
                "请检查 Tiara 输出或降低 min_contig_len。"
            )

        # ── Step 3: 低复杂度掩蔽 ──────────────────────────────
        logger.info("Step 3: 低复杂度序列掩蔽（DUST 算法）...")
        masks = {}
        mask_stats_all = {}
        unusable = 0
        for cid, seq in seqs.items():
            _, mask = mask_low_complexity(
                seq,
                dust_threshold=self.dust_threshold,
                method=self.mask_method
            )
            stats = masking_stats(seq, mask)
            masks[cid] = mask
            mask_stats_all[cid] = stats
            if not stats["usable"]:
                unusable += 1

        log["n_contigs_high_repeat"] = unusable
        logger.info(
            f"  掩蔽完成：{unusable} 个 contig 重复比例 >95%（保留但降权）"
        )

        # ── Step 4: 计算重复掩蔽 TNF ──────────────────────────
        logger.info("Step 4: 计算重复掩蔽 TNF（136 维）...")
        tnf_ids, tnf_matrix, tnf_stats = compute_tnf_matrix(
            seqs,
            masks=masks,
            min_contig_len=self.min_contig_len,
            min_valid_bases=self.min_valid_tnf_bases,
        )
        tnf_matrix = clr_transform(tnf_matrix)  # CLR 变换
        log.update({f"tnf_{k}": v for k, v in tnf_stats.items()})

        # ── Step 5: 读取覆盖度 ────────────────────────────────
        logger.info("Step 5: 读取覆盖度数据...")
        if depth_format == "jgi":
            cov_ids, cov_raw, var_raw = read_jgi_coverage(depth_file)
        else:
            cov_ids, cov_raw = read_simple_coverage(depth_file)
            var_raw = None

        # 细胞器覆盖度检测（高覆盖度异常检测）
        cov_outliers = detect_high_coverage_outliers(
            cov_ids, cov_raw,
            outlier_factor=self.organelle_cov_factor
        )
        organelle_ids = list(set(organelle_ids + cov_outliers))
        log["n_organelle_cov"] = len(cov_outliers)

        # 标准化覆盖度
        cov_norm = normalize_coverage(cov_raw, method=self.coverage_norm)

        # 对齐到 TNF contig 顺序
        cov_aligned = align_coverage_to_contigs(
            tnf_ids, cov_ids, cov_norm
        )
        log["n_samples"] = cov_aligned.shape[1]

        # ── Step 6: 计算 GC 特征 ─────────────────────────────
        logger.info("Step 6: 计算 GC 特征（9 维）...")
        # 只对 TNF 通过的 contig 计算
        seqs_filtered = {cid: seqs[cid] for cid in tnf_ids if cid in seqs}
        masks_filtered = {cid: masks[cid] for cid in tnf_ids if cid in masks}
        _, gc_matrix = compute_gc_matrix(seqs_filtered, masks=masks_filtered)

        # ── Step 7: 基因密度（可选）──────────────────────────
        gene_matrix = None
        if gff_file:
            logger.info("Step 7: 计算基因密度特征（5 维）...")
            contig_genes = parse_gff(gff_file, feature_type="CDS")
            _, gene_matrix = compute_gene_density_matrix(
                tnf_ids, lengths, contig_genes, masks_filtered
            )

        # ── Step 8: 汇总 ────────────────────────────────────
        t1 = time.time()
        log["extraction_time_sec"] = round(t1 - t0, 2)
        log["n_contigs_final"] = len(tnf_ids)
        log["feature_dim"] = (
            N_TNF + cov_aligned.shape[1] + gc_matrix.shape[1]
            + (gene_matrix.shape[1] if gene_matrix is not None else 0)
        )

        logger.info(
            f"\n{'='*50}\n"
            f"特征提取完成！\n"
            f"  最终 contig 数: {len(tnf_ids)}\n"
            f"  特征维度:       {log['feature_dim']}\n"
            f"  细胞器候选数:   {len(organelle_ids)}\n"
            f"  耗时:           {log['extraction_time_sec']}s\n"
            f"{'='*50}"
        )

        return EukBinFeatures(
            contig_ids=tnf_ids,
            contig_lengths={cid: lengths.get(cid, 0) for cid in tnf_ids},
            tnf=tnf_matrix,
            coverage=cov_aligned,
            gc=gc_matrix,
            gene_density=gene_matrix,
            mask_stats=mask_stats_all,
            organelle_candidates=organelle_ids,
            n_samples=cov_aligned.shape[1],
            extraction_log=log,
        )

    def _filter_by_tiara(
        self,
        seqs: Dict[str, str],
        classifications: Dict[str, str]
    ) -> Tuple[Dict[str, str], List[str]]:
        """
        根据 Tiara 分类结果过滤 contig。

        Returns:
            filtered_seqs:  仅保留真核 contig
            organelle_ids:  被识别为细胞器的 contig ID
        """
        filtered = {}
        organelle_ids = []
        unclassified = 0

        for cid, seq in seqs.items():
            cls = classifications.get(cid, "unk")

            if cls in self.tiara_classes_to_keep:
                filtered[cid] = seq
            elif cls in self.tiara_organelle_classes:
                organelle_ids.append(cid)
            elif cls == "unk":
                # 未分类的保留（宁可多保留，避免漏掉未知真核类群）
                filtered[cid] = seq
                unclassified += 1

        logger.info(
            f"Tiara 过滤：保留 {len(filtered)} 个真核 contig，"
            f"移除细胞器 {len(organelle_ids)} 个，"
            f"保留未分类 {unclassified} 个"
        )
        return filtered, organelle_ids
