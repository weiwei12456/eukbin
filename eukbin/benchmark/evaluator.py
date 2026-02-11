"""
evaluator.py — Bin 质量评估模块

基于 BUSCO 指标对每套 binning 结果进行标准化评估，
输出与 DAS_Tool / CheckM 兼容的质量分级报告。

质量分级（与 MIMAG 标准对齐）：
  HQ (High Quality):    Completeness ≥ 90%，Contamination ≤ 5%
  MQ (Medium Quality):  Completeness ≥ 50%，Contamination ≤ 10%
  LQ (Low Quality):     其余有 BUSCO 命中的 bin

评估指标：
  - BUSCO 完整度 / 污染度（per bin）
  - N50（contig length N50）
  - 总分箱 bp 数 / 分箱率
  - 每套 bins 的 HQ/MQ/LQ 数量汇总
"""

import numpy as np
import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set, Tuple

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# 单 bin 指标
# ──────────────────────────────────────────────────────────────

@dataclass
class SingleBinMetrics:
    """单个 bin 的质量指标。"""
    bin_id: int
    tool_name: str

    # 基本统计
    n_contigs: int = 0
    total_length: int = 0       # 总 bp 数
    n50: int = 0                # N50（bp）
    mean_contig_length: float = 0.0

    # BUSCO 指标
    busco_complete: int = 0
    busco_duplicated: int = 0   # bin 内重复（污染指标）
    busco_fragmented: int = 0
    completeness: float = 0.0   # (C+D) / total_busco_genes
    contamination: float = 0.0  # D / (C+D)

    # 覆盖度（可选）
    mean_coverage: float = 0.0

    @property
    def quality_tier(self) -> str:
        """返回质量等级：HQ / MQ / LQ / NoBUSCO。"""
        if self.busco_complete + self.busco_duplicated == 0:
            return "NoBUSCO"
        if self.completeness >= 0.90 and self.contamination <= 0.05:
            return "HQ"
        if self.completeness >= 0.50 and self.contamination <= 0.10:
            return "MQ"
        return "LQ"

    @property
    def is_hq(self) -> bool:
        return self.quality_tier == "HQ"

    @property
    def is_mq(self) -> bool:
        return self.quality_tier == "MQ"


# ──────────────────────────────────────────────────────────────
# 工具级别汇总指标
# ──────────────────────────────────────────────────────────────

@dataclass
class ToolBinSetMetrics:
    """一套 binning 结果的汇总指标。"""
    tool_name: str

    # 各 bin 的指标列表
    bin_metrics: List[SingleBinMetrics] = field(default_factory=list)

    # 汇总
    n_bins: int = 0
    n_hq: int = 0
    n_mq: int = 0
    n_lq: int = 0
    n_no_busco: int = 0

    # 分箱量
    total_binned_bp: int = 0
    binned_fraction: float = 0.0   # 占总 assembly 的比例

    # 平均指标（仅有 BUSCO 的 bin）
    mean_completeness: float = 0.0
    mean_contamination: float = 0.0
    mean_n50: int = 0

    # 运行时间（秒）
    runtime_seconds: float = 0.0

    def __post_init__(self):
        if self.bin_metrics:
            self._compute_summary()

    def _compute_summary(self):
        self.n_bins = len(self.bin_metrics)
        self.n_hq = sum(1 for b in self.bin_metrics if b.is_hq)
        self.n_mq = sum(1 for b in self.bin_metrics if b.is_mq)
        self.n_lq = sum(
            1 for b in self.bin_metrics
            if b.quality_tier == "LQ"
        )
        self.n_no_busco = sum(
            1 for b in self.bin_metrics
            if b.quality_tier == "NoBUSCO"
        )

        self.total_binned_bp = sum(b.total_length for b in self.bin_metrics)

        busco_bins = [b for b in self.bin_metrics
                      if b.busco_complete + b.busco_duplicated > 0]
        if busco_bins:
            self.mean_completeness = float(
                np.mean([b.completeness for b in busco_bins])
            )
            self.mean_contamination = float(
                np.mean([b.contamination for b in busco_bins])
            )
        self.mean_n50 = int(np.mean([b.n50 for b in self.bin_metrics])
                            if self.bin_metrics else 0)

    def row(self) -> List:
        """返回适合放入报告表格的行数据。"""
        return [
            self.tool_name,
            self.n_bins,
            self.n_hq,
            self.n_mq,
            self.n_lq,
            f"{self.mean_completeness:.1%}",
            f"{self.mean_contamination:.1%}",
            f"{self.total_binned_bp / 1e6:.1f} Mb",
            f"{self.binned_fraction:.1%}",
            f"{self.runtime_seconds:.0f}s" if self.runtime_seconds > 0 else "N/A",
        ]

    @classmethod
    def column_names(cls) -> List[str]:
        return [
            "Tool", "N_bins", "HQ", "MQ", "LQ",
            "Mean_completeness", "Mean_contamination",
            "Total_binned", "Binned_fraction", "Runtime",
        ]


# ──────────────────────────────────────────────────────────────
# 评估函数
# ──────────────────────────────────────────────────────────────

def evaluate_bin_set(
    tool_name: str,
    assignments: Dict[str, int],
    busco_result,
    contig_lengths: Dict[str, int],
    coverage_matrix: Optional[np.ndarray] = None,
    contig_ids: Optional[List[str]] = None,
    total_busco_genes: int = 255,
    total_assembly_bp: Optional[int] = None,
    runtime_seconds: float = 0.0,
) -> ToolBinSetMetrics:
    """
    对一套 binning 结果（{contig_id: bin_id}）进行全面质量评估。

    Args:
        tool_name:          工具名称
        assignments:        {contig_id: bin_id}
        busco_result:       BuscoParseResult 对象（可为 None）
        contig_lengths:     {contig_id: length}
        coverage_matrix:    shape=(N, S) 覆盖度矩阵（可选）
        contig_ids:         对应 coverage_matrix 的 contig ID 列表
        total_busco_genes:  BUSCO 数据集总基因数
        total_assembly_bp:  整个 assembly 的总 bp 数（计算分箱率）
        runtime_seconds:    工具运行时间

    Returns:
        ToolBinSetMetrics
    """
    # 按 bin 分组
    bin_to_contigs: Dict[int, List[str]] = {}
    for cid, bid in assignments.items():
        bin_to_contigs.setdefault(bid, []).append(cid)

    # 覆盖度索引
    cov_idx: Dict[str, int] = {}
    if coverage_matrix is not None and contig_ids is not None:
        cov_idx = {c: i for i, c in enumerate(contig_ids)}

    bin_metrics_list = []
    for bid, contigs in sorted(bin_to_contigs.items()):
        bm = _evaluate_single_bin(
            bin_id=bid,
            tool_name=tool_name,
            contig_ids=contigs,
            busco_result=busco_result,
            contig_lengths=contig_lengths,
            coverage_matrix=coverage_matrix,
            cov_idx=cov_idx,
            total_busco_genes=total_busco_genes,
        )
        bin_metrics_list.append(bm)

    # 汇总
    total_bp = sum(contig_lengths.get(c, 0) for c in assignments)
    if total_assembly_bp is None:
        total_assembly_bp = sum(contig_lengths.values()) if contig_lengths else 1

    metrics = ToolBinSetMetrics(
        tool_name=tool_name,
        bin_metrics=bin_metrics_list,
        runtime_seconds=runtime_seconds,
    )
    metrics.binned_fraction = (
        total_bp / total_assembly_bp if total_assembly_bp > 0 else 0.0
    )

    logger.info(
        f"[{tool_name}] 评估结果："
        f"{metrics.n_bins} bins，"
        f"HQ={metrics.n_hq}，MQ={metrics.n_mq}，LQ={metrics.n_lq}，"
        f"completeness={metrics.mean_completeness:.1%}，"
        f"contamination={metrics.mean_contamination:.1%}"
    )
    return metrics


def _evaluate_single_bin(
    bin_id: int,
    tool_name: str,
    contig_ids: List[str],
    busco_result,
    contig_lengths: Dict[str, int],
    coverage_matrix: Optional[np.ndarray],
    cov_idx: Dict[str, int],
    total_busco_genes: int,
) -> SingleBinMetrics:
    """评估单个 bin 的质量指标。"""
    bm = SingleBinMetrics(bin_id=bin_id, tool_name=tool_name)
    bm.n_contigs = len(contig_ids)

    # 长度统计
    lengths = [contig_lengths.get(c, 0) for c in contig_ids]
    bm.total_length = sum(lengths)
    bm.n50 = _compute_n50(lengths)
    bm.mean_contig_length = float(np.mean(lengths)) if lengths else 0.0

    # BUSCO 指标
    if busco_result is not None:
        _compute_bin_busco(bm, contig_ids, busco_result, total_busco_genes)

    # 覆盖度
    if coverage_matrix is not None and cov_idx:
        cov_rows = [
            coverage_matrix[cov_idx[c]]
            for c in contig_ids if c in cov_idx
        ]
        if cov_rows:
            bm.mean_coverage = float(
                np.mean([row.mean() for row in cov_rows])
            )

    return bm


def _compute_bin_busco(
    bm: SingleBinMetrics,
    contig_ids: List[str],
    busco_result,
    total_busco_genes: int,
):
    """计算 bin 内的 BUSCO 污染度指标（bin 内重复检测）。"""
    # 同 refinement/ploidy.py 的逻辑：
    # 检测在 bin 内出现于 ≥2 个 contig 的 BUSCO 基因
    busco_to_contigs: Dict[str, Set[str]] = {}
    busco_frag: Set[str] = set()

    for cid in contig_ids:
        if cid not in busco_result.contig_profiles:
            continue
        p = busco_result.contig_profiles[cid]
        for bid in p.complete_buscos | p.duplicated_buscos:
            busco_to_contigs.setdefault(bid, set()).add(cid)
        busco_frag.update(p.fragmented_buscos)

    all_buscos = set(busco_to_contigs.keys())
    within_bin_dup = {
        bid for bid, cs in busco_to_contigs.items() if len(cs) >= 2
    }

    bm.busco_complete = len(all_buscos - within_bin_dup)
    bm.busco_duplicated = len(within_bin_dup)
    bm.busco_fragmented = len(busco_frag)

    total = len(all_buscos)
    if total_busco_genes > 0:
        bm.completeness = total / total_busco_genes
    if total > 0:
        bm.contamination = len(within_bin_dup) / total


def _compute_n50(lengths: List[int]) -> int:
    """计算 contig N50（bp）。"""
    if not lengths:
        return 0
    sorted_lens = sorted(lengths, reverse=True)
    total = sum(sorted_lens)
    cumsum = 0
    for length in sorted_lens:
        cumsum += length
        if cumsum >= total / 2:
            return length
    return sorted_lens[-1]


# ──────────────────────────────────────────────────────────────
# 多工具比较
# ──────────────────────────────────────────────────────────────

def compare_tools(
    results: Dict[str, ToolBinSetMetrics],
    sort_by: str = "n_hq",
) -> List[ToolBinSetMetrics]:
    """
    对多工具结果排序，默认按 HQ bin 数量降序。

    Args:
        results:  {tool_name: ToolBinSetMetrics}
        sort_by:  排序字段（"n_hq", "n_mq", "mean_completeness"）

    Returns:
        排序后的 ToolBinSetMetrics 列表
    """
    key_fn = {
        "n_hq":               lambda m: m.n_hq,
        "n_mq":               lambda m: m.n_hq + m.n_mq,
        "mean_completeness":  lambda m: m.mean_completeness,
        "mean_contamination": lambda m: -m.mean_contamination,
    }.get(sort_by, lambda m: m.n_hq)

    return sorted(results.values(), key=key_fn, reverse=True)


def per_bin_comparison(
    results: Dict[str, Dict[str, int]],   # {tool_name: {contig_id: bin_id}}
    busco_result,
    contig_lengths: Dict[str, int],
    total_busco_genes: int = 255,
) -> Dict[str, ToolBinSetMetrics]:
    """
    对多套 binning 结果批量评估。

    Args:
        results:         {tool_name: {contig_id: bin_id}}
        busco_result:    BuscoParseResult
        contig_lengths:  {contig_id: length}
        total_busco_genes: BUSCO 数据集总基因数

    Returns:
        {tool_name: ToolBinSetMetrics}
    """
    tool_metrics = {}
    total_bp = sum(contig_lengths.values())

    for tool_name, assignments in results.items():
        metrics = evaluate_bin_set(
            tool_name=tool_name,
            assignments=assignments,
            busco_result=busco_result,
            contig_lengths=contig_lengths,
            total_busco_genes=total_busco_genes,
            total_assembly_bp=total_bp,
        )
        tool_metrics[tool_name] = metrics

    return tool_metrics
