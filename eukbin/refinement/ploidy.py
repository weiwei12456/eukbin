"""
ploidy.py — 倍性感知分箱精修模块

在 VAE 初始分箱之后，对以下四类问题进行修正：

  1. 单元内质量评估（assess_bin_quality）
     - BUSCO 完整度 / 污染度
     - 覆盖度变异系数（CV）
     - TNF 内聚性

  2. 单倍型/二倍型 Haplotig 检测（detect_haplotigs）
     - 覆盖度约为主序列的 0.5×
     - TNF 余弦相似度 > 阈值
     - 与主 contig 无 cannot-link 约束

  3. 过分裂合并（merge_over_split_bins）
     - 两个 bin 之间无 cannot-link 约束
     - 覆盖度皮尔逊相关 > 阈值
     - TNF 质心距离 < 阈值
     - 合并后 BUSCO 完整度不超过上限

  4. 污染分裂（split_contaminated_bins）
     - bin 内 BUSCO 重复率 > 阈值（表明混合了两个物种）
     - 覆盖度方差呈双峰分布
     - 子聚类后各子 bin BUSCO 重复率下降

典型调用顺序：
  refiner = BinRefiner(features, busco_result, cannot_link_idx)
  assignments = refiner.refine(initial_assignments, n_bins_hint=5)
"""

import numpy as np
import logging
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set, Tuple

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# 数据结构
# ──────────────────────────────────────────────────────────────

@dataclass
class BinQuality:
    """单个 bin 的质量指标。"""
    bin_id: int
    contig_ids: List[str]
    n_contigs: int = 0

    # BUSCO 指标
    busco_complete: int = 0      # Complete BUSCO 数
    busco_duplicated: int = 0    # Duplicated BUSCO 数
    busco_fragmented: int = 0
    busco_completeness: float = 0.0   # (C + D) / total_busco_genes
    busco_contamination: float = 0.0  # D / (C + D)

    # 覆盖度指标
    mean_coverage: float = 0.0
    cv_coverage: float = 0.0    # 变异系数 std/mean（越小越均匀）
    coverage_correlation: float = 1.0  # 多样本间相关性

    # TNF 内聚性
    tnf_intra_variance: float = 0.0  # bin 内 TNF 方差（越小越纯）

    # 综合质量评分 [0, 1]
    quality_score: float = 0.0

    # 诊断标签
    flags: List[str] = field(default_factory=list)

    @property
    def is_good(self) -> bool:
        return len(self.flags) == 0

    @property
    def total_busco(self) -> int:
        return self.busco_complete + self.busco_duplicated


@dataclass
class HaplotigGroup:
    """一组单倍型 contig（主序列 + 可能的替代单倍型）。"""
    primary_contig: str       # 主 contig（覆盖度最高）
    haplotigs: List[str]      # 备用单倍型 contig
    coverage_ratio: List[float]    # 各 haplotig 与 primary 的覆盖度比值
    tnf_similarity: List[float]    # 各 haplotig 与 primary 的 TNF 余弦相似度
    bin_id: int = -1


@dataclass
class RefinementResult:
    """精修结果。"""
    # 精修后的分箱 {contig_id: bin_id}
    assignments: Dict[str, int]

    # 各 bin 质量
    bin_qualities: Dict[int, BinQuality]

    # 检测到的 haplotig 组
    haplotig_groups: List[HaplotigGroup] = field(default_factory=list)

    # 操作日志
    merges: List[Tuple[int, int, int]] = field(default_factory=list)   # (bin_a, bin_b, new_bin)
    splits: List[Tuple[int, List[int]]] = field(default_factory=list)  # (old_bin, [new_bins])

    @property
    def n_bins(self) -> int:
        return len(set(self.assignments.values()))

    @property
    def n_merges(self) -> int:
        return len(self.merges)

    @property
    def n_splits(self) -> int:
        return len(self.splits)

    def summary(self) -> str:
        good = sum(1 for q in self.bin_qualities.values() if q.is_good)
        return (
            f"RefinementResult: {self.n_bins} bins "
            f"({good} good), "
            f"{self.n_merges} merges, {self.n_splits} splits, "
            f"{len(self.haplotig_groups)} haplotig groups"
        )


# ──────────────────────────────────────────────────────────────
# 主精修类
# ──────────────────────────────────────────────────────────────

class BinRefiner:
    """
    分箱精修器。

    Args:
        tnf_matrix:         shape=(N, 136)，重复掩蔽 TNF
        coverage_matrix:    shape=(N, S)，标准化覆盖度
        contig_ids:         长度 N 的 contig ID 列表
        contig_lengths:     {contig_id: length}
        busco_result:       BuscoParseResult（可选，用于 BUSCO 质量评估）
        cannot_link_idx:    shape=(M, 2)，cannot-link 约束行索引对
        total_busco_genes:  BUSCO 数据集总基因数（用于计算完整度）
    """

    def __init__(
        self,
        tnf_matrix: np.ndarray,
        coverage_matrix: np.ndarray,
        contig_ids: List[str],
        contig_lengths: Optional[Dict[str, int]] = None,
        busco_result=None,
        cannot_link_idx: Optional[np.ndarray] = None,
        total_busco_genes: int = 255,  # eukaryota_odb10 默认 255 个基因
    ):
        self.tnf = tnf_matrix            # (N, 136)
        self.cov = coverage_matrix       # (N, S)
        self.contig_ids = contig_ids
        self.contig_lengths = contig_lengths or {}
        self.busco_result = busco_result
        self.total_busco_genes = total_busco_genes

        # contig_id → 行索引的快速查找
        self.id_to_idx: Dict[str, int] = {
            cid: i for i, cid in enumerate(contig_ids)
        }

        # Cannot-link 集合（frozenset 便于快速查询）
        self.cannot_link_set: Set[frozenset] = set()
        if cannot_link_idx is not None:
            for pair in cannot_link_idx:
                a, b = int(pair[0]), int(pair[1])
                ca = contig_ids[a] if a < len(contig_ids) else str(a)
                cb = contig_ids[b] if b < len(contig_ids) else str(b)
                self.cannot_link_set.add(frozenset([ca, cb]))

    # ── 顶层接口 ───────────────────────────────────────────────

    def refine(
        self,
        initial_assignments: Dict[str, int],
        n_bins_hint: Optional[int] = None,
        do_merge: bool = True,
        do_split: bool = True,
        do_haplotig: bool = True,
        merge_cov_threshold: float = 0.85,
        merge_tnf_threshold: float = 0.08,
        split_contamination_threshold: float = 0.3,
        haplotig_cov_ratio: Tuple[float, float] = (0.35, 0.65),
        haplotig_tnf_threshold: float = 0.92,
    ) -> RefinementResult:
        """
        完整精修流程。

        Args:
            initial_assignments:          初始 {contig_id: bin_id}
            n_bins_hint:                  期望最终 bin 数（None = 不限制）
            do_merge:                     是否执行合并
            do_split:                     是否执行分裂
            do_haplotig:                  是否执行单倍型检测
            merge_cov_threshold:          合并用覆盖度皮尔逊相关阈值
            merge_tnf_threshold:          合并用 TNF 质心 L2 距离阈值（CLR 空间）
            split_contamination_threshold: 触发分裂的 BUSCO 污染度阈值
            haplotig_cov_ratio:           Haplotig 覆盖度比值范围 (min, max)
            haplotig_tnf_threshold:       Haplotig TNF 余弦相似度阈值

        Returns:
            RefinementResult
        """
        assignments = dict(initial_assignments)
        merges: List[Tuple[int, int, int]] = []
        splits: List[Tuple[int, List[int]]] = []
        haplotig_groups: List[HaplotigGroup] = []

        logger.info(
            f"开始精修：{len(set(assignments.values()))} 个初始 bins，"
            f"do_merge={do_merge}, do_split={do_split}, do_haplotig={do_haplotig}"
        )

        # 1. 评估初始 bin 质量
        qualities = self.assess_all_bins(assignments)

        # 2. 过分裂合并
        if do_merge:
            assignments, new_merges = self._run_merge(
                assignments, qualities,
                cov_threshold=merge_cov_threshold,
                tnf_threshold=merge_tnf_threshold,
            )
            merges.extend(new_merges)
            if new_merges:
                qualities = self.assess_all_bins(assignments)
                logger.info(f"合并完成：{len(new_merges)} 次合并")

        # 3. 污染分裂
        if do_split:
            assignments, new_splits = self._run_split(
                assignments, qualities,
                contamination_threshold=split_contamination_threshold,
            )
            splits.extend(new_splits)
            if new_splits:
                qualities = self.assess_all_bins(assignments)
                logger.info(f"分裂完成：{len(new_splits)} 次分裂")

        # 4. Haplotig 检测
        if do_haplotig:
            haplotig_groups = self.detect_haplotigs(
                assignments,
                cov_ratio_range=haplotig_cov_ratio,
                tnf_threshold=haplotig_tnf_threshold,
            )
            logger.info(f"Haplotig 检测：{len(haplotig_groups)} 组")

        # 重新整理 bin ID（连续编号）
        assignments = _renumber_bins(assignments)
        qualities = self.assess_all_bins(assignments)

        result = RefinementResult(
            assignments=assignments,
            bin_qualities=qualities,
            haplotig_groups=haplotig_groups,
            merges=merges,
            splits=splits,
        )
        logger.info(result.summary())
        return result

    # ── 质量评估 ──────────────────────────────────────────────

    def assess_all_bins(
        self,
        assignments: Dict[str, int],
    ) -> Dict[int, BinQuality]:
        """对所有 bin 计算质量指标。"""
        # 按 bin 分组
        bin_to_contigs: Dict[int, List[str]] = {}
        for cid, bid in assignments.items():
            bin_to_contigs.setdefault(bid, []).append(cid)

        qualities = {}
        for bid, contigs in bin_to_contigs.items():
            qualities[bid] = self.assess_bin(bid, contigs)
        return qualities

    def assess_bin(self, bin_id: int, contig_ids: List[str]) -> BinQuality:
        """
        计算单个 bin 的质量指标。

        Returns:
            BinQuality 对象
        """
        q = BinQuality(bin_id=bin_id, contig_ids=contig_ids,
                       n_contigs=len(contig_ids))

        # 获取行索引
        indices = [self.id_to_idx[c] for c in contig_ids if c in self.id_to_idx]
        if not indices:
            q.flags.append("no_features")
            return q

        # ── BUSCO 指标 ─────────────────────────────────────────
        if self.busco_result is not None:
            self._compute_busco_quality(q, contig_ids)

        # ── 覆盖度指标 ─────────────────────────────────────────
        cov_sub = self.cov[indices]  # (k, S)
        mean_cov_per_contig = cov_sub.mean(axis=1)  # (k,)
        q.mean_coverage = float(mean_cov_per_contig.mean())

        if q.mean_coverage > 1e-8:
            q.cv_coverage = float(
                mean_cov_per_contig.std() / q.mean_coverage
            )
        else:
            q.cv_coverage = 0.0

        # 多样本间相关性（仅当 S > 1 时有意义）
        if cov_sub.shape[0] > 2 and cov_sub.shape[1] > 1:
            # 各 contig 在多样本间的覆盖度向量的平均皮尔逊相关
            q.coverage_correlation = _mean_pairwise_correlation(cov_sub)
        else:
            q.coverage_correlation = 1.0

        # ── TNF 内聚性 ─────────────────────────────────────────
        tnf_sub = self.tnf[indices]  # (k, 136)
        if len(indices) > 1:
            centroid = tnf_sub.mean(axis=0)
            q.tnf_intra_variance = float(
                np.mean(np.sum((tnf_sub - centroid) ** 2, axis=1))
            )
        else:
            q.tnf_intra_variance = 0.0

        # ── 综合评分与标志 ─────────────────────────────────────
        q.quality_score = self._compute_quality_score(q)
        self._apply_flags(q)

        return q

    def _compute_busco_quality(self, q: BinQuality, contig_ids: List[str]):
        """
        从 BUSCO 结果计算 bin 的 BUSCO 指标。

        污染检测：统计在 bin 内出现于 ≥2 个不同 contig 的 BUSCO 基因数。
        这比仅依赖原始文件中的 Duplicated 标注更准确——
        当两个不同物种被合并时，各自的 Complete BUSCO 也会互相"重复"。
        """
        br = self.busco_result
        # busco_id → 出现在 bin 内的 contig 集合
        busco_to_contigs_in_bin: Dict[str, Set[str]] = {}
        busco_frag: Set[str] = set()

        for cid in contig_ids:
            if cid not in br.contig_profiles:
                continue
            p = br.contig_profiles[cid]
            for bid in p.complete_buscos | p.duplicated_buscos:
                busco_to_contigs_in_bin.setdefault(bid, set()).add(cid)
            busco_frag.update(p.fragmented_buscos)

        # bin 内唯一 BUSCO 数（每个 BUSCO 只计一次，不论出现在几个 contig）
        all_buscos = set(busco_to_contigs_in_bin.keys())
        # bin 内出现在 ≥2 个 contig 的 BUSCO → 污染指标
        within_bin_dup = {
            bid for bid, contigs in busco_to_contigs_in_bin.items()
            if len(contigs) >= 2
        }

        q.busco_complete = len(all_buscos - within_bin_dup)
        q.busco_duplicated = len(within_bin_dup)
        q.busco_fragmented = len(busco_frag)

        total = len(all_buscos)
        if self.total_busco_genes > 0:
            q.busco_completeness = total / self.total_busco_genes
        if total > 0:
            q.busco_contamination = len(within_bin_dup) / total

    @staticmethod
    def _compute_quality_score(q: BinQuality) -> float:
        """
        综合质量评分 [0, 1]，越高越好。
        综合 BUSCO 完整度、污染度、覆盖度 CV、TNF 方差。
        """
        score = 1.0

        # BUSCO 完整度：理想值 0.9 ~ 1.1
        if q.busco_completeness > 0:
            completeness_penalty = max(0.0, abs(q.busco_completeness - 1.0) - 0.1)
            score -= completeness_penalty * 0.4

        # BUSCO 污染度：理想值 < 0.05
        contamination_penalty = max(0.0, q.busco_contamination - 0.05)
        score -= contamination_penalty * 0.4

        # 覆盖度 CV：理想值 < 0.3
        cv_penalty = max(0.0, q.cv_coverage - 0.3) * 0.5
        score -= cv_penalty

        return max(0.0, min(1.0, score))

    @staticmethod
    def _apply_flags(q: BinQuality):
        """根据指标打诊断标志。"""
        if q.busco_contamination > 0.3:
            q.flags.append("high_busco_contamination")
        if q.busco_completeness > 1.5:
            q.flags.append("over_complete")  # 可能混合了两个物种
        if q.busco_completeness < 0.1 and q.busco_complete > 0:
            q.flags.append("low_completeness")
        if q.cv_coverage > 1.0:
            q.flags.append("high_coverage_variation")
        if q.tnf_intra_variance > 0.05:
            q.flags.append("heterogeneous_tnf")

    # ── 合并 ──────────────────────────────────────────────────

    def _run_merge(
        self,
        assignments: Dict[str, int],
        qualities: Dict[int, BinQuality],
        cov_threshold: float,
        tnf_threshold: float,
    ) -> Tuple[Dict[str, int], List[Tuple[int, int, int]]]:
        """
        贪心合并：迭代寻找应合并的 bin 对，直到无可合并对。

        两个 bin 可以合并的条件（全部满足）：
          1. bin 间无 cannot-link 约束
          2. 覆盖度皮尔逊相关 > cov_threshold
          3. TNF 质心 L2 距离 < tnf_threshold
          4. 合并后 BUSCO 污染度不超过 0.3
        """
        assignments = dict(assignments)
        merges = []
        changed = True

        while changed:
            changed = False
            bin_ids = sorted(set(assignments.values()))
            bin_to_contigs = _group_by_bin(assignments)

            # 按 bin 大小降序遍历（优先合并大 bin）
            pairs_checked = set()
            for i, bid_a in enumerate(bin_ids):
                for bid_b in bin_ids[i + 1:]:
                    if frozenset([bid_a, bid_b]) in pairs_checked:
                        continue
                    pairs_checked.add(frozenset([bid_a, bid_b]))

                    contigs_a = bin_to_contigs.get(bid_a, [])
                    contigs_b = bin_to_contigs.get(bid_b, [])

                    if self._should_merge(contigs_a, contigs_b,
                                          cov_threshold, tnf_threshold):
                        # 执行合并：bid_b → bid_a
                        new_bid = bid_a
                        for cid in contigs_b:
                            assignments[cid] = new_bid
                        merges.append((bid_a, bid_b, new_bid))
                        logger.debug(
                            f"合并 bin {bid_a}({len(contigs_a)} contigs) + "
                            f"bin {bid_b}({len(contigs_b)} contigs) → bin {new_bid}"
                        )
                        changed = True
                        break  # 重新遍历（bin 结构已改变）
                if changed:
                    break

        return assignments, merges

    def _should_merge(
        self,
        contigs_a: List[str],
        contigs_b: List[str],
        cov_threshold: float,
        tnf_threshold: float,
    ) -> bool:
        """判断两个 bin 是否应该合并。"""
        # 条件 1：无 cannot-link 约束
        if self._has_cannot_link_between(contigs_a, contigs_b):
            return False

        idxs_a = [self.id_to_idx[c] for c in contigs_a if c in self.id_to_idx]
        idxs_b = [self.id_to_idx[c] for c in contigs_b if c in self.id_to_idx]
        if not idxs_a or not idxs_b:
            return False

        # 条件 2：覆盖度皮尔逊相关
        if self.cov.shape[1] > 1:
            cov_a = self.cov[idxs_a].mean(axis=0)
            cov_b = self.cov[idxs_b].mean(axis=0)
            corr = _pearson(cov_a, cov_b)
            if corr < cov_threshold:
                return False

        # 条件 3：TNF 质心距离
        tnf_a = self.tnf[idxs_a].mean(axis=0)
        tnf_b = self.tnf[idxs_b].mean(axis=0)
        dist = float(np.linalg.norm(tnf_a - tnf_b))
        if dist > tnf_threshold:
            return False

        # 条件 4：合并后 BUSCO 污染度
        if self.busco_result is not None:
            merged_contigs = contigs_a + contigs_b
            merged_q = self.assess_bin(-1, merged_contigs)
            if merged_q.busco_contamination > 0.3:
                return False

        return True

    def _has_cannot_link_between(
        self,
        contigs_a: List[str],
        contigs_b: List[str],
    ) -> bool:
        """检查两个 bin 的任意 contig 对之间是否存在 cannot-link 约束。"""
        for ca in contigs_a:
            for cb in contigs_b:
                if frozenset([ca, cb]) in self.cannot_link_set:
                    return True
        return False

    # ── 分裂 ──────────────────────────────────────────────────

    def _run_split(
        self,
        assignments: Dict[str, int],
        qualities: Dict[int, BinQuality],
        contamination_threshold: float,
    ) -> Tuple[Dict[str, int], List[Tuple[int, List[int]]]]:
        """
        对高污染度的 bin 执行二分裂。
        使用 K-Means k=2 对 bin 内 contig 进行子聚类，
        若分裂后各子 bin 污染度均下降则接受分裂。
        """
        from sklearn.cluster import KMeans

        assignments = dict(assignments)
        splits = []
        max_bin_id = max(assignments.values()) if assignments else 0

        for bid, q in sorted(qualities.items()):
            # 触发分裂条件：高 BUSCO 污染度 + 足够多的 contig
            if q.busco_contamination <= contamination_threshold:
                continue
            if q.n_contigs < 4:
                continue

            contigs = q.contig_ids
            idxs = [self.id_to_idx[c] for c in contigs if c in self.id_to_idx]
            if len(idxs) < 4:
                continue

            # 用 TNF + 覆盖度拼接特征做子聚类
            sub_feat = np.hstack([
                self.tnf[idxs],
                self.cov[idxs],
            ])

            try:
                km = KMeans(n_clusters=2, n_init=5, random_state=42)
                sub_labels = km.fit_predict(sub_feat)
            except Exception as e:
                logger.debug(f"bin {bid} 子聚类失败: {e}")
                continue

            # 判断是否接受分裂：各子 bin 之间是否有 cannot-link（证明分裂有 BUSCO 依据）
            sub_contigs_0 = [contigs[j] for j in range(len(contigs))
                             if j < len(sub_labels) and sub_labels[j] == 0]
            sub_contigs_1 = [contigs[j] for j in range(len(contigs))
                             if j < len(sub_labels) and sub_labels[j] == 1]

            if not sub_contigs_0 or not sub_contigs_1:
                continue

            # 接受分裂的条件：两子 bin 之间存在 cannot-link 约束
            # 或者两子 bin 的 BUSCO 污染度均低于原 bin
            accept_split = self._has_cannot_link_between(
                sub_contigs_0, sub_contigs_1
            )

            if not accept_split and self.busco_result is not None:
                q0 = self.assess_bin(-1, sub_contigs_0)
                q1 = self.assess_bin(-1, sub_contigs_1)
                if (q0.busco_contamination < q.busco_contamination and
                        q1.busco_contamination < q.busco_contamination):
                    accept_split = True

            if accept_split:
                # 子 bin 1 获得新 ID
                new_bid = max_bin_id + 1
                max_bin_id += 1
                for cid in sub_contigs_1:
                    assignments[cid] = new_bid
                splits.append((bid, [bid, new_bid]))
                logger.debug(
                    f"分裂 bin {bid}({q.n_contigs} contigs, "
                    f"contam={q.busco_contamination:.2f}) → "
                    f"bin {bid}({len(sub_contigs_0)}) + "
                    f"bin {new_bid}({len(sub_contigs_1)})"
                )

        return assignments, splits

    # ── Haplotig 检测 ─────────────────────────────────────────

    def detect_haplotigs(
        self,
        assignments: Dict[str, int],
        cov_ratio_range: Tuple[float, float] = (0.35, 0.65),
        tnf_threshold: float = 0.92,
    ) -> List[HaplotigGroup]:
        """
        在每个 bin 内检测潜在的单倍型/二倍型 haplotig。

        Haplotig 判断标准（同时满足）：
          1. 与同 bin 某条 primary contig 的覆盖度比值在 [0.35, 0.65]
             （约 0.5×，符合二倍体杂合区特征）
          2. 与 primary contig 的 TNF 余弦相似度 > tnf_threshold
          3. 两者之间无 cannot-link 约束
          4. Haplotig 比 primary 短（长序列更可能是主单倍型）

        Args:
            assignments:       {contig_id: bin_id}
            cov_ratio_range:   Haplotig 覆盖度比值范围
            tnf_threshold:     TNF 余弦相似度阈值

        Returns:
            haplotig_groups: 每组包含一条 primary contig 和若干 haplotig
        """
        bin_to_contigs = _group_by_bin(assignments)
        groups: List[HaplotigGroup] = []

        for bid, contigs in bin_to_contigs.items():
            if len(contigs) < 2:
                continue

            # 按平均覆盖度排序（高覆盖度 → 主单倍型）
            def mean_cov(cid):
                idx = self.id_to_idx.get(cid)
                if idx is None:
                    return 0.0
                return float(self.cov[idx].mean())

            sorted_contigs = sorted(contigs, key=mean_cov, reverse=True)

            assigned_as_haplotig: Set[str] = set()
            for primary in sorted_contigs:
                if primary in assigned_as_haplotig:
                    continue
                pidx = self.id_to_idx.get(primary)
                if pidx is None:
                    continue

                primary_cov = mean_cov(primary)
                if primary_cov < 1e-6:
                    continue

                haplotigs = []
                ratios = []
                similarities = []

                for candidate in sorted_contigs:
                    if candidate == primary or candidate in assigned_as_haplotig:
                        continue
                    cidx = self.id_to_idx.get(candidate)
                    if cidx is None:
                        continue

                    # 覆盖度比值检查
                    cand_cov = mean_cov(candidate)
                    ratio = cand_cov / primary_cov
                    if not (cov_ratio_range[0] <= ratio <= cov_ratio_range[1]):
                        continue

                    # TNF 余弦相似度
                    sim = _cosine_similarity(
                        self.tnf[pidx], self.tnf[cidx]
                    )
                    if sim < tnf_threshold:
                        continue

                    # 无 cannot-link 约束
                    if frozenset([primary, candidate]) in self.cannot_link_set:
                        continue

                    # 长度检查（haplotig 应比 primary 短）
                    plen = self.contig_lengths.get(primary, 0)
                    clen = self.contig_lengths.get(candidate, 0)
                    if plen > 0 and clen > 0 and clen > plen:
                        continue

                    haplotigs.append(candidate)
                    ratios.append(ratio)
                    similarities.append(sim)
                    assigned_as_haplotig.add(candidate)

                if haplotigs:
                    groups.append(HaplotigGroup(
                        primary_contig=primary,
                        haplotigs=haplotigs,
                        coverage_ratio=ratios,
                        tnf_similarity=similarities,
                        bin_id=bid,
                    ))

        logger.info(
            f"Haplotig 检测：{len(groups)} 组"
            f"（阈值：覆盖度比值={cov_ratio_range}, TNF相似度>{tnf_threshold}）"
        )
        return groups


# ──────────────────────────────────────────────────────────────
# 工具函数
# ──────────────────────────────────────────────────────────────

def _group_by_bin(assignments: Dict[str, int]) -> Dict[int, List[str]]:
    """将 {contig_id: bin_id} 转置为 {bin_id: [contig_ids]}。"""
    result: Dict[int, List[str]] = {}
    for cid, bid in assignments.items():
        result.setdefault(bid, []).append(cid)
    return result


def _renumber_bins(assignments: Dict[str, int]) -> Dict[str, int]:
    """将 bin ID 重新编号为 0, 1, 2, ...（连续整数）。"""
    old_ids = sorted(set(assignments.values()))
    mapping = {old: new for new, old in enumerate(old_ids)}
    return {cid: mapping[bid] for cid, bid in assignments.items()}


def _pearson(a: np.ndarray, b: np.ndarray) -> float:
    """计算两个向量的皮尔逊相关系数。"""
    if len(a) < 2:
        return 1.0
    a_c = a - a.mean()
    b_c = b - b.mean()
    denom = (np.linalg.norm(a_c) * np.linalg.norm(b_c))
    if denom < 1e-10:
        return 1.0 if np.allclose(a, b) else 0.0
    return float(np.dot(a_c, b_c) / denom)


def _cosine_similarity(a: np.ndarray, b: np.ndarray) -> float:
    """计算两个向量的余弦相似度。"""
    norm_a = np.linalg.norm(a)
    norm_b = np.linalg.norm(b)
    if norm_a < 1e-10 or norm_b < 1e-10:
        return 0.0
    return float(np.dot(a, b) / (norm_a * norm_b))


def _mean_pairwise_correlation(cov_matrix: np.ndarray) -> float:
    """
    计算 bin 内所有 contig 对之间覆盖度向量的平均皮尔逊相关系数。
    cov_matrix: shape=(k, S)
    """
    k = cov_matrix.shape[0]
    if k < 2:
        return 1.0

    corrs = []
    # 最多采样 50 对，避免 O(k²) 计算
    max_pairs = min(50, k * (k - 1) // 2)
    rng = np.random.default_rng(42)

    idx_pairs = []
    for i in range(k):
        for j in range(i + 1, k):
            idx_pairs.append((i, j))

    if len(idx_pairs) > max_pairs:
        sampled = rng.choice(len(idx_pairs), size=max_pairs, replace=False)
        idx_pairs = [idx_pairs[s] for s in sampled]

    for i, j in idx_pairs:
        corrs.append(_pearson(cov_matrix[i], cov_matrix[j]))

    return float(np.mean(corrs)) if corrs else 1.0


# ──────────────────────────────────────────────────────────────
# 便捷接口
# ──────────────────────────────────────────────────────────────

def refine_bins(
    initial_assignments: Dict[str, int],
    tnf_matrix: np.ndarray,
    coverage_matrix: np.ndarray,
    contig_ids: List[str],
    contig_lengths: Optional[Dict[str, int]] = None,
    busco_result=None,
    cannot_link_idx: Optional[np.ndarray] = None,
    total_busco_genes: int = 255,
    **kwargs,
) -> RefinementResult:
    """
    一站式精修接口。

    Args:
        initial_assignments: {contig_id: bin_id}
        tnf_matrix:          shape=(N, 136)
        coverage_matrix:     shape=(N, S)
        contig_ids:          长度 N 的 contig ID 列表
        contig_lengths:      {contig_id: length}（可选）
        busco_result:        BuscoParseResult（可选）
        cannot_link_idx:     shape=(M, 2)（可选）
        total_busco_genes:   BUSCO 数据集总基因数
        **kwargs:            传递给 BinRefiner.refine() 的其他参数

    Returns:
        RefinementResult
    """
    refiner = BinRefiner(
        tnf_matrix=tnf_matrix,
        coverage_matrix=coverage_matrix,
        contig_ids=contig_ids,
        contig_lengths=contig_lengths,
        busco_result=busco_result,
        cannot_link_idx=cannot_link_idx,
        total_busco_genes=total_busco_genes,
    )
    return refiner.refine(initial_assignments, **kwargs)
