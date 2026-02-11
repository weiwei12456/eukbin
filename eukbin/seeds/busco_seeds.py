"""
busco_seeds.py — BUSCO 锚点种子生成模块

利用 BUSCO（Benchmarking Universal Single-Copy Orthologs）结果生成：
  1. Cannot-link 约束：同一 BUSCO 基因出现在两个不同 contig → 来自不同物种
  2. Must-link 约束：同一 contig 上的多个 BUSCO 基因（平凡相同 bin）
  3. 锚点 contig：含有最多唯一 BUSCO 的 contig → 初始 bin seeds
  4. 物种数估计：基于 BUSCO 重复率推断样品中有多少个基因组

BUSCO full_table.tsv 格式（BUSCO v5+）：
  列：Busco id | Status | Sequence | Score | Length | OrthoDB url | Description
  Status 取值：Complete | Duplicated | Fragmented | Missing

核心约束逻辑：
  - Duplicated BUSCO → 出现在 contig A 和 contig B → cannot-link(A, B)
  - 同一 contig 上 Complete BUSCO ≥ 2 → must-link 自身（平凡，已在同 bin）
  - 跨 contig 的 must-link 需要覆盖度协方差支撑（在 bin_seeding 中处理）

使用示例：
  parser = BuscoParser("full_table.tsv")
  result = parser.parse()
  constraints = generate_constraints(result)
  seeds = find_bin_seeds(result, features, n_bins=5)
"""

import numpy as np
import logging
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, FrozenSet, List, Optional, Set, Tuple

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# 数据结构
# ──────────────────────────────────────────────────────────────

@dataclass
class BuscoHit:
    """单条 BUSCO 命中记录。"""
    busco_id: str       # BUSCO 基因 ID（如 "1at2759"）
    status: str         # Complete / Duplicated / Fragmented / Missing
    contig_id: str      # 所在 contig
    score: float        # BUSCO 比对得分
    length: int         # 预测的基因长度（bp）

    @property
    def is_complete(self) -> bool:
        return self.status == "Complete"

    @property
    def is_duplicated(self) -> bool:
        return self.status == "Duplicated"

    @property
    def is_fragmented(self) -> bool:
        return self.status == "Fragmented"


@dataclass
class ContigBuscoProfile:
    """单个 contig 的 BUSCO 命中汇总。"""
    contig_id: str
    complete_buscos: Set[str] = field(default_factory=set)    # Complete 命中的 BUSCO IDs
    duplicated_buscos: Set[str] = field(default_factory=set)  # Duplicated 命中的 BUSCO IDs
    fragmented_buscos: Set[str] = field(default_factory=set)  # Fragmented 命中的 BUSCO IDs
    scores: Dict[str, float] = field(default_factory=dict)    # busco_id → 最高得分
    gene_lengths: Dict[str, int] = field(default_factory=dict)  # busco_id → 基因长度

    @property
    def n_complete(self) -> int:
        return len(self.complete_buscos)

    @property
    def n_duplicated(self) -> int:
        return len(self.duplicated_buscos)

    @property
    def all_buscos(self) -> Set[str]:
        """所有命中的 BUSCO IDs（不含 Missing）。"""
        return self.complete_buscos | self.duplicated_buscos | self.fragmented_buscos

    @property
    def anchor_score(self) -> float:
        """
        锚点质量得分：用于选取 bin seed 的优先级。
        主要考虑 Complete 命中数量，次要考虑平均比对得分。
        """
        if not self.complete_buscos:
            return 0.0
        mean_score = np.mean([self.scores[b] for b in self.complete_buscos
                               if b in self.scores])
        return self.n_complete + mean_score / 10000.0


@dataclass
class BuscoParseResult:
    """BUSCO 文件解析结果。"""
    # 所有命中记录（含重复）
    hits: List[BuscoHit] = field(default_factory=list)

    # 按 busco_id 索引：busco_id → [contig_ids]（Complete/Duplicated）
    busco_to_contigs: Dict[str, List[str]] = field(default_factory=dict)

    # 按 contig_id 索引：contig_id → ContigBuscoProfile
    contig_profiles: Dict[str, ContigBuscoProfile] = field(default_factory=dict)

    # BUSCO 数据集总基因数（从文件头解析，若无则为 None）
    total_busco_genes: Optional[int] = None

    # 文件级汇总统计
    n_complete: int = 0      # Complete 状态的 BUSCO 数
    n_duplicated: int = 0    # Duplicated 状态的 BUSCO 数
    n_fragmented: int = 0    # Fragmented 状态的 BUSCO 数
    n_missing: int = 0       # Missing 状态的 BUSCO 数

    @property
    def n_contigs_with_busco(self) -> int:
        return len(self.contig_profiles)

    @property
    def duplication_rate(self) -> float:
        """BUSCO 重复率 = Duplicated / (Complete + Duplicated)"""
        total = self.n_complete + self.n_duplicated
        return self.n_duplicated / total if total > 0 else 0.0

    @property
    def completeness(self) -> float:
        """BUSCO 完整性 = (Complete + Duplicated) / 总基因数"""
        if self.total_busco_genes is None or self.total_busco_genes == 0:
            return 0.0
        return (self.n_complete + self.n_duplicated) / self.total_busco_genes


@dataclass
class BuscoConstraints:
    """从 BUSCO 结果生成的约束对。"""
    # Cannot-link 对：两个 contig 不能在同一 bin
    # 原因：它们含有同一 BUSCO 基因（= 来自不同物种）
    cannot_link: List[Tuple[str, str]] = field(default_factory=list)

    # Must-link 对：两个 contig 必须在同一 bin
    # 目前仅保留基于覆盖度协方差推断的跨-contig must-link（由外部生成）
    must_link: List[Tuple[str, str]] = field(default_factory=list)

    # 锚点 contig（按 anchor_score 降序）
    anchor_contigs: List[str] = field(default_factory=list)

    # 每个锚点 contig 对应的 BUSCO 标记集（用于 VAE 约束）
    anchor_buscos: Dict[str, Set[str]] = field(default_factory=dict)

    # cannot-link 来源说明（debug 用）
    cannot_link_reasons: Dict[Tuple[str, str], str] = field(default_factory=dict)

    @property
    def n_cannot_link(self) -> int:
        return len(self.cannot_link)

    @property
    def n_must_link(self) -> int:
        return len(self.must_link)

    @property
    def n_anchors(self) -> int:
        return len(self.anchor_contigs)

    def summary(self) -> str:
        return (
            f"BuscoConstraints: {self.n_cannot_link} cannot-link, "
            f"{self.n_must_link} must-link, {self.n_anchors} anchors"
        )


@dataclass
class BinSeed:
    """单个 bin 的初始种子信息。"""
    bin_id: int                      # Bin 编号（0-based）
    anchor_contig: str               # 代表 contig（含最多 BUSCO）
    busco_markers: Set[str]          # 该 bin 包含的 BUSCO 标记
    member_contigs: List[str]        # 确定属于此 bin 的 contig（初始阶段仅含 anchor）
    confidence: float                # 种子置信度 [0, 1]


# ──────────────────────────────────────────────────────────────
# BUSCO 文件解析
# ──────────────────────────────────────────────────────────────

class BuscoParser:
    """
    解析 BUSCO v5 full_table.tsv 文件。

    支持的格式：
      - BUSCO v5 输出（推荐）：7 列（含 OrthoDB url 和 Description）
      - BUSCO v4 输出：5 列（无 url 和 Description）
      - 注释行（# 开头）会被跳过或解析为元数据
    """

    VALID_STATUSES = {"Complete", "Duplicated", "Fragmented", "Missing"}

    def __init__(self, busco_file: str):
        self.busco_file = Path(busco_file)
        if not self.busco_file.exists():
            raise FileNotFoundError(f"BUSCO 文件不存在: {busco_file}")

    def parse(self) -> BuscoParseResult:
        """
        解析 BUSCO full_table.tsv 文件。

        Returns:
            BuscoParseResult 对象
        """
        result = BuscoParseResult()
        busco_to_contigs: Dict[str, List[str]] = defaultdict(list)
        contig_profiles: Dict[str, ContigBuscoProfile] = {}

        n_skipped = 0

        with open(self.busco_file, 'r') as f:
            for line in f:
                line = line.rstrip('\n')

                # 解析注释行中的元数据
                if line.startswith('#'):
                    self._parse_comment(line, result)
                    continue

                if not line.strip():
                    continue

                parts = line.split('\t')
                if len(parts) < 3:
                    n_skipped += 1
                    continue

                busco_id = parts[0].strip()
                status = parts[1].strip()

                if status not in self.VALID_STATUSES:
                    n_skipped += 1
                    continue

                # Missing 行没有 contig 信息
                if status == "Missing":
                    result.n_missing += 1
                    continue

                if len(parts) < 5:
                    n_skipped += 1
                    continue

                contig_id = parts[2].strip()
                try:
                    score = float(parts[3])
                    length = int(parts[4])
                except (ValueError, IndexError):
                    n_skipped += 1
                    continue

                # 创建命中记录
                hit = BuscoHit(
                    busco_id=busco_id,
                    status=status,
                    contig_id=contig_id,
                    score=score,
                    length=length,
                )
                result.hits.append(hit)

                # 更新统计计数
                if status == "Complete":
                    result.n_complete += 1
                elif status == "Duplicated":
                    result.n_duplicated += 1
                elif status == "Fragmented":
                    result.n_fragmented += 1

                # 更新 busco_to_contigs（仅 Complete/Duplicated 参与约束生成）
                if status in ("Complete", "Duplicated"):
                    busco_to_contigs[busco_id].append(contig_id)

                # 更新 contig_profiles
                if contig_id not in contig_profiles:
                    contig_profiles[contig_id] = ContigBuscoProfile(contig_id=contig_id)

                profile = contig_profiles[contig_id]
                if status == "Complete":
                    profile.complete_buscos.add(busco_id)
                elif status == "Duplicated":
                    profile.duplicated_buscos.add(busco_id)
                elif status == "Fragmented":
                    profile.fragmented_buscos.add(busco_id)

                # 保留最高得分
                if busco_id not in profile.scores or score > profile.scores[busco_id]:
                    profile.scores[busco_id] = score
                    profile.gene_lengths[busco_id] = length

        result.busco_to_contigs = dict(busco_to_contigs)
        result.contig_profiles = contig_profiles

        logger.info(
            f"BUSCO 解析完成：{len(result.hits)} 条命中，"
            f"Complete={result.n_complete}, Duplicated={result.n_duplicated}, "
            f"Fragmented={result.n_fragmented}, Missing={result.n_missing}，"
            f"涉及 {result.n_contigs_with_busco} 个 contig"
        )
        if n_skipped > 0:
            logger.warning(f"跳过 {n_skipped} 行（格式错误或无效）")

        return result

    @staticmethod
    def _parse_comment(line: str, result: BuscoParseResult):
        """从注释行提取元数据（如数据集总基因数）。"""
        # 例："# Total number of contigs: 5"
        # 或 BUSCO v5 的 "# number_of_genes\t4085"
        line_lower = line.lower()
        if "total" in line_lower and ("busco" in line_lower or "gene" in line_lower):
            # 尝试提取数字
            import re
            nums = re.findall(r'\d+', line)
            if nums:
                # 取最后一个数字（通常是基因数）
                result.total_busco_genes = int(nums[-1])


# ──────────────────────────────────────────────────────────────
# 约束生成
# ──────────────────────────────────────────────────────────────

def generate_constraints(
    busco_result: BuscoParseResult,
    max_cannot_link_per_busco: int = 100,
    min_anchor_buscos: int = 3,
) -> BuscoConstraints:
    """
    从 BUSCO 解析结果生成 must-link / cannot-link 约束。

    Cannot-link 生成规则：
      对每个 Duplicated BUSCO（出现在多个 contig 上），
      在这些 contig 之间生成两两 cannot-link。
      这表明这些 contig 来自不同物种（或不同个体）。

    锚点生成规则：
      选取 Complete BUSCO 数量最多的 contig，
      其 BUSCO 标记作为该 bin 的"DNA 指纹"。

    Args:
        busco_result:              BuscoParseResult 对象
        max_cannot_link_per_busco: 每个 BUSCO 最多生成多少 cannot-link 对
                                   （防止超高重复度数据爆炸）
        min_anchor_buscos:         锚点 contig 至少需要多少个 Complete BUSCO

    Returns:
        BuscoConstraints 对象
    """
    constraints = BuscoConstraints()
    cannot_link_set: Set[FrozenSet[str]] = set()  # 去重

    # ── 1. 生成 Cannot-link ──────────────────────────
    n_multi_copy = 0
    for busco_id, contigs in busco_result.busco_to_contigs.items():
        # 去重：同一 contig 可能重复出现（Duplicated 条目会有多行）
        unique_contigs = list(dict.fromkeys(contigs))  # 保序去重
        if len(unique_contigs) < 2:
            continue

        n_multi_copy += 1

        # 两两生成 cannot-link（对数量做限制）
        pairs_for_this_busco = 0
        for i in range(len(unique_contigs)):
            for j in range(i + 1, len(unique_contigs)):
                if pairs_for_this_busco >= max_cannot_link_per_busco:
                    break
                a, b = unique_contigs[i], unique_contigs[j]
                pair = frozenset([a, b])
                if pair not in cannot_link_set:
                    cannot_link_set.add(pair)
                    pair_tuple = (a, b)
                    constraints.cannot_link.append(pair_tuple)
                    constraints.cannot_link_reasons[pair_tuple] = (
                        f"shared duplicated BUSCO: {busco_id}"
                    )
                pairs_for_this_busco += 1

    logger.info(
        f"Cannot-link 约束：{len(constraints.cannot_link)} 对，"
        f"来自 {n_multi_copy} 个多拷贝 BUSCO 基因"
    )

    # ── 2. 选取锚点 contig ─────────────────────────
    # 按 anchor_score 降序排列，要求至少有 min_anchor_buscos 个 Complete BUSCO
    anchor_candidates = [
        (profile.anchor_score, cid, profile)
        for cid, profile in busco_result.contig_profiles.items()
        if profile.n_complete >= min_anchor_buscos
    ]
    anchor_candidates.sort(reverse=True, key=lambda x: x[0])

    for _, cid, profile in anchor_candidates:
        constraints.anchor_contigs.append(cid)
        constraints.anchor_buscos[cid] = set(profile.complete_buscos)

    logger.info(
        f"锚点 contig：{constraints.n_anchors} 个"
        f"（要求 Complete BUSCO ≥ {min_anchor_buscos}）"
    )

    return constraints


# ──────────────────────────────────────────────────────────────
# 物种数估计
# ──────────────────────────────────────────────────────────────

def estimate_genome_count(
    busco_result: BuscoParseResult,
    coverage_matrix: Optional[np.ndarray] = None,
    contig_ids: Optional[List[str]] = None,
) -> Dict[str, object]:
    """
    估计样品中的真核基因组数量。

    方法 1（仅 BUSCO）：
      - 找出所有"多拷贝"BUSCO 基因（Duplicated）
      - 构建 contig 冲突图：有 cannot-link 边的 contig 不能同属一个基因组
      - 用贪心图着色估计最少需要多少个"颜色"（= 基因组数）

    方法 2（BUSCO + 覆盖度）：
      - 对有 BUSCO 的 contig 做覆盖度层次聚类
      - 聚类数 = 基因组数估计

    Args:
        busco_result:    BuscoParseResult
        coverage_matrix: shape=(N_contigs, N_samples) 的覆盖度矩阵（可选）
        contig_ids:      对应 coverage_matrix 行的 contig ID 列表（可选）

    Returns:
        dict with keys:
          n_genomes_busco:      基于 BUSCO 冲突图的估计
          n_genomes_coverage:   基于覆盖度聚类的估计（如有覆盖度数据）
          n_genomes_combined:   综合估计（两种方法的中位数）
          conflict_graph_info:  冲突图统计
          busco_anchor_count:   有 BUSCO 的 contig 数量
    """
    # ── 方法 1：BUSCO 冲突图着色 ──────────────────────
    conflicts = _build_conflict_graph(busco_result)
    n_genomes_busco = _greedy_graph_coloring(conflicts)

    result = {
        "n_genomes_busco": n_genomes_busco,
        "n_genomes_coverage": None,
        "n_genomes_combined": n_genomes_busco,
        "conflict_graph_info": {
            "n_nodes": len(conflicts),
            "n_edges": sum(len(v) for v in conflicts.values()) // 2,
        },
        "busco_anchor_count": busco_result.n_contigs_with_busco,
        "duplication_rate": busco_result.duplication_rate,
    }

    # ── 方法 2：覆盖度聚类（可选）────────────────────
    if coverage_matrix is not None and contig_ids is not None:
        n_genomes_cov = _estimate_from_coverage(
            busco_result, coverage_matrix, contig_ids
        )
        result["n_genomes_coverage"] = n_genomes_cov
        # 综合估计：取两种方法的最大值（保守估计，避免欠分箱）
        result["n_genomes_combined"] = max(n_genomes_busco, n_genomes_cov)

    logger.info(
        f"基因组数估计：BUSCO图着色={n_genomes_busco}, "
        f"覆盖度聚类={result['n_genomes_coverage']}, "
        f"综合={result['n_genomes_combined']}"
    )
    return result


def _build_conflict_graph(
    busco_result: BuscoParseResult,
) -> Dict[str, Set[str]]:
    """
    构建 contig 冲突图（邻接表）。
    两个 contig 有相同的 BUSCO 标记 → 之间有冲突边。
    """
    graph: Dict[str, Set[str]] = defaultdict(set)

    for busco_id, contigs in busco_result.busco_to_contigs.items():
        unique_contigs = list(dict.fromkeys(contigs))
        if len(unique_contigs) < 2:
            continue
        for i in range(len(unique_contigs)):
            for j in range(i + 1, len(unique_contigs)):
                a, b = unique_contigs[i], unique_contigs[j]
                graph[a].add(b)
                graph[b].add(a)

    return dict(graph)


def _greedy_graph_coloring(graph: Dict[str, Set[str]]) -> int:
    """
    贪心图着色，返回需要的颜色数（= 估计基因组数下界）。

    按度数降序排列节点（度数大的先着色），
    贪心分配最小可用颜色。
    """
    if not graph:
        return 1  # 无冲突，视为单个基因组

    nodes = sorted(graph.keys(), key=lambda n: len(graph.get(n, [])), reverse=True)
    colors: Dict[str, int] = {}
    max_color = 0

    for node in nodes:
        neighbor_colors = {colors[nb] for nb in graph.get(node, []) if nb in colors}
        # 找最小可用颜色
        c = 0
        while c in neighbor_colors:
            c += 1
        colors[node] = c
        if c > max_color:
            max_color = c

    return max_color + 1  # 颜色数 = 最大颜色编号 + 1


def _estimate_from_coverage(
    busco_result: BuscoParseResult,
    coverage_matrix: np.ndarray,
    contig_ids: List[str],
    n_max_clusters: int = 20,
) -> int:
    """
    使用覆盖度层次聚类估计基因组数。

    仅对含 BUSCO 的 contig 做聚类，
    使用 Ward 链接 + 轮廓系数选择最优 k。
    """
    try:
        from scipy.cluster.hierarchy import linkage, fcluster
        from scipy.spatial.distance import pdist
    except ImportError:
        logger.warning("scipy 未安装，跳过覆盖度聚类估计")
        return busco_result.duplication_rate + 1

    # 找出有 BUSCO 命中的 contig 的覆盖度行
    busco_contigs = set(busco_result.contig_profiles.keys())
    id_to_idx = {cid: i for i, cid in enumerate(contig_ids)}

    selected_indices = [
        id_to_idx[cid]
        for cid in busco_contigs
        if cid in id_to_idx
    ]

    if len(selected_indices) < 4:
        logger.debug("有 BUSCO 的 contig 太少（<4），跳过覆盖度聚类")
        return 1

    X = coverage_matrix[selected_indices].astype(np.float64)

    # 对数变换避免量级差异
    X = np.log1p(X)

    # 标准化各样本
    std = X.std(axis=0)
    std[std == 0] = 1
    X = (X - X.mean(axis=0)) / std

    # 层次聚类 + 轮廓系数选 k
    try:
        from sklearn.metrics import silhouette_score
        from scipy.cluster.hierarchy import linkage, fcluster

        Z = linkage(X, method='ward')
        best_k = 2
        best_score = -1.0
        max_k = min(n_max_clusters, len(selected_indices) - 1)

        for k in range(2, max_k + 1):
            labels = fcluster(Z, k, criterion='maxclust')
            if len(set(labels)) < 2:
                continue
            score = silhouette_score(X, labels)
            if score > best_score:
                best_score = score
                best_k = k

        return best_k

    except Exception as e:
        logger.debug(f"覆盖度聚类失败: {e}")
        return 1


# ──────────────────────────────────────────────────────────────
# Bin Seed 生成
# ──────────────────────────────────────────────────────────────

def find_bin_seeds(
    busco_result: BuscoParseResult,
    n_bins: Optional[int] = None,
    coverage_matrix: Optional[np.ndarray] = None,
    contig_ids: Optional[List[str]] = None,
    contig_lengths: Optional[Dict[str, int]] = None,
    min_anchor_buscos: int = 2,
) -> List[BinSeed]:
    """
    使用贪心 Set Cover 算法找到各 bin 的初始种子 contig。

    算法：
      1. 对所有有 BUSCO 命中的 contig 按 anchor_score 降序排列
      2. 选得分最高的 contig 作为 seed_0，标记其所有 BUSCO 为"已覆盖"
      3. 从剩余 contig 中找到与 seed_0 有 cannot-link 关系（含相同 BUSCO）
         的 contig，作为候选 seed_1
      4. 重复直到找到 n_bins 个种子或无法找到更多非冲突种子

    This implements a greedy approach similar to BUSCO-guided
    bin initialization in existing binning tools.

    Args:
        busco_result:     BuscoParseResult 对象
        n_bins:           目标 bin 数（若 None，由 BUSCO 重复率自动推断）
        coverage_matrix:  可选，用于辅助种子选择
        contig_ids:       对应 coverage_matrix 的 contig ID 列表
        contig_lengths:   可选，{contig_id: length}，优先选长 contig
        min_anchor_buscos: 种子 contig 至少需要的 BUSCO 数

    Returns:
        seeds: List[BinSeed]，按置信度降序排列
    """
    if n_bins is None:
        # 自动估计基因组数
        est = estimate_genome_count(busco_result, coverage_matrix, contig_ids)
        n_bins = est["n_genomes_combined"]
        logger.info(f"自动推断 bin 数: {n_bins}")

    # 候选 anchor contig（按 anchor_score 降序）
    candidates = [
        profile
        for profile in busco_result.contig_profiles.values()
        if profile.n_complete >= min_anchor_buscos
    ]
    candidates.sort(key=lambda p: _compute_seed_priority(
        p, contig_lengths), reverse=True)

    if not candidates:
        logger.warning("没有满足条件的锚点 contig，返回空 seeds")
        return []

    seeds: List[BinSeed] = []
    covered_buscos: Set[str] = set()      # 已被某个 seed 覆盖的 BUSCO IDs
    used_contigs: Set[str] = set()        # 已被选为 seed 的 contig

    # 构建 cannot-link 图（快速查找）
    conflict_graph = _build_conflict_graph(busco_result)

    for candidate in candidates:
        if len(seeds) >= n_bins:
            break

        cid = candidate.contig_id

        if cid in used_contigs:
            continue

        # 检查是否与已有 seed 存在冲突（cannot-link）
        # 若存在冲突 → 说明这是不同物种的代表，可以作为新 seed
        # 若无冲突但 BUSCO 已被覆盖 → 可能是同一物种的另一 contig，跳过
        has_conflict_with_existing = any(
            cid in conflict_graph.get(seed.anchor_contig, set())
            for seed in seeds
        )

        if seeds and not has_conflict_with_existing:
            # 检查是否有新的 BUSCO 信息（该 contig 的 BUSCO 尚未被覆盖）
            new_buscos = candidate.complete_buscos - covered_buscos
            if len(new_buscos) < min_anchor_buscos:
                continue  # 与已有 seed 同物种且无新信息

        # 计算置信度：覆盖的唯一 BUSCO 比例
        unique_buscos = candidate.complete_buscos - covered_buscos
        if seeds:  # 第一个种子不需要 unique BUSCOs
            if len(unique_buscos) < min_anchor_buscos:
                continue

        # 确定置信度
        total_buscos_so_far = sum(
            len(s.busco_markers) for s in seeds
        ) + len(candidate.complete_buscos)

        confidence = min(1.0, candidate.n_complete / max(10.0, total_buscos_so_far))

        seed = BinSeed(
            bin_id=len(seeds),
            anchor_contig=cid,
            busco_markers=set(candidate.complete_buscos),
            member_contigs=[cid],
            confidence=confidence,
        )
        seeds.append(seed)
        covered_buscos.update(candidate.complete_buscos)
        used_contigs.add(cid)

        logger.debug(
            f"Bin seed {seed.bin_id}: contig={cid}, "
            f"n_busco={candidate.n_complete}, confidence={confidence:.2f}"
        )

    logger.info(
        f"找到 {len(seeds)} 个 bin seeds（目标 {n_bins}），"
        f"覆盖 {len(covered_buscos)} 个 BUSCO 标记"
    )
    return seeds


def _compute_seed_priority(
    profile: ContigBuscoProfile,
    contig_lengths: Optional[Dict[str, int]] = None,
) -> float:
    """
    计算种子候选的优先级分数。

    优先级 = anchor_score（主要）+ log(length) * 0.1（次要）
    """
    score = profile.anchor_score
    if contig_lengths and profile.contig_id in contig_lengths:
        length = contig_lengths[profile.contig_id]
        score += np.log10(max(length, 1)) * 0.1
    return score


# ──────────────────────────────────────────────────────────────
# 约束矩阵构建（供 VAE 使用）
# ──────────────────────────────────────────────────────────────

def build_constraint_matrices(
    constraints: BuscoConstraints,
    contig_ids: List[str],
) -> Tuple[np.ndarray, np.ndarray]:
    """
    将约束对转换为稀疏索引矩阵（供 VAE 损失函数使用）。

    Args:
        constraints: BuscoConstraints 对象
        contig_ids:  特征矩阵中对应的 contig ID 列表

    Returns:
        cannot_link_idx: shape=(M, 2)，每行为一对 cannot-link contig 的行索引
        must_link_idx:   shape=(K, 2)，每行为一对 must-link contig 的行索引
    """
    id_to_idx = {cid: i for i, cid in enumerate(contig_ids)}

    def _pairs_to_indices(pairs: List[Tuple[str, str]]) -> np.ndarray:
        indices = []
        for a, b in pairs:
            if a in id_to_idx and b in id_to_idx:
                indices.append([id_to_idx[a], id_to_idx[b]])
        if not indices:
            return np.zeros((0, 2), dtype=np.int64)
        return np.array(indices, dtype=np.int64)

    cannot_link_idx = _pairs_to_indices(constraints.cannot_link)
    must_link_idx = _pairs_to_indices(constraints.must_link)

    logger.info(
        f"约束矩阵：cannot-link={cannot_link_idx.shape[0]} 对，"
        f"must-link={must_link_idx.shape[0]} 对"
    )
    return cannot_link_idx, must_link_idx


# ──────────────────────────────────────────────────────────────
# 便捷接口
# ──────────────────────────────────────────────────────────────

def process_busco(
    busco_file: str,
    contig_ids: Optional[List[str]] = None,
    coverage_matrix: Optional[np.ndarray] = None,
    contig_lengths: Optional[Dict[str, int]] = None,
    n_bins: Optional[int] = None,
    min_anchor_buscos: int = 3,
) -> Tuple[BuscoParseResult, BuscoConstraints, List[BinSeed]]:
    """
    一站式 BUSCO 处理接口。

    Args:
        busco_file:       BUSCO full_table.tsv 文件路径
        contig_ids:       特征矩阵的 contig ID 列表（可选）
        coverage_matrix:  覆盖度矩阵（可选）
        contig_lengths:   {contig_id: length}（可选）
        n_bins:           目标 bin 数（None = 自动估计）
        min_anchor_buscos: 锚点最少 BUSCO 数

    Returns:
        (parse_result, constraints, bin_seeds)
    """
    parser = BuscoParser(busco_file)
    parse_result = parser.parse()

    constraints = generate_constraints(
        parse_result,
        min_anchor_buscos=min_anchor_buscos,
    )

    seeds = find_bin_seeds(
        parse_result,
        n_bins=n_bins,
        coverage_matrix=coverage_matrix,
        contig_ids=contig_ids,
        contig_lengths=contig_lengths,
        min_anchor_buscos=min_anchor_buscos,
    )

    return parse_result, constraints, seeds
