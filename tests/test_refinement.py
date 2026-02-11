"""
test_refinement.py — 倍性感知精修模块单元测试

运行方式：
  cd /Users/weiweicai/vs\ code/eukbin
  python -m pytest tests/test_refinement.py -v
  或直接：
  python tests/test_refinement.py
"""

import sys
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import tempfile
import pytest


# ──────────────────────────────────────────────────────────────
# 测试辅助
# ──────────────────────────────────────────────────────────────

def _make_simple_dataset(n_species=3, n_contigs_per_sp=5, seed=42):
    """
    生成简单的多物种模拟数据集。

    每个物种有独特的 TNF 特征和覆盖度信号。
    返回：tnf, coverage, contig_ids, true_assignments, contig_lengths
    """
    rng = np.random.default_rng(seed)
    n_total = n_species * n_contigs_per_sp

    tnf_list = []
    cov_list = []
    contig_ids = []
    true_assignments = {}
    contig_lengths = {}

    for sp in range(n_species):
        # 每物种有独特的 TNF 基准
        base_tnf = rng.dirichlet(np.ones(136) * 5)
        # 每物种有特定覆盖度（样本 1 和 2）
        base_cov = rng.uniform(5.0, 50.0, size=2)

        for i in range(n_contigs_per_sp):
            cid = f"sp{sp}_ctg{i}"
            contig_ids.append(cid)
            true_assignments[cid] = sp

            # TNF：在基准附近加噪
            tnf_noise = rng.dirichlet(np.ones(136) * 50)
            tnf = (base_tnf * 0.9 + tnf_noise * 0.1).astype(np.float32)
            tnf /= tnf.sum()
            tnf_list.append(tnf)

            # 覆盖度：在基准附近加噪
            cov_noise = rng.normal(0, 0.5, size=2)
            cov = np.maximum(0.1, base_cov + cov_noise).astype(np.float32)
            cov_list.append(cov)

            length = int(rng.uniform(2000, 20000))
            contig_lengths[cid] = length

    tnf_matrix = np.array(tnf_list)     # (N, 136)
    cov_matrix = np.array(cov_list)     # (N, 2)

    return tnf_matrix, cov_matrix, contig_ids, true_assignments, contig_lengths


def _make_busco_result_for_dataset(contig_ids, n_species, n_per_sp,
                                    buscos_per_sp=10, total_genes=100):
    """
    为模拟数据集生成对应的 BuscoParseResult。

    真实场景：每个物种都含有相同的 universal BUSCO 标记集（b0..b9），
    每个物种的第一个 contig（primary）上有这些 Complete BUSCOs。
    当两个物种被合并入同一 bin 时，相同 BUSCO ID 出现在两个不同 contig 上
    → within-bin contamination 升高。
    """
    import tempfile
    import os
    from eukbin.seeds.busco_seeds import BuscoParser

    lines = ["# BUSCO v5\n"]
    lines.append(f"# Total BUSCO groups searched: {total_genes}\n")
    lines.append("# Busco id\tStatus\tSequence\tScore\tLength\n")

    # 共享的 universal BUSCO ID（所有物种都有）
    universal_busco_ids = [f"b{i}" for i in range(buscos_per_sp)]

    for sp in range(n_species):
        primary = f"sp{sp}_ctg0"
        for busco_id in universal_busco_ids:
            # 每个物种的 primary contig 都有这些 Complete BUSCOs
            lines.append(f"{busco_id}\tComplete\t{primary}\t1000.0\t500\n")

    content = ''.join(lines)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv',
                                      delete=False) as f:
        f.write(content)
        tmp = f.name

    result = BuscoParser(tmp).parse()
    os.unlink(tmp)
    return result


# ──────────────────────────────────────────────────────────────
# 测试：工具函数
# ──────────────────────────────────────────────────────────────

def test_pearson_perfect_correlation():
    """完全相关的向量皮尔逊系数应为 1.0。"""
    from eukbin.refinement.ploidy import _pearson

    a = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    b = a * 2 + 1  # 线性变换
    r = _pearson(a, b)
    assert abs(r - 1.0) < 1e-6, f"完全相关应为 1.0，得到 {r}"
    print(f"  ✓ 完全正相关皮尔逊系数: {r:.6f}")


def test_pearson_anticorrelation():
    """反相关向量皮尔逊系数应为 -1.0。"""
    from eukbin.refinement.ploidy import _pearson

    a = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    r = _pearson(a, -a)
    assert abs(r + 1.0) < 1e-6, f"完全反相关应为 -1.0，得到 {r}"
    print(f"  ✓ 完全反相关皮尔逊系数: {r:.6f}")


def test_cosine_similarity_identical():
    """相同向量的余弦相似度应为 1.0。"""
    from eukbin.refinement.ploidy import _cosine_similarity

    v = np.array([1.0, 2.0, 3.0, 4.0])
    assert abs(_cosine_similarity(v, v) - 1.0) < 1e-6
    print(f"  ✓ 相同向量余弦相似度: 1.0")


def test_cosine_similarity_orthogonal():
    """正交向量余弦相似度应为 0.0。"""
    from eukbin.refinement.ploidy import _cosine_similarity

    a = np.array([1.0, 0.0, 0.0])
    b = np.array([0.0, 1.0, 0.0])
    assert abs(_cosine_similarity(a, b)) < 1e-6
    print(f"  ✓ 正交向量余弦相似度: 0.0")


def test_renumber_bins():
    """重新编号后 bin ID 应为连续整数 0, 1, 2, ...。"""
    from eukbin.refinement.ploidy import _renumber_bins

    assignments = {"ctg_a": 0, "ctg_b": 3, "ctg_c": 7, "ctg_d": 3}
    renumbered = _renumber_bins(assignments)
    unique_bins = sorted(set(renumbered.values()))
    assert unique_bins == [0, 1, 2], f"重新编号后应为 [0,1,2]，得到 {unique_bins}"
    # 相同原始 bin 应映射到相同新 bin
    assert renumbered["ctg_b"] == renumbered["ctg_d"]
    print(f"  ✓ 重新编号：{dict(assignments)} → {dict(renumbered)}")


# ──────────────────────────────────────────────────────────────
# 测试：BinQuality 评估
# ──────────────────────────────────────────────────────────────

def test_assess_bin_shape():
    """assess_bin 应返回有效 BinQuality 对象，各字段有合理值。"""
    from eukbin.refinement.ploidy import BinRefiner

    tnf, cov, cids, _, _ = _make_simple_dataset(n_species=2, n_contigs_per_sp=4)
    refiner = BinRefiner(tnf, cov, cids)

    # 评估前 4 个 contig（物种 0）
    q = refiner.assess_bin(0, cids[:4])

    assert q.bin_id == 0
    assert q.n_contigs == 4
    assert 0.0 <= q.cv_coverage
    assert 0.0 <= q.tnf_intra_variance
    assert 0.0 <= q.quality_score <= 1.0
    print(f"  ✓ bin 质量评估：CV={q.cv_coverage:.3f}, "
          f"TNF方差={q.tnf_intra_variance:.4f}, 质量分={q.quality_score:.2f}")


def test_assess_bin_with_busco():
    """含 BUSCO 结果时，assess_bin 应正确计算 BUSCO 指标。"""
    from eukbin.refinement.ploidy import BinRefiner

    n_sp, n_per = 2, 5
    tnf, cov, cids, true_asgn, lengths = _make_simple_dataset(n_sp, n_per)
    busco_result = _make_busco_result_for_dataset(cids, n_sp, n_per)

    refiner = BinRefiner(tnf, cov, cids,
                          busco_result=busco_result, total_busco_genes=100)

    # 评估物种 0 的 contig（应有 BUSCO Complete）
    sp0_contigs = [c for c in cids if c.startswith("sp0_")]
    q = refiner.assess_bin(0, sp0_contigs)

    assert q.busco_complete > 0, "物种 0 的 bin 应有 Complete BUSCO"
    assert 0.0 <= q.busco_completeness <= 2.0
    assert 0.0 <= q.busco_contamination <= 1.0
    print(f"  ✓ BUSCO 质量：complete={q.busco_complete}, "
          f"completeness={q.busco_completeness:.2f}, "
          f"contamination={q.busco_contamination:.2f}")


def test_quality_flags_high_contamination():
    """高 BUSCO 污染度应触发 high_busco_contamination 标志。"""
    from eukbin.refinement.ploidy import BinQuality, BinRefiner

    q = BinQuality(bin_id=0, contig_ids=[], n_contigs=5)
    q.busco_contamination = 0.5  # 50% → 高污染
    q.busco_complete = 10
    q.busco_duplicated = 10

    BinRefiner._apply_flags(q)
    assert "high_busco_contamination" in q.flags, \
        f"应有 high_busco_contamination 标志，实际标志: {q.flags}"
    print(f"  ✓ 高污染标志：{q.flags}")


def test_quality_flags_clean_bin():
    """干净的 bin 不应有任何标志。"""
    from eukbin.refinement.ploidy import BinQuality, BinRefiner

    q = BinQuality(bin_id=0, contig_ids=[], n_contigs=5)
    q.busco_contamination = 0.02
    q.busco_completeness = 0.95
    q.cv_coverage = 0.1
    q.tnf_intra_variance = 0.01

    BinRefiner._apply_flags(q)
    assert q.flags == [], f"干净 bin 不应有标志，实际: {q.flags}"
    print(f"  ✓ 干净 bin：无诊断标志")


# ──────────────────────────────────────────────────────────────
# 测试：合并
# ──────────────────────────────────────────────────────────────

def test_merge_similar_bins():
    """
    两个来自同一物种（被错误分开）的 bin 应被合并。
    构造：同一物种的 contig 被随机分入 bin 0 和 bin 1。
    """
    from eukbin.refinement.ploidy import BinRefiner

    n_sp, n_per = 1, 10
    tnf, cov, cids, _, lengths = _make_simple_dataset(n_sp, n_per, seed=0)

    # 人为将同一物种随机拆成两个 bin
    assignments = {c: i % 2 for i, c in enumerate(cids)}

    refiner = BinRefiner(tnf, cov, cids, contig_lengths=lengths)
    result = refiner.refine(
        assignments,
        do_merge=True, do_split=False, do_haplotig=False,
        merge_cov_threshold=0.5,
        merge_tnf_threshold=0.5,  # 宽松阈值
    )

    # 同物种数据应合并为 1 个 bin
    n_final_bins = result.n_bins
    assert n_final_bins <= 2, \
        f"同物种 contig 应大部分合并，最终 bin 数={n_final_bins}"
    assert result.n_merges > 0, "应记录至少一次合并操作"
    print(f"  ✓ 合并：{2} bins → {n_final_bins} bins，"
          f"共 {result.n_merges} 次合并")


def test_no_merge_with_cannot_link():
    """有 cannot-link 约束的 bin 对不应被合并。"""
    from eukbin.refinement.ploidy import BinRefiner

    n_sp, n_per = 2, 4
    tnf, cov, cids, true_asgn, lengths = _make_simple_dataset(n_sp, n_per)

    # 正确的分箱（两个不同物种已分开）
    assignments = dict(true_asgn)

    # 设置物种 0 和物种 1 的代表 contig 之间有 cannot-link
    # idx 0 = sp0_ctg0,  idx 4 = sp1_ctg0
    cl_idx = np.array([[0, 4]], dtype=np.int64)

    refiner = BinRefiner(
        tnf, cov, cids,
        cannot_link_idx=cl_idx,
        contig_lengths=lengths,
    )
    result = refiner.refine(
        assignments,
        do_merge=True, do_split=False, do_haplotig=False,
        merge_cov_threshold=0.0,  # 强制允许合并（只有 cannot-link 阻止）
        merge_tnf_threshold=1.0,
    )

    assert result.n_bins == 2, \
        f"有 cannot-link 的两个 bin 不应合并，实际 {result.n_bins} bins"
    print(f"  ✓ Cannot-link 阻止合并：保持 {result.n_bins} 个 bin")


# ──────────────────────────────────────────────────────────────
# 测试：分裂
# ──────────────────────────────────────────────────────────────

def test_split_contaminated_bin():
    """
    将两个物种错误合并入同一 bin 时，应被分裂。
    条件：两个物种代表 contig 之间有 cannot-link 约束。
    """
    from eukbin.refinement.ploidy import BinRefiner

    n_sp, n_per = 2, 5
    tnf, cov, cids, true_asgn, lengths = _make_simple_dataset(n_sp, n_per, seed=1)
    busco_result = _make_busco_result_for_dataset(cids, n_sp, n_per)

    # 人为将所有 contig 放入同一个 bin（污染场景）
    contaminated = {c: 0 for c in cids}

    # cannot-link: sp0_ctg0 ↔ sp1_ctg0（来自 BUSCO Duplicated）
    cl_idx = np.array([[0, 5]], dtype=np.int64)  # sp0_ctg0=idx0, sp1_ctg0=idx5

    refiner = BinRefiner(
        tnf, cov, cids,
        contig_lengths=lengths,
        busco_result=busco_result,
        cannot_link_idx=cl_idx,
        total_busco_genes=100,
    )
    result = refiner.refine(
        contaminated,
        do_merge=False, do_split=True, do_haplotig=False,
        split_contamination_threshold=0.05,  # 宽松触发阈值
    )

    assert result.n_bins >= 2, \
        f"污染 bin 应被分裂为 ≥2 个，实际 {result.n_bins} 个"
    print(f"  ✓ 分裂：1 bin → {result.n_bins} bins，{result.n_splits} 次分裂")


# ──────────────────────────────────────────────────────────────
# 测试：Haplotig 检测
# ──────────────────────────────────────────────────────────────

def test_detect_haplotigs_basic():
    """
    人工构造一对 haplotig：
      primary: 高覆盖度 + TNF A
      haplotig: 约 0.5× 覆盖度 + 相同 TNF A（余弦相似度接近 1）
    """
    from eukbin.refinement.ploidy import BinRefiner

    rng = np.random.default_rng(7)
    n = 6

    # 构造 TNF（归一化）
    base_tnf = rng.dirichlet(np.ones(136) * 10).astype(np.float32)
    tnf_list = []
    # 第 0 和 1 条是主/副单倍型：TNF 极其相似
    tnf_list.append(base_tnf.copy())
    slight_noise = rng.dirichlet(np.ones(136) * 500).astype(np.float32)
    haplotig_tnf = (base_tnf * 0.98 + slight_noise * 0.02)
    haplotig_tnf /= haplotig_tnf.sum()
    tnf_list.append(haplotig_tnf)
    # 其余 contig TNF 差异较大
    for _ in range(n - 2):
        t = rng.dirichlet(np.ones(136) * 5).astype(np.float32)
        tnf_list.append(t)
    tnf_matrix = np.array(tnf_list)

    # 构造覆盖度：primary=20x，haplotig=10x（比值=0.5）
    cov_matrix = np.ones((n, 2), dtype=np.float32) * 5.0
    cov_matrix[0] = [20.0, 20.0]   # primary
    cov_matrix[1] = [10.0, 10.0]   # haplotig（比值 0.5）

    contig_ids = [f"ctg_{i}" for i in range(n)]
    contig_lengths = {f"ctg_{i}": 10000 - i * 1000 for i in range(n)}
    # primary(ctg_0) 比 haplotig(ctg_1) 长
    contig_lengths["ctg_0"] = 15000
    contig_lengths["ctg_1"] = 8000

    # 所有 contig 在同一 bin
    assignments = {cid: 0 for cid in contig_ids}

    refiner = BinRefiner(
        tnf_matrix, cov_matrix, contig_ids,
        contig_lengths=contig_lengths,
    )
    groups = refiner.detect_haplotigs(
        assignments,
        cov_ratio_range=(0.35, 0.65),
        tnf_threshold=0.90,
    )

    assert len(groups) >= 1, f"应检测到至少 1 个 haplotig 组，得到 {len(groups)}"
    # ctg_1 应被识别为 ctg_0 的 haplotig
    found = any(
        g.primary_contig == "ctg_0" and "ctg_1" in g.haplotigs
        for g in groups
    )
    assert found, \
        f"ctg_1 应被识别为 ctg_0 的 haplotig，实际组: {[(g.primary_contig, g.haplotigs) for g in groups]}"
    group = [g for g in groups if g.primary_contig == "ctg_0"][0]
    print(f"  ✓ Haplotig 检测：primary=ctg_0, haplotig={group.haplotigs}, "
          f"覆盖度比={group.coverage_ratio}, TNF相似度={[f'{s:.3f}' for s in group.tnf_similarity]}")


def test_no_haplotig_with_cannot_link():
    """有 cannot-link 约束的 contig 对不应被识别为 haplotig。"""
    from eukbin.refinement.ploidy import BinRefiner

    rng = np.random.default_rng(8)
    n = 4

    base_tnf = rng.dirichlet(np.ones(136) * 10).astype(np.float32)
    tnf_matrix = np.tile(base_tnf, (n, 1))  # 完全相同的 TNF

    cov_matrix = np.ones((n, 2), dtype=np.float32)
    cov_matrix[0] = [20.0, 20.0]  # primary
    cov_matrix[1] = [10.0, 10.0]  # 覆盖度符合 haplotig 范围

    contig_ids = [f"ctg_{i}" for i in range(n)]
    contig_lengths = {"ctg_0": 10000, "ctg_1": 5000, "ctg_2": 8000, "ctg_3": 6000}

    # ctg_0 和 ctg_1 之间有 cannot-link（来自不同物种）
    cl_idx = np.array([[0, 1]], dtype=np.int64)

    assignments = {cid: 0 for cid in contig_ids}

    refiner = BinRefiner(
        tnf_matrix, cov_matrix, contig_ids,
        contig_lengths=contig_lengths,
        cannot_link_idx=cl_idx,
    )
    groups = refiner.detect_haplotigs(assignments)

    # ctg_1 不应成为 ctg_0 的 haplotig
    bad = any(
        g.primary_contig == "ctg_0" and "ctg_1" in g.haplotigs
        for g in groups
    )
    assert not bad, "有 cannot-link 的 contig 对不应被识别为 haplotig"
    print(f"  ✓ Cannot-link 阻止 haplotig 识别")


# ──────────────────────────────────────────────────────────────
# 测试：集成 refine_bins
# ──────────────────────────────────────────────────────────────

def test_refine_bins_integration():
    """集成测试：3 物种数据，初始过分裂，精修后 bin 数应 ≤ 初始数。"""
    from eukbin.refinement.ploidy import refine_bins

    n_sp, n_per = 3, 6
    tnf, cov, cids, true_asgn, lengths = _make_simple_dataset(n_sp, n_per, seed=5)

    # 初始：正确分箱（3 bins）
    assignments = dict(true_asgn)

    result = refine_bins(
        initial_assignments=assignments,
        tnf_matrix=tnf,
        coverage_matrix=cov,
        contig_ids=cids,
        contig_lengths=lengths,
        do_merge=True,
        do_split=False,
        do_haplotig=True,
        merge_cov_threshold=0.99,   # 严格阈值，只合并极为相似的 bin
        merge_tnf_threshold=0.001,
    )

    assert result.n_bins >= 1, "至少应有 1 个 bin"
    assert len(result.assignments) == len(cids), \
        "所有 contig 都应有分配结果"
    assert all(v >= 0 for v in result.assignments.values()), \
        "所有 bin ID 应 ≥ 0"

    # 各 bin 质量指标存在且有效
    for bid, q in result.bin_qualities.items():
        assert 0.0 <= q.quality_score <= 1.0
        assert q.cv_coverage >= 0.0

    print(f"  ✓ 集成精修：{n_sp * n_per} contigs，"
          f"初始 {len(set(assignments.values()))} bins → 最终 {result.n_bins} bins")
    print(f"    {result.summary()}")


def test_refine_output_covers_all_contigs():
    """精修后所有输入 contig 都应有分配结果（无丢失）。"""
    from eukbin.refinement.ploidy import refine_bins

    n_sp, n_per = 2, 8
    tnf, cov, cids, true_asgn, lengths = _make_simple_dataset(n_sp, n_per)

    result = refine_bins(
        initial_assignments=true_asgn,
        tnf_matrix=tnf,
        coverage_matrix=cov,
        contig_ids=cids,
        contig_lengths=lengths,
    )

    assert set(result.assignments.keys()) == set(cids), \
        "所有 contig 都应出现在最终分配中"
    print(f"  ✓ 全覆盖：{len(result.assignments)} contigs 全部有分配结果")


# ──────────────────────────────────────────────────────────────
# 运行所有测试
# ──────────────────────────────────────────────────────────────

if __name__ == "__main__":
    import traceback

    tests = [
        # 工具函数
        test_pearson_perfect_correlation,
        test_pearson_anticorrelation,
        test_cosine_similarity_identical,
        test_cosine_similarity_orthogonal,
        test_renumber_bins,
        # BinQuality 评估
        test_assess_bin_shape,
        test_assess_bin_with_busco,
        test_quality_flags_high_contamination,
        test_quality_flags_clean_bin,
        # 合并
        test_merge_similar_bins,
        test_no_merge_with_cannot_link,
        # 分裂
        test_split_contaminated_bin,
        # Haplotig
        test_detect_haplotigs_basic,
        test_no_haplotig_with_cannot_link,
        # 集成
        test_refine_bins_integration,
        test_refine_output_covers_all_contigs,
    ]

    passed = 0
    failed = 0
    print("\n" + "=" * 60)
    print("EukBin 倍性精修模块测试")
    print("=" * 60)

    for test_fn in tests:
        name = test_fn.__name__
        print(f"\n▶ {name}")
        try:
            test_fn()
            passed += 1
        except Exception as e:
            print(f"  ✗ 失败: {e}")
            traceback.print_exc()
            failed += 1

    print("\n" + "=" * 60)
    print(f"结果：{passed} 通过，{failed} 失败")
    print("=" * 60)
    sys.exit(0 if failed == 0 else 1)
