"""
test_seeds.py — BUSCO 锚点种子模块单元测试

运行方式：
  cd /Users/weiweicai/vs\ code/eukbin
  python -m pytest tests/test_seeds.py -v
  或直接：
  python tests/test_seeds.py
"""

import sys
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import tempfile
import pytest


# ──────────────────────────────────────────────────────────────
# 测试数据生成器
# ──────────────────────────────────────────────────────────────

def _make_busco_table(entries, total_genes=None):
    """
    生成模拟的 BUSCO full_table.tsv 文件内容。

    entries: list of (busco_id, status, contig_id, score, length)
             status = "Missing" 时忽略 contig_id/score/length
    """
    lines = []
    lines.append("# BUSCO version is: 5.4.0")
    if total_genes:
        lines.append(f"# Total BUSCO groups searched: {total_genes}")
    lines.append("# Busco id\tStatus\tSequence\tScore\tLength\tOrthoDB url\tDescription")

    for entry in entries:
        busco_id, status = entry[0], entry[1]
        if status == "Missing":
            lines.append(f"{busco_id}\tMissing\t\t\t\t\t")
        else:
            contig_id, score, length = entry[2], entry[3], entry[4]
            lines.append(
                f"{busco_id}\t{status}\t{contig_id}\t{score}\t{length}\t"
                f"https://orthodb.org/?query={busco_id}\tHypothetical protein"
            )

    return '\n'.join(lines)


def _write_temp_busco(entries, total_genes=None):
    """将 BUSCO 表写入临时文件，返回文件路径。"""
    content = _make_busco_table(entries, total_genes)
    with tempfile.NamedTemporaryFile(
        mode='w', suffix='.tsv', delete=False, prefix='busco_test_'
    ) as f:
        f.write(content)
        return f.name


# ──────────────────────────────────────────────────────────────
# 测试：BuscoParser
# ──────────────────────────────────────────────────────────────

def test_parser_basic():
    """基本解析：Complete / Duplicated / Missing 状态均正确计数。"""
    from eukbin.seeds.busco_seeds import BuscoParser

    entries = [
        ("1at2759", "Complete",   "ctg_1", 1200.0, 900),
        ("2at2759", "Complete",   "ctg_1", 980.5,  456),
        ("3at2759", "Duplicated", "ctg_2", 876.0,  543),
        ("3at2759", "Duplicated", "ctg_5", 543.0,  321),
        ("4at2759", "Missing",    None,    None,   None),
        ("5at2759", "Fragmented", "ctg_3", 200.0,  150),
    ]
    tmp = _write_temp_busco(entries, total_genes=100)

    try:
        result = BuscoParser(tmp).parse()
        assert result.n_complete == 2,   f"Complete 应为 2，得到 {result.n_complete}"
        assert result.n_duplicated == 2, f"Duplicated 应为 2，得到 {result.n_duplicated}"
        assert result.n_missing == 1,    f"Missing 应为 1，得到 {result.n_missing}"
        assert result.n_fragmented == 1, f"Fragmented 应为 1，得到 {result.n_fragmented}"
        assert result.total_busco_genes == 100
        assert len(result.hits) == 5     # Missing 行不生成 hit
        print(f"  ✓ 基本解析：{result.n_complete}C / {result.n_duplicated}D / "
              f"{result.n_fragmented}F / {result.n_missing}M")
    finally:
        os.unlink(tmp)


def test_parser_contig_profiles():
    """ContigBuscoProfile 应正确汇总每个 contig 的 BUSCO。"""
    from eukbin.seeds.busco_seeds import BuscoParser

    entries = [
        ("1at2759", "Complete",   "ctg_A", 1200.0, 900),
        ("2at2759", "Complete",   "ctg_A", 980.5,  456),
        ("3at2759", "Complete",   "ctg_A", 750.0,  300),
        ("4at2759", "Complete",   "ctg_B", 800.0,  400),
        ("5at2759", "Duplicated", "ctg_A", 600.0,  250),
        ("5at2759", "Duplicated", "ctg_B", 550.0,  240),
    ]
    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        assert "ctg_A" in result.contig_profiles
        assert "ctg_B" in result.contig_profiles

        profile_a = result.contig_profiles["ctg_A"]
        assert profile_a.n_complete == 3
        assert profile_a.n_duplicated == 1
        assert "1at2759" in profile_a.complete_buscos
        assert profile_a.anchor_score > 0

        profile_b = result.contig_profiles["ctg_B"]
        assert profile_b.n_complete == 1
        assert profile_b.n_duplicated == 1

        print(f"  ✓ contig profiles：ctg_A {profile_a.n_complete}C, "
              f"ctg_B {profile_b.n_complete}C")
    finally:
        os.unlink(tmp)


def test_parser_busco_to_contigs():
    """busco_to_contigs 映射应正确记录 Duplicated BUSCO 的多个 contig。"""
    from eukbin.seeds.busco_seeds import BuscoParser

    entries = [
        ("dup_busco", "Duplicated", "ctg_1", 900.0, 500),
        ("dup_busco", "Duplicated", "ctg_2", 880.0, 490),
        ("dup_busco", "Duplicated", "ctg_3", 860.0, 480),
        ("single_busco", "Complete", "ctg_1", 950.0, 600),
    ]
    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        assert "dup_busco" in result.busco_to_contigs
        assert len(result.busco_to_contigs["dup_busco"]) == 3
        assert "single_busco" in result.busco_to_contigs
        assert len(result.busco_to_contigs["single_busco"]) == 1
        print(f"  ✓ busco_to_contigs：dup_busco→3 contigs, single_busco→1 contig")
    finally:
        os.unlink(tmp)


def test_parser_empty_file():
    """空文件（只有注释）应返回空结果，不报错。"""
    from eukbin.seeds.busco_seeds import BuscoParser

    with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv', delete=False) as f:
        f.write("# BUSCO v5\n# No data\n")
        tmp = f.name

    try:
        result = BuscoParser(tmp).parse()
        assert result.n_complete == 0
        assert result.n_contigs_with_busco == 0
        assert len(result.hits) == 0
        print(f"  ✓ 空文件解析：正确返回空结果")
    finally:
        os.unlink(tmp)


# ──────────────────────────────────────────────────────────────
# 测试：generate_constraints
# ──────────────────────────────────────────────────────────────

def test_cannot_link_from_duplicated():
    """Duplicated BUSCO 应生成 cannot-link 约束对。"""
    from eukbin.seeds.busco_seeds import BuscoParser, generate_constraints

    # ctg_1 和 ctg_2 共享 dup_1；ctg_2 和 ctg_3 共享 dup_2
    entries = [
        ("dup_1", "Duplicated", "ctg_1", 900.0, 500),
        ("dup_1", "Duplicated", "ctg_2", 880.0, 490),
        ("dup_2", "Duplicated", "ctg_2", 860.0, 480),
        ("dup_2", "Duplicated", "ctg_3", 840.0, 470),
        # ctg_1 有足够的 Complete BUSCO 成为锚点
        ("b1", "Complete", "ctg_1", 1000.0, 600),
        ("b2", "Complete", "ctg_1", 990.0,  580),
        ("b3", "Complete", "ctg_1", 980.0,  560),
        ("b4", "Complete", "ctg_2", 970.0,  540),
        ("b5", "Complete", "ctg_2", 960.0,  520),
        ("b6", "Complete", "ctg_2", 950.0,  500),
    ]
    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        constraints = generate_constraints(result, min_anchor_buscos=3)

        # 检查 cannot-link 包含 (ctg_1, ctg_2) 和 (ctg_2, ctg_3)
        cl_set = {frozenset(p) for p in constraints.cannot_link}
        assert frozenset(["ctg_1", "ctg_2"]) in cl_set, \
            f"ctg_1-ctg_2 应有 cannot-link，实际: {cl_set}"
        assert frozenset(["ctg_2", "ctg_3"]) in cl_set, \
            f"ctg_2-ctg_3 应有 cannot-link，实际: {cl_set}"

        print(f"  ✓ Cannot-link 约束：{constraints.n_cannot_link} 对，"
              f"锚点：{constraints.n_anchors} 个")
    finally:
        os.unlink(tmp)


def test_no_cannot_link_for_single_copy():
    """单拷贝 Complete BUSCO 不应生成 cannot-link。"""
    from eukbin.seeds.busco_seeds import BuscoParser, generate_constraints

    entries = [
        ("b1", "Complete", "ctg_1", 1000.0, 600),
        ("b2", "Complete", "ctg_2", 990.0,  580),
        ("b3", "Complete", "ctg_3", 980.0,  560),
    ]
    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        constraints = generate_constraints(result)
        assert constraints.n_cannot_link == 0, \
            f"单拷贝 BUSCO 不应有 cannot-link，得到 {constraints.n_cannot_link}"
        print(f"  ✓ 单拷贝 BUSCO：0 个 cannot-link（正确）")
    finally:
        os.unlink(tmp)


def test_anchor_contigs_ordering():
    """锚点 contig 应按 Complete BUSCO 数量降序排列。"""
    from eukbin.seeds.busco_seeds import BuscoParser, generate_constraints

    # ctg_A: 5 Complete; ctg_B: 3 Complete; ctg_C: 1 Complete
    entries = []
    for i in range(5):
        entries.append((f"b{i}", "Complete", "ctg_A", 1000.0 - i * 10, 500))
    for i in range(3):
        entries.append((f"c{i}", "Complete", "ctg_B", 900.0 - i * 10, 400))
    for i in range(1):
        entries.append((f"d{i}", "Complete", "ctg_C", 800.0, 300))

    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        constraints = generate_constraints(result, min_anchor_buscos=3)

        # ctg_A 和 ctg_B 满足 min_anchor_buscos=3，ctg_C 不满足
        assert constraints.anchor_contigs[0] == "ctg_A", \
            f"第一锚点应为 ctg_A，得到 {constraints.anchor_contigs[0]}"
        assert "ctg_C" not in constraints.anchor_contigs, \
            "ctg_C（只有1个BUSCO）不应成为锚点"
        print(f"  ✓ 锚点排序：{constraints.anchor_contigs}")
    finally:
        os.unlink(tmp)


# ──────────────────────────────────────────────────────────────
# 测试：estimate_genome_count
# ──────────────────────────────────────────────────────────────

def test_estimate_genome_count_two_species():
    """
    两物种混合样品：所有 BUSCO 都是 Duplicated（各 2 个 contig），
    应估计为 2 个基因组。
    """
    from eukbin.seeds.busco_seeds import BuscoParser, estimate_genome_count

    # 10 个 BUSCO 基因，每个都在 ctg_sp1 和 ctg_sp2 上各出现一次
    entries = []
    for i in range(10):
        entries.append((f"b{i}", "Duplicated", "ctg_sp1", 1000.0, 500))
        entries.append((f"b{i}", "Duplicated", "ctg_sp2", 990.0,  490))

    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        est = estimate_genome_count(result)
        # 图着色：ctg_sp1 和 ctg_sp2 互相冲突 → 需要 2 种颜色
        assert est["n_genomes_busco"] == 2, \
            f"应估计为 2 个基因组，得到 {est['n_genomes_busco']}"
        print(f"  ✓ 两物种估计：{est['n_genomes_busco']} 个基因组（正确）")
    finally:
        os.unlink(tmp)


def test_estimate_genome_count_single_species():
    """单物种样品：无 Duplicated BUSCO，应估计为 1 个基因组。"""
    from eukbin.seeds.busco_seeds import BuscoParser, estimate_genome_count

    entries = [
        (f"b{i}", "Complete", "ctg_1", 1000.0 - i, 500)
        for i in range(20)
    ]
    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        est = estimate_genome_count(result)
        assert est["n_genomes_busco"] == 1, \
            f"单物种应估计为 1 个基因组，得到 {est['n_genomes_busco']}"
        print(f"  ✓ 单物种估计：{est['n_genomes_busco']} 个基因组（正确）")
    finally:
        os.unlink(tmp)


def test_estimate_three_species():
    """三物种：同一 BUSCO 出现在三个不同 contig 上 → 应估计为 3。"""
    from eukbin.seeds.busco_seeds import BuscoParser, estimate_genome_count

    entries = []
    for i in range(5):
        entries.append((f"b{i}", "Duplicated", "ctg_sp1", 1000.0, 500))
        entries.append((f"b{i}", "Duplicated", "ctg_sp2", 990.0,  490))
        entries.append((f"b{i}", "Duplicated", "ctg_sp3", 980.0,  480))

    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        est = estimate_genome_count(result)
        assert est["n_genomes_busco"] >= 3, \
            f"三物种应估计为 ≥3 个基因组，得到 {est['n_genomes_busco']}"
        print(f"  ✓ 三物种估计：{est['n_genomes_busco']} 个基因组")
    finally:
        os.unlink(tmp)


# ──────────────────────────────────────────────────────────────
# 测试：find_bin_seeds
# ──────────────────────────────────────────────────────────────

def test_find_bin_seeds_two_species():
    """
    两物种混合样品应找到 2 个 bin seeds，
    且 seed 的 anchor contig 互相有 cannot-link 关系。
    """
    from eukbin.seeds.busco_seeds import BuscoParser, find_bin_seeds

    # 物种1：ctg_sp1 有 5 个独有 BUSCO + dup_busco
    # 物种2：ctg_sp2 有 4 个独有 BUSCO + dup_busco
    entries = []
    for i in range(5):
        entries.append((f"sp1_b{i}", "Complete", "ctg_sp1", 1000.0 - i, 500))
    for i in range(4):
        entries.append((f"sp2_b{i}", "Complete", "ctg_sp2", 990.0 - i, 480))
    # 共享 duplicated BUSCO（产生 cannot-link）
    for i in range(3):
        entries.append((f"dup_{i}", "Duplicated", "ctg_sp1", 900.0 - i, 400))
        entries.append((f"dup_{i}", "Duplicated", "ctg_sp2", 890.0 - i, 390))

    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        seeds = find_bin_seeds(result, n_bins=2, min_anchor_buscos=3)

        assert len(seeds) == 2, f"应找到 2 个 seeds，得到 {len(seeds)}"
        anchor_set = {s.anchor_contig for s in seeds}
        assert "ctg_sp1" in anchor_set, "ctg_sp1 应成为 seed"
        assert "ctg_sp2" in anchor_set, "ctg_sp2 应成为 seed"

        # seed 0 应有较高置信度
        assert seeds[0].confidence > 0

        print(f"  ✓ 两物种 bin seeds：{[s.anchor_contig for s in seeds]}，"
              f"置信度：{[f'{s.confidence:.2f}' for s in seeds]}")
    finally:
        os.unlink(tmp)


def test_find_bin_seeds_auto_n():
    """不指定 n_bins 时，应自动推断基因组数。"""
    from eukbin.seeds.busco_seeds import BuscoParser, find_bin_seeds

    entries = []
    for i in range(6):
        entries.append((f"b{i}", "Complete", "ctg_A", 1000.0, 500))
    for i in range(6):
        entries.append((f"c{i}", "Complete", "ctg_B", 990.0, 490))
    # 互相冲突
    for i in range(4):
        entries.append((f"dup_{i}", "Duplicated", "ctg_A", 900.0, 400))
        entries.append((f"dup_{i}", "Duplicated", "ctg_B", 890.0, 390))

    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        seeds = find_bin_seeds(result, n_bins=None, min_anchor_buscos=3)
        assert len(seeds) >= 1, "至少应找到 1 个 seed"
        print(f"  ✓ 自动推断：找到 {len(seeds)} 个 bin seeds")
    finally:
        os.unlink(tmp)


# ──────────────────────────────────────────────────────────────
# 测试：build_constraint_matrices
# ──────────────────────────────────────────────────────────────

def test_build_constraint_matrices():
    """约束矩阵应正确将 contig ID 转换为行索引。"""
    from eukbin.seeds.busco_seeds import BuscoParser, generate_constraints, build_constraint_matrices

    entries = [
        ("dup_1", "Duplicated", "ctg_0", 900.0, 500),
        ("dup_1", "Duplicated", "ctg_2", 880.0, 490),
        ("dup_2", "Duplicated", "ctg_1", 860.0, 480),
        ("dup_2", "Duplicated", "ctg_3", 840.0, 470),
    ]
    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        constraints = generate_constraints(result, min_anchor_buscos=1)

        # 特征矩阵的 contig 顺序
        contig_ids = ["ctg_0", "ctg_1", "ctg_2", "ctg_3", "ctg_4"]
        cl_idx, ml_idx = build_constraint_matrices(constraints, contig_ids)

        assert cl_idx.ndim == 2
        assert cl_idx.shape[1] == 2
        # ctg_0(idx=0) 和 ctg_2(idx=2) 应有 cannot-link
        cl_pairs = {(r[0], r[1]) for r in cl_idx}
        cl_pairs_sym = cl_pairs | {(b, a) for a, b in cl_pairs}
        assert (0, 2) in cl_pairs_sym or (2, 0) in cl_pairs_sym, \
            f"ctg_0(0)-ctg_2(2) 应在约束矩阵中，实际: {cl_idx}"

        print(f"  ✓ 约束矩阵：cannot-link shape={cl_idx.shape}，"
              f"must-link shape={ml_idx.shape}")
    finally:
        os.unlink(tmp)


def test_constraint_matrix_unknown_contigs():
    """特征矩阵中不存在的 contig ID 应被跳过，不报错。"""
    from eukbin.seeds.busco_seeds import BuscoParser, generate_constraints, build_constraint_matrices

    entries = [
        ("dup_1", "Duplicated", "ctg_X", 900.0, 500),
        ("dup_1", "Duplicated", "ctg_Y", 880.0, 490),
    ]
    tmp = _write_temp_busco(entries)

    try:
        result = BuscoParser(tmp).parse()
        constraints = generate_constraints(result)

        # 特征矩阵中没有 ctg_X 和 ctg_Y
        contig_ids = ["ctg_A", "ctg_B", "ctg_C"]
        cl_idx, ml_idx = build_constraint_matrices(constraints, contig_ids)

        assert cl_idx.shape[0] == 0, \
            f"未知 contig 不应生成约束，得到 {cl_idx.shape[0]} 对"
        print(f"  ✓ 未知 contig 处理：正确返回空约束矩阵")
    finally:
        os.unlink(tmp)


# ──────────────────────────────────────────────────────────────
# 测试：process_busco（一站式接口）
# ──────────────────────────────────────────────────────────────

def test_process_busco_integration():
    """集成测试：process_busco 一站式接口。"""
    from eukbin.seeds.busco_seeds import process_busco

    # 模拟 3 物种混合样品
    np.random.seed(42)
    entries = []
    species = ["sp1", "sp2", "sp3"]
    contig_ids = []

    for sp_idx, sp in enumerate(species):
        cid = f"contig_{sp}"
        contig_ids.append(cid)
        # 每物种 8 个独有 BUSCO
        for i in range(8):
            entries.append((f"{sp}_unique_{i}", "Complete", cid, 1000.0 - i, 500))
        # 所有物种共享的 Duplicated BUSCO
        for i in range(5):
            entries.append((f"shared_{i}", "Duplicated", cid, 900.0 - i, 400))

    # 模拟覆盖度矩阵（3 物种，2 样本）
    coverage = np.random.rand(3, 2).astype(np.float32) + 1.0

    tmp = _write_temp_busco(entries, total_genes=50)

    try:
        parse_result, constraints, seeds = process_busco(
            tmp,
            contig_ids=contig_ids,
            coverage_matrix=coverage,
            n_bins=3,
            min_anchor_buscos=5,
        )

        assert parse_result.n_complete == 3 * 8, \
            f"期望 24 个 Complete，得到 {parse_result.n_complete}"
        assert parse_result.n_duplicated == 3 * 5, \
            f"期望 15 个 Duplicated，得到 {parse_result.n_duplicated}"

        # 3 物种互相冲突，应有 cannot-link
        assert constraints.n_cannot_link > 0, "应有 cannot-link 约束"

        # 3 个 seed（每物种一个）
        assert len(seeds) == 3, f"期望 3 个 seeds，得到 {len(seeds)}"
        seed_anchors = {s.anchor_contig for s in seeds}
        for cid in contig_ids:
            assert cid in seed_anchors, f"{cid} 应成为 bin seed"

        print(f"  ✓ 集成测试：")
        print(f"    Complete={parse_result.n_complete}, "
              f"Duplicated={parse_result.n_duplicated}")
        print(f"    Cannot-link={constraints.n_cannot_link} 对")
        print(f"    Bin seeds: {[s.anchor_contig for s in seeds]}")
        print(f"    Seed 置信度: {[f'{s.confidence:.2f}' for s in seeds]}")
    finally:
        os.unlink(tmp)


# ──────────────────────────────────────────────────────────────
# 运行所有测试
# ──────────────────────────────────────────────────────────────

if __name__ == "__main__":
    import traceback

    tests = [
        # BuscoParser
        test_parser_basic,
        test_parser_contig_profiles,
        test_parser_busco_to_contigs,
        test_parser_empty_file,
        # generate_constraints
        test_cannot_link_from_duplicated,
        test_no_cannot_link_for_single_copy,
        test_anchor_contigs_ordering,
        # estimate_genome_count
        test_estimate_genome_count_two_species,
        test_estimate_genome_count_single_species,
        test_estimate_three_species,
        # find_bin_seeds
        test_find_bin_seeds_two_species,
        test_find_bin_seeds_auto_n,
        # build_constraint_matrices
        test_build_constraint_matrices,
        test_constraint_matrix_unknown_contigs,
        # integration
        test_process_busco_integration,
    ]

    passed = 0
    failed = 0
    print("\n" + "=" * 60)
    print("EukBin BUSCO 种子模块测试")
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
