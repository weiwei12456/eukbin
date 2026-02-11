"""
test_benchmark.py — 基准对比模块单元测试

运行方式：
  cd /Users/weiweicai/vs\ code/eukbin
  python -m pytest tests/test_benchmark.py -v
  或直接：
  python tests/test_benchmark.py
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

def _make_mock_busco(contig_ids, n_bins, buscos_per_bin=20, total_genes=100,
                     contamination_bin: int = -1):
    """
    生成模拟 BuscoParseResult：
      - 每个 bin 有 buscos_per_bin 个 Complete BUSCO（共享相同 BUSCO ID）
      - contamination_bin 指定的 bin 会有额外重复（模拟污染）
    """
    import tempfile
    from eukbin.seeds.busco_seeds import BuscoParser

    # 按 bin 分组
    bins: dict = {}
    for i, cid in enumerate(contig_ids):
        bid = i % n_bins
        bins.setdefault(bid, []).append(cid)

    universal_busco_ids = [f"b{i}" for i in range(buscos_per_bin)]
    lines = [
        f"# Total BUSCO groups searched: {total_genes}\n",
        "# Busco id\tStatus\tSequence\tScore\tLength\n",
    ]

    for bid, contigs in bins.items():
        # 第一个 contig 代表该 bin（有 Complete BUSCO）
        primary = contigs[0]
        for busco_id in universal_busco_ids:
            lines.append(
                f"{busco_id}\tComplete\t{primary}\t1000.0\t500\n"
            )
        # 污染 bin：第二个 contig 也有相同 BUSCO（产生 bin 内重复）
        if bid == contamination_bin and len(contigs) > 1:
            secondary = contigs[1]
            for busco_id in universal_busco_ids[:buscos_per_bin // 2]:
                lines.append(
                    f"{busco_id}\tComplete\t{secondary}\t990.0\t490\n"
                )

    with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv', delete=False) as f:
        f.write(''.join(lines))
        tmp = f.name

    result = BuscoParser(tmp).parse()
    os.unlink(tmp)
    return result


def _make_assignments(contig_ids, n_bins, shuffle=False, seed=42):
    """生成 {contig_id: bin_id} 字典。"""
    rng = np.random.default_rng(seed)
    ids = list(contig_ids)
    if shuffle:
        rng.shuffle(ids)
    return {cid: i % n_bins for i, cid in enumerate(ids)}


# ──────────────────────────────────────────────────────────────
# 测试：输出格式解析器
# ──────────────────────────────────────────────────────────────

def test_parse_fasta_bins():
    """MetaBAT2/MaxBin2 FASTA bin 目录解析应正确提取 contig→bin 映射。"""
    from eukbin.benchmark.runners import _parse_fasta_bins

    with tempfile.TemporaryDirectory() as tmpdir:
        # 创建 bin.1.fa, bin.2.fa, bin.3.fa
        for bid in [1, 2, 3]:
            with open(os.path.join(tmpdir, f"bin.{bid}.fa"), 'w') as f:
                for j in range(4):
                    f.write(f">contig_{bid}_{j}\nACGTACGT\n")

        result = _parse_fasta_bins(tmpdir, pattern=r"bin\.(\d+)\.fa$")

    assert len(result) == 12, f"应有 12 个 contig，得到 {len(result)}"
    assert len(set(result.values())) == 3, f"应有 3 个 bin，得到 {len(set(result.values()))}"
    # contig_1_0 应在 bin 1
    assert result.get("contig_1_0") == 1
    assert result.get("contig_2_0") == 2
    print(f"  ✓ FASTA bins 解析：{len(result)} contigs，{len(set(result.values()))} bins")


def test_parse_concoct_csv():
    """CONCOCT CSV 文件解析应正确提取 contig→cluster 映射。"""
    from eukbin.benchmark.runners import _parse_concoct_csv

    content = (
        "contig_id,cluster_id\n"
        "ctg_1,0\n"
        "ctg_2,0\n"
        "ctg_3,1\n"
        "ctg_4,2\n"
        "ctg_5,1\n"
    )
    with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as f:
        f.write(content)
        tmp = f.name

    try:
        result = _parse_concoct_csv(tmp)
        assert len(result) == 5
        assert result["ctg_1"] == 0
        assert result["ctg_3"] == 1
        assert result["ctg_4"] == 2
        assert len(set(result.values())) == 3
        print(f"  ✓ CONCOCT CSV 解析：{len(result)} contigs，{len(set(result.values()))} clusters")
    finally:
        os.unlink(tmp)


def test_parse_concoct_csv_no_header():
    """无 header 的 CONCOCT CSV 也应正确解析。"""
    from eukbin.benchmark.runners import _parse_concoct_csv

    content = "ctg_A,5\nctg_B,5\nctg_C,3\n"
    with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as f:
        f.write(content)
        tmp = f.name

    try:
        result = _parse_concoct_csv(tmp)
        assert result["ctg_A"] == 5
        assert result["ctg_C"] == 3
        print(f"  ✓ CONCOCT CSV（无 header）：{len(result)} contigs")
    finally:
        os.unlink(tmp)


def test_parse_vamb_tsv():
    """VAMB clusters.tsv 解析应将字符串 cluster 名转为整数 bin ID。"""
    from eukbin.benchmark.runners import _parse_vamb_tsv

    content = (
        "S1C1\tcontig_a\n"
        "S1C1\tcontig_b\n"
        "S1C2\tcontig_c\n"
        "S1C3\tcontig_d\n"
        "S1C2\tcontig_e\n"
    )
    with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv', delete=False) as f:
        f.write(content)
        tmp = f.name

    try:
        result = _parse_vamb_tsv(tmp)
        assert len(result) == 5
        assert len(set(result.values())) == 3
        # S1C1 的两个 contig 应在同一 bin
        assert result["contig_a"] == result["contig_b"]
        # S1C2 的两个 contig 应在同一 bin
        assert result["contig_c"] == result["contig_e"]
        # S1C1, S1C2, S1C3 应在不同 bin
        assert result["contig_a"] != result["contig_c"] != result["contig_d"]
        print(f"  ✓ VAMB TSV 解析：{len(result)} contigs，{len(set(result.values()))} clusters")
    finally:
        os.unlink(tmp)


# ──────────────────────────────────────────────────────────────
# 测试：Runner 命令构建
# ──────────────────────────────────────────────────────────────

def test_metabat2_command_structure():
    """MetaBAT2 命令应包含所有必要参数。"""
    from eukbin.benchmark.runners import MetaBAT2Runner

    runner = MetaBAT2Runner(output_dir="/tmp/test_mb2", threads=4, min_contig_len=1500)
    cmd = runner.build_command("contigs.fa", "depth.tsv")

    assert "metabat2" in cmd
    assert "-i" in cmd
    assert "contigs.fa" in cmd
    assert "-a" in cmd
    assert "depth.tsv" in cmd
    assert "--minContig" in cmd
    assert "1500" in cmd
    print(f"  ✓ MetaBAT2 命令：{' '.join(cmd[:6])}...")


def test_vamb_command_structure():
    """VAMB 命令应包含 --outdir, --fasta, --jgi 参数。"""
    from eukbin.benchmark.runners import VAMBRunner

    runner = VAMBRunner(output_dir="/tmp/test_vamb", threads=8)
    cmd = runner.build_command("contigs.fa", "depth.jgi")

    assert "vamb" in cmd
    assert "--outdir" in cmd
    assert "--fasta" in cmd
    assert "contigs.fa" in cmd
    assert "--jgi" in cmd
    print(f"  ✓ VAMB 命令：{' '.join(cmd[:5])}...")


def test_runner_dry_run():
    """dry_run 模式应返回成功结果（不执行实际命令）。"""
    from eukbin.benchmark.runners import MetaBAT2Runner

    with tempfile.TemporaryDirectory() as tmpdir:
        runner = MetaBAT2Runner(output_dir=tmpdir)
        result = runner.run("contigs.fa", "depth.tsv", dry_run=True)

    assert result.success
    assert result.tool_name == "MetaBAT2"
    assert "dry_run" in result.error_msg
    print(f"  ✓ dry_run 模式：{result.tool_name} 返回成功（{result.error_msg}）")


# ──────────────────────────────────────────────────────────────
# 测试：SingleBinMetrics 质量分级
# ──────────────────────────────────────────────────────────────

def test_quality_tier_hq():
    """完整度 ≥ 90%，污染度 ≤ 5% 应为 HQ。"""
    from eukbin.benchmark.evaluator import SingleBinMetrics

    bm = SingleBinMetrics(bin_id=0, tool_name="Test")
    bm.completeness = 0.95
    bm.contamination = 0.03
    bm.busco_complete = 19
    bm.busco_duplicated = 1

    assert bm.quality_tier == "HQ"
    assert bm.is_hq
    print(f"  ✓ HQ 分级：completeness={bm.completeness:.0%}, contamination={bm.contamination:.0%}")


def test_quality_tier_mq():
    """完整度 ≥ 50%，污染度 ≤ 10% 应为 MQ。"""
    from eukbin.benchmark.evaluator import SingleBinMetrics

    bm = SingleBinMetrics(bin_id=0, tool_name="Test")
    bm.completeness = 0.70
    bm.contamination = 0.08
    bm.busco_complete = 14
    bm.busco_duplicated = 6

    assert bm.quality_tier == "MQ"
    assert bm.is_mq
    print(f"  ✓ MQ 分级：completeness={bm.completeness:.0%}, contamination={bm.contamination:.0%}")


def test_quality_tier_lq():
    """低完整度或高污染度应为 LQ。"""
    from eukbin.benchmark.evaluator import SingleBinMetrics

    bm = SingleBinMetrics(bin_id=0, tool_name="Test")
    bm.completeness = 0.40
    bm.contamination = 0.15
    bm.busco_complete = 8
    bm.busco_duplicated = 3

    assert bm.quality_tier == "LQ"
    print(f"  ✓ LQ 分级：completeness={bm.completeness:.0%}, contamination={bm.contamination:.0%}")


def test_quality_tier_no_busco():
    """无 BUSCO 命中的 bin 应为 NoBUSCO。"""
    from eukbin.benchmark.evaluator import SingleBinMetrics

    bm = SingleBinMetrics(bin_id=0, tool_name="Test")
    # 默认 busco_complete=0, busco_duplicated=0
    assert bm.quality_tier == "NoBUSCO"
    print(f"  ✓ NoBUSCO 分级")


# ──────────────────────────────────────────────────────────────
# 测试：N50 计算
# ──────────────────────────────────────────────────────────────

def test_n50_basic():
    """基本 N50 计算。"""
    from eukbin.benchmark.evaluator import _compute_n50

    # 长度 [100, 200, 300, 400, 500]，总长 1500，半总长 750
    # 降序：[500, 400, 300, 200, 100]
    # 累计：500, 900 ≥ 750 → N50 = 400
    lengths = [100, 200, 300, 400, 500]
    n50 = _compute_n50(lengths)
    assert n50 == 400, f"N50 应为 400，得到 {n50}"
    print(f"  ✓ N50 计算：{n50}")


def test_n50_single():
    """单个 contig 的 N50 应等于其长度。"""
    from eukbin.benchmark.evaluator import _compute_n50

    assert _compute_n50([1000]) == 1000
    assert _compute_n50([]) == 0
    print(f"  ✓ 单 contig N50 = 1000")


# ──────────────────────────────────────────────────────────────
# 测试：evaluate_bin_set
# ──────────────────────────────────────────────────────────────

def test_evaluate_bin_set_basic():
    """evaluate_bin_set 应正确计算 bin 数量、HQ/MQ 计数。"""
    from eukbin.benchmark.evaluator import evaluate_bin_set

    n_bins, n_per = 3, 8
    contig_ids = [f"ctg_{i}" for i in range(n_bins * n_per)]
    contig_lengths = {cid: 5000 + i * 100 for i, cid in enumerate(contig_ids)}
    assignments = _make_assignments(contig_ids, n_bins)
    busco_result = _make_mock_busco(contig_ids, n_bins, buscos_per_bin=20, total_genes=100)

    metrics = evaluate_bin_set(
        tool_name="TestTool",
        assignments=assignments,
        busco_result=busco_result,
        contig_lengths=contig_lengths,
        total_busco_genes=100,
    )

    assert metrics.n_bins == n_bins
    assert metrics.n_hq + metrics.n_mq + metrics.n_lq + metrics.n_no_busco == n_bins
    assert metrics.total_binned_bp > 0
    assert 0.0 <= metrics.mean_completeness <= 1.5
    assert 0.0 <= metrics.mean_contamination <= 1.0

    print(f"  ✓ 评估结果：{metrics.n_bins} bins，"
          f"HQ={metrics.n_hq}，MQ={metrics.n_mq}，"
          f"completeness={metrics.mean_completeness:.1%}")


def test_evaluate_detects_contamination():
    """评估应正确检测 bin 内 BUSCO 污染（同一 BUSCO 在多个 contig 上）。"""
    from eukbin.benchmark.evaluator import evaluate_bin_set

    n_bins, n_per = 2, 6
    contig_ids = [f"ctg_{i}" for i in range(n_bins * n_per)]
    contig_lengths = {cid: 5000 for cid in contig_ids}

    # bin 0 被设为污染 bin（contamination_bin=0）
    assignments = {cid: i % n_bins for i, cid in enumerate(contig_ids)}
    busco_result = _make_mock_busco(
        contig_ids, n_bins, buscos_per_bin=20,
        total_genes=100, contamination_bin=0
    )

    metrics = evaluate_bin_set(
        tool_name="Test",
        assignments=assignments,
        busco_result=busco_result,
        contig_lengths=contig_lengths,
        total_busco_genes=100,
    )

    # 找到 bin 0 的指标
    bin0_metrics = next((b for b in metrics.bin_metrics if b.bin_id == 0), None)
    assert bin0_metrics is not None
    assert bin0_metrics.busco_duplicated > 0, \
        f"污染 bin 应有 busco_duplicated > 0，得到 {bin0_metrics.busco_duplicated}"
    assert bin0_metrics.contamination > 0, \
        f"污染 bin 的 contamination 应 > 0，得到 {bin0_metrics.contamination}"
    print(f"  ✓ 污染检测：bin 0 contamination={bin0_metrics.contamination:.1%}，"
          f"busco_dup={bin0_metrics.busco_duplicated}")


# ──────────────────────────────────────────────────────────────
# 测试：compare_tools
# ──────────────────────────────────────────────────────────────

def test_compare_tools_sorting():
    """compare_tools 应按 HQ bin 数量降序排序。"""
    from eukbin.benchmark.evaluator import ToolBinSetMetrics, compare_tools, SingleBinMetrics

    def _make_mock_metrics(tool_name, hq, mq, lq):
        bins = []
        for _ in range(hq):
            b = SingleBinMetrics(bin_id=0, tool_name=tool_name)
            b.completeness = 0.95
            b.contamination = 0.02
            b.busco_complete = 19
            b.busco_duplicated = 1
            bins.append(b)
        for _ in range(mq):
            b = SingleBinMetrics(bin_id=0, tool_name=tool_name)
            b.completeness = 0.65
            b.contamination = 0.07
            b.busco_complete = 13
            b.busco_duplicated = 2
            bins.append(b)
        for _ in range(lq):
            b = SingleBinMetrics(bin_id=0, tool_name=tool_name)
            b.completeness = 0.30
            b.contamination = 0.20
            b.busco_complete = 6
            b.busco_duplicated = 4
            bins.append(b)
        return ToolBinSetMetrics(tool_name=tool_name, bin_metrics=bins)

    results = {
        "Tool_A": _make_mock_metrics("Tool_A", hq=1, mq=2, lq=3),
        "Tool_B": _make_mock_metrics("Tool_B", hq=4, mq=1, lq=1),
        "Tool_C": _make_mock_metrics("Tool_C", hq=2, mq=3, lq=0),
    }

    ranked = compare_tools(results, sort_by="n_hq")
    assert ranked[0].tool_name == "Tool_B", \
        f"HQ 最多的工具应排第一，得到 {ranked[0].tool_name}"
    assert ranked[-1].tool_name == "Tool_A", \
        f"HQ 最少的工具应排最后，得到 {ranked[-1].tool_name}"
    print(f"  ✓ 工具排序：{[m.tool_name for m in ranked]}")


# ──────────────────────────────────────────────────────────────
# 测试：BenchmarkReport
# ──────────────────────────────────────────────────────────────

def test_report_generation():
    """build_report + text_report 应生成包含所有工具的完整报告。"""
    from eukbin.benchmark.report import build_report

    n_bins, n_per = 3, 6
    contig_ids = [f"ctg_{i}" for i in range(n_bins * n_per)]
    contig_lengths = {cid: 10000 + i * 500 for i, cid in enumerate(contig_ids)}
    busco_result = _make_mock_busco(contig_ids, n_bins, buscos_per_bin=20, total_genes=100)

    # 三个工具的分箱结果
    tool_results = {
        "EukBin":   _make_assignments(contig_ids, n_bins, seed=0),
        "MetaBAT2": _make_assignments(contig_ids, n_bins + 1, seed=1),
        "VAMB":     _make_assignments(contig_ids, n_bins - 1, seed=2),
    }

    report = build_report(
        tool_results=tool_results,
        busco_result=busco_result,
        contig_lengths=contig_lengths,
        total_busco_genes=100,
        sample_name="test_sample",
    )

    assert len(report.tool_metrics) == 3
    text = report.text_report()
    assert "EukBin" in text
    assert "MetaBAT2" in text
    assert "VAMB" in text
    assert "test_sample" in text

    print(f"  ✓ 报告生成：{len(report.tool_metrics)} 个工具，报告长度 {len(text)} 字符")


def test_report_save_to_disk():
    """BenchmarkReport.save() 应在目录中生成正确的文件。"""
    from eukbin.benchmark.report import build_report

    n_bins, n_per = 2, 5
    contig_ids = [f"ctg_{i}" for i in range(n_bins * n_per)]
    contig_lengths = {cid: 8000 for cid in contig_ids}
    busco_result = _make_mock_busco(contig_ids, n_bins, buscos_per_bin=15, total_genes=100)

    tool_results = {
        "EukBin":   _make_assignments(contig_ids, n_bins),
        "MetaBAT2": _make_assignments(contig_ids, n_bins, shuffle=True),
    }

    with tempfile.TemporaryDirectory() as tmpdir:
        report = build_report(
            tool_results=tool_results,
            busco_result=busco_result,
            contig_lengths=contig_lengths,
            total_busco_genes=100,
            sample_name="disk_test",
        )
        report.save(tmpdir)

        # 检查文件是否存在
        assert os.path.exists(os.path.join(tmpdir, "report.txt"))
        assert os.path.exists(os.path.join(tmpdir, "summary.tsv"))
        assert os.path.exists(os.path.join(tmpdir, "per_bin", "EukBin.tsv"))
        assert os.path.exists(os.path.join(tmpdir, "per_bin", "MetaBAT2.tsv"))

        # 检查 summary.tsv 内容
        with open(os.path.join(tmpdir, "summary.tsv")) as f:
            content = f.read()
        assert "EukBin" in content
        assert "MetaBAT2" in content

        print(f"  ✓ 报告保存：report.txt, summary.tsv, per_bin/EukBin.tsv, per_bin/MetaBAT2.tsv")


def test_report_refine_comparison():
    """含精修前结果的报告应生成精修对比表格。"""
    from eukbin.benchmark.report import build_report

    n_bins, n_per = 2, 6
    contig_ids = [f"ctg_{i}" for i in range(n_bins * n_per)]
    contig_lengths = {cid: 7000 for cid in contig_ids}
    busco_result = _make_mock_busco(contig_ids, n_bins, buscos_per_bin=20, total_genes=100)

    after_asgn  = _make_assignments(contig_ids, n_bins)
    before_asgn = _make_assignments(contig_ids, n_bins + 2, seed=99)  # 精修前更碎

    report = build_report(
        tool_results={"EukBin": after_asgn},
        busco_result=busco_result,
        contig_lengths=contig_lengths,
        total_busco_genes=100,
        eukbin_before_refine_assignments=before_asgn,
    )

    assert report.eukbin_before_refine is not None
    comparison = report.refine_comparison_table()
    assert "Before refinement" in comparison
    assert "After refinement" in comparison
    print(f"  ✓ 精修对比表格生成成功")


# ──────────────────────────────────────────────────────────────
# 测试：per_bin_comparison（多工具批量评估）
# ──────────────────────────────────────────────────────────────

def test_per_bin_comparison_multiple_tools():
    """per_bin_comparison 应对多工具一次性批量评估。"""
    from eukbin.benchmark.evaluator import per_bin_comparison

    n_bins, n_per = 3, 5
    contig_ids = [f"c{i}" for i in range(n_bins * n_per)]
    contig_lengths = {cid: 6000 for cid in contig_ids}
    busco_result = _make_mock_busco(contig_ids, n_bins, buscos_per_bin=15, total_genes=100)

    results = {
        "EukBin":   _make_assignments(contig_ids, n_bins, seed=0),
        "MetaBAT2": _make_assignments(contig_ids, n_bins, seed=1),
        "MaxBin2":  _make_assignments(contig_ids, n_bins + 1, seed=2),
    }

    tool_metrics = per_bin_comparison(results, busco_result, contig_lengths, 100)

    assert set(tool_metrics.keys()) == {"EukBin", "MetaBAT2", "MaxBin2"}
    for tool_name, tm in tool_metrics.items():
        assert tm.n_bins > 0
        assert tm.total_binned_bp > 0
    print(f"  ✓ 多工具批量评估：{list(tool_metrics.keys())}")


# ──────────────────────────────────────────────────────────────
# 运行所有测试
# ──────────────────────────────────────────────────────────────

if __name__ == "__main__":
    import traceback

    tests = [
        # 解析器
        test_parse_fasta_bins,
        test_parse_concoct_csv,
        test_parse_concoct_csv_no_header,
        test_parse_vamb_tsv,
        # Runner 命令
        test_metabat2_command_structure,
        test_vamb_command_structure,
        test_runner_dry_run,
        # 质量分级
        test_quality_tier_hq,
        test_quality_tier_mq,
        test_quality_tier_lq,
        test_quality_tier_no_busco,
        # N50
        test_n50_basic,
        test_n50_single,
        # 评估
        test_evaluate_bin_set_basic,
        test_evaluate_detects_contamination,
        # 排序
        test_compare_tools_sorting,
        # 报告
        test_report_generation,
        test_report_save_to_disk,
        test_report_refine_comparison,
        test_per_bin_comparison_multiple_tools,
    ]

    passed = 0
    failed = 0
    print("\n" + "=" * 60)
    print("EukBin 基准对比模块测试")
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
