"""
test_pipeline.py — EukBin 完整流程集成测试

测试要点：
  1. 基础流程（fasta + depth）
  2. 带 BUSCO 约束的完整流程
  3. 精修前后对比
  4. 输出文件完整性
  5. Benchmark 模块集成
"""

import pytest
import tempfile
from pathlib import Path
import numpy as np

from eukbin import EukBinConfig, EukBinPipeline
from eukbin.seeds import BuscoParseResult, ContigBuscoProfile, BuscoHit


# ──────────────────────────────────────────────────────────────
# 测试数据生成
# ──────────────────────────────────────────────────────────────

def _make_test_fasta(path: Path, n_contigs: int = 50, contig_len: int = 5000):
    """生成测试 FASTA 文件。"""
    lines = []
    for i in range(n_contigs):
        lines.append(f">contig_{i}")
        # 随机 DNA 序列
        seq = "".join(np.random.choice(list("ACGT"), size=contig_len))
        lines.append(seq)
    path.write_text("\n".join(lines), encoding="utf-8")


def _make_test_depth(path: Path, contig_ids: list, n_samples: int = 3):
    """生成测试 JGI depth 文件。"""
    lines = ["contigName\tcontigLen\ttotalAvgDepth"]
    for j in range(n_samples):
        lines[0] += f"\tsample{j+1}.bam\tsample{j+1}.bam-var"

    for i, cid in enumerate(contig_ids):
        length = 5000 + i * 100
        # 模拟 2-3 个 bin 的覆盖度模式
        bin_id = i % 3
        base_cov = [10.0, 25.0, 40.0][bin_id]
        covs = [base_cov * (1 + 0.1 * np.random.randn()) for _ in range(n_samples)]
        total_avg = np.mean(covs)
        line = f"{cid}\t{length}\t{total_avg:.2f}"
        for cov in covs:
            var = cov * 0.1
            line += f"\t{cov:.2f}\t{var:.2f}"
        lines.append(line)

    path.write_text("\n".join(lines), encoding="utf-8")


def _make_test_busco(path: Path, contig_ids: list, n_genomes: int = 3):
    """
    生成测试 BUSCO full_table.tsv。
    每个 genome 有一个主要 anchor contig（集中 ≥5 个 BUSCOs），
    确保能生成有效的 bin seeds。
    """
    lines = [
        "# BUSCO version is: 5.4.0",
        "# The lineage dataset is: eukaryota_odb10 (Creation date: 2020-09-10, number of genomes: 70, number of BUSCOs: 255)",
        "# Busco id\tStatus\tSequence\tScore\tLength\tOrthoDB url\tDescription",
    ]

    busco_id = 0
    for genome_idx in range(n_genomes):
        # 每个 genome 分配一些 contigs
        genome_contigs = [
            cid for i, cid in enumerate(contig_ids)
            if i % n_genomes == genome_idx
        ][:15]  # 每个 genome 最多 15 条 contigs

        if not genome_contigs:
            continue

        # 选择一个主要 anchor contig（集中 ≥5 个 BUSCOs）
        anchor_contig = genome_contigs[0]

        # 在 anchor contig 上放置 5-8 个 Complete BUSCO
        n_anchor_buscos = min(8, 5 + genome_idx)
        for _ in range(n_anchor_buscos):
            lines.append(
                f"b{busco_id}\tComplete\t{anchor_contig}\t1500.0\t450\t"
                f"https://example.com\tTest gene {busco_id}"
            )
            busco_id += 1

        # 在其他 contigs 上随机分布剩余 BUSCOs
        for _ in range(5):
            if len(genome_contigs) > 1:
                cid = np.random.choice(genome_contigs[1:])
                lines.append(
                    f"b{busco_id}\tComplete\t{cid}\t1500.0\t450\t"
                    f"https://example.com\tTest gene {busco_id}"
                )
                busco_id += 1

        # 2 个 Duplicated BUSCO（跨 2 条 contigs）
        for _ in range(2):
            if len(genome_contigs) < 2:
                break
            c1, c2 = np.random.choice(genome_contigs, size=2, replace=False)
            lines.append(
                f"b{busco_id}\tDuplicated\t{c1}\t1400.0\t450\t"
                f"https://example.com\tTest gene {busco_id}"
            )
            lines.append(
                f"b{busco_id}\tDuplicated\t{c2}\t1350.0\t450\t"
                f"https://example.com\tTest gene {busco_id}"
            )
            busco_id += 1

    path.write_text("\n".join(lines), encoding="utf-8")


# ──────────────────────────────────────────────────────────────
# 测试类
# ──────────────────────────────────────────────────────────────

class TestPipelineBasic:
    """基础流程测试（不带 BUSCO）。"""

    def test_minimal_run(self):
        """测试最小输入（仅 fasta + depth）。"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "contigs.fa"
            depth = tmp / "depth.tsv"
            output = tmp / "out"

            # 生成测试数据
            _make_test_fasta(fasta, n_contigs=30, contig_len=3000)
            contig_ids = [f"contig_{i}" for i in range(30)]
            _make_test_depth(depth, contig_ids, n_samples=2)

            # 配置并运行
            config = EukBinConfig(
                fasta_file=str(fasta),
                depth_file=str(depth),
                output_dir=str(output),
                n_bins=3,  # 手动指定（无 BUSCO 时必需）
                n_epochs=5,  # 快速测试
                threads=2,
                seed=42,
            )

            pipeline = EukBinPipeline(config)
            result = pipeline.run()

            # 验证结果
            assert result.assignments is not None
            assert len(result.assignments) > 0
            assert result.n_bins == 3
            assert result.feature_matrix is not None
            assert result.embeddings is not None

            # 验证输出文件
            assert (output / "bin_assignments.tsv").exists()
            assert (output / "pipeline_stats.json").exists()

    def test_no_merge_no_split(self):
        """测试禁用精修。"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "contigs.fa"
            depth = tmp / "depth.tsv"
            output = tmp / "out"

            _make_test_fasta(fasta, n_contigs=20)
            contig_ids = [f"contig_{i}" for i in range(20)]
            _make_test_depth(depth, contig_ids)

            config = EukBinConfig(
                fasta_file=str(fasta),
                depth_file=str(depth),
                output_dir=str(output),
                n_bins=2,
                n_epochs=3,
                do_merge=False,
                do_split=False,
                do_haplotig=False,
            )

            pipeline = EukBinPipeline(config)
            result = pipeline.run()

            # 即使禁用精修，assignments 应该存在（来自初始聚类）
            assert result.assignments is not None
            assert len(result.assignments) > 0


class TestPipelineWithBUSCO:
    """带 BUSCO 约束的完整流程测试。"""

    def test_full_pipeline_with_busco(self):
        """测试完整流程（fasta + depth + BUSCO）。"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "contigs.fa"
            depth = tmp / "depth.tsv"
            busco = tmp / "full_table.tsv"
            output = tmp / "out"

            # 生成测试数据
            n_contigs = 50
            _make_test_fasta(fasta, n_contigs=n_contigs)
            contig_ids = [f"contig_{i}" for i in range(n_contigs)]
            _make_test_depth(depth, contig_ids, n_samples=3)
            _make_test_busco(busco, contig_ids, n_genomes=3)

            # 配置并运行
            config = EukBinConfig(
                fasta_file=str(fasta),
                depth_file=str(depth),
                busco_file=str(busco),
                output_dir=str(output),
                n_epochs=10,
                threads=2,
                seed=42,
            )

            pipeline = EukBinPipeline(config)
            result = pipeline.run()

            # 验证 BUSCO 处理
            assert result.busco_result is not None
            assert result.busco_constraints is not None
            assert result.bin_seeds is not None
            assert result.n_bins >= 1

            # 验证训练
            assert result.vae_model is not None
            assert result.trainer is not None
            assert result.embeddings is not None

            # 验证分箱
            assert result.assignments is not None
            assert len(result.assignments) > 0

            # 验证精修
            assert result.refined_assignments is not None
            assert result.refinement is not None

            # 验证输出文件
            assert (output / "bin_assignments.tsv").exists()
            assert (output / "pipeline_stats.json").exists()

    def test_n_bins_auto_estimation(self):
        """测试自动推断 bin 数量（通过 BUSCO）。"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "contigs.fa"
            depth = tmp / "depth.tsv"
            busco = tmp / "full_table.tsv"
            output = tmp / "out"

            _make_test_fasta(fasta, n_contigs=40)
            contig_ids = [f"contig_{i}" for i in range(40)]
            _make_test_depth(depth, contig_ids)
            _make_test_busco(busco, contig_ids, n_genomes=2)

            config = EukBinConfig(
                fasta_file=str(fasta),
                depth_file=str(depth),
                busco_file=str(busco),
                output_dir=str(output),
                n_bins=None,  # 自动推断
                n_epochs=5,
            )

            pipeline = EukBinPipeline(config)
            result = pipeline.run()

            # 应该自动推断出 ~2 个 bins
            assert result.n_bins >= 1
            assert result.estimated_n_genomes is not None


class TestPipelineOutput:
    """输出文件测试。"""

    def test_fasta_bins_export(self):
        """测试 FASTA bin 文件输出。"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "contigs.fa"
            depth = tmp / "depth.tsv"
            output = tmp / "out"

            _make_test_fasta(fasta, n_contigs=20)
            contig_ids = [f"contig_{i}" for i in range(20)]
            _make_test_depth(depth, contig_ids)

            config = EukBinConfig(
                fasta_file=str(fasta),
                depth_file=str(depth),
                output_dir=str(output),
                n_bins=2,
                n_epochs=3,
                save_fasta_bins=True,
            )

            pipeline = EukBinPipeline(config)
            result = pipeline.run()

            # 验证 bins/ 目录
            bins_dir = output / "bins"
            assert bins_dir.exists()
            fasta_files = list(bins_dir.glob("bin.*.fa"))  # 注意文件名格式：bin.0.fa, bin.1.fa
            assert len(fasta_files) >= 1, f"Expected FASTA bins but found: {list(bins_dir.iterdir())}"

    def test_no_fasta_bins_export(self):
        """测试禁用 FASTA bin 输出。"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "contigs.fa"
            depth = tmp / "depth.tsv"
            output = tmp / "out"

            _make_test_fasta(fasta, n_contigs=20)
            contig_ids = [f"contig_{i}" for i in range(20)]
            _make_test_depth(depth, contig_ids)

            config = EukBinConfig(
                fasta_file=str(fasta),
                depth_file=str(depth),
                output_dir=str(output),
                n_bins=2,
                n_epochs=3,
                save_fasta_bins=False,
            )

            pipeline = EukBinPipeline(config)
            result = pipeline.run()

            # 不应有 bins/ 目录
            bins_dir = output / "bins"
            assert not bins_dir.exists()

    def test_save_embeddings(self):
        """测试保存 VAE 嵌入。"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "contigs.fa"
            depth = tmp / "depth.tsv"
            output = tmp / "out"

            _make_test_fasta(fasta, n_contigs=20)
            contig_ids = [f"contig_{i}" for i in range(20)]
            _make_test_depth(depth, contig_ids)

            config = EukBinConfig(
                fasta_file=str(fasta),
                depth_file=str(depth),
                output_dir=str(output),
                n_bins=2,
                n_epochs=3,
                save_embeddings=True,
            )

            pipeline = EukBinPipeline(config)
            result = pipeline.run()

            # 验证 embeddings.npz
            emb_file = output / "embeddings.npz"
            assert emb_file.exists()
            data = np.load(emb_file)
            assert "embeddings" in data
            assert "contig_ids" in data


class TestPipelineBenchmark:
    """Benchmark 集成测试。"""

    def test_benchmark_with_external_tools(self):
        """测试外部工具对比（模拟）。"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "contigs.fa"
            depth = tmp / "depth.tsv"
            busco = tmp / "full_table.tsv"
            output = tmp / "out"

            # 模拟外部工具结果
            ext_tool_result = tmp / "metabat_bins.tsv"
            n_contigs = 30
            _make_test_fasta(fasta, n_contigs=n_contigs)
            contig_ids = [f"contig_{i}" for i in range(n_contigs)]
            _make_test_depth(depth, contig_ids)
            _make_test_busco(busco, contig_ids, n_genomes=2)

            # 写入假的 MetaBAT2 结果
            ext_lines = ["contig_id\tbin_id"]
            for i, cid in enumerate(contig_ids[:20]):
                ext_lines.append(f"{cid}\t{i % 2}")
            ext_tool_result.write_text("\n".join(ext_lines), encoding="utf-8")

            config = EukBinConfig(
                fasta_file=str(fasta),
                depth_file=str(depth),
                busco_file=str(busco),
                output_dir=str(output),
                benchmark_results={"MetaBAT2": str(ext_tool_result)},
                n_epochs=5,
            )

            pipeline = EukBinPipeline(config)
            result = pipeline.run()

            # 验证 benchmark 报告
            assert result.benchmark_report is not None
            assert "EukBin" in result.benchmark_report.tool_metrics
            assert "MetaBAT2" in result.benchmark_report.tool_metrics

            # 验证报告文件
            report_dir = output / "benchmark_report"
            assert report_dir.exists()
            assert (report_dir / "report.txt").exists()
            assert (report_dir / "summary.tsv").exists()


class TestPipelineErrors:
    """错误处理测试。"""

    def test_missing_fasta(self):
        """测试缺失 FASTA 文件。"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            depth = tmp / "depth.tsv"
            output = tmp / "out"

            config = EukBinConfig(
                fasta_file=str(tmp / "missing.fa"),
                depth_file=str(depth),
                output_dir=str(output),
                n_bins=2,
            )

            pipeline = EukBinPipeline(config)

            with pytest.raises(FileNotFoundError):
                pipeline.run()

    def test_no_n_bins_no_busco(self):
        """测试无 BUSCO 且不指定 n_bins（应报错）。"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "contigs.fa"
            depth = tmp / "depth.tsv"
            output = tmp / "out"

            _make_test_fasta(fasta, n_contigs=20)
            contig_ids = [f"contig_{i}" for i in range(20)]
            _make_test_depth(depth, contig_ids)

            config = EukBinConfig(
                fasta_file=str(fasta),
                depth_file=str(depth),
                output_dir=str(output),
                n_bins=None,  # 不指定
                busco_file=None,  # 无 BUSCO
            )

            pipeline = EukBinPipeline(config)

            with pytest.raises(ValueError, match="必须提供"):
                pipeline.run()


class TestResultSummary:
    """Result 对象测试。"""

    def test_result_summary(self):
        """测试 result.summary() 生成。"""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            fasta = tmp / "contigs.fa"
            depth = tmp / "depth.tsv"
            output = tmp / "out"

            _make_test_fasta(fasta, n_contigs=20)
            contig_ids = [f"contig_{i}" for i in range(20)]
            _make_test_depth(depth, contig_ids)

            config = EukBinConfig(
                fasta_file=str(fasta),
                depth_file=str(depth),
                output_dir=str(output),
                n_bins=2,
                n_epochs=3,
            )

            pipeline = EukBinPipeline(config)
            result = pipeline.run()

            summary = result.summary()
            assert "EukBin 分析结果" in summary
            assert "分箱数" in summary
