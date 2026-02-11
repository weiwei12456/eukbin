#!/usr/bin/env python3
"""
api_example.py — EukBin Python API 使用示例

展示如何通过 Python API 调用 EukBin，而不是使用命令行。
适用于需要集成到更大的分析流程中的场景。
"""

from pathlib import Path
from eukbin import EukBinConfig, EukBinPipeline

# ──────────────────────────────────────────────────────────────
# 示例 1: 基础用法
# ──────────────────────────────────────────────────────────────

def example_basic():
    """最简单的使用示例。"""
    print("=" * 60)
    print("示例 1: 基础用法")
    print("=" * 60)

    # 配置参数
    config = EukBinConfig(
        fasta_file="data/assembly.fa",
        depth_file="data/depth.tsv",
        busco_file="data/full_table.tsv",
        output_dir="output/basic_run",
        n_epochs=100,  # 快速测试用较少的 epochs
        threads=8,
    )

    # 运行 pipeline
    pipeline = EukBinPipeline(config)
    result = pipeline.run()

    # 查看结果摘要
    print(result.summary())

    # 访问结果数据
    print(f"\n分箱结果:")
    print(f"  - 总 bins: {result.n_bins}")
    print(f"  - 分箱 contigs: {len(result.assignments)}")
    if result.busco_result:
        print(f"  - BUSCO 完整度: {result.busco_result.completeness:.1%}")

    # 输出文件路径
    print(f"\n输出文件:")
    for key, path in result.output_files.items():
        print(f"  - {key}: {path}")


# ──────────────────────────────────────────────────────────────
# 示例 2: 完整配置（所有参数）
# ──────────────────────────────────────────────────────────────

def example_full_config():
    """展示所有可配置参数。"""
    print("\n" + "=" * 60)
    print("示例 2: 完整配置")
    print("=" * 60)

    config = EukBinConfig(
        # ── 必需输入 ──
        fasta_file="data/assembly.fa",
        depth_file="data/depth.tsv",
        output_dir="output/full_config_run",

        # ── 可选输入 ──
        busco_file="data/full_table.tsv",
        tiara_file="data/tiara_out.txt",
        gff_file="data/genes.gff",

        # ── 特征提取参数 ──
        min_contig_len=2000,
        depth_format="jgi",
        dust_threshold=2.0,
        use_tiara_filter=True,

        # ── BUSCO 参数 ──
        total_busco_genes=255,
        min_anchor_buscos=3,
        min_cl_buscos=1,

        # ── VAE 训练参数 ──
        n_bins=None,  # 自动推断
        latent_dim=64,
        n_epochs=500,
        batch_size=256,
        learning_rate=1e-3,
        beta=1.0,
        lambda_cl=3.0,
        lambda_ml=0.5,
        cl_margin=4.0,
        beta_warmup_epochs=50,
        early_stop_patience=50,

        # ── 精修参数 ──
        do_merge=True,
        do_split=True,
        do_haplotig=True,
        merge_cov_threshold=0.85,
        merge_tnf_threshold=0.08,
        split_contamination_threshold=0.3,

        # ── 输出控制 ──
        save_fasta_bins=True,
        save_embeddings=True,

        # ── 系统参数 ──
        threads=16,
        seed=42,
        device="cuda",  # 使用 GPU 加速
    )

    pipeline = EukBinPipeline(config)
    result = pipeline.run()

    print(result.summary())


# ──────────────────────────────────────────────────────────────
# 示例 3: 仅评估模式（不运行分箱）
# ──────────────────────────────────────────────────────────────

def example_evaluate_only():
    """评估已有的分箱结果。"""
    print("\n" + "=" * 60)
    print("示例 3: 评估已有分箱结果")
    print("=" * 60)

    from eukbin import evaluate_bin_set
    from eukbin.seeds import BuscoParser
    from eukbin.features import read_fasta

    # 读取分箱结果（TSV 格式）
    assignments = {}
    with open("data/external_bins.tsv") as f:
        next(f)  # 跳过表头
        for line in f:
            contig_id, bin_id = line.strip().split("\t")[:2]
            assignments[contig_id] = int(bin_id)

    # 读取 BUSCO 结果
    busco_result = BuscoParser("data/full_table.tsv").parse()

    # 读取 contig 长度
    _, contig_lengths = read_fasta("data/assembly.fa")

    # 评估
    metrics = evaluate_bin_set(
        tool_name="ExternalTool",
        assignments=assignments,
        busco_result=busco_result,
        contig_lengths=contig_lengths,
        total_busco_genes=255,
    )

    # 打印结果
    print(f"\n工具：{metrics.tool_name}")
    print(f"总 bins：{metrics.n_bins}")
    print(f"  HQ: {metrics.n_hq}")
    print(f"  MQ: {metrics.n_mq}")
    print(f"  LQ: {metrics.n_lq}")
    print(f"平均完整度：{metrics.mean_completeness:.1%}")
    print(f"平均污染度：{metrics.mean_contamination:.1%}")


# ──────────────────────────────────────────────────────────────
# 示例 4: 多工具对比
# ──────────────────────────────────────────────────────────────

def example_benchmark():
    """对比多个分箱工具的结果。"""
    print("\n" + "=" * 60)
    print("示例 4: 多工具对比")
    print("=" * 60)

    from eukbin import build_report
    from eukbin.benchmark import _parse_fasta_bins, _parse_vamb_tsv
    from eukbin.seeds import BuscoParser
    from eukbin.features import read_fasta

    # 读取各工具结果
    tool_results = {
        "EukBin": _parse_vamb_tsv("output/basic_run/bin_assignments.tsv"),
        "MetaBAT2": _parse_fasta_bins("data/metabat_bins/"),
        "VAMB": _parse_vamb_tsv("data/vamb_clusters.tsv"),
    }

    # 读取 BUSCO 和 contig 信息
    busco_result = BuscoParser("data/full_table.tsv").parse()
    _, contig_lengths = read_fasta("data/assembly.fa")

    # 生成对比报告
    report = build_report(
        tool_results=tool_results,
        busco_result=busco_result,
        contig_lengths=contig_lengths,
        total_busco_genes=255,
        sample_name="SampleA",
    )

    # 打印报告
    print(report.text_report())

    # 保存报告
    report.save("output/comparison_report/")
    print("\n报告已保存到: output/comparison_report/")


# ──────────────────────────────────────────────────────────────
# 示例 5: 访问中间结果
# ──────────────────────────────────────────────────────────────

def example_intermediate_results():
    """访问 pipeline 各步骤的中间结果。"""
    print("\n" + "=" * 60)
    print("示例 5: 访问中间结果")
    print("=" * 60)

    config = EukBinConfig(
        fasta_file="data/assembly.fa",
        depth_file="data/depth.tsv",
        busco_file="data/full_table.tsv",
        output_dir="output/intermediate_run",
        save_embeddings=True,
    )

    pipeline = EukBinPipeline(config)
    result = pipeline.run()

    # 访问各步骤结果
    print("\n1. 特征提取结果:")
    if result.features:
        print(f"   - Contigs: {len(result.features.contig_ids)}")
        print(f"   - 特征维度: {result.features.combined_features.shape}")
        print(f"   - TNF: {result.features.tnf.shape}")
        print(f"   - Coverage: {result.features.coverage.shape}")

    print("\n2. BUSCO 种子:")
    if result.busco_result:
        print(f"   - Complete: {result.busco_result.n_complete}")
        print(f"   - Duplicated: {result.busco_result.n_duplicated}")
        print(f"   - 估计物种数: {len(result.bin_seeds)}")

    if result.busco_constraints:
        print(f"   - Cannot-link 对: {result.busco_constraints.n_cannot_link}")
        print(f"   - Anchor contigs: {result.busco_constraints.n_anchors}")

    print("\n3. VAE 训练:")
    if result.vae_model:
        print(f"   - 模型参数量: {result.vae_model.n_parameters():,}")
    if result.embeddings is not None:
        print(f"   - 嵌入维度: {result.embeddings.shape}")

    print("\n4. 精修结果:")
    if result.refinement:
        print(f"   - 合并次数: {result.refinement.n_merges}")
        print(f"   - 分裂次数: {result.refinement.n_splits}")
        print(f"   - 检测到的 haplotigs: {len(result.refinement.haplotig_groups)}")

    print("\n5. 质量评估:")
    if result.eukbin_metrics:
        m = result.eukbin_metrics
        print(f"   - HQ bins: {m.n_hq}")
        print(f"   - MQ bins: {m.n_mq}")
        print(f"   - 平均完整度: {m.mean_completeness:.1%}")


# ──────────────────────────────────────────────────────────────
# 主函数
# ──────────────────────────────────────────────────────────────

def main():
    """运行所有示例（根据需要注释掉部分）。"""

    # 检查数据文件是否存在
    data_dir = Path("data")
    if not data_dir.exists():
        print("错误：data/ 目录不存在")
        print("请先准备以下文件：")
        print("  - data/assembly.fa")
        print("  - data/depth.tsv")
        print("  - data/full_table.tsv")
        return

    # 运行示例（根据需要选择）
    # example_basic()
    # example_full_config()
    # example_evaluate_only()
    # example_benchmark()
    # example_intermediate_results()

    print("\n" + "=" * 60)
    print("提示：请取消注释上面的示例函数来运行")
    print("=" * 60)


if __name__ == "__main__":
    main()
