"""
__main__.py — EukBin 命令行入口

使用方式：
  python -m eukbin run --fasta contigs.fa --depth depth.tsv \
                       --busco full_table.tsv --output eukbin_out

子命令：
  run       完整分箱流程（M1→M6）
  evaluate  对已有分箱结果进行质量评估
  report    对多工具分箱结果生成比较报告
"""

import argparse
import logging
import sys
from pathlib import Path

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# 子命令：run
# ──────────────────────────────────────────────────────────────

def cmd_run(args):
    """完整 EukBin 分箱流程。"""
    from .pipeline import EukBinConfig, EukBinPipeline

    # 解析外部工具结果（--benchmark tool:path 格式）
    benchmark = {}
    for entry in (args.benchmark or []):
        if ':' not in entry:
            print(f"警告：跳过无效 --benchmark 参数 '{entry}'（需要 'tool:path' 格式）")
            continue
        tool, path = entry.split(':', 1)
        benchmark[tool] = path

    config = EukBinConfig(
        fasta_file=args.fasta,
        depth_file=args.depth,
        output_dir=args.output,
        busco_file=args.busco,
        tiara_file=args.tiara,
        gff_file=args.gff,
        benchmark_results=benchmark,
        min_contig_len=args.min_contig_len,
        depth_format=args.depth_format,
        total_busco_genes=args.total_busco_genes,
        n_bins=args.n_bins,
        latent_dim=args.latent_dim,
        n_epochs=args.epochs,
        batch_size=args.batch_size,
        learning_rate=args.lr,
        beta=args.beta,
        lambda_cl=args.lambda_cl,
        cl_margin=args.cl_margin,
        do_merge=not args.no_merge,
        do_split=not args.no_split,
        do_haplotig=not args.no_haplotig,
        save_fasta_bins=not args.no_fasta_bins,
        save_embeddings=args.save_embeddings,
        threads=args.threads,
        seed=args.seed,
        device=args.device,
    )

    pipeline = EukBinPipeline(config)
    result = pipeline.run()

    # 打印输出文件列表
    print("\n输出文件：")
    for key, path in result.output_files.items():
        print(f"  {key:<20} {path}")

    return 0 if result.assignments else 1


# ──────────────────────────────────────────────────────────────
# 子命令：evaluate
# ──────────────────────────────────────────────────────────────

def cmd_evaluate(args):
    """对已有分箱结果进行 BUSCO 质量评估。"""
    from .benchmark.evaluator import evaluate_bin_set
    from .benchmark.runners import (
        _parse_fasta_bins, _parse_concoct_csv, _parse_vamb_tsv, _parse_eukbin_tsv
    )
    from .seeds.busco_seeds import BuscoParser

    # 解析分箱结果
    p = Path(args.bins)
    if p.is_dir():
        assignments = _parse_fasta_bins(str(p))
    elif p.suffix.lower() == '.csv':
        assignments = _parse_concoct_csv(str(p))
    else:
        # TSV 文件：尝试智能检测格式
        # 先尝试 EukBin 格式（有 header: contig_id\tbin_id\tlength）
        try:
            with open(str(p), 'r') as f:
                first_line = f.readline().strip()
                # 检查是否为 EukBin 格式的 header
                if first_line.lower().startswith('contig'):
                    assignments = _parse_eukbin_tsv(str(p))
                else:
                    # VAMB 格式（无 header）
                    assignments = _parse_vamb_tsv(str(p))
        except Exception:
            # 如果检测失败，默认尝试 VAMB 格式
            assignments = _parse_vamb_tsv(str(p))

    if not assignments:
        print("错误：无法解析分箱文件")
        return 1

    # 读 contig 长度（从 FASTA）
    contig_lengths = {}
    if args.fasta:
        from .features.extractor import read_fasta
        _, contig_lengths = read_fasta(args.fasta)

    # 解析 BUSCO
    busco_result = None
    if args.busco:
        busco_result = BuscoParser(args.busco).parse()

    metrics = evaluate_bin_set(
        tool_name=args.tool_name or p.name,
        assignments=assignments,
        busco_result=busco_result,
        contig_lengths=contig_lengths,
        total_busco_genes=args.total_busco_genes,
    )

    # 打印结果
    print(f"\n{'─'*60}")
    print(f"工具：{metrics.tool_name}")
    print(f"Bins 总数：{metrics.n_bins}")
    print(f"  HQ (≥90% comp, ≤5% cont):  {metrics.n_hq}")
    print(f"  MQ (≥50% comp, ≤10% cont): {metrics.n_mq}")
    print(f"  LQ:                         {metrics.n_lq}")
    print(f"  NoBUSCO:                    {metrics.n_no_busco}")
    print(f"平均完整度：{metrics.mean_completeness:.1%}")
    print(f"平均污染度：{metrics.mean_contamination:.1%}")
    print(f"总分箱量：  {metrics.total_binned_bp/1e6:.1f} Mb")
    print(f"{'─'*60}")

    return 0


# ──────────────────────────────────────────────────────────────
# 子命令：report
# ──────────────────────────────────────────────────────────────

def cmd_report(args):
    """对多工具分箱结果生成比较报告。"""
    from .benchmark.report import build_report
    from .benchmark.runners import (
        _parse_fasta_bins, _parse_concoct_csv, _parse_vamb_tsv, _parse_eukbin_tsv
    )
    from .seeds.busco_seeds import BuscoParser

    # 解析 BUSCO
    busco_result = None
    if args.busco:
        busco_result = BuscoParser(args.busco).parse()

    # 读 contig 长度
    contig_lengths = {}
    if args.fasta:
        from .features.extractor import read_fasta
        _, contig_lengths = read_fasta(args.fasta)

    # 加载所有工具结果（tool:path 格式）
    tool_results = {}
    for entry in (args.tools or []):
        if ':' not in entry:
            print(f"跳过：{entry}（需要 'tool:path' 格式）")
            continue
        tool, path = entry.split(':', 1)
        p = Path(path)
        if p.is_dir():
            asgn = _parse_fasta_bins(str(p))
        elif p.suffix.lower() == '.csv':
            asgn = _parse_concoct_csv(str(p))
        else:
            # TSV 文件：智能检测格式
            try:
                with open(str(p), 'r') as f:
                    first_line = f.readline().strip()
                    # 检查是否为 EukBin 格式的 header
                    if first_line.lower().startswith('contig'):
                        asgn = _parse_eukbin_tsv(str(p))
                    else:
                        # VAMB 格式（无 header）
                        asgn = _parse_vamb_tsv(str(p))
            except Exception:
                asgn = _parse_vamb_tsv(str(p))
        tool_results[tool] = asgn
        print(f"  加载 {tool}: {len(set(asgn.values()))} bins")

    if not tool_results:
        print("错误：没有有效的工具结果")
        return 1

    report = build_report(
        tool_results=tool_results,
        busco_result=busco_result,
        contig_lengths=contig_lengths,
        total_busco_genes=args.total_busco_genes,
        sample_name=args.sample_name or "sample",
    )

    print("\n" + report.text_report())

    if args.output:
        report.save(args.output)
        print(f"\n报告已保存到：{args.output}")

    return 0


# ──────────────────────────────────────────────────────────────
# 参数解析
# ──────────────────────────────────────────────────────────────

def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="eukbin",
        description="EukBin — 真核微生物宏基因组分箱工具",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
示例：
  # 完整流程
  python -m eukbin run \\
    --fasta contigs.fa --depth depth.tsv \\
    --busco full_table.tsv --output eukbin_out \\
    --n-bins 5

  # 仅评估
  python -m eukbin evaluate \\
    --bins metabat_bins/ --busco full_table.tsv \\
    --fasta contigs.fa

  # 多工具对比报告
  python -m eukbin report \\
    --tools EukBin:eukbin_out/bin_assignments.tsv \\
            MetaBAT2:metabat_bins/ \\
    --busco full_table.tsv --fasta contigs.fa \\
    --output comparison_report/
""",
    )
    sub = parser.add_subparsers(dest="command", help="子命令")

    # ── run ──────────────────────────────────────────────────
    p_run = sub.add_parser("run", help="完整分箱流程（M1→M6）")

    # 必需输入
    p_run.add_argument("--fasta", required=True, metavar="FILE",
                       help="组装 FASTA 文件")
    p_run.add_argument("--depth", required=True, metavar="FILE",
                       help="JGI 格式覆盖度文件（jgi_summarize_bam_contig_depths 输出）")
    p_run.add_argument("--output", "-o", default="eukbin_out", metavar="DIR",
                       help="输出目录（默认: eukbin_out）")

    # 可选输入
    p_run.add_argument("--busco", metavar="FILE",
                       help="BUSCO full_table.tsv（强烈推荐，提供约束和锚点）")
    p_run.add_argument("--tiara", metavar="FILE",
                       help="Tiara 分类结果（用于细胞器 contig 过滤）")
    p_run.add_argument("--gff", metavar="FILE",
                       help="基因预测 GFF3 文件（提供基因密度特征）")
    p_run.add_argument("--benchmark", nargs="+", metavar="TOOL:PATH",
                       help="外部工具结果（格式：MetaBAT2:/path/to/bins/）")

    # 特征参数
    grp_feat = p_run.add_argument_group("特征提取")
    grp_feat.add_argument("--min-contig-len", type=int, default=1000,
                          help="最小 contig 长度（默认: 1000）")
    grp_feat.add_argument("--depth-format", choices=["jgi", "simple"],
                          default="jgi", help="覆盖度文件格式（默认: jgi）")
    grp_feat.add_argument("--total-busco-genes", type=int, default=255,
                          help="BUSCO 数据集总基因数（默认: 255 for eukaryota_odb10）")

    # VAE 参数
    grp_vae = p_run.add_argument_group("VAE 训练")
    grp_vae.add_argument("--n-bins", type=int, default=None,
                         help="目标 bin 数（默认: 由 BUSCO 自动推断）")
    grp_vae.add_argument("--latent-dim", type=int, default=32,
                         help="潜变量维度（默认: 32）")
    grp_vae.add_argument("--epochs", type=int, default=300,
                         help="训练轮数（默认: 300）")
    grp_vae.add_argument("--batch-size", type=int, default=256,
                         help="批大小（默认: 256）")
    grp_vae.add_argument("--lr", type=float, default=1e-3,
                         help="学习率（默认: 1e-3）")
    grp_vae.add_argument("--beta", type=float, default=1.0,
                         help="KL 损失权重 β（默认: 1.0）")
    grp_vae.add_argument("--lambda-cl", type=float, default=2.0,
                         help="Cannot-link 损失权重（默认: 2.0）")
    grp_vae.add_argument("--cl-margin", type=float, default=4.0,
                         help="Cannot-link 排斥间距（默认: 4.0）")

    # 精修参数
    grp_ref = p_run.add_argument_group("精修")
    grp_ref.add_argument("--no-merge", action="store_true",
                         help="禁用 bin 合并")
    grp_ref.add_argument("--no-split", action="store_true",
                         help="禁用 bin 分裂")
    grp_ref.add_argument("--no-haplotig", action="store_true",
                         help="禁用 haplotig 检测")

    # 输出控制
    grp_out = p_run.add_argument_group("输出")
    grp_out.add_argument("--no-fasta-bins", action="store_true",
                         help="不输出各 bin 的 FASTA 文件")
    grp_out.add_argument("--save-embeddings", action="store_true",
                         help="保存 VAE 潜变量嵌入（.npz）")

    # 系统参数
    grp_sys = p_run.add_argument_group("系统")
    grp_sys.add_argument("--threads", type=int, default=8)
    grp_sys.add_argument("--seed", type=int, default=42)
    grp_sys.add_argument("--device", default="auto",
                         choices=["auto", "cpu", "cuda", "mps"],
                         help="计算设备（默认: auto）")

    # ── evaluate ──────────────────────────────────────────────
    p_eval = sub.add_parser("evaluate", help="评估分箱质量")
    p_eval.add_argument("--bins", required=True, metavar="FILE_OR_DIR",
                        help="分箱结果（目录=MetaBAT2/MaxBin2，.csv=CONCOCT，.tsv=VAMB/EukBin）")
    p_eval.add_argument("--busco", metavar="FILE", help="BUSCO full_table.tsv")
    p_eval.add_argument("--fasta", metavar="FILE", help="原始 FASTA（用于 contig 长度）")
    p_eval.add_argument("--tool-name", metavar="NAME", help="工具名称（用于报告）")
    p_eval.add_argument("--total-busco-genes", type=int, default=255)

    # ── report ──────────────────────────────────────────────
    p_rep = sub.add_parser("report", help="多工具比较报告")
    p_rep.add_argument("--tools", nargs="+", metavar="TOOL:PATH", required=True,
                       help="工具结果列表，格式：ToolName:/path/to/result")
    p_rep.add_argument("--busco", metavar="FILE")
    p_rep.add_argument("--fasta", metavar="FILE")
    p_rep.add_argument("--output", "-o", metavar="DIR", help="报告输出目录")
    p_rep.add_argument("--sample-name", metavar="NAME", help="样本名称")
    p_rep.add_argument("--total-busco-genes", type=int, default=255)

    return parser


def main():
    parser = build_parser()
    args = parser.parse_args()

    if args.command is None:
        parser.print_help()
        return 1

    dispatch = {
        "run":      cmd_run,
        "evaluate": cmd_evaluate,
        "report":   cmd_report,
    }
    return dispatch[args.command](args)


if __name__ == "__main__":
    sys.exit(main())
