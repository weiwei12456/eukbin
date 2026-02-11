"""
EukBin — 真核微生物宏基因组分箱工具

核心创新：
  1. Repeat-masked TNF: 仅在非重复区域计算四核苷酸频率
  2. BUSCO-guided constraints: 利用 BUSCO 标记基因生成约束和锚点
  3. Constrained VAE: 带对比损失的变分自编码器
  4. Ploidy-aware refinement: 倍性感知的 bin 合并/分裂/单倍型检测

主要模块：
  - features: 特征提取（TNF, coverage, GC, gene density）
  - seeds: BUSCO 种子和约束生成
  - model: Constrained VAE 训练和聚类
  - refinement: Ploidy-aware bin 精修
  - benchmark: 多工具对比评估
  - pipeline: 完整分箱流程

使用示例：
    from eukbin import EukBinConfig, EukBinPipeline

    config = EukBinConfig(
        fasta_file="contigs.fa",
        depth_file="depth.tsv",
        output_dir="eukbin_out",
        busco_file="full_table.tsv",
    )
    pipeline = EukBinPipeline(config)
    result = pipeline.run()

命令行使用：
    python -m eukbin run --fasta contigs.fa --depth depth.tsv \\
                          --busco full_table.tsv --output eukbin_out
"""

__version__ = "0.1.0"
__author__ = "EukBin Development Team"

# ── 主要流程接口 ──────────────────────────────────────────────
from .pipeline import EukBinConfig, EukBinResult, EukBinPipeline

# ── 特征提取 ──────────────────────────────────────────────────
from .features import EukBinExtractor, EukBinFeatures

# ── BUSCO 种子 ───────────────────────────────────────────────
from .seeds import (
    BuscoParser, BuscoParseResult,
    generate_constraints, estimate_genome_count, find_bin_seeds,
    process_busco,
)

# ── VAE 模型 ─────────────────────────────────────────────────
from .model import EukBinVAE, EukBinTrainer, TrainConfig

# ── 精修 ─────────────────────────────────────────────────────
from .refinement import BinRefiner, BinQuality, HaplotigGroup

# ── 基准评估 ─────────────────────────────────────────────────
from .benchmark import (
    evaluate_bin_set, compare_tools,
    ToolBinSetMetrics, SingleBinMetrics,
    build_report, BenchmarkReport,
)

__all__ = [
    # 版本信息
    "__version__",
    "__author__",

    # 主流程
    "EukBinConfig",
    "EukBinResult",
    "EukBinPipeline",

    # 特征提取
    "EukBinExtractor",
    "EukBinFeatures",

    # BUSCO 种子
    "BuscoParser",
    "BuscoParseResult",
    "generate_constraints",
    "estimate_genome_count",
    "find_bin_seeds",
    "process_busco",

    # VAE 模型
    "EukBinVAE",
    "EukBinTrainer",
    "TrainConfig",

    # 精修
    "BinRefiner",
    "BinQuality",
    "HaplotigGroup",

    # 基准评估
    "evaluate_bin_set",
    "compare_tools",
    "ToolBinSetMetrics",
    "SingleBinMetrics",
    "build_report",
    "BenchmarkReport",
]
