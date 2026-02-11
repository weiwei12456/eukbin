"""
pipeline.py — EukBin 端到端分箱流程

将 M1~M6 串成完整的分析流程：

  Step 1  特征提取   EukBinExtractor  → EukBinFeatures
  Step 2  BUSCO 种子  BuscoParser      → BuscoConstraints + BinSeeds
  Step 3  VAE 训练   EukBinTrainer    → 潜变量嵌入 + 初始分箱
  Step 4  精修       BinRefiner       → RefinementResult
  Step 5  基准对比   per_bin_comparison → ToolBinSetMetrics  [可选]
  Step 6  结果导出   FASTA bins + TSV + 质量报告

使用示例：
  config = EukBinConfig(
      fasta_file="contigs.fa",
      depth_file="depth.tsv",
      busco_file="full_table.tsv",
      output_dir="eukbin_output",
      n_bins=5,
  )
  result = EukBinPipeline(config).run()
  print(result.summary())
"""

import logging
import time
import json
import numpy as np
from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# 配置
# ──────────────────────────────────────────────────────────────

@dataclass
class EukBinConfig:
    """EukBin 完整流程配置。"""

    # ── 必需输入 ──────────────────────────────────────────
    fasta_file: str = ""           # 组装 FASTA
    depth_file: str = ""           # 覆盖度文件（JGI 格式）
    output_dir: str = "eukbin_out" # 输出目录

    # ── 可选输入 ──────────────────────────────────────────
    busco_file: Optional[str] = None    # BUSCO full_table.tsv
    tiara_file: Optional[str] = None    # Tiara 分类结果（细胞器过滤）
    gff_file: Optional[str] = None      # 基因预测 GFF（基因密度特征）

    # ── 基准对比工具分箱结果（可选）──────────────────────
    # {tool_name: assignments_file_or_dir}
    # 文件：CONCOCT CSV / VAMB TSV；目录：MetaBAT2/MaxBin2 FASTA bins
    benchmark_results: Dict[str, str] = field(default_factory=dict)

    # ── 特征提取参数（Step 1）──────────────────────────
    min_contig_len: int = 1000
    depth_format: str = "jgi"          # "jgi" 或 "simple"
    dust_threshold: float = 2.0
    use_tiara_filter: bool = True

    # ── BUSCO 参数（Step 2）────────────────────────────
    total_busco_genes: int = 255        # eukaryota_odb10 = 255
    min_anchor_buscos: int = 3
    min_cl_buscos: int = 1             # 触发 cannot-link 的最低 BUSCO 数

    # ── VAE 训练参数（Step 3）──────────────────────────
    n_bins: Optional[int] = None       # None = 由 BUSCO 自动推断
    latent_dim: int = 32
    n_epochs: int = 300
    batch_size: int = 256
    learning_rate: float = 1e-3
    beta: float = 1.0
    lambda_cl: float = 2.0
    lambda_ml: float = 0.5
    cl_margin: float = 4.0
    beta_warmup_epochs: int = 50
    early_stop_patience: int = 50

    # ── 精修参数（Step 4）──────────────────────────────
    do_merge: bool = True
    do_split: bool = True
    do_haplotig: bool = True
    merge_cov_threshold: float = 0.85
    merge_tnf_threshold: float = 0.08
    split_contamination_threshold: float = 0.3

    # ── 输出控制 ────────────────────────────────────────
    save_fasta_bins: bool = True       # 是否输出各 bin 的 FASTA 文件
    save_embeddings: bool = False      # 是否保存 VAE 潜变量嵌入
    threads: int = 8
    seed: int = 42
    device: str = "auto"

    def validate(self):
        """检查必需字段是否填写。"""
        if not self.fasta_file:
            raise ValueError("fasta_file 不能为空")
        if not self.depth_file:
            raise ValueError("depth_file 不能为空")
        if not Path(self.fasta_file).exists():
            raise FileNotFoundError(f"FASTA 文件不存在: {self.fasta_file}")
        if not Path(self.depth_file).exists():
            raise FileNotFoundError(f"覆盖度文件不存在: {self.depth_file}")
        if self.busco_file and not Path(self.busco_file).exists():
            raise FileNotFoundError(f"BUSCO 文件不存在: {self.busco_file}")


# ──────────────────────────────────────────────────────────────
# 结果容器
# ──────────────────────────────────────────────────────────────

@dataclass
class EukBinResult:
    """EukBin 完整流程结果。"""

    # 最终分箱（精修后）
    assignments: Dict[str, int] = field(default_factory=dict)

    # 各步骤中间结果
    features = None          # EukBinFeatures
    busco_parse = None       # BuscoParseResult
    busco_constraints = None # BuscoConstraints
    bin_seeds: List = field(default_factory=list)
    initial_assignments: Dict[str, int] = field(default_factory=dict)
    refinement = None        # RefinementResult

    # 质量评估
    eukbin_metrics = None    # ToolBinSetMetrics（精修后）
    benchmark_metrics: Dict = field(default_factory=dict)  # {tool: metrics}

    # 报告
    report = None            # BenchmarkReport

    # 时间统计（秒）
    step_times: Dict[str, float] = field(default_factory=dict)
    total_time: float = 0.0

    # 输出文件路径
    output_files: Dict[str, str] = field(default_factory=dict)

    # ── 便捷属性（向后兼容）──────────────────────────────
    @property
    def n_bins(self) -> int:
        """当前分箱数量。"""
        return len(set(self.assignments.values())) if self.assignments else 0

    @property
    def busco_result(self):
        """BUSCO 解析结果（别名）。"""
        return self.busco_parse

    @property
    def refined_assignments(self):
        """精修后的分箱结果（别名，若未精修则为 None）。"""
        return self.assignments if self.refinement else None

    @property
    def benchmark_report(self):
        """基准对比报告（别名）。"""
        return self.report

    @property
    def feature_matrix(self):
        """特征矩阵（从 features 提取）。"""
        if self.features:
            return self.features.combined_features
        return None

    @property
    def embeddings(self):
        """VAE 嵌入（从 initial_assignments 推断是否训练了 VAE）。"""
        # 注意：实际的 embeddings 存储在 trainer 中，这里返回 None
        # 若需要保存，需在 pipeline 中显式保存到 result
        return getattr(self, '_embeddings', None)

    @property
    def vae_model(self):
        """VAE 模型。"""
        return getattr(self, '_vae_model', None)

    @property
    def trainer(self):
        """训练器。"""
        return getattr(self, '_trainer', None)

    @property
    def estimated_n_genomes(self):
        """估计的物种/基因组数量。"""
        return len(self.bin_seeds) if self.bin_seeds else None

    def summary(self) -> str:
        lines = [
            "=" * 60,
            "EukBin 分析结果",
            "=" * 60,
            f"  输入 contig 数:   {len(self.features.contig_ids) if self.features else 'N/A'}",
            f"  分箱数:          {self.n_bins}",
            f"  总耗时:          {self.total_time:.1f}s",
            "",
        ]
        # BUSCO 汇总
        if self.busco_parse:
            bp = self.busco_parse
            lines += [
                f"  BUSCO 完整度:   {bp.completeness:.1%}  "
                f"(C={bp.n_complete}, D={bp.n_duplicated})",
                f"  估计物种数:     {self.estimated_n_genomes}",
                "",
            ]
        # 质量评估
        if self.eukbin_metrics:
            m = self.eukbin_metrics
            lines += [
                f"  EukBin 质量：",
                f"    HQ bins:     {m.n_hq}",
                f"    MQ bins:     {m.n_mq}",
                f"    分箱率:      {m.binned_fraction:.1%}",
                "",
            ]
        # 步骤耗时
        if self.step_times:
            lines.append("  各步骤耗时：")
            for step, t in self.step_times.items():
                lines.append(f"    {step:<20} {t:.1f}s")
        lines.append("=" * 60)
        return "\n".join(lines)


# ──────────────────────────────────────────────────────────────
# 主流程
# ──────────────────────────────────────────────────────────────

class EukBinPipeline:
    """
    EukBin 端到端分箱流程。

    用法：
      pipeline = EukBinPipeline(config)
      result = pipeline.run()
    """

    def __init__(self, config: EukBinConfig):
        self.config = config
        self.output_dir = Path(config.output_dir)
        self.result = EukBinResult()

    def run(self) -> EukBinResult:
        """运行完整流程，返回 EukBinResult。"""
        self.config.validate()
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self._setup_logging()

        t_start = time.time()
        logger.info("=" * 60)
        logger.info("EukBin 分析流程启动")
        logger.info("=" * 60)

        self._step1_extract_features()
        self._step2_busco_seeds()
        self._step3_vae_train()
        self._step4_refine()
        self._step5_benchmark()
        self._step6_export()

        self.result.total_time = time.time() - t_start
        logger.info(self.result.summary())
        return self.result

    # ── Step 1：特征提取 ──────────────────────────────────────

    def _step1_extract_features(self):
        from .features.extractor import EukBinExtractor

        t0 = time.time()
        logger.info("\n[ Step 1 ] 特征提取...")
        cfg = self.config

        extractor = EukBinExtractor(
            min_contig_len=cfg.min_contig_len,
            dust_threshold=cfg.dust_threshold,
            use_tiara_filter=cfg.use_tiara_filter and cfg.tiara_file is not None,
        )
        features = extractor.extract(
            fasta_file=cfg.fasta_file,
            depth_file=cfg.depth_file,
            tiara_file=cfg.tiara_file,
            gff_file=cfg.gff_file,
            depth_format=cfg.depth_format,
        )
        self.result.features = features
        self.result.step_times["1_features"] = time.time() - t0

        logger.info(
            f"  contig 数: {features.n_contigs}，"
            f"特征维度: {features.feature_dim}，"
            f"覆盖度样本数: {features.n_samples}，"
            f"耗时: {self.result.step_times['1_features']:.1f}s"
        )
        if features.organelle_candidates:
            logger.info(
                f"  细胞器候选（已排除）: "
                f"{len(features.organelle_candidates)} 个 contig"
            )

    # ── Step 2：BUSCO 种子生成 ────────────────────────────────

    def _step2_busco_seeds(self):
        t0 = time.time()
        logger.info("\n[ Step 2 ] BUSCO 锚点种子生成...")
        cfg = self.config
        features = self.result.features

        if cfg.busco_file is None:
            logger.info("  未提供 BUSCO 文件，跳过约束生成")
            self.result.busco_parse = None
            self.result.busco_constraints = None
            self.result.bin_seeds = []
            self.result.step_times["2_busco"] = 0.0
            return

        from .seeds.busco_seeds import process_busco, build_constraint_matrices

        parse_result, constraints, seeds = process_busco(
            busco_file=cfg.busco_file,
            contig_ids=features.contig_ids,
            coverage_matrix=features.coverage,
            contig_lengths=features.contig_lengths,
            n_bins=cfg.n_bins,
            min_anchor_buscos=cfg.min_anchor_buscos,
        )

        self.result.busco_parse = parse_result
        self.result.busco_constraints = constraints
        self.result.bin_seeds = seeds

        # 构建约束矩阵（供 VAE 使用）
        self._cannot_link_idx, self._must_link_idx = build_constraint_matrices(
            constraints, features.contig_ids
        )

        # 锚点 contig 的行索引（供聚类初始化）
        id_to_idx = {c: i for i, c in enumerate(features.contig_ids)}
        self._anchor_indices = [
            id_to_idx[s.anchor_contig]
            for s in seeds
            if s.anchor_contig in id_to_idx
        ]

        self.result.step_times["2_busco"] = time.time() - t0
        logger.info(
            f"  cannot-link 对: {constraints.n_cannot_link}，"
            f"锚点 contig: {constraints.n_anchors}，"
            f"估计 bin 数: {len(seeds)}，"
            f"耗时: {self.result.step_times['2_busco']:.1f}s"
        )

    # ── Step 3：VAE 训练 + 初始聚类 ──────────────────────────

    def _step3_vae_train(self):
        from .model.trainer import EukBinTrainer, TrainConfig

        t0 = time.time()
        logger.info("\n[ Step 3 ] VAE 训练 + 初始聚类...")
        cfg = self.config
        features = self.result.features

        # 确定 n_bins
        n_bins = cfg.n_bins
        if n_bins is None:
            if not self.result.bin_seeds:
                raise ValueError(
                    "必须提供 --n-bins 或 --busco 来确定目标 bin 数量"
                )
            n_bins = max(len(self.result.bin_seeds), 2)
            logger.info(f"  自动推断 n_bins = {n_bins}")

        train_cfg = TrainConfig(
            latent_dim=cfg.latent_dim,
            n_epochs=cfg.n_epochs,
            batch_size=min(cfg.batch_size, features.n_contigs),
            learning_rate=cfg.learning_rate,
            beta=cfg.beta,
            lambda_cl=cfg.lambda_cl,
            lambda_ml=cfg.lambda_ml,
            cl_margin=cfg.cl_margin,
            beta_warmup_epochs=cfg.beta_warmup_epochs,
            early_stop_patience=cfg.early_stop_patience,
            seed=cfg.seed,
            device=cfg.device,
        )

        # 获取约束矩阵（若无 BUSCO 则为 None）
        cl_idx = getattr(self, '_cannot_link_idx', None)
        ml_idx = getattr(self, '_must_link_idx', None)
        anchor_indices = getattr(self, '_anchor_indices', None)

        trainer = EukBinTrainer(
            features=features.combined_features,
            contig_ids=features.contig_ids,
            cannot_link_idx=cl_idx,
            must_link_idx=ml_idx,
            anchor_contig_idx=anchor_indices,
            config=train_cfg,
        )

        history = trainer.fit()
        self._trainer = trainer  # 保留供后续使用

        # 保存 VAE 相关对象到 result（供测试和外部访问）
        self.result._trainer = trainer
        self.result._vae_model = trainer.vae
        self.result._embeddings = trainer.get_embeddings()

        # 初始聚类（BUSCO 锚点初始化）
        initial_assignments = trainer.assign_bins(
            n_bins=n_bins,
            anchor_indices=anchor_indices,
        )
        self.result.initial_assignments = initial_assignments
        self._n_bins = n_bins

        self.result.step_times["3_vae"] = time.time() - t0
        n_final = len(set(initial_assignments.values()))
        logger.info(
            f"  训练 {len(history.epochs)} epochs，"
            f"最终损失: {history.total_loss[-1]:.4f}，"
            f"初始 bins: {n_final}，"
            f"耗时: {self.result.step_times['3_vae']:.1f}s"
        )

        # 可选：保存嵌入
        if cfg.save_embeddings:
            emb_path = str(self.output_dir / "embeddings")
            trainer.save_embeddings(emb_path)
            self.result.output_files["embeddings"] = emb_path + ".npz"

    # ── Step 4：精修 ─────────────────────────────────────────

    def _step4_refine(self):
        from .refinement.ploidy import refine_bins

        t0 = time.time()
        logger.info("\n[ Step 4 ] 倍性感知精修...")
        cfg = self.config
        features = self.result.features

        cl_idx_np = None
        if hasattr(self, '_cannot_link_idx') and self._cannot_link_idx is not None:
            cl_idx_np = self._cannot_link_idx.cpu().numpy() \
                if hasattr(self._cannot_link_idx, 'cpu') \
                else self._cannot_link_idx

        refinement = refine_bins(
            initial_assignments=self.result.initial_assignments,
            tnf_matrix=features.tnf,
            coverage_matrix=features.coverage,
            contig_ids=features.contig_ids,
            contig_lengths=features.contig_lengths,
            busco_result=self.result.busco_parse,
            cannot_link_idx=cl_idx_np,
            total_busco_genes=cfg.total_busco_genes,
            do_merge=cfg.do_merge,
            do_split=cfg.do_split,
            do_haplotig=cfg.do_haplotig,
            merge_cov_threshold=cfg.merge_cov_threshold,
            merge_tnf_threshold=cfg.merge_tnf_threshold,
            split_contamination_threshold=cfg.split_contamination_threshold,
        )

        self.result.refinement = refinement
        self.result.assignments = refinement.assignments
        self.result.step_times["4_refine"] = time.time() - t0

        logger.info(
            f"  {refinement.summary()}，"
            f"耗时: {self.result.step_times['4_refine']:.1f}s"
        )

    # ── Step 5：基准对比 ─────────────────────────────────────

    def _step5_benchmark(self):
        t0 = time.time()
        logger.info("\n[ Step 5 ] 质量评估与基准对比...")
        cfg = self.config
        features = self.result.features

        if self.result.busco_parse is None:
            logger.info("  无 BUSCO 数据，跳过质量评估")
            self.result.step_times["5_benchmark"] = 0.0
            return

        from .benchmark.evaluator import evaluate_bin_set
        from .benchmark.report import build_report
        from .benchmark.runners import (
            _parse_fasta_bins, _parse_concoct_csv, _parse_vamb_tsv,
        )

        total_bp = sum(features.contig_lengths.values())

        # EukBin 精修前指标
        before_asgn = self.result.initial_assignments if self.result.initial_assignments else None

        # EukBin 精修后指标
        eukbin_metrics = evaluate_bin_set(
            tool_name="EukBin",
            assignments=self.result.assignments,
            busco_result=self.result.busco_parse,
            contig_lengths=features.contig_lengths,
            coverage_matrix=features.coverage,
            contig_ids=features.contig_ids,
            total_busco_genes=cfg.total_busco_genes,
            total_assembly_bp=total_bp,
        )
        self.result.eukbin_metrics = eukbin_metrics

        # 加载外部工具结果
        all_tool_results = {"EukBin": self.result.assignments}
        for tool_name, result_path in cfg.benchmark_results.items():
            p = Path(result_path)
            try:
                if p.is_dir():
                    # MetaBAT2 / MaxBin2 风格
                    asgn = _parse_fasta_bins(str(p))
                elif p.suffix.lower() == '.csv':
                    asgn = _parse_concoct_csv(str(p))
                elif p.suffix.lower() in ('.tsv', '.txt'):
                    asgn = _parse_vamb_tsv(str(p))
                else:
                    logger.warning(f"  未知格式：{result_path}，跳过 {tool_name}")
                    continue
                all_tool_results[tool_name] = asgn
                logger.info(f"  加载 {tool_name}：{len(set(asgn.values()))} bins")
            except Exception as e:
                logger.warning(f"  加载 {tool_name} 失败: {e}")

        # 构建报告
        report = build_report(
            tool_results=all_tool_results,
            busco_result=self.result.busco_parse,
            contig_lengths=features.contig_lengths,
            total_busco_genes=cfg.total_busco_genes,
            sample_name=Path(cfg.fasta_file).stem,
            eukbin_before_refine_assignments=before_asgn,
        )
        self.result.report = report
        self.result.benchmark_metrics = report.tool_metrics

        self.result.step_times["5_benchmark"] = time.time() - t0
        logger.info(
            f"  EukBin: HQ={eukbin_metrics.n_hq}, MQ={eukbin_metrics.n_mq}，"
            f"耗时: {self.result.step_times['5_benchmark']:.1f}s"
        )

    # ── Step 6：结果导出 ─────────────────────────────────────

    def _step6_export(self):
        t0 = time.time()
        logger.info("\n[ Step 6 ] 结果导出...")
        cfg = self.config
        features = self.result.features

        # 1. 分箱分配 TSV
        assignments_path = self.output_dir / "bin_assignments.tsv"
        self._write_assignments_tsv(
            assignments_path,
            self.result.assignments,
            features.contig_lengths,
        )
        self.result.output_files["assignments"] = str(assignments_path)
        logger.info(f"  分配表: {assignments_path}")

        # 2. FASTA bins（每个 bin 一个文件）
        if cfg.save_fasta_bins:
            fasta_dir = self.output_dir / "bins"
            fasta_dir.mkdir(exist_ok=True)
            n_written = self._write_fasta_bins(
                fasta_dir,
                self.result.assignments,
                features.contig_ids,
            )
            self.result.output_files["fasta_bins_dir"] = str(fasta_dir)
            logger.info(f"  FASTA bins: {fasta_dir}（{n_written} 个文件）")

        # 3. 质量报告
        if self.result.report is not None:
            report_dir = self.output_dir / "benchmark_report"
            self.result.report.save(str(report_dir))
            self.result.output_files["report_dir"] = str(report_dir)
            logger.info(f"  质量报告: {report_dir}")

        # 4. 精修统计 JSON
        refine_stats = self._collect_refine_stats()
        stats_path = self.output_dir / "pipeline_stats.json"
        stats_path.write_text(
            json.dumps(refine_stats, indent=2, ensure_ascii=False),
            encoding="utf-8"
        )
        self.result.output_files["stats"] = str(stats_path)

        self.result.step_times["6_export"] = time.time() - t0
        logger.info(
            f"  输出目录: {self.output_dir}，"
            f"耗时: {self.result.step_times['6_export']:.1f}s"
        )

    # ── 工具方法 ─────────────────────────────────────────────

    @staticmethod
    def _write_assignments_tsv(
        path: Path,
        assignments: Dict[str, int],
        contig_lengths: Dict[str, int],
    ):
        """写 bin_assignments.tsv：contig_id, bin_id, length。"""
        lines = ["contig_id\tbin_id\tlength\n"]
        for cid, bid in sorted(assignments.items(), key=lambda x: x[1]):
            length = contig_lengths.get(cid, 0)
            lines.append(f"{cid}\t{bid}\t{length}\n")
        path.write_text("".join(lines), encoding="utf-8")

    def _write_fasta_bins(
        self,
        fasta_dir: Path,
        assignments: Dict[str, int],
        contig_ids: List[str],
    ) -> int:
        """
        从原始 FASTA 读取序列，按 bin 分组写出。
        返回写出的文件数。
        """
        from .features.extractor import read_fasta

        seqs, _ = read_fasta(self.config.fasta_file, min_len=0)
        bin_to_contigs: Dict[int, List[str]] = {}
        for cid, bid in assignments.items():
            bin_to_contigs.setdefault(bid, []).append(cid)

        for bid, contigs in sorted(bin_to_contigs.items()):
            out_path = fasta_dir / f"bin.{bid}.fa"
            with open(out_path, 'w') as f:
                for cid in sorted(contigs):
                    if cid in seqs:
                        f.write(f">{cid}\n{seqs[cid]}\n")

        return len(bin_to_contigs)

    def _collect_refine_stats(self) -> dict:
        """收集各步骤统计信息，写入 JSON。"""
        features = self.result.features
        stats = {
            "input": {
                "fasta_file": self.config.fasta_file,
                "n_input_contigs": len(features.contig_ids) if features else 0,
                "n_organelle_excluded": len(features.organelle_candidates) if features else 0,
            },
            "busco": {
                "n_complete": self.result.busco_parse.n_complete if self.result.busco_parse else 0,
                "n_duplicated": self.result.busco_parse.n_duplicated if self.result.busco_parse else 0,
                "completeness": self.result.busco_parse.completeness if self.result.busco_parse else 0.0,
                "n_estimated_bins": len(self.result.bin_seeds),
            },
            "vae": {
                "latent_dim": self.config.latent_dim,
                "n_epochs_trained": len(self._trainer.history.epochs) if hasattr(self, '_trainer') else 0,
                "final_loss": float(self._trainer.history.total_loss[-1]) if hasattr(self, '_trainer') and self._trainer.history.total_loss else 0.0,
            },
            "initial_bins": len(set(self.result.initial_assignments.values())) if self.result.initial_assignments else 0,
            "refinement": {
                "n_merges": self.result.refinement.n_merges if self.result.refinement else 0,
                "n_splits": self.result.refinement.n_splits if self.result.refinement else 0,
                "n_haplotig_groups": len(self.result.refinement.haplotig_groups) if self.result.refinement else 0,
            },
            "final_bins": len(set(self.result.assignments.values())),
            "quality": {
                "hq": self.result.eukbin_metrics.n_hq if self.result.eukbin_metrics else 0,
                "mq": self.result.eukbin_metrics.n_mq if self.result.eukbin_metrics else 0,
                "binned_fraction": self.result.eukbin_metrics.binned_fraction if self.result.eukbin_metrics else 0.0,
            },
            "step_times_seconds": self.result.step_times,
            "total_time_seconds": self.result.total_time,
        }
        return stats

    def _setup_logging(self):
        """配置日志同时输出到终端和文件。"""
        log_path = self.output_dir / "eukbin.log"
        logging.basicConfig(
            level=logging.INFO,
            format="%(asctime)s %(levelname)s %(message)s",
            handlers=[
                logging.StreamHandler(),
                logging.FileHandler(log_path, mode='w', encoding='utf-8'),
            ],
        )
