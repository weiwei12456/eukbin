"""
report.py — 基准对比报告生成模块

输出格式：
  - 控制台友好的 ASCII 表格（用于快速查看）
  - TSV 文件（用于后续分析）
  - per-bin 详细报告 TSV

报告结构：
  1. 总览表格（每工具一行）
  2. per-bin 详细表格（每 bin 一行）
  3. 精修前后对比（EukBin 专用）
"""

import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional

from .evaluator import ToolBinSetMetrics, SingleBinMetrics, compare_tools

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# ASCII 表格渲染
# ──────────────────────────────────────────────────────────────

def _format_table(headers: List[str], rows: List[List]) -> str:
    """渲染等宽 ASCII 表格。"""
    all_rows = [headers] + [[str(v) for v in row] for row in rows]
    col_widths = [
        max(len(str(all_rows[r][c])) for r in range(len(all_rows)))
        for c in range(len(headers))
    ]

    def fmt_row(row):
        return "│ " + " │ ".join(
            str(v).ljust(col_widths[i]) for i, v in enumerate(row)
        ) + " │"

    sep = "├─" + "─┼─".join("─" * w for w in col_widths) + "─┤"
    top = "┌─" + "─┬─".join("─" * w for w in col_widths) + "─┐"
    bot = "└─" + "─┴─".join("─" * w for w in col_widths) + "─┘"

    lines = [top, fmt_row(headers), sep]
    for row in rows:
        lines.append(fmt_row(row))
    lines.append(bot)
    return "\n".join(lines)


# ──────────────────────────────────────────────────────────────
# 报告内容
# ──────────────────────────────────────────────────────────────

@dataclass
class BenchmarkReport:
    """完整的基准对比报告。"""
    tool_metrics: Dict[str, ToolBinSetMetrics]
    sample_name: str = "sample"
    eukbin_before_refine: Optional[ToolBinSetMetrics] = None  # 精修前

    def summary_table(self, sort_by: str = "n_hq") -> str:
        """生成总览 ASCII 表格。"""
        ranked = compare_tools(self.tool_metrics, sort_by=sort_by)
        headers = ToolBinSetMetrics.column_names()
        rows = [m.row() for m in ranked]
        return _format_table(headers, rows)

    def per_bin_table(self, tool_name: str) -> str:
        """生成某工具的 per-bin 详细 ASCII 表格。"""
        if tool_name not in self.tool_metrics:
            return f"工具 {tool_name} 不在结果中"

        headers = [
            "BinID", "Tier", "N_contigs", "Total_bp",
            "N50", "Completeness", "Contamination",
            "BUSCO_C", "BUSCO_D",
        ]
        bm_list = sorted(
            self.tool_metrics[tool_name].bin_metrics,
            key=lambda b: b.completeness, reverse=True
        )
        rows = []
        for bm in bm_list:
            rows.append([
                bm.bin_id,
                bm.quality_tier,
                bm.n_contigs,
                f"{bm.total_length / 1e6:.2f} Mb",
                f"{bm.n50 / 1000:.1f} kb",
                f"{bm.completeness:.1%}",
                f"{bm.contamination:.1%}",
                bm.busco_complete,
                bm.busco_duplicated,
            ])
        return _format_table(headers, rows)

    def refine_comparison_table(self) -> str:
        """生成 EukBin 精修前后对比表格（若有精修前数据）。"""
        if "EukBin" not in self.tool_metrics:
            return "EukBin 结果不存在"

        after = self.tool_metrics["EukBin"]
        before = self.eukbin_before_refine

        headers = ["Stage", "N_bins", "HQ", "MQ", "LQ",
                   "Mean_completeness", "Mean_contamination"]

        rows = []
        if before is not None:
            rows.append([
                "Before refinement",
                before.n_bins, before.n_hq, before.n_mq, before.n_lq,
                f"{before.mean_completeness:.1%}",
                f"{before.mean_contamination:.1%}",
            ])
        rows.append([
            "After refinement",
            after.n_bins, after.n_hq, after.n_mq, after.n_lq,
            f"{after.mean_completeness:.1%}",
            f"{after.mean_contamination:.1%}",
        ])
        return _format_table(headers, rows)

    def text_report(self) -> str:
        """生成完整文本报告。"""
        lines = [
            "=" * 70,
            f"EukBin 基准对比报告  样本：{self.sample_name}",
            "=" * 70,
            "",
            "── 总览（按 HQ bin 数量排序）",
            self.summary_table(),
            "",
        ]

        # EukBin 精修前后对比
        if "EukBin" in self.tool_metrics:
            lines += [
                "── EukBin 精修效果",
                self.refine_comparison_table(),
                "",
            ]

        # 各工具 per-bin 详情
        for tool_name in sorted(self.tool_metrics):
            tm = self.tool_metrics[tool_name]
            lines += [
                f"── {tool_name} per-bin 详情（{tm.n_bins} bins）",
                self.per_bin_table(tool_name),
                "",
            ]

        return "\n".join(lines)

    # ── 文件输出 ──────────────────────────────────────────────

    def save(self, output_dir: str):
        """
        将报告保存到目录：
          - summary.tsv      总览表格
          - per_bin/*.tsv    各工具 per-bin 详情
          - report.txt       人类可读全文报告
        """
        out = Path(output_dir)
        out.mkdir(parents=True, exist_ok=True)

        # 全文报告
        report_text = self.text_report()
        (out / "report.txt").write_text(report_text, encoding="utf-8")

        # 总览 TSV
        self._save_summary_tsv(out / "summary.tsv")

        # per-bin TSV
        per_bin_dir = out / "per_bin"
        per_bin_dir.mkdir(exist_ok=True)
        for tool_name, tm in self.tool_metrics.items():
            self._save_per_bin_tsv(
                per_bin_dir / f"{tool_name}.tsv", tm
            )

        logger.info(f"报告已保存到 {output_dir}")

    def _save_summary_tsv(self, path: Path):
        """保存总览 TSV。"""
        headers = ToolBinSetMetrics.column_names()
        ranked = compare_tools(self.tool_metrics)
        lines = ["\t".join(headers)]
        for m in ranked:
            lines.append("\t".join(str(v) for v in m.row()))
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    @staticmethod
    def _save_per_bin_tsv(path: Path, tm: ToolBinSetMetrics):
        """保存单工具 per-bin TSV。"""
        headers = [
            "bin_id", "quality_tier", "n_contigs", "total_length_bp",
            "n50_bp", "completeness", "contamination",
            "busco_complete", "busco_duplicated", "busco_fragmented",
            "mean_coverage",
        ]
        lines = ["\t".join(headers)]
        for bm in sorted(tm.bin_metrics, key=lambda b: b.bin_id):
            lines.append("\t".join(str(v) for v in [
                bm.bin_id, bm.quality_tier, bm.n_contigs,
                bm.total_length, bm.n50,
                f"{bm.completeness:.4f}", f"{bm.contamination:.4f}",
                bm.busco_complete, bm.busco_duplicated, bm.busco_fragmented,
                f"{bm.mean_coverage:.2f}",
            ]))
        path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ──────────────────────────────────────────────────────────────
# 便捷接口
# ──────────────────────────────────────────────────────────────

def build_report(
    tool_results: Dict[str, Dict[str, int]],
    busco_result,
    contig_lengths: Dict[str, int],
    total_busco_genes: int = 255,
    sample_name: str = "sample",
    eukbin_before_refine_assignments: Optional[Dict[str, int]] = None,
    runtime_seconds: Optional[Dict[str, float]] = None,
) -> BenchmarkReport:
    """
    一站式报告构建接口。

    Args:
        tool_results:    {tool_name: {contig_id: bin_id}}
        busco_result:    BuscoParseResult
        contig_lengths:  {contig_id: length}
        total_busco_genes: BUSCO 数据集总基因数
        sample_name:     样本名称（用于报告标题）
        eukbin_before_refine_assignments: EukBin 精修前的分箱结果（可选）
        runtime_seconds: {tool_name: 运行时间（秒）}

    Returns:
        BenchmarkReport
    """
    from .evaluator import per_bin_comparison, evaluate_bin_set

    runtime_seconds = runtime_seconds or {}
    total_bp = sum(contig_lengths.values())

    tool_metrics = per_bin_comparison(
        results=tool_results,
        busco_result=busco_result,
        contig_lengths=contig_lengths,
        total_busco_genes=total_busco_genes,
    )

    # 注入运行时间
    for tool_name, secs in runtime_seconds.items():
        if tool_name in tool_metrics:
            tool_metrics[tool_name].runtime_seconds = secs
    # 注入分箱率
    for tm in tool_metrics.values():
        tm.binned_fraction = (
            sum(contig_lengths.get(c, 0)
                for c in (list(tool_results.get(tm.tool_name, {}).keys())))
            / total_bp
        ) if total_bp > 0 else 0.0

    # EukBin 精修前指标（可选）
    before_metrics = None
    if eukbin_before_refine_assignments is not None:
        before_metrics = evaluate_bin_set(
            tool_name="EukBin_before",
            assignments=eukbin_before_refine_assignments,
            busco_result=busco_result,
            contig_lengths=contig_lengths,
            total_busco_genes=total_busco_genes,
            total_assembly_bp=total_bp,
        )

    return BenchmarkReport(
        tool_metrics=tool_metrics,
        sample_name=sample_name,
        eukbin_before_refine=before_metrics,
    )
