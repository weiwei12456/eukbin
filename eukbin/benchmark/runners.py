"""
runners.py — 外部 binning 工具运行器与输出解析器

支持的工具：
  - MetaBAT2   (metabat2)
  - MaxBin2    (run_MaxBin.pl)
  - CONCOCT    (concoct + cut_up_fasta.py + merge_cutup_clustering.py)
  - VAMB       (vamb)

各工具输出格式：
  MetaBAT2 / MaxBin2 → 目录，每个 bin 一个 FASTA 文件
  CONCOCT            → clustering_gt1000.csv (contig_id, cluster_id)
  VAMB               → clusters.tsv (cluster_name\\tcontig_name)

所有 runner 统一返回：
  Dict[str, int]  — {contig_id: bin_id}
"""

import os
import re
import subprocess
import logging
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# 运行结果容器
# ──────────────────────────────────────────────────────────────

@dataclass
class RunnerResult:
    """外部工具运行结果。"""
    tool_name: str
    assignments: Dict[str, int]     # {contig_id: bin_id}
    success: bool
    error_msg: str = ""
    runtime_seconds: float = 0.0
    output_dir: str = ""
    n_bins: int = 0
    n_binned_contigs: int = 0

    def __post_init__(self):
        if self.assignments:
            self.n_bins = len(set(self.assignments.values()))
            self.n_binned_contigs = len(self.assignments)


# ──────────────────────────────────────────────────────────────
# 基类
# ──────────────────────────────────────────────────────────────

class BaseBinnerRunner(ABC):
    """
    外部 binning 工具运行器基类。

    子类需要实现：
      - build_command(): 构建命令行参数列表
      - parse_output(): 解析输出目录/文件 → {contig_id: bin_id}
      - is_available(): 检查工具是否已安装
    """

    def __init__(
        self,
        output_dir: str,
        threads: int = 8,
        min_contig_len: int = 1000,
        extra_args: Optional[Dict] = None,
    ):
        self.output_dir = Path(output_dir)
        self.threads = threads
        self.min_contig_len = min_contig_len
        self.extra_args = extra_args or {}

    @property
    @abstractmethod
    def tool_name(self) -> str:
        pass

    @abstractmethod
    def build_command(
        self,
        fasta_file: str,
        depth_file: str,
        **kwargs,
    ) -> List[str]:
        """返回完整命令行参数列表。"""
        pass

    @abstractmethod
    def parse_output(self, output_dir: str) -> Dict[str, int]:
        """解析输出，返回 {contig_id: bin_id}。"""
        pass

    def is_available(self) -> bool:
        """检查工具是否在 PATH 中可用。"""
        executable = self._get_executable()
        try:
            subprocess.run(
                [executable, "--version"],
                capture_output=True, timeout=5
            )
            return True
        except (FileNotFoundError, subprocess.TimeoutExpired):
            return False

    def _get_executable(self) -> str:
        """返回主可执行文件名。"""
        return self.tool_name.lower()

    def run(
        self,
        fasta_file: str,
        depth_file: str,
        dry_run: bool = False,
        **kwargs,
    ) -> RunnerResult:
        """
        运行工具并解析结果。

        Args:
            fasta_file: 输入 FASTA 文件路径
            depth_file: 覆盖度文件路径（JGI 格式）
            dry_run:    若为 True，只构建命令不实际执行（用于调试/测试）

        Returns:
            RunnerResult
        """
        import time

        self.output_dir.mkdir(parents=True, exist_ok=True)
        cmd = self.build_command(fasta_file, depth_file, **kwargs)

        logger.info(f"[{self.tool_name}] 命令: {' '.join(cmd)}")

        if dry_run:
            return RunnerResult(
                tool_name=self.tool_name,
                assignments={},
                success=True,
                output_dir=str(self.output_dir),
                error_msg="dry_run mode",
            )

        t0 = time.time()
        try:
            proc = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                timeout=7200,  # 2 小时超时
            )
            runtime = time.time() - t0

            if proc.returncode != 0:
                logger.error(f"[{self.tool_name}] 运行失败: {proc.stderr[-500:]}")
                return RunnerResult(
                    tool_name=self.tool_name,
                    assignments={},
                    success=False,
                    error_msg=proc.stderr[-500:],
                    runtime_seconds=runtime,
                    output_dir=str(self.output_dir),
                )

            assignments = self.parse_output(str(self.output_dir))
            logger.info(
                f"[{self.tool_name}] 完成：{len(set(assignments.values()))} bins，"
                f"耗时 {runtime:.1f}s"
            )
            return RunnerResult(
                tool_name=self.tool_name,
                assignments=assignments,
                success=True,
                runtime_seconds=runtime,
                output_dir=str(self.output_dir),
            )

        except subprocess.TimeoutExpired:
            return RunnerResult(
                tool_name=self.tool_name,
                assignments={},
                success=False,
                error_msg="超时（>2h）",
                output_dir=str(self.output_dir),
            )
        except Exception as e:
            return RunnerResult(
                tool_name=self.tool_name,
                assignments={},
                success=False,
                error_msg=str(e),
                output_dir=str(self.output_dir),
            )


# ──────────────────────────────────────────────────────────────
# 工具实现
# ──────────────────────────────────────────────────────────────

class MetaBAT2Runner(BaseBinnerRunner):
    """
    MetaBAT2 运行器。

    命令：
      metabat2 -i contigs.fa -a depth.tsv -o bins/bin
               --minContig 1000 --numThreads 8

    输出：bins/bin.1.fa, bins/bin.2.fa, ...
    """

    @property
    def tool_name(self) -> str:
        return "MetaBAT2"

    def _get_executable(self) -> str:
        return "metabat2"

    def build_command(self, fasta_file: str, depth_file: str, **kwargs) -> List[str]:
        out_prefix = str(self.output_dir / "bin")
        cmd = [
            "metabat2",
            "-i", fasta_file,
            "-a", depth_file,
            "-o", out_prefix,
            "--minContig", str(self.min_contig_len),
            "--numThreads", str(self.threads),
            "--seed", "42",
        ]
        for k, v in self.extra_args.items():
            cmd.extend([f"--{k}", str(v)])
        return cmd

    def parse_output(self, output_dir: str) -> Dict[str, int]:
        """解析 bin.*.fa 文件，提取 contig → bin 映射。"""
        return _parse_fasta_bins(output_dir, pattern=r"bin\.(\d+)\.fa$")


class MaxBin2Runner(BaseBinnerRunner):
    """
    MaxBin2 运行器。

    命令：
      run_MaxBin.pl -contig contigs.fa -abund depth.tsv
                   -out bins/maxbin -min_contig_len 1000 -thread 8

    输出：bins/maxbin.001.fasta, ...
    """

    @property
    def tool_name(self) -> str:
        return "MaxBin2"

    def _get_executable(self) -> str:
        return "run_MaxBin.pl"

    def build_command(self, fasta_file: str, depth_file: str, **kwargs) -> List[str]:
        out_prefix = str(self.output_dir / "maxbin")
        return [
            "run_MaxBin.pl",
            "-contig", fasta_file,
            "-abund", depth_file,
            "-out", out_prefix,
            "-min_contig_len", str(self.min_contig_len),
            "-thread", str(self.threads),
        ]

    def parse_output(self, output_dir: str) -> Dict[str, int]:
        return _parse_fasta_bins(output_dir, pattern=r"maxbin\.(\d+)\.fasta$")


class CONCOCTRunner(BaseBinnerRunner):
    """
    CONCOCT 运行器（三步流程）。

    步骤：
      1. cut_up_fasta.py contigs.fa -c 10000 -o 0 --merge_last -b bed > cut.fa
      2. concoct_coverage_table.py cut.bed bam/*.bam > coverage_table.tsv
      3. concoct --composition_file cut.fa --coverage_file coverage_table.tsv
                 -b concoct_output/
      4. merge_cutup_clustering.py concoct_output/clustering_gt1000.csv > merged.csv

    输出：merged.csv (contig_id,cluster_id)

    注意：CONCOCT 需要 BAM 文件而非 JGI 深度文件，
          此处接受 JGI 文件仅用于接口一致性，实际运行需配置 bam_dir。
    """

    @property
    def tool_name(self) -> str:
        return "CONCOCT"

    def _get_executable(self) -> str:
        return "concoct"

    def build_command(
        self,
        fasta_file: str,
        depth_file: str,
        bam_dir: Optional[str] = None,
        **kwargs,
    ) -> List[str]:
        """
        构建 CONCOCT 主命令（第 3 步）。
        注意：完整流程需要额外调用 cut_up_fasta.py 和 coverage table 脚本。
        """
        cut_fa = str(self.output_dir / "cut.fa")
        cov_table = str(self.output_dir / "coverage_table.tsv")
        out_prefix = str(self.output_dir / "concoct_output")

        return [
            "concoct",
            "--composition_file", cut_fa,
            "--coverage_file", cov_table,
            "-b", out_prefix,
            "--threads", str(self.threads),
            "--seed", "42",
        ]

    def parse_output(self, output_dir: str) -> Dict[str, int]:
        """解析 CONCOCT 聚类 CSV 文件。"""
        # 优先读合并后的聚类结果
        for fname in ["merged_clustering.csv", "clustering_gt1000.csv"]:
            fpath = Path(output_dir) / fname
            if fpath.exists():
                return _parse_concoct_csv(str(fpath))

        # 在子目录中查找
        for p in Path(output_dir).rglob("clustering_gt1000.csv"):
            return _parse_concoct_csv(str(p))

        logger.warning(f"[CONCOCT] 未找到聚类结果文件在 {output_dir}")
        return {}


class VAMBRunner(BaseBinnerRunner):
    """
    VAMB 运行器。

    命令：
      vamb --outdir vamb_output/ --fasta contigs.fa
           --jgi depth.tsv --minfasta 200000

    输出：vamb_output/clusters.tsv (cluster_name\\tcontig_name)
    """

    @property
    def tool_name(self) -> str:
        return "VAMB"

    def _get_executable(self) -> str:
        return "vamb"

    def build_command(self, fasta_file: str, depth_file: str, **kwargs) -> List[str]:
        return [
            "vamb",
            "--outdir", str(self.output_dir),
            "--fasta", fasta_file,
            "--jgi", depth_file,
            "--minfasta", str(self.extra_args.get("minfasta", 200000)),
            "-p", str(self.threads),
            "--seed", "42",
        ]

    def parse_output(self, output_dir: str) -> Dict[str, int]:
        """解析 VAMB clusters.tsv 文件。"""
        clusters_file = Path(output_dir) / "clusters.tsv"
        if not clusters_file.exists():
            # 尝试子目录
            found = list(Path(output_dir).rglob("clusters.tsv"))
            if not found:
                logger.warning(f"[VAMB] 未找到 clusters.tsv 在 {output_dir}")
                return {}
            clusters_file = found[0]
        return _parse_vamb_tsv(str(clusters_file))


# ──────────────────────────────────────────────────────────────
# 输出格式解析器
# ──────────────────────────────────────────────────────────────

def _parse_fasta_bins(
    output_dir: str,
    pattern: str = r"bin\.(\d+)\.fa$",
) -> Dict[str, int]:
    """
    解析一组 FASTA 文件（MetaBAT2 / MaxBin2 格式）。

    每个文件对应一个 bin，文件名中含有 bin 编号。
    返回 {contig_id: bin_id}。
    """
    assignments = {}
    output_path = Path(output_dir)
    regex = re.compile(pattern)

    for fasta_file in sorted(output_path.iterdir()):
        match = regex.search(fasta_file.name)
        if not match:
            continue
        bin_id = int(match.group(1))
        # 读取 FASTA 中的 contig 头行
        with open(fasta_file, 'r') as f:
            for line in f:
                if line.startswith('>'):
                    contig_id = line[1:].split()[0].strip()
                    assignments[contig_id] = bin_id

    logger.debug(
        f"解析 FASTA bins：{output_dir}，"
        f"找到 {len(set(assignments.values()))} bins，"
        f"{len(assignments)} contigs"
    )
    return assignments


def _parse_concoct_csv(csv_file: str) -> Dict[str, int]:
    """
    解析 CONCOCT 聚类 CSV 文件。

    格式（无 header）：
      contig_id,cluster_id
    或带 header：
      contig_id,cluster_id
    """
    assignments = {}
    with open(csv_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            # 跳过 header 行
            if line.startswith("contig_id"):
                continue
            parts = line.split(',')
            if len(parts) < 2:
                continue
            try:
                contig_id = parts[0].strip()
                cluster_id = int(parts[1].strip())
                assignments[contig_id] = cluster_id
            except ValueError:
                continue

    logger.debug(
        f"解析 CONCOCT CSV：{csv_file}，"
        f"{len(set(assignments.values()))} clusters，"
        f"{len(assignments)} contigs"
    )
    return assignments


def _parse_vamb_tsv(tsv_file: str) -> Dict[str, int]:
    """
    解析 VAMB clusters.tsv 文件。

    格式（无 header）：
      cluster_name\\tcontig_name

    cluster_name 形如 "S1C1"（Sample1, Cluster1），
    此处将其转为整数 bin ID。
    """
    assignments = {}
    cluster_to_id: Dict[str, int] = {}
    next_id = 0

    with open(tsv_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split('\t')
            if len(parts) < 2:
                continue
            cluster_name = parts[0].strip()
            contig_id = parts[1].strip()

            if cluster_name not in cluster_to_id:
                cluster_to_id[cluster_name] = next_id
                next_id += 1
            assignments[contig_id] = cluster_to_id[cluster_name]

    logger.debug(
        f"解析 VAMB TSV：{tsv_file}，"
        f"{len(cluster_to_id)} clusters，{len(assignments)} contigs"
    )
    return assignments


def _parse_eukbin_tsv(tsv_file: str) -> Dict[str, int]:
    """
    解析 EukBin bin_assignments.tsv 文件。

    格式（有 header）：
      contig_id\\tbin_id\\tlength
      contig_1\\t0\\t2500
      contig_2\\t1\\t3000

    返回 {contig_id: bin_id}
    """
    assignments = {}

    with open(tsv_file, 'r') as f:
        for i, line in enumerate(f):
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            parts = line.split('\t')
            if len(parts) < 2:
                continue

            # 跳过 header 行（检查第一列是否为 "contig_id"）
            if i == 0 and parts[0].lower() in ('contig_id', 'contigname', 'contig'):
                continue

            contig_id = parts[0].strip()
            try:
                bin_id = int(parts[1].strip())
            except ValueError:
                # 如果 bin_id 不是整数，跳过该行（可能是 header）
                continue

            assignments[contig_id] = bin_id

    logger.debug(
        f"解析 EukBin TSV：{tsv_file}，"
        f"{len(set(assignments.values()))} bins，{len(assignments)} contigs"
    )
    return assignments


# ──────────────────────────────────────────────────────────────
# 工具注册表
# ──────────────────────────────────────────────────────────────

RUNNER_REGISTRY = {
    "metabat2": MetaBAT2Runner,
    "maxbin2":  MaxBin2Runner,
    "concoct":  CONCOCTRunner,
    "vamb":     VAMBRunner,
}


def check_tool_availability() -> Dict[str, bool]:
    """检查所有已知工具是否可用，返回 {tool_name: available}。"""
    results = {}
    for name, cls in RUNNER_REGISTRY.items():
        runner = cls(output_dir="/tmp")
        results[name] = runner.is_available()
        status = "✓" if results[name] else "✗"
        logger.info(f"工具 {name}: {status}")
    return results


def get_runner(
    tool_name: str,
    output_dir: str,
    **kwargs,
) -> BaseBinnerRunner:
    """按名称获取 runner 实例。"""
    key = tool_name.lower()
    if key not in RUNNER_REGISTRY:
        raise ValueError(
            f"未知工具: {tool_name}。"
            f"可用工具: {list(RUNNER_REGISTRY.keys())}"
        )
    return RUNNER_REGISTRY[key](output_dir=output_dir, **kwargs)
