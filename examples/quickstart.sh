#!/bin/bash
#
# quickstart.sh — EukBin 快速入门示例
#
# 完整的真核宏基因组分箱流程，从原始测序数据到最终分箱结果。
# 使用示例数据演示 EukBin 的典型用法。
#
# 使用方法：
#   bash quickstart.sh
#
# 需要预先安装的工具：
#   - fastp (质控)
#   - metaspades.py (组装)
#   - bwa, samtools (比对和覆盖度)
#   - busco (标记基因鉴定)
#   - eukbin (本工具)
#

set -e  # 遇到错误立即退出
set -u  # 使用未定义变量时报错

# ──────────────────────────────────────────────────────────────
# 配置参数
# ──────────────────────────────────────────────────────────────

# 线程数（根据你的 CPU 核心数调整）
THREADS=16

# 输入数据（修改为你的实际路径）
R1="data/raw_reads_R1.fq.gz"
R2="data/raw_reads_R2.fq.gz"

# 输出目录
OUTDIR="quickstart_output"
mkdir -p "$OUTDIR"

# 进入输出目录
cd "$OUTDIR"

echo "=========================================="
echo "EukBin 快速入门流程"
echo "=========================================="
echo "输出目录: $(pwd)"
echo "线程数: $THREADS"
echo ""

# ──────────────────────────────────────────────────────────────
# Step 1: 质控（可选，如果已有干净数据可跳过）
# ──────────────────────────────────────────────────────────────

echo "[1/7] 质量控制..."
if [ ! -f "clean_R1.fq.gz" ]; then
    fastp \
        -i "../$R1" \
        -I "../$R2" \
        -o clean_R1.fq.gz \
        -O clean_R2.fq.gz \
        -w $THREADS \
        --html qc_report.html \
        --json qc_report.json
    echo "✓ 质控完成"
else
    echo "✓ 使用已有的质控数据"
fi

# ──────────────────────────────────────────────────────────────
# Step 2: 宏基因组组装
# ──────────────────────────────────────────────────────────────

echo ""
echo "[2/7] 宏基因组组装（metaSPAdes）..."
if [ ! -f "assembly/scaffolds.fasta" ]; then
    metaspades.py \
        -1 clean_R1.fq.gz \
        -2 clean_R2.fq.gz \
        -o assembly \
        -t $THREADS \
        -m 100  # 最大内存 (GB)

    # 过滤短 contigs（< 1000 bp）
    seqkit seq -m 1000 assembly/scaffolds.fasta > contigs.fa
    echo "✓ 组装完成，生成 contigs.fa"
else
    echo "✓ 使用已有的组装结果"
    [ ! -f "contigs.fa" ] && seqkit seq -m 1000 assembly/scaffolds.fasta > contigs.fa
fi

# ──────────────────────────────────────────────────────────────
# Step 3: 计算覆盖度（Depth）
# ──────────────────────────────────────────────────────────────

echo ""
echo "[3/7] 计算覆盖度..."
if [ ! -f "depth.tsv" ]; then
    # 建立索引
    bwa index contigs.fa

    # 比对
    bwa mem -t $THREADS contigs.fa clean_R1.fq.gz clean_R2.fq.gz | \
        samtools sort -@ 8 -o mapped.bam

    # 建立 BAM 索引
    samtools index mapped.bam

    # 计算覆盖度（JGI 格式）
    jgi_summarize_bam_contig_depths --outputDepth depth.tsv mapped.bam

    echo "✓ 覆盖度计算完成"
else
    echo "✓ 使用已有的覆盖度文件"
fi

# ──────────────────────────────────────────────────────────────
# Step 4: BUSCO 分析（强烈推荐）
# ──────────────────────────────────────────────────────────────

echo ""
echo "[4/7] BUSCO 标记基因鉴定..."
if [ ! -f "busco_out/run_eukaryota_odb10/full_table.tsv" ]; then
    busco \
        -i contigs.fa \
        -o busco_out \
        -l eukaryota_odb10 \
        -m genome \
        -c $THREADS \
        --offline  # 如果已下载数据库

    echo "✓ BUSCO 分析完成"
else
    echo "✓ 使用已有的 BUSCO 结果"
fi

# ──────────────────────────────────────────────────────────────
# Step 5: Tiara 分类（可选，用于过滤细菌/古菌）
# ──────────────────────────────────────────────────────────────

echo ""
echo "[5/7] Tiara 序列分类（可选）..."
if [ ! -f "tiara_out.txt" ]; then
    tiara \
        -i contigs.fa \
        -o tiara_out.txt \
        -t $THREADS \
        --tf all

    echo "✓ Tiara 分类完成"
else
    echo "✓ 使用已有的 Tiara 结果"
fi

# ──────────────────────────────────────────────────────────────
# Step 6: EukBin 分箱
# ──────────────────────────────────────────────────────────────

echo ""
echo "[6/7] EukBin 分箱..."
python -m eukbin run \
    --fasta contigs.fa \
    --depth depth.tsv \
    --busco busco_out/run_eukaryota_odb10/full_table.tsv \
    --tiara tiara_out.txt \
    --output eukbin_out \
    --epochs 300 \
    --threads $THREADS \
    --device auto \
    --save-embeddings

echo "✓ EukBin 分箱完成"

# ──────────────────────────────────────────────────────────────
# Step 7: 质量检查（可选，使用 CheckM2）
# ──────────────────────────────────────────────────────────────

echo ""
echo "[7/7] 质量检查（CheckM2）..."
if command -v checkm2 &> /dev/null; then
    checkm2 predict \
        --input eukbin_out/bins \
        --output-directory checkm2_out \
        -x fa \
        --threads $THREADS

    echo "✓ CheckM2 质量检查完成"
else
    echo "⚠ 未安装 CheckM2，跳过质量检查"
    echo "  安装方法: conda install -c conda-forge checkm2"
fi

# ──────────────────────────────────────────────────────────────
# 完成
# ──────────────────────────────────────────────────────────────

echo ""
echo "=========================================="
echo "流程完成！"
echo "=========================================="
echo ""
echo "主要输出文件："
echo "  - eukbin_out/bin_assignments.tsv  (分箱结果表)"
echo "  - eukbin_out/bins/*.fa             (各 bin 的 FASTA 文件)"
echo "  - eukbin_out/pipeline_stats.json  (统计信息)"
echo "  - checkm2_out/quality_report.tsv  (质量报告)"
echo ""
echo "下一步："
echo "  1. 查看分箱质量: cat eukbin_out/pipeline_stats.json"
echo "  2. 检查 HQ bins: grep 'HQ' checkm2_out/quality_report.tsv"
echo "  3. 下游分析: 注释、系统发育、比较基因组学等"
echo ""
