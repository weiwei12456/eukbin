#!/bin/bash
# ============================================
# EukBin 完整分箱流程 - 示例脚本
# ============================================
#
# 用途：演示从 contigs 到 bins 的完整流程
# 作者：Claude Code
# 日期：2026-02-11
#
# 使用方法：
#   1. 修改下面的配置参数
#   2. chmod +x example_workflow.sh
#   3. ./example_workflow.sh
#
# ============================================

set -e  # 遇到错误立即退出
set -u  # 使用未定义变量时报错

# ============================================
# 配置参数 - 根据您的实际情况修改
# ============================================

# 输入文件
ASSEMBLY="assembly.fa"           # 宏基因组组装结果
READS_1="reads_1.fq.gz"          # 双端测序 R1
READS_2="reads_2.fq.gz"          # 双端测序 R2
# READS_SINGLE="reads.fq.gz"     # 单端测序（如果使用）

# 输出目录
OUTPUT_DIR="eukbin_workflow_$(date +%Y%m%d_%H%M%S)"

# 计算资源
THREADS=16                       # CPU 线程数
DEVICE="cpu"                     # cpu 或 cuda (如果有 GPU)

# EukBin 参数
N_BINS=10                        # 预期的物种数量
EPOCHS=300                       # VAE 训练轮数
BATCH_SIZE=256                   # 批次大小
MIN_CONTIG_LEN=1500              # 最小 contig 长度(bp)

# BUSCO 数据库
BUSCO_LINEAGE="eukaryota_odb10"  # 或 fungi_odb10, metazoa_odb10

# 可选功能开关
RUN_TIARA=true                   # 是否运行 Tiara 分类
KEEP_BAM=true                    # 是否保留 BAM 文件
SAVE_EMBEDDINGS=true             # 是否保存 VAE 嵌入

# ============================================
# 函数定义
# ============================================

# 打印带时间戳的日志
log() {
    echo "[$(date '+%Y-%m-%d %H:%M:%S')] $1"
}

# 打印步骤标题
step_header() {
    echo ""
    echo "============================================"
    echo "$1"
    echo "============================================"
    echo ""
}

# 检查命令是否存在
check_command() {
    if ! command -v $1 &> /dev/null; then
        log "错误: 找不到命令 '$1'"
        log "请安装: $2"
        exit 1
    fi
}

# 检查文件是否存在
check_file() {
    if [ ! -f "$1" ]; then
        log "错误: 找不到文件 '$1'"
        exit 1
    fi
}

# ============================================
# 前置检查
# ============================================

step_header "前置检查"

# 检查输入文件
log "检查输入文件..."
check_file "$ASSEMBLY"
check_file "$READS_1"
check_file "$READS_2"

# 检查必需软件
log "检查必需软件..."
check_command "bwa" "conda install -c bioconda bwa"
check_command "samtools" "conda install -c bioconda samtools"
check_command "jgi_summarize_bam_contig_depths" "conda install -c bioconda metabat2"
check_command "busco" "conda install -c bioconda busco"
check_command "python" "conda install python"

if [ "$RUN_TIARA" = true ]; then
    check_command "tiara" "conda install -c bioconda tiara"
fi

# 检查 EukBin
log "检查 EukBin 安装..."
if ! python -c "import eukbin" 2>/dev/null; then
    log "错误: 找不到 EukBin"
    log "请安装: pip install eukbin"
    exit 1
fi

# 创建输出目录
log "创建输出目录: $OUTPUT_DIR"
mkdir -p "$OUTPUT_DIR"
cd "$OUTPUT_DIR"

# 保存配置
cat > config.txt << EOF
========================================
EukBin 工作流配置
========================================
运行时间: $(date)
工作目录: $(pwd)

输入文件:
  - Assembly: $ASSEMBLY
  - Reads R1: $READS_1
  - Reads R2: $READS_2

参数设置:
  - Threads: $THREADS
  - Device: $DEVICE
  - N_bins: $N_BINS
  - Epochs: $EPOCHS
  - Batch size: $BATCH_SIZE
  - Min contig length: $MIN_CONTIG_LEN
  - BUSCO lineage: $BUSCO_LINEAGE

可选功能:
  - Run Tiara: $RUN_TIARA
  - Keep BAM: $KEEP_BAM
  - Save embeddings: $SAVE_EMBEDDINGS
========================================
EOF

log "配置已保存到 config.txt"

# ============================================
# 步骤 1: 计算测序深度
# ============================================

step_header "步骤 1/5: 计算测序深度"

DEPTH_FILE="depth.tsv"

if [ -f "$DEPTH_FILE" ]; then
    log "跳过：深度文件已存在"
else
    # 1.1 构建 BWA 索引
    if [ ! -f "../${ASSEMBLY}.bwt" ]; then
        log "构建 BWA 索引..."
        bwa index "../$ASSEMBLY"
    else
        log "BWA 索引已存在"
    fi

    # 1.2 比对 reads
    if [ ! -f "mapped.bam" ]; then
        log "比对 reads 到 assembly..."
        log "  使用线程数: $THREADS"

        bwa mem -t $THREADS "../$ASSEMBLY" "../$READS_1" "../$READS_2" 2>> bwa.log | \
            samtools sort -@ 8 -o mapped.bam 2>> samtools.log

        log "创建 BAM 索引..."
        samtools index mapped.bam

        log "BAM 文件统计:"
        samtools flagstat mapped.bam | tee mapped_stats.txt
    else
        log "BAM 文件已存在"
    fi

    # 1.3 计算深度
    log "计算 contig 深度..."
    jgi_summarize_bam_contig_depths \
        --outputDepth "$DEPTH_FILE" \
        mapped.bam 2>> jgi.log

    # 检查输出
    if [ -f "$DEPTH_FILE" ]; then
        CONTIG_COUNT=$(tail -n +2 "$DEPTH_FILE" | wc -l)
        log "✅ 深度计算完成: $DEPTH_FILE ($CONTIG_COUNT contigs)"
    else
        log "❌ 错误: 深度文件未生成"
        exit 1
    fi

    # 清理 BAM 文件（可选）
    if [ "$KEEP_BAM" = false ]; then
        log "清理 BAM 文件..."
        rm -f mapped.bam mapped.bam.bai
    fi
fi

# ============================================
# 步骤 2: BUSCO 分析
# ============================================

step_header "步骤 2/5: BUSCO 分析"

BUSCO_FILE="busco_results.tsv"

if [ -f "$BUSCO_FILE" ]; then
    log "跳过：BUSCO 结果已存在"
else
    log "运行 BUSCO 分析..."
    log "  数据库: $BUSCO_LINEAGE"
    log "  线程数: $THREADS"

    # 运行 BUSCO
    busco \
        -i "../$ASSEMBLY" \
        -o busco_output \
        -l "$BUSCO_LINEAGE" \
        -m genome \
        --cpu $THREADS \
        --force \
        2>&1 | tee busco.log

    # 提取 full_table
    FULL_TABLE="busco_output/run_${BUSCO_LINEAGE}/full_table.tsv"

    if [ -f "$FULL_TABLE" ]; then
        cp "$FULL_TABLE" "$BUSCO_FILE"

        # 统计 BUSCO 基因
        COMPLETE=$(grep -c "Complete" "$BUSCO_FILE" || true)
        DUPLICATED=$(grep -c "Duplicated" "$BUSCO_FILE" || true)
        FRAGMENTED=$(grep -c "Fragmented" "$BUSCO_FILE" || true)

        log "✅ BUSCO 分析完成: $BUSCO_FILE"
        log "  Complete: $COMPLETE"
        log "  Duplicated: $DUPLICATED"
        log "  Fragmented: $FRAGMENTED"
    else
        log "❌ 错误: BUSCO 输出文件未找到"
        log "检查日志: busco.log"
        exit 1
    fi
fi

# ============================================
# 步骤 3: Tiara 分类（可选）
# ============================================

step_header "步骤 3/5: Tiara 分类 (可选)"

TIARA_FILE="tiara_output.tsv"
TIARA_ARG=""

if [ "$RUN_TIARA" = true ]; then
    if [ -f "$TIARA_FILE" ]; then
        log "跳过：Tiara 结果已存在"
    else
        log "运行 Tiara 分类..."

        tiara \
            -i "../$ASSEMBLY" \
            -o "$TIARA_FILE" \
            --threads $THREADS \
            2>&1 | tee tiara.log

        if [ -f "$TIARA_FILE" ]; then
            # 统计分类结果
            EUKARYA=$(grep -c "eukarya" "$TIARA_FILE" || true)
            BACTERIA=$(grep -c "bacteria" "$TIARA_FILE" || true)
            ARCHAEA=$(grep -c "archaea" "$TIARA_FILE" || true)

            log "✅ Tiara 分类完成: $TIARA_FILE"
            log "  Eukarya: $EUKARYA"
            log "  Bacteria: $BACTERIA"
            log "  Archaea: $ARCHAEA"
        else
            log "⚠️  警告: Tiara 输出文件未找到，继续运行（不使用 Tiara）"
        fi
    fi

    if [ -f "$TIARA_FILE" ]; then
        TIARA_ARG="--tiara $TIARA_FILE"
    fi
else
    log "跳过 Tiara 分类（RUN_TIARA=false）"
fi

# ============================================
# 步骤 4: EukBin 分箱
# ============================================

step_header "步骤 4/5: EukBin 分箱"

EUKBIN_OUTPUT="eukbin_results"

if [ -d "$EUKBIN_OUTPUT" ]; then
    log "跳过：EukBin 结果已存在"
else
    log "运行 EukBin 分箱..."
    log "  参数:"
    log "    - Assembly: ../$ASSEMBLY"
    log "    - Depth: $DEPTH_FILE"
    log "    - BUSCO: $BUSCO_FILE"
    log "    - N_bins: $N_BINS"
    log "    - Epochs: $EPOCHS"
    log "    - Batch size: $BATCH_SIZE"
    log "    - Min contig length: $MIN_CONTIG_LEN"
    log "    - Device: $DEVICE"
    log "    - Threads: $THREADS"

    # 构建命令
    CMD="python -m eukbin run \
        --fasta ../$ASSEMBLY \
        --depth $DEPTH_FILE \
        --busco $BUSCO_FILE \
        $TIARA_ARG \
        --output $EUKBIN_OUTPUT \
        --n-bins $N_BINS \
        --epochs $EPOCHS \
        --batch-size $BATCH_SIZE \
        --min-contig-len $MIN_CONTIG_LEN \
        --threads $THREADS \
        --device $DEVICE"

    if [ "$SAVE_EMBEDDINGS" = true ]; then
        CMD="$CMD --save-embeddings"
    fi

    # 运行 EukBin
    log "执行命令:"
    echo "$CMD" | tee eukbin_cmd.txt
    echo ""

    eval $CMD 2>&1 | tee eukbin.log

    # 检查输出
    if [ -f "$EUKBIN_OUTPUT/bin_assignments.tsv" ]; then
        BIN_COUNT=$(tail -n +2 "$EUKBIN_OUTPUT/bin_assignments.tsv" | cut -f2 | sort -u | wc -l)
        BINNED_CONTIGS=$(tail -n +2 "$EUKBIN_OUTPUT/bin_assignments.tsv" | wc -l)

        log "✅ EukBin 分箱完成！"
        log "  生成 bins 数量: $BIN_COUNT"
        log "  分箱 contigs 数量: $BINNED_CONTIGS"
        log "  输出目录: $EUKBIN_OUTPUT"
    else
        log "❌ 错误: EukBin 输出文件未生成"
        log "检查日志: eukbin.log"
        exit 1
    fi
fi

# ============================================
# 步骤 5: 质量评估
# ============================================

step_header "步骤 5/5: 质量评估"

EVAL_FILE="evaluation_report.txt"

if [ -f "$EVAL_FILE" ]; then
    log "跳过：评估报告已存在"
else
    log "运行质量评估..."

    python -m eukbin evaluate \
        --bins "$EUKBIN_OUTPUT/bin_assignments.tsv" \
        --busco "$BUSCO_FILE" \
        --fasta "../$ASSEMBLY" \
        --tool-name EukBin \
        > "$EVAL_FILE" 2>&1

    if [ -f "$EVAL_FILE" ]; then
        log "✅ 质量评估完成: $EVAL_FILE"
        echo ""
        cat "$EVAL_FILE"
    else
        log "⚠️  警告: 评估报告未生成"
    fi
fi

# ============================================
# 生成总结报告
# ============================================

step_header "生成总结报告"

SUMMARY_FILE="workflow_summary.txt"

cat > "$SUMMARY_FILE" << EOF
========================================
EukBin 工作流运行总结
========================================
完成时间: $(date)
工作目录: $(pwd)

========================================
输入文件
========================================
Assembly: $ASSEMBLY
  - 文件大小: $(du -h "../$ASSEMBLY" | cut -f1)

Reads:
  - R1: $READS_1 ($(du -h "../$READS_1" | cut -f1))
  - R2: $READS_2 ($(du -h "../$READS_2" | cut -f1))

========================================
输出文件
========================================
EOF

# 列出主要输出文件
for file in "$DEPTH_FILE" "$BUSCO_FILE" "$TIARA_FILE" "$EVAL_FILE"; do
    if [ -f "$file" ]; then
        echo "✅ $file ($(du -h "$file" | cut -f1))" >> "$SUMMARY_FILE"
    fi
done

cat >> "$SUMMARY_FILE" << EOF

EukBin 结果:
  - bin_assignments.tsv
  - bins/ ($(ls "$EUKBIN_OUTPUT/bins/" 2>/dev/null | wc -l) FASTA files)
  - pipeline_stats.json

========================================
质量统计
========================================
EOF

if [ -f "$EUKBIN_OUTPUT/pipeline_stats.json" ]; then
    cat "$EUKBIN_OUTPUT/pipeline_stats.json" >> "$SUMMARY_FILE"
fi

cat >> "$SUMMARY_FILE" << EOF

========================================
详细评估
========================================
EOF

if [ -f "$EVAL_FILE" ]; then
    cat "$EVAL_FILE" >> "$SUMMARY_FILE"
fi

cat >> "$SUMMARY_FILE" << EOF

========================================
下一步建议
========================================
1. 查看高质量 bins:
   ls -lh $EUKBIN_OUTPUT/bins/

2. 进行基因预测:
   prodigal -i $EUKBIN_OUTPUT/bins/bin_001.fa \\
            -o genes.gff -a proteins.faa

3. 物种鉴定:
   gtdbtk classify_wf \\
       --genome_dir $EUKBIN_OUTPUT/bins/ \\
       --out_dir gtdbtk_output

4. 功能注释:
   emapper.py -i proteins.faa -o annotation

========================================
日志文件
========================================
- bwa.log: BWA 比对日志
- samtools.log: Samtools 日志
- jgi.log: 深度计算日志
- busco.log: BUSCO 分析日志
- tiara.log: Tiara 分类日志 (如果运行)
- eukbin.log: EukBin 运行日志

========================================
EOF

log "总结报告已生成: $SUMMARY_FILE"

# ============================================
# 完成
# ============================================

step_header "流程完成！"

cat "$SUMMARY_FILE"

log ""
log "所有步骤已完成！"
log "工作目录: $(pwd)"
log ""
log "主要输出文件:"
log "  - $SUMMARY_FILE       : 总结报告"
log "  - $DEPTH_FILE         : 深度信息"
log "  - $BUSCO_FILE         : BUSCO 分析"
log "  - $EUKBIN_OUTPUT/     : EukBin 结果"
log "  - $EVAL_FILE          : 质量评估"
log ""
log "检查结果:"
log "  cat $SUMMARY_FILE"
log "  ls $EUKBIN_OUTPUT/bins/"
log ""

exit 0
