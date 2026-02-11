# EukBin 完整分箱流程 - 从 Contigs 到 Bins

## 📋 流程总览

```
原始数据 (reads.fq)
    ↓
[可选] 质控和去宿主
    ↓
宏基因组组装 (metaSPAdes/MEGAHIT)
    ↓
Contigs (assembly.fa) ← 您从这里开始
    ↓
┌─────────────────────┬─────────────────────┬─────────────────────┐
│                     │                     │                     │
│ 步骤 1: 计算深度     │ 步骤 2: BUSCO 分析  │ 步骤 3: 其他特征    │
│ (必需)              │ (必需)              │ (可选)              │
│                     │                     │                     │
│ Reads → BAM         │ Contigs → BUSCO     │ Tiara/GFF          │
│   ↓                 │   ↓                 │   ↓                 │
│ depth.tsv           │ full_table.tsv      │ tiara.tsv/gff      │
└─────────────────────┴─────────────────────┴─────────────────────┘
                            ↓
                    步骤 4: EukBin 分箱
                            ↓
                    ┌───────────────────┐
                    │ bin_assignments   │
                    │ bins/*.fa         │
                    │ stats.json        │
                    └───────────────────┘
                            ↓
                    步骤 5: 后续分析
                    (基因预测、注释等)
```

---

## 🎯 完整流程详解

### 准备工作：您需要什么

**必需输入：**
1. ✅ **Contigs (assembly.fa)** - 宏基因组组装结果
2. ✅ **原始 Reads (reads_1.fq, reads_2.fq)** - 用于计算深度

**可选输入：**
3. ⚠️ 已有的 BAM 文件（如果已做过比对）

---

## 📍 步骤 1: 计算测序深度 (Depth Calculation)

### 为什么需要？
- **深度信息** = 每个 contig 的测序覆盖度
- EukBin 用深度来判断不同生物的丰度差异
- 同一物种的 contigs 应该有相似的深度

### 方法 A: 使用 BWA + MetaBAT2 工具链（推荐）

#### 1.1 构建索引
```bash
# 为 assembly 建立 BWA 索引
bwa index assembly.fa
```

#### 1.2 比对 reads
```bash
# 双端测序数据
bwa mem -t 16 assembly.fa reads_1.fq reads_2.fq | \
    samtools sort -@ 8 -o mapped.bam

# 单端测序数据
bwa mem -t 16 assembly.fa reads.fq | \
    samtools sort -@ 8 -o mapped.bam
```

**参数说明：**
- `-t 16`: 使用 16 线程
- `-@ 8`: samtools 使用 8 线程
- `mapped.bam`: 输出的排序 BAM 文件

#### 1.3 计算深度（JGI 格式）
```bash
# 使用 MetaBAT2 的 jgi_summarize_bam_contig_depths 工具
jgi_summarize_bam_contig_depths \
    --outputDepth depth.tsv \
    mapped.bam

# 如果有多个样本
jgi_summarize_bam_contig_depths \
    --outputDepth depth.tsv \
    sample1.bam sample2.bam sample3.bam
```

**输出格式：**
```
contigName  contigLen  totalAvgDepth  sample1.bam  sample1.bam-var  sample2.bam  sample2.bam-var
contig_1    5000       45.2           50.1         5.2              40.3         4.8
contig_2    8000       23.8           25.0         3.1              22.6         2.9
```

### 方法 B: 使用 CoverM（更快）

```bash
# 安装 CoverM
conda install -c bioconda coverm

# 计算深度
coverm contig \
    --coupled reads_1.fq reads_2.fq \
    --reference assembly.fa \
    --output-file depth.tsv \
    --output-format metabat \
    --threads 16
```

---

## 📍 步骤 2: BUSCO 分析（必需）

### 为什么需要？
- **BUSCO** = 单拷贝直系同源基因标记
- EukBin 用 BUSCO 作为种子和约束
- 帮助识别高质量的真核生物基因组片段

### 2.1 安装 BUSCO

```bash
# 使用 conda 安装
conda create -n busco -c bioconda -c conda-forge busco=5.4.0
conda activate busco

# 或使用 Docker
docker pull ezlabgva/busco:v5.4.0_cv1
```

### 2.2 下载 BUSCO 数据库

```bash
# 下载真核生物数据库（推荐用于宏基因组）
busco --download eukaryota_odb10

# 其他可选数据库
busco --download fungi_odb10          # 真菌
busco --download metazoa_odb10         # 后生动物
busco --download viridiplantae_odb10   # 绿色植物
```

### 2.3 运行 BUSCO

```bash
# 基本运行
busco \
    -i assembly.fa \
    -o busco_output \
    -l eukaryota_odb10 \
    -m genome \
    --cpu 16

# 输出文件位置
# busco_output/run_eukaryota_odb10/full_table.tsv  ← 这是我们需要的
```

**重要参数：**
- `-i`: 输入的 assembly FASTA
- `-o`: 输出目录名
- `-l`: BUSCO 数据库（eukaryota_odb10 包含 255 个基因）
- `-m genome`: 模式（genome 模式用于组装结果）
- `--cpu`: 线程数

### 2.4 提取需要的文件

```bash
# EukBin 需要的是 full_table.tsv
cp busco_output/run_eukaryota_odb10/full_table.tsv ./busco_results.tsv
```

**输出格式：**
```
# Busco id    Status      Sequence    Score    Length    OrthoDB url    Description
EOG090X0001   Complete    contig_1    1500.0   450       https://...    DNA polymerase
EOG090X0002   Complete    contig_1    1480.0   420       https://...    RNA polymerase II
EOG090X0003   Duplicated  contig_1    1400.0   450       https://...    Histone H3
EOG090X0003   Duplicated  contig_2    1380.0   445       https://...    Histone H3
```

---

## 📍 步骤 3: 可选特征（提高准确性）

### 3.1 Tiara - 真核/原核分类（推荐）

**为什么使用？**
- 区分真核和原核 contigs
- EukBin 只处理真核 contigs，提高效率

```bash
# 安装 Tiara
conda install -c bioconda tiara

# 运行 Tiara
tiara -i assembly.fa \
      -o tiara_output.tsv \
      --threads 16

# Tiara 输出格式
# sequence_id    classification    confidence
# contig_1       eukarya          0.95
# contig_2       bacteria         0.88
# contig_3       eukarya          0.91
```

### 3.2 基因预测 (GFF) - 高级用户

```bash
# 使用 Augustus 或 GeneMark 进行基因预测
augustus --species=generic assembly.fa > genes.gff
```

---

## 📍 步骤 4: 运行 EukBin 分箱

### 4.1 准备输入文件检查清单

确认您有以下文件：
```bash
✅ assembly.fa        # 组装结果
✅ depth.tsv          # 深度信息（步骤1）
✅ busco_results.tsv  # BUSCO 分析（步骤2）
⚠️ tiara_output.tsv  # 可选
⚠️ genes.gff         # 可选
```

### 4.2 命令行运行（推荐）

```bash
# 基本运行（只用必需参数）
python -m eukbin run \
    --fasta assembly.fa \
    --depth depth.tsv \
    --busco busco_results.tsv \
    --output eukbin_output \
    --n-bins 10

# 完整运行（包含可选参数）
python -m eukbin run \
    --fasta assembly.fa \
    --depth depth.tsv \
    --busco busco_results.tsv \
    --tiara tiara_output.tsv \
    --output eukbin_output \
    --n-bins 10 \
    --epochs 300 \
    --batch-size 256 \
    --threads 16 \
    --device cuda
```

**关键参数说明：**

| 参数 | 说明 | 推荐值 |
|------|------|--------|
| `--n-bins` | 预期的物种数量 | 根据样本复杂度设置（5-20） |
| `--epochs` | VAE 训练轮数 | 快速测试: 50，标准: 300，高质量: 1000 |
| `--batch-size` | 批次大小 | 小数据: 64-128，大数据: 256-512 |
| `--min-contig-len` | 最小 contig 长度 | 1000-2500 bp |
| `--threads` | CPU 线程数 | 8-32 |
| `--device` | 计算设备 | `cpu` 或 `cuda` (有GPU时) |

### 4.3 Galaxy 界面运行

如果使用 Galaxy：
1. 上传所有准备好的文件
2. 搜索 "EukBin: Complete binning"
3. 选择输入文件
4. 调整参数（根据上面的推荐值）
5. 点击 Execute

### 4.4 查看输出

```bash
eukbin_output/
├── bin_assignments.tsv    # 主要结果：每个 contig 的分箱
├── bins/                  # 每个 bin 的 FASTA 文件
│   ├── bin_001.fa
│   ├── bin_002.fa
│   └── ...
├── pipeline_stats.json    # 质量统计
└── embeddings.npz         # VAE 嵌入（可选）
```

**bin_assignments.tsv 格式：**
```
contig_id    bin_id    length    coverage
contig_1     1         5000      45.2
contig_2     1         8000      48.5
contig_3     2         6000      23.8
```

---

## 📍 步骤 5: 质量评估和后续分析

### 5.1 使用 EukBin Evaluate

```bash
python -m eukbin evaluate \
    --bins eukbin_output/bin_assignments.tsv \
    --busco busco_results.tsv \
    --fasta assembly.fa \
    --tool-name EukBin
```

### 5.2 使用 CheckM2（独立验证）

```bash
# 安装 CheckM2
conda install -c bioconda checkm2

# 评估每个 bin
checkm2 predict \
    --input eukbin_output/bins/ \
    --output checkm2_output \
    --threads 16
```

### 5.3 后续分析

1. **基因预测和注释**
   ```bash
   # 对每个高质量 bin 进行基因预测
   prodigal -i bin_001.fa -o genes.gff -a proteins.faa
   ```

2. **物种鉴定**
   ```bash
   # 使用 GTDB-Tk 进行分类
   gtdbtk classify_wf \
       --genome_dir eukbin_output/bins/ \
       --out_dir gtdbtk_output
   ```

3. **功能注释**
   ```bash
   # 使用 eggNOG-mapper
   emapper.py -i proteins.faa -o annotation
   ```

---

## 🔄 完整流程脚本示例

创建一个自动化脚本 `complete_eukbin_workflow.sh`：

```bash
#!/bin/bash
set -e  # 遇到错误立即退出

# ============================================
# EukBin 完整分箱流程
# ============================================

# 配置参数
ASSEMBLY="assembly.fa"
READS_1="reads_1.fq"
READS_2="reads_2.fq"
THREADS=16
OUTPUT_DIR="eukbin_workflow_output"

echo "=== EukBin 完整分箱流程 ==="
echo "Assembly: $ASSEMBLY"
echo "Reads: $READS_1, $READS_2"
echo "Threads: $THREADS"
echo ""

# 创建输出目录
mkdir -p $OUTPUT_DIR
cd $OUTPUT_DIR

# ============================================
# 步骤 1: 计算深度
# ============================================
echo "[1/4] 计算测序深度..."

# 1.1 构建 BWA 索引
if [ ! -f "../$ASSEMBLY.bwt" ]; then
    echo "  - 构建 BWA 索引"
    bwa index ../$ASSEMBLY
fi

# 1.2 比对 reads
if [ ! -f "mapped.bam" ]; then
    echo "  - 比对 reads 到 assembly"
    bwa mem -t $THREADS ../$ASSEMBLY ../$READS_1 ../$READS_2 | \
        samtools sort -@ 8 -o mapped.bam
    samtools index mapped.bam
fi

# 1.3 计算深度
if [ ! -f "depth.tsv" ]; then
    echo "  - 计算 contig 深度"
    jgi_summarize_bam_contig_depths \
        --outputDepth depth.tsv \
        mapped.bam
fi

echo "✅ 深度计算完成: depth.tsv"

# ============================================
# 步骤 2: BUSCO 分析
# ============================================
echo "[2/4] 运行 BUSCO 分析..."

if [ ! -f "busco_results.tsv" ]; then
    busco \
        -i ../$ASSEMBLY \
        -o busco_output \
        -l eukaryota_odb10 \
        -m genome \
        --cpu $THREADS \
        --force

    # 提取 full_table
    cp busco_output/run_eukaryota_odb10/full_table.tsv busco_results.tsv
fi

echo "✅ BUSCO 分析完成: busco_results.tsv"

# ============================================
# 步骤 3: Tiara 分类（可选）
# ============================================
echo "[3/4] 运行 Tiara 分类..."

if [ ! -f "tiara_output.tsv" ]; then
    tiara \
        -i ../$ASSEMBLY \
        -o tiara_output.tsv \
        --threads $THREADS
fi

echo "✅ Tiara 分类完成: tiara_output.tsv"

# ============================================
# 步骤 4: EukBin 分箱
# ============================================
echo "[4/4] 运行 EukBin 分箱..."

python -m eukbin run \
    --fasta ../$ASSEMBLY \
    --depth depth.tsv \
    --busco busco_results.tsv \
    --tiara tiara_output.tsv \
    --output eukbin_results \
    --n-bins 10 \
    --epochs 300 \
    --batch-size 256 \
    --threads $THREADS \
    --device cpu \
    --save-embeddings

echo "✅ EukBin 分箱完成！"

# ============================================
# 步骤 5: 质量评估
# ============================================
echo "[5/5] 评估分箱质量..."

python -m eukbin evaluate \
    --bins eukbin_results/bin_assignments.tsv \
    --busco busco_results.tsv \
    --fasta ../$ASSEMBLY \
    --tool-name EukBin \
    > evaluation_report.txt

echo "✅ 质量评估完成！"

# ============================================
# 总结
# ============================================
echo ""
echo "=========================================="
echo "完整流程运行完毕！"
echo "=========================================="
echo ""
echo "输出文件："
echo "  - depth.tsv              : 深度信息"
echo "  - busco_results.tsv      : BUSCO 分析"
echo "  - tiara_output.tsv       : 真核/原核分类"
echo "  - eukbin_results/        : EukBin 分箱结果"
echo "    ├── bin_assignments.tsv"
echo "    ├── bins/*.fa"
echo "    └── pipeline_stats.json"
echo "  - evaluation_report.txt  : 质量评估报告"
echo ""
echo "下一步："
echo "  1. 查看质量报告: cat evaluation_report.txt"
echo "  2. 检查 bins: ls eukbin_results/bins/"
echo "  3. 进行下游分析（基因预测、注释等）"
echo ""
```

**使用方法：**
```bash
# 1. 保存脚本
nano complete_eukbin_workflow.sh

# 2. 赋予执行权限
chmod +x complete_eukbin_workflow.sh

# 3. 运行
./complete_eukbin_workflow.sh
```

---

## 📊 不同数据规模的参数建议

### 小型数据集 (<500 MB assembly)
```bash
--n-bins 5
--epochs 100
--batch-size 128
--min-contig-len 1000
--threads 8
```

### 中型数据集 (0.5-2 GB assembly)
```bash
--n-bins 10
--epochs 300
--batch-size 256
--min-contig-len 1500
--threads 16
--device cuda  # 如果有 GPU
```

### 大型数据集 (>2 GB assembly)
```bash
--n-bins 20
--epochs 500
--batch-size 512
--min-contig-len 2500
--threads 32
--device cuda  # 强烈推荐 GPU
```

---

## ⏱️ 预计运行时间

| 步骤 | 小型 | 中型 | 大型 |
|------|------|------|------|
| BWA 比对 | 10-30 分钟 | 1-3 小时 | 6-12 小时 |
| 深度计算 | 5 分钟 | 10-30 分钟 | 1-2 小时 |
| BUSCO | 30 分钟 - 2 小时 | 2-6 小时 | 12-24 小时 |
| Tiara | 5-10 分钟 | 10-30 分钟 | 30 分钟 - 1 小时 |
| EukBin (CPU) | 10-30 分钟 | 30 分钟 - 2 小时 | 2-6 小时 |
| EukBin (GPU) | 5-10 分钟 | 15-30 分钟 | 30 分钟 - 1 小时 |
| **总计 (CPU)** | **1-4 小时** | **4-12 小时** | **24-48 小时** |
| **总计 (GPU)** | **1-3 小时** | **3-8 小时** | **18-36 小时** |

---

## 🎯 快速测试流程（使用提供的测试数据）

如果您只想快速测试 EukBin 本身（跳过深度和 BUSCO 计算）：

```bash
# 使用已准备好的测试数据
cd /Users/weiweicai/vs code/eukbin/examples/galaxy_test

# 直接运行 EukBin
python -m eukbin run \
    --fasta test_assembly.fa \
    --depth test_depth.tsv \
    --busco test_busco.tsv \
    --output quick_test \
    --n-bins 3 \
    --epochs 50 \
    --batch-size 64 \
    --device cpu

# 查看结果
cat quick_test/pipeline_stats.json
ls quick_test/bins/
```

---

## 📚 参考资源

### 软件安装
- **BWA**: https://github.com/lh3/bwa
- **Samtools**: http://www.htslib.org/
- **MetaBAT2**: https://bitbucket.org/berkeleylab/metabat
- **BUSCO**: https://busco.ezlab.org/
- **Tiara**: https://github.com/ibe-uw/tiara
- **CoverM**: https://github.com/wwood/CoverM

### 数据库
- **BUSCO数据库**: https://busco-data.ezlab.org/v5/data/lineages/
- **eukaryota_odb10**: 255 个单拷贝基因，适用于大多数真核生物

### 教程
- **宏基因组组装**: https://metagenomics-workshop.readthedocs.io/
- **BUSCO 使用**: https://busco.ezlab.org/busco_userguide.html

---

## ✅ 流程检查清单

完成流程前检查：
- [ ] 有组装好的 contigs (assembly.fa)
- [ ] 有原始 reads 文件（用于计算深度）
- [ ] 安装了所需软件（BWA, Samtools, MetaBAT2, BUSCO, EukBin）
- [ ] 下载了 BUSCO 数据库（eukaryota_odb10）
- [ ] 有足够的计算资源（RAM, CPU/GPU）

运行过程中：
- [ ] 每一步都生成了预期的输出文件
- [ ] 检查日志没有错误信息
- [ ] 中间文件大小合理（不是空文件）

完成后：
- [ ] bin_assignments.tsv 包含所有 contigs
- [ ] bins/ 文件夹有 FASTA 文件
- [ ] pipeline_stats.json 显示合理的质量指标
- [ ] 至少有 1-2 个 HQ 或 MQ bins

---

**创建日期：** 2026-02-11
**适用版本：** EukBin 0.1.0
**流程类型：** 真核宏基因组分箱
