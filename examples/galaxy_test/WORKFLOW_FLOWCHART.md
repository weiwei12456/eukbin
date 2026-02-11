# EukBin 完整流程图解

## 📊 简化流程图

```
┌─────────────────────────────────────────────────────────────┐
│                   起点：宏基因组组装                          │
│                   assembly.fa (contigs)                      │
└─────────────────────────────────────────────────────────────┘
                            │
                ┌───────────┴───────────┐
                │                       │
                ▼                       ▼
    ┌───────────────────┐   ┌───────────────────┐
    │  原始 Reads       │   │  组装结果         │
    │  reads_1.fq       │   │  assembly.fa      │
    │  reads_2.fq       │   │                   │
    └───────────────────┘   └───────────────────┘
                │                       │
                ▼                       ▼
    ┌───────────────────┐   ┌───────────────────┐
    │ 步骤 1: 比对      │   │ 步骤 2: BUSCO     │
    │ BWA + Samtools    │   │ busco -l euk...   │
    │ 30分钟-3小时      │   │ 2-6小时           │
    └───────────────────┘   └───────────────────┘
                │                       │
                ▼                       ▼
    ┌───────────────────┐   ┌───────────────────┐
    │ BAM 文件          │   │ BUSCO 结果        │
    │ mapped.bam        │   │ full_table.tsv    │
    └───────────────────┘   └───────────────────┘
                │                       │
                ▼                       │
    ┌───────────────────┐               │
    │ 计算深度          │               │
    │ jgi_...depths     │               │
    │ 10-30分钟         │               │
    └───────────────────┘               │
                │                       │
                ▼                       │
    ┌───────────────────┐               │
    │ depth.tsv         │               │
    └───────────────────┘               │
                │                       │
                └───────────┬───────────┘
                            │
                            ▼
                ┌───────────────────────┐
                │   [可选] 步骤 3       │
                │   Tiara 分类          │
                │   tiara_output.tsv    │
                └───────────────────────┘
                            │
                            ▼
        ┌─────────────────────────────────────┐
        │       步骤 4: EukBin 分箱           │
        │   python -m eukbin run ...          │
        │   30分钟-6小时 (取决于数据大小)      │
        └─────────────────────────────────────┘
                            │
                ┌───────────┴───────────┐
                │                       │
                ▼                       ▼
    ┌───────────────────┐   ┌───────────────────┐
    │ bin_assignments   │   │ FASTA bins        │
    │ .tsv              │   │ bin_001.fa        │
    │                   │   │ bin_002.fa        │
    │                   │   │ ...               │
    └───────────────────┘   └───────────────────┘
                │                       │
                └───────────┬───────────┘
                            │
                            ▼
                ┌───────────────────────┐
                │  步骤 5: 质量评估     │
                │  eukbin evaluate      │
                │  或 CheckM2           │
                └───────────────────────┘
                            │
                            ▼
                ┌───────────────────────┐
                │  evaluation_report    │
                │  HQ/MQ/LQ 统计        │
                └───────────────────────┘
                            │
                            ▼
                ┌───────────────────────┐
                │  后续分析             │
                │  - 基因预测           │
                │  - 物种鉴定           │
                │  - 功能注释           │
                └───────────────────────┘
```

---

## 🔄 详细步骤拆解

### 前置条件

**您需要有：**
```
✅ assembly.fa           宏基因组组装结果
✅ reads_1.fq.gz        原始测序数据 (R1)
✅ reads_2.fq.gz        原始测序数据 (R2)
```

**软件要求：**
```
✅ BWA              reads 比对
✅ Samtools         BAM 处理
✅ MetaBAT2         深度计算
✅ BUSCO            标记基因分析
✅ EukBin           分箱主程序
⚠️ Tiara (可选)     真核/原核分类
```

---

### 步骤 1: 计算测序深度 (Depth Calculation)

**输入：**
- assembly.fa
- reads_1.fq.gz
- reads_2.fq.gz

**命令：**
```bash
# 1.1 建立索引
bwa index assembly.fa

# 1.2 比对
bwa mem -t 16 assembly.fa reads_1.fq reads_2.fq | \
    samtools sort -o mapped.bam

# 1.3 计算深度
jgi_summarize_bam_contig_depths \
    --outputDepth depth.tsv \
    mapped.bam
```

**输出：**
```
depth.tsv (格式)
┌────────────┬───────────┬──────────┬────────────┬─────────────┐
│ contigName │ contigLen │ avgDepth │ sample1    │ sample1-var │
├────────────┼───────────┼──────────┼────────────┼─────────────┤
│ contig_1   │ 5000      │ 45.2     │ 50.1       │ 5.2         │
│ contig_2   │ 8000      │ 23.8     │ 25.0       │ 3.1         │
└────────────┴───────────┴──────────┴────────────┴─────────────┘
```

**时间估计：**
- 小型数据 (<500MB): 30分钟 - 1小时
- 中型数据 (0.5-2GB): 1-3小时
- 大型数据 (>2GB): 6-12小时

---

### 步骤 2: BUSCO 分析

**输入：**
- assembly.fa

**命令：**
```bash
# 下载数据库（仅首次）
busco --download eukaryota_odb10

# 运行 BUSCO
busco -i assembly.fa \
      -o busco_output \
      -l eukaryota_odb10 \
      -m genome \
      --cpu 16

# 提取结果
cp busco_output/run_eukaryota_odb10/full_table.tsv \
   busco_results.tsv
```

**输出：**
```
busco_results.tsv (格式)
┌─────────────┬────────────┬──────────┬───────┬────────┐
│ Busco id    │ Status     │ Sequence │ Score │ Length │
├─────────────┼────────────┼──────────┼───────┼────────┤
│ EOG090X0001 │ Complete   │ contig_1 │ 1500  │ 450    │
│ EOG090X0002 │ Complete   │ contig_1 │ 1480  │ 420    │
│ EOG090X0003 │ Duplicated │ contig_1 │ 1400  │ 450    │
│ EOG090X0003 │ Duplicated │ contig_2 │ 1380  │ 445    │
│ EOG090X0004 │ Fragmented │ contig_3 │ 800   │ 200    │
└─────────────┴────────────┴──────────┴───────┴────────┘
```

**BUSCO 状态说明：**
- **Complete**: 完整基因，单拷贝
- **Duplicated**: 完整基因，多拷贝（可能表示污染或倍性）
- **Fragmented**: 不完整基因
- **Missing**: 未找到的基因

**时间估计：**
- 小型数据: 30分钟 - 2小时
- 中型数据: 2-6小时
- 大型数据: 12-24小时

---

### 步骤 3: Tiara 分类 (可选但推荐)

**输入：**
- assembly.fa

**命令：**
```bash
tiara -i assembly.fa \
      -o tiara_output.tsv \
      --threads 16
```

**输出：**
```
tiara_output.tsv (格式)
┌─────────────┬────────────────┬────────────┐
│ sequence_id │ classification │ confidence │
├─────────────┼────────────────┼────────────┤
│ contig_1    │ eukarya        │ 0.95       │
│ contig_2    │ eukarya        │ 0.91       │
│ contig_3    │ bacteria       │ 0.88       │
│ contig_4    │ archaea        │ 0.76       │
└─────────────┴────────────────┴────────────┘
```

**作用：**
- 过滤掉原核生物 contigs
- 提高 EukBin 运行效率
- 减少假阳性

**时间估计：** 5-30分钟

---

### 步骤 4: EukBin 分箱 (核心步骤)

**输入：**
- assembly.fa
- depth.tsv (步骤1)
- busco_results.tsv (步骤2)
- tiara_output.tsv (步骤3, 可选)

**命令：**
```bash
python -m eukbin run \
    --fasta assembly.fa \
    --depth depth.tsv \
    --busco busco_results.tsv \
    --tiara tiara_output.tsv \
    --output eukbin_results \
    --n-bins 10 \
    --epochs 300 \
    --batch-size 256 \
    --threads 16 \
    --device cpu
```

**内部流程：**
```
M1: 特征提取 (5分钟)
  ├─ TNF (四核苷酸频率)
  ├─ GC content
  └─ Coverage (从 depth.tsv)

M2: BUSCO 种子 (1分钟)
  ├─ 生成约束 (同一 BUSCO → 同一 bin)
  └─ 锚定 contigs (包含 BUSCO 的 contigs)

M3: VAE 训练和聚类 (70% 时间)
  ├─ 训练带约束的 β-VAE
  ├─ 降维到潜在空间
  └─ K-means 聚类

M4: 精修 (20% 时间)
  ├─ Merge (合并相似 bins)
  ├─ Split (分割异质 bins)
  └─ Haplotig 检测

M5: 质量评估 (5% 时间)
  └─ BUSCO 完整度/污染度

M6: 输出 (<1分钟)
  ├─ bin_assignments.tsv
  ├─ bins/*.fa
  └─ pipeline_stats.json
```

**输出：**
```
eukbin_results/
├── bin_assignments.tsv     每个 contig 的分箱结果
├── bins/                   每个 bin 的 FASTA 文件
│   ├── bin_001.fa
│   ├── bin_002.fa
│   └── ...
├── pipeline_stats.json     质量统计 (HQ/MQ/LQ counts)
└── embeddings.npz          VAE 嵌入 (可选)
```

**时间估计：**
- 小型数据 (CPU): 10-30分钟
- 中型数据 (CPU): 30分钟 - 2小时
- 大型数据 (CPU): 2-6小时
- 使用 GPU 可加速 3-5 倍

---

### 步骤 5: 质量评估

**输入：**
- bin_assignments.tsv
- busco_results.tsv
- assembly.fa

**命令：**
```bash
python -m eukbin evaluate \
    --bins eukbin_results/bin_assignments.tsv \
    --busco busco_results.tsv \
    --fasta assembly.fa \
    --tool-name EukBin
```

**输出示例：**
```
────────────────────────────────────────────────
工具：EukBin
Bins 总数：12
  HQ (≥90% comp, ≤5% cont):  8
  MQ (≥50% comp, ≤10% cont): 3
  LQ:                         1
平均完整度：85.3%
平均污染度：3.2%
总分箱量：  145.6 Mb
────────────────────────────────────────────────
```

**质量标准（MIMAG）：**
- **HQ**: 完整度 ≥90%, 污染度 ≤5% → 可发表
- **MQ**: 完整度 ≥50%, 污染度 ≤10% → 可分析
- **LQ**: 其他 → 参考

---

## 📁 文件依赖关系图

```
assembly.fa ────┐
                ├──→ BWA index
reads_*.fq ─────┘        │
                         ▼
                    mapped.bam
                         │
                         ▼
                    depth.tsv ─────┐
                                   │
assembly.fa ───→ BUSCO ───→ busco_results.tsv ─┤
                                                ├──→ EukBin ───→ bins
assembly.fa ───→ Tiara ───→ tiara_output.tsv ──┘
```

---

## ⚡ 快速命令速查

### 从头开始（完整流程）
```bash
# 1. 深度
bwa index assembly.fa
bwa mem -t 16 assembly.fa reads_1.fq reads_2.fq | samtools sort -o mapped.bam
jgi_summarize_bam_contig_depths --outputDepth depth.tsv mapped.bam

# 2. BUSCO
busco -i assembly.fa -o busco_out -l eukaryota_odb10 -m genome --cpu 16
cp busco_out/run_eukaryota_odb10/full_table.tsv busco_results.tsv

# 3. Tiara (可选)
tiara -i assembly.fa -o tiara_output.tsv --threads 16

# 4. EukBin
python -m eukbin run \
    --fasta assembly.fa \
    --depth depth.tsv \
    --busco busco_results.tsv \
    --tiara tiara_output.tsv \
    --output eukbin_results \
    --n-bins 10 \
    --epochs 300 \
    --device cpu

# 5. 评估
python -m eukbin evaluate \
    --bins eukbin_results/bin_assignments.tsv \
    --busco busco_results.tsv \
    --fasta assembly.fa \
    --tool-name EukBin
```

### 只测试 EukBin（使用准备好的数据）
```bash
python -m eukbin run \
    --fasta test_assembly.fa \
    --depth test_depth.tsv \
    --busco test_busco.tsv \
    --output quick_test \
    --n-bins 3 \
    --epochs 50 \
    --batch-size 64
```

---

## 🎯 不同场景的建议

### 场景 1: 快速测试
```
目标: 验证流程可行性
数据: 测试数据或小样本
时间: 1-2 小时
参数:
  --n-bins 3-5
  --epochs 50
  --batch-size 64
```

### 场景 2: 标准分析
```
目标: 生产环境，平衡质量和时间
数据: 中等规模宏基因组
时间: 半天 - 1天
参数:
  --n-bins 10
  --epochs 300
  --batch-size 256
  --device cuda (如果有GPU)
```

### 场景 3: 高质量分析
```
目标: 发表论文，最高质量
数据: 重要样本
时间: 1-3 天
参数:
  --n-bins 15-20
  --epochs 1000
  --batch-size 128
  --device cuda
  多次运行取最佳结果
```

---

## 💡 常见问题

### Q1: 我只有 contigs，没有 reads，怎么办？
**A:** 无法计算深度。需要：
- 重新获取原始 reads
- 或使用平均覆盖度替代（不推荐）

### Q2: BUSCO 运行太慢怎么办？
**A:**
- 增加 CPU 核心数 (`--cpu`)
- 使用更小的数据库（如 fungi_odb10 代替 eukaryota_odb10）
- 仅分析较长的 contigs (>2kb)

### Q3: 我的样本是混合的（真核+原核），怎么处理？
**A:**
- 使用 Tiara 预先分类
- 或分别对真核和原核 contigs 使用不同工具

### Q4: 如何选择 n-bins 参数？
**A:**
- 从深度文件估计：查看有几个明显的覆盖度峰
- 从 BUSCO 估计：重复基因数量可能表示物种数
- 一般设置为预期物种数的 1.5-2 倍

### Q5: GPU 能加速多少？
**A:**
- VAE 训练部分：3-5 倍加速
- 其他步骤无影响
- 总体：约 2-3 倍加速

---

**创建日期：** 2026-02-11
**适用于：** EukBin 0.1.0
**文档类型：** 流程图解和快速参考
