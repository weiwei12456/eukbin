# EukBin Galaxy 测试文件清单

## 📂 文件位置
`/Users/weiweicai/vs code/eukbin/examples/galaxy_test/`

---

## 📄 测试文件列表

### 必需文件（测试 Complete binning）
| 文件名 | 大小 | 用途 | 说明 |
|--------|------|------|------|
| test_assembly.fa | ~11 KB | Assembly FASTA | 5 个 contigs (1.5-3.2 kb) |
| test_depth.tsv | <1 KB | 覆盖度数据 | JGI 格式，2 个样本 |
| test_busco.tsv | ~2 KB | BUSCO 结果 | 20 个基因 (eukaryota_odb10) |

### 可选文件（测试 Evaluate & Compare）
| 文件名 | 大小 | 用途 | 说明 |
|--------|------|------|------|
| test_bins_eukbin.tsv | <1 KB | 模拟 EukBin 结果 | 3 bins |
| test_bins_metabat2.tsv | <1 KB | 模拟 MetaBAT2 结果 | 3 bins |

### 文档文件
| 文件名 | 用途 |
|--------|------|
| GALAXY_TEST_GUIDE.md | 完整测试指南 |
| FILES_LIST.md | 本文件（文件清单） |
| QUICK_UPLOAD.md | 快速上传命令 |

---

## 🚀 快速开始

### 方法 1: Galaxy Web 界面上传（推荐）

1. 打开：http://localhost:8080
2. 点击左侧 **"Upload Data"** 图标
3. 选择文件：
   - test_assembly.fa
   - test_depth.tsv
   - test_busco.tsv
4. 点击 **"Start"** → **"Close"**
5. 按照 GALAXY_TEST_GUIDE.md 操作

---

### 方法 2: 命令行批量上传（高级）

```bash
# 需要 Galaxy API key
API_KEY="your-api-key-here"

# 上传测试文件
cd /Users/weiweicai/vs code/eukbin/examples/galaxy_test

for file in test_assembly.fa test_depth.tsv test_busco.tsv; do
  planemo upload --galaxy_url http://localhost:8080 \
                 --galaxy_api_key $API_KEY \
                 $file
done
```

**获取 API key 方法：**
1. Galaxy Web → 右上角用户菜单 → "Preferences"
2. 左侧菜单 → "Manage API Key"
3. 点击 "Create a new key"
4. 复制显示的 API key

---

## 📊 数据统计

### test_assembly.fa
```
Contigs:  5
Total:    11,100 bp
Shortest: 1,500 bp (contig_5)
Longest:  3,200 bp (contig_2)
N50:      2,500 bp
```

### test_busco.tsv
```
Total BUSCO genes: 20
  Complete:        18 (90%)
  Duplicated:      2  (10%)
  Fragmented:      1  (5%)

Distribution:
  contig_1: 6 genes (5C + 1D)
  contig_2: 6 genes (5C + 1D)
  contig_3: 3 genes (3C)
  contig_4: 3 genes (3C)
  contig_5: 3 genes (2C + 1F)
```

### test_depth.tsv
```
Samples: 2 (sample1, sample2)
Coverage range: 23.8x - 67.5x
Mean coverage:  42.0x
```

---

## ✅ 验证文件完整性

```bash
cd /Users/weiweicai/vs code/eukbin/examples/galaxy_test

# 检查文件是否存在
for file in test_assembly.fa test_depth.tsv test_busco.tsv \
            test_bins_eukbin.tsv test_bins_metabat2.tsv; do
  if [ -f "$file" ]; then
    echo "✅ $file"
    wc -l "$file"
  else
    echo "❌ $file - NOT FOUND"
  fi
done

# 预期输出：
# ✅ test_assembly.fa
#      156 test_assembly.fa        (约150行FASTA序列)
# ✅ test_depth.tsv
#        6 test_depth.tsv          (1 header + 5 contigs)
# ✅ test_busco.tsv
#       23 test_busco.tsv          (3 headers + 20 genes + 重复行)
# ✅ test_bins_eukbin.tsv
#        6 test_bins_eukbin.tsv    (1 header + 5 contigs)
# ✅ test_bins_metabat2.tsv
#        6 test_bins_metabat2.tsv  (1 header + 5 contigs)
```

---

## 🔍 文件格式验证

### FASTA 格式检查
```bash
grep "^>" test_assembly.fa
# 应该输出5行，每行是一个 contig 名称
```

### TSV 格式检查
```bash
# Depth file 应该有7列
head -1 test_depth.tsv | awk '{print NF}'
# 输出: 7

# BUSCO file header
head -3 test_busco.tsv
# 应该看到3行注释（以 # 开头）
```

---

## 🎯 测试目标和预期结果

### 测试工具 1: Complete binning
**输入：**
- test_assembly.fa
- test_depth.tsv
- test_busco.tsv

**预期输出：**
- bin_assignments.tsv (6行：1 header + 5 contigs)
- pipeline_stats.json (包含 n_bins, n_hq, n_mq等)
- bins/ 文件夹 (2-3个 FASTA 文件)

**质量预期：**
- Bins 数量: 2-3
- HQ bins: 0-1 (数据太小，可能没有HQ)
- MQ bins: 1-2

---

### 测试工具 2: Evaluate bins
**输入：**
- test_bins_eukbin.tsv
- test_busco.tsv
- test_assembly.fa

**预期输出：**
- evaluation_report.txt (包含质量统计)

**质量预期：**
- 应该能识别3个bins
- 报告应包含 completeness 和 contamination

---

### 测试工具 3: Compare tools
**输入：**
- test_bins_eukbin.tsv (Tool 1)
- test_bins_metabat2.tsv (Tool 2)
- test_busco.tsv
- test_assembly.fa

**预期输出：**
- text_report.txt (ASCII对比表格)
- summary.tsv (2行数据：EukBin vs MetaBAT2)
- per_bin/ 文件夹 (2个TSV文件)

**对比预期：**
- 应该能对比两个工具
- 表格应按HQ bins排序
- 应该能看出哪个工具更好

---

## 📝 使用建议

### 初次测试建议
1. ✅ 先测试 **Complete binning** (主工具)
2. ✅ 然后测试 **Evaluate bins** (单工具评估)
3. ✅ 最后测试 **Compare tools** (多工具对比)

### 参数建议（小数据集）
```
Complete binning:
  ✅ Number of bins: 3
  ✅ Training epochs: 50 (快速测试)
  ✅ Batch size: 64
  ✅ Minimum contig length: 1000
  ✅ Device: cpu
```

### 预计运行时间
- Complete binning: 5-15 分钟 (取决于CPU性能)
- Evaluate bins: <1 分钟
- Compare tools: 1-2 分钟

---

## 🆘 故障排查快速参考

| 问题 | 可能原因 | 解决方案 |
|------|----------|----------|
| 文件上传失败 | 文件路径错误 | 检查文件是否存在 |
| 工具运行失败 | EukBin未安装 | 重新运行安装命令 |
| 结果为空 | 数据太小 | 调整参数（减少bins数量） |
| 运行很慢 | epochs太多 | 减少到20-50 |
| OOM错误 | 内存不足 | 减小batch_size到32 |

---

## 📚 相关文档

1. **GALAXY_TEST_GUIDE.md** - 详细测试步骤和参数说明
2. **/Users/weiweicai/vs code/eukbin/galaxy/QUICK_START.md** - EukBin工具使用指南
3. **/Users/weiweicai/vs code/eukbin/galaxy/DEPLOYMENT_COMPLETE.md** - 部署详情

---

**创建日期：** 2026-02-11
**数据版本：** v1.0
**适用于：** EukBin 0.1.0 + Galaxy 25.1.1
