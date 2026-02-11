# EukBin Galaxy 工具 - 快速开始指南

## 🚀 访问工具

### Galaxy Web 界面
打开浏览器访问：**http://localhost:8080**

### 工具位置
左侧工具面板 → **"EukBin - Eukaryotic Metagenome Binning"**

---

## 🛠️ 可用工具

### 1. EukBin: Complete binning
**用途：** 完整的真核生物宏基因组分箱流程（M1-M6）

**必需输入：**
- Assembly FASTA（组装后的 contigs）
- Depth file（JGI 格式的覆盖度文件）
- BUSCO 结果（TSV 格式）

**输出：**
- Bin assignments（分箱结果）
- Statistics（统计信息）
- FASTA bins（可选，每个 bin 的 FASTA 文件）

---

### 2. EukBin: Evaluate bins
**用途：** 评估任意工具的分箱结果质量

**必需输入：**
- Bin assignments（TSV/CSV 或 FASTA bins）
- BUSCO 结果（可选，用于质量计算）
- Assembly FASTA（可选）

**输出：**
- Evaluation report（质量评估报告）

---

### 3. EukBin: Compare tools
**用途：** 对比多个分箱工具的结果

**必需输入：**
- 至少 2 个工具的分箱结果
- BUSCO 结果（可选）
- Sample name

**输出：**
- Text report（对比报告）
- Summary TSV（汇总表格）
- Per-bin reports（每个 bin 的详细信息）

---

## ⚙️ 安装依赖（首次使用）

在运行工具前，需要在 Galaxy 容器中安装 EukBin：

```bash
# 安装 EukBin 和依赖
docker exec galaxy_server /bin/bash -c "
  source /galaxy_venv/bin/activate
  pip install torch numpy pandas biopython pyyaml scikit-learn h5py
"

# 从本地源码安装 EukBin
cd /Users/weiweicai/vs\ code/eukbin
docker cp . galaxy_server:/tmp/eukbin/
docker exec galaxy_server /bin/bash -c "
  source /galaxy_venv/bin/activate
  cd /tmp/eukbin
  pip install -e .
"

# 验证安装
docker exec galaxy_server /bin/bash -c "
  source /galaxy_venv/bin/activate
  python -c 'import eukbin; print(eukbin.__version__)'
"
```

---

## 📝 使用示例

### 示例 1: 完整分箱流程

1. **准备数据**
   - `assembly.fa` - 宏基因组组装结果
   - `depth.tsv` - BWA 比对后用 jgi_summarize_bam_contig_depths 生成
   - `busco.tsv` - BUSCO 分析结果（eukaryota_odb10）

2. **在 Galaxy 中运行**
   - 上传数据文件
   - 选择 "EukBin: Complete binning"
   - 填写参数（使用默认值即可快速测试）
   - 点击 "Execute"

3. **查看结果**
   - `bin_assignments.tsv` - 每个 contig 的分箱结果
   - `pipeline_stats.json` - 统计信息
   - `bins/` - 每个 bin 的 FASTA 文件（如果启用）

---

### 示例 2: 评估 MetaBAT2 结果

1. **准备数据**
   - MetaBAT2 输出的 bin FASTA 文件
   - BUSCO 结果
   - Assembly FASTA

2. **在 Galaxy 中运行**
   - 选择 "EukBin: Evaluate bins"
   - Bin format 选择 "FASTA bins"
   - 上传所有 bin 文件
   - Tool name 填写 "MetaBAT2"

3. **查看报告**
   - HQ/MQ/LQ bins 数量
   - 平均完整度和污染度

---

### 示例 3: 对比多个工具

1. **准备数据**
   - EukBin 的 TSV 结果
   - MetaBAT2 的 FASTA bins
   - VAMB 的 TSV 结果

2. **在 Galaxy 中运行**
   - 选择 "EukBin: Compare tools"
   - 点击 "Insert Binning tool result" 添加每个工具
   - 为每个工具指定名称和文件

3. **查看对比报告**
   - 按 HQ bins 数量排序的总览表
   - 每个工具的详细信息
   - 汇总统计

---

## 📊 测试数据

测试数据位于：`/export/galaxy/tools/eukbin/test-data/`

- `test_assembly.fa` - 3 条 contigs（60-240 bp）
- `test_depth.tsv` - 2 个样本的覆盖度
- `test_busco.tsv` - 8 个 BUSCO 标记

⚠️ **注意：** 测试数据非常小，仅用于验证工具是否正常加载，不能用于真实分析。

---

## 🔍 故障排查

### 工具显示但无法运行

**原因：** EukBin Python 包未安装

**解决：**
```bash
docker exec galaxy_server /bin/bash -c "
  source /galaxy_venv/bin/activate
  pip install eukbin
"
```

---

### 任务失败：找不到 eukbin 模块

**检查安装：**
```bash
docker exec galaxy_server /bin/bash -c "
  source /galaxy_venv/bin/activate
  python -c 'import eukbin'
"
```

**重新安装：**
```bash
docker exec galaxy_server /bin/bash -c "
  source /galaxy_venv/bin/activate
  pip uninstall -y eukbin
  pip install eukbin
"
```

---

### GPU 不可用

**检查 CUDA：**
```bash
docker exec galaxy_server nvidia-smi
```

**如果没有 GPU：**
- 在工具参数中选择 "cpu" 设备
- 适当减少 epochs 和 batch size

---

## 📚 更多信息

- **完整文档：** `/Users/weiweicai/vs code/eukbin/README.md`
- **部署详情：** `DEPLOYMENT_COMPLETE.md`
- **测试结果：** `TEST_RESULTS.md`
- **API 文档：** http://localhost:8080/api/docs

---

## 🆘 获取帮助

**Galaxy 问题：**
- Galaxy Help: https://help.galaxyproject.org/

**EukBin 问题：**
- GitHub Issues: https://github.com/yourusername/eukbin/issues

**快速检查清单：**
- [ ] Galaxy 容器正在运行：`docker ps | grep galaxy_server`
- [ ] Galaxy Web 可访问：http://localhost:8080
- [ ] 工具在面板中可见：左侧 → EukBin 分类
- [ ] EukBin 已安装：`docker exec galaxy_server bash -c "source /galaxy_venv/bin/activate && python -c 'import eukbin'"`
- [ ] 依赖包已安装：torch, numpy, pandas, biopython

---

**创建日期：** 2026-02-11
**Galaxy 版本：** 25.1.1.dev0
**工具版本：** 0.1.0+galaxy0
