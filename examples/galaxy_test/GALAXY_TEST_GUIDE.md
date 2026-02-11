# EukBin Galaxy 工具测试指南

## 📂 测试数据准备完成！

已在 `/Users/weiweicai/vs code/eukbin/examples/galaxy_test/` 创建以下测试文件：

### 核心测试数据
1. **test_assembly.fa** - 5个 contigs（1500-3200 bp）
2. **test_depth.tsv** - JGI 格式覆盖度数据
3. **test_busco.tsv** - 20个 BUSCO 基因（包含 Complete、Duplicated、Fragmented）

### 额外测试数据（用于 Evaluate 和 Compare 工具）
4. **test_bins_eukbin.tsv** - 模拟 EukBin 的分箱结果
5. **test_bins_metabat2.tsv** - 模拟 MetaBAT2 的分箱结果

---

## 🚀 测试步骤

### 测试 1: EukBin Complete binning（完整流程）

#### 1.1 访问 Galaxy
```
打开浏览器：http://localhost:8080
```

#### 1.2 上传测试数据
1. 点击左侧工具栏的 **"Upload Data"** 按钮（上传图标）
2. 点击 **"Choose local files"**
3. 选择以下文件：
   - test_assembly.fa
   - test_depth.tsv
   - test_busco.tsv
4. 点击 **"Start"** 开始上传
5. 等待上传完成（文件会变成绿色）
6. 点击 **"Close"** 关闭上传窗口

#### 1.3 运行 EukBin Complete binning
1. 在左侧工具面板搜索框输入 **"EukBin"**
2. 展开 **"EukBin - Eukaryotic Metagenome Binning"** 分类
3. 点击 **"EukBin: Complete binning"**
4. 填写参数：
   ```
   Assembly FASTA: test_assembly.fa
   Depth file: test_depth.tsv
   BUSCO results: test_busco.tsv

   ⚠️ 重要：调整参数以适应小数据集
   Feature extraction:
     - Minimum contig length: 1000 (默认值即可)

   VAE Training:
     - Number of bins: 3 (因为数据小，设置较少的 bins)
     - Training epochs: 50 (快速测试，默认是300)
     - Batch size: 64 (数据小，减小batch size)

   Output options:
     ✅ Save FASTA bins (勾选，查看每个 bin 的 FASTA)
     ✅ Save embeddings (可选，查看 VAE 嵌入)

   System parameters:
     - Device: cpu (除非有 GPU)
   ```
5. 点击 **"Execute"** 运行工具
6. 等待任务完成（右侧历史记录中的任务变成绿色）

#### 1.4 查看结果
- **bin_assignments.tsv**: 每个 contig 属于哪个 bin
- **pipeline_stats.json**: 统计信息（HQ/MQ/LQ bins 数量）
- **FASTA bins**: 每个 bin 的 FASTA 文件（点击眼睛图标查看）

**预期结果：**
- 应该能产生 2-3 个 bins
- 部分 bins 应该是 HQ 或 MQ 质量

---

### 测试 2: EukBin Evaluate bins（评估工具）

#### 2.1 上传额外数据
上传 **test_bins_eukbin.tsv**

#### 2.2 运行 Evaluate bins
1. 在左侧搜索 **"EukBin"**
2. 点击 **"EukBin: Evaluate bins"**
3. 填写参数：
   ```
   Bin file format: TSV (EukBin/VAMB format)
   Bin assignments TSV: test_bins_eukbin.tsv
   BUSCO results: test_busco.tsv
   Assembly FASTA: test_assembly.fa
   Tool name: EukBin_test
   ```
4. 点击 **"Execute"**

#### 2.3 查看结果
- **evaluation_report.txt**: 质量评估报告

**预期结果：**
```
────────────────────────────────────────────────
工具：EukBin_test
Bins 总数：3
  HQ (≥90% comp, ≤5% cont):  X
  MQ (≥50% comp, ≤10% cont): X
  LQ:                         X
平均完整度：XX.X%
平均污染度：XX.X%
────────────────────────────────────────────────
```

---

### 测试 3: EukBin Compare tools（对比工具）

#### 3.1 准备数据
确保已上传：
- test_bins_eukbin.tsv
- test_bins_metabat2.tsv
- test_busco.tsv
- test_assembly.fa

#### 3.2 运行 Compare tools
1. 点击 **"EukBin: Compare tools"**
2. 填写第一个工具：
   ```
   Tool name: EukBin
   Result format: TSV (EukBin/VAMB)
   Bin assignments TSV: test_bins_eukbin.tsv
   ```
3. 点击 **"Insert Binning tool result"** 添加第二个工具
4. 填写第二个工具：
   ```
   Tool name: MetaBAT2
   Result format: TSV (EukBin/VAMB)
   Bin assignments TSV: test_bins_metabat2.tsv
   ```
5. 填写共同参数：
   ```
   BUSCO results: test_busco.tsv
   Assembly FASTA: test_assembly.fa
   Sample name: Test_Sample
   ```
6. 点击 **"Execute"**

#### 3.3 查看结果
- **text_report.txt**: 完整对比报告
- **summary.tsv**: 汇总表格
- **per_bin_reports**: 每个工具的详细报告

**预期结果：**
```
══════════════════════════════════════════════
EukBin 基准对比报告  样本：Test_Sample
══════════════════════════════════════════════

── 总览（按 HQ bin 数量排序）
┌──────────┬────────┬─────┬─────┬─────┐
│ Tool     │ N_bins │ HQ  │ MQ  │ LQ  │
├──────────┼────────┼─────┼─────┼─────┤
│ EukBin   │ 3      │ X   │ X   │ X   │
│ MetaBAT2 │ 3      │ X   │ X   │ X   │
└──────────┴────────┴─────┴─────┴─────┘
```

---

## ⚠️ 常见问题排查

### 问题 1: 任务失败（红色）

**检查步骤：**
1. 点击失败的任务（红色方块）
2. 点击 "i" 图标查看详细错误信息
3. 查看是否有以下错误：

**错误 A: "ModuleNotFoundError: No module named 'eukbin'"**
```bash
# 解决：重新安装 EukBin
docker exec galaxy_server /bin/bash -c "
  source /galaxy_venv/bin/activate
  cd /tmp/eukbin
  pip install -e .
"
```

**错误 B: "Contig lengths too small"**
```
解决：在工具参数中设置
  - Minimum contig length: 500 (降低到 500)
```

**错误 C: "Not enough data for training"**
```
解决：VAE参数调整
  - Number of bins: 2 (减少到2)
  - Training epochs: 20 (进一步减少)
  - Batch size: 32 (减小)
```

---

### 问题 2: 工具运行很慢

**原因：** 数据虽小但 VAE 训练仍需时间

**加速方法：**
1. 减少 epochs（50 → 20）
2. 减少 batch size（256 → 64）
3. 使用 CPU 模式（已默认）

**预计运行时间：**
- Complete binning: 5-15 分钟
- Evaluate bins: < 1 分钟
- Compare tools: < 2 分钟

---

### 问题 3: 输出结果为空

**检查：**
1. 确认输入数据格式正确
2. 查看任务日志（点击任务 → View Details → Tool Standard Error）
3. 确认 BUSCO 文件格式正确（包含 header）

---

## 📊 测试数据说明

### test_assembly.fa
- **5 个 contigs**
- **总长度**: ~11.1 kb
- **Contig 长度**: 1500-3200 bp
- **模拟**: 2-3 个不同的真核生物基因组片段

### test_busco.tsv
- **20 个 BUSCO 基因**
- **分布**:
  - contig_1: 5 Complete + 1 Duplicated
  - contig_2: 5 Complete + 1 Duplicated
  - contig_3: 3 Complete
  - contig_4: 3 Complete
  - contig_5: 2 Complete + 1 Fragmented
- **期望质量**:
  - Bin 1 (contig_1+2): 高污染（有重复BUSCO）
  - Bin 2 (contig_3+4): 中等质量
  - Bin 3 (contig_5): 低质量（有片段化）

### test_depth.tsv
- **2 个样本** (sample1, sample2)
- **覆盖度范围**: 23.8x - 67.5x
- **模拟**: 不同丰度的生物

---

## ✅ 测试成功标准

### 最小验证（必须通过）
- [ ] Complete binning 能运行完成（绿色）
- [ ] 产生至少 1 个 bin
- [ ] bin_assignments.tsv 包含所有 contigs
- [ ] Evaluate bins 能产生报告
- [ ] Compare tools 能生成对比表格

### 理想验证（期望通过）
- [ ] Complete binning 产生 2-3 个 bins
- [ ] 至少有 1 个 MQ 或 HQ bin
- [ ] pipeline_stats.json 包含合理的质量指标
- [ ] Compare tools 能正确对比两个工具
- [ ] Per-bin reports 包含详细信息

---

## 📝 测试记录模板

```
测试日期：________
Galaxy 版本：25.1.1.dev0
EukBin 版本：0.1.0

测试 1 - Complete binning
状态：□ 成功  □ 失败
Bins 数量：_____
HQ/MQ/LQ：_____/_____/_____
运行时间：_____ 分钟
备注：________________________________

测试 2 - Evaluate bins
状态：□ 成功  □ 失败
报告生成：□ 是  □ 否
备注：________________________________

测试 3 - Compare tools
状态：□ 成功  □ 失败
对比结果：□ 合理  □ 异常
备注：________________________________
```

---

## 🔧 高级测试（可选）

### 测试真实数据
如果您有真实的宏基因组数据，可以：

1. **准备真实数据**：
   - Assembly FASTA (>100 Mb, contigs >1kb)
   - Depth file (jgi_summarize_bam_contig_depths 输出)
   - BUSCO results (busco -l eukaryota_odb10 输出)

2. **调整参数**：
   ```
   Number of bins: 10-20 (根据预期物种数)
   Training epochs: 300-1000 (真实数据需要更多训练)
   Batch size: 256 (标准设置)
   ```

3. **运行完整流程**：
   - 预计时间：30 分钟 - 数小时（取决于数据大小）
   - 需要资源：16-64 GB RAM，GPU 可选

---

## 📧 获取帮助

如果测试中遇到问题：

1. **查看日志**：Galaxy 任务详情 → Tool Standard Error
2. **检查容器**：
   ```bash
   docker logs galaxy_server | tail -100
   docker exec galaxy_server /bin/bash -c "source /galaxy_venv/bin/activate && python -c 'import eukbin'"
   ```
3. **提供以下信息**：
   - 错误截图
   - 任务日志
   - 输入文件大小和格式
   - 使用的参数

---

**测试准备人员：** Claude Code
**最后更新：** 2026-02-11
**Galaxy 地址：** http://localhost:8080
