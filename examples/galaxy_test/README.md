# EukBin 测试和教程资源

这个目录包含 EukBin Galaxy 工具的测试数据和完整流程文档。

---

## 📂 目录结构

```
/Users/weiweicai/vs code/eukbin/examples/galaxy_test/
├── README.md                    # 本文件 - 总览
├── FILES_LIST.md                # 文件清单和快速参考
├── GALAXY_TEST_GUIDE.md         # Galaxy 界面测试指南
├── COMPLETE_WORKFLOW.md         # 从 contigs 到 bins 的完整流程
├── WORKFLOW_FLOWCHART.md        # 流程图解和快速命令
├── example_workflow.sh          # 可运行的自动化脚本
│
├── test_assembly.fa             # 测试数据：5个 contigs
├── test_depth.tsv               # 测试数据：JGI 深度格式
├── test_busco.tsv               # 测试数据：20个 BUSCO 基因
├── test_bins_eukbin.tsv         # 测试数据：模拟 EukBin 结果
└── test_bins_metabat2.tsv       # 测试数据：模拟 MetaBAT2 结果
```

---

## 🎯 快速导航

### 我想...

#### ✅ 在 Galaxy 中测试 EukBin 工具
**阅读：** [GALAXY_TEST_GUIDE.md](GALAXY_TEST_GUIDE.md)
- 详细的 Galaxy 界面操作步骤
- 参数设置建议
- 常见问题排查

**测试数据：**
- test_assembly.fa
- test_depth.tsv
- test_busco.tsv

---

#### ✅ 了解从 contigs 到 bins 的完整流程
**阅读：** [COMPLETE_WORKFLOW.md](COMPLETE_WORKFLOW.md)
- 每个步骤的详细说明
- 所需软件和命令
- 输入输出格式
- 参数调优建议

**关键内容：**
- 步骤 1: 计算测序深度 (BWA + jgi_summarize_bam_contig_depths)
- 步骤 2: BUSCO 分析
- 步骤 3: Tiara 分类 (可选)
- 步骤 4: EukBin 分箱
- 步骤 5: 质量评估

---

#### ✅ 快速查看流程图和命令
**阅读：** [WORKFLOW_FLOWCHART.md](WORKFLOW_FLOWCHART.md)
- 可视化流程图
- 快速命令速查
- 文件依赖关系
- 不同场景的建议

**最佳用于：** 快速参考，已熟悉流程的用户

---

#### ✅ 运行自动化脚本（命令行）
**使用：** [example_workflow.sh](example_workflow.sh)

**前置要求：**
- 有 assembly.fa 和 reads 文件
- 已安装所需软件（BWA, BUSCO, EukBin等）

**运行步骤：**
```bash
# 1. 编辑脚本，修改配置参数
nano example_workflow.sh

# 2. 赋予执行权限（已完成）
chmod +x example_workflow.sh

# 3. 运行
./example_workflow.sh
```

**脚本功能：**
- 自动完成所有 5 个步骤
- 生成详细日志
- 错误检查和前置验证
- 生成总结报告

---

#### ✅ 查看文件清单和数据统计
**阅读：** [FILES_LIST.md](FILES_LIST.md)
- 所有文件的详细说明
- 数据统计和格式
- 验证命令
- 快速上传指南

---

## 📊 测试数据说明

### test_assembly.fa
- **5 个 contigs**
- **长度范围**: 1500-3200 bp
- **总长度**: ~11.1 kb
- **用途**: 模拟 2-3 个真核生物基因组片段

### test_depth.tsv
- **2 个样本**
- **覆盖度**: 23.8x - 67.5x
- **格式**: JGI (jgi_summarize_bam_contig_depths 输出)

### test_busco.tsv
- **20 个 BUSCO 基因**
- **分布**: Complete (18), Duplicated (2), Fragmented (1)
- **数据库**: eukaryota_odb10 (总共 255 个基因)

### test_bins_*.tsv
- **用途**: 测试 Evaluate 和 Compare 工具
- **格式**: contig_id → bin_id 映射

---

## 🚀 开始测试

### 最快的方式（Galaxy Web 界面）

1. **打开 Galaxy**
   ```
   http://localhost:8080
   ```

2. **上传测试数据**
   - 点击 "Upload Data"
   - 选择 test_assembly.fa, test_depth.tsv, test_busco.tsv
   - 点击 "Start"

3. **运行工具**
   - 搜索 "EukBin"
   - 选择 "EukBin: Complete binning"
   - 填写参数（参考 GALAXY_TEST_GUIDE.md）
   - 点击 "Execute"

4. **查看结果**
   - 等待任务完成（绿色）
   - 点击眼睛图标查看输出

**预计时间**: 5-15 分钟

---

### 完整流程（命令行）

如果您有真实的 assembly 和 reads 数据：

```bash
# 1. 编辑配置
nano example_workflow.sh
# 修改 ASSEMBLY, READS_1, READS_2 路径

# 2. 运行
./example_workflow.sh

# 3. 等待完成
# 查看进度：tail -f eukbin_workflow_*/eukbin.log

# 4. 查看结果
cat eukbin_workflow_*/workflow_summary.txt
ls eukbin_workflow_*/eukbin_results/bins/
```

**预计时间**: 根据数据大小，1小时 - 1天

---

## 📚 推荐阅读顺序

### 新手用户
1. **README.md** (本文件) - 了解整体结构
2. **GALAXY_TEST_GUIDE.md** - 跟随步骤在 Galaxy 测试
3. **FILES_LIST.md** - 了解测试数据

### 进阶用户
1. **WORKFLOW_FLOWCHART.md** - 快速了解流程
2. **COMPLETE_WORKFLOW.md** - 深入学习每个步骤
3. **example_workflow.sh** - 自动化脚本

### 已有经验的用户
1. **WORKFLOW_FLOWCHART.md** - 命令速查
2. **example_workflow.sh** - 直接使用或修改脚本

---

## 🔧 软件要求

### Galaxy 测试（最简单）
- ✅ Galaxy 实例运行中 (http://localhost:8080)
- ✅ EukBin 已安装到 Galaxy
- ✅ 测试数据（已提供）

### 完整流程（命令行）
```bash
# 必需软件
✅ BWA              # conda install -c bioconda bwa
✅ Samtools         # conda install -c bioconda samtools
✅ MetaBAT2         # conda install -c bioconda metabat2
✅ BUSCO            # conda install -c bioconda busco
✅ EukBin           # pip install eukbin

# 可选软件
⚠️ Tiara           # conda install -c bioconda tiara
⚠️ CheckM2         # conda install -c bioconda checkm2
```

### 系统要求
- **最小配置**: 8 GB RAM, 4 CPU cores
- **推荐配置**: 32 GB RAM, 16 CPU cores
- **高性能配置**: 64 GB RAM, 32 CPU cores, NVIDIA GPU

---

## ⏱️ 预计运行时间

### Galaxy 测试（测试数据）
| 工具 | 时间 |
|------|------|
| Complete binning | 5-15 分钟 |
| Evaluate bins | <1 分钟 |
| Compare tools | 1-2 分钟 |

### 完整流程（真实数据）
| 数据规模 | CPU | GPU |
|---------|-----|-----|
| 小型 (<500MB) | 1-4 小时 | 1-3 小时 |
| 中型 (0.5-2GB) | 4-12 小时 | 3-8 小时 |
| 大型 (>2GB) | 24-48 小时 | 18-36 小时 |

---

## 🆘 故障排查

### Galaxy 测试失败
1. 检查 Galaxy 是否运行: http://localhost:8080
2. 检查 EukBin 是否安装:
   ```bash
   docker exec galaxy_server bash -c "source /galaxy_venv/bin/activate && python -c 'import eukbin'"
   ```
3. 查看任务日志: Galaxy 任务 → "i" 图标 → Tool Standard Error

### 命令行运行失败
1. 检查所有软件是否安装
2. 查看日志文件: `*.log`
3. 确认输入文件存在且格式正确
4. 检查磁盘空间和内存

### 参数调整
- **数据太小**: 减少 `--epochs`, `--batch-size`, `--n-bins`
- **内存不足**: 减少 `--batch-size`
- **运行太慢**: 减少 `--epochs`, 使用 GPU

---

## 📧 获取帮助

### 文档资源
- **完整文档**: /Users/weiweicai/vs code/eukbin/README.md
- **Galaxy 工具文档**: /Users/weiweicai/vs code/eukbin/galaxy/QUICK_START.md
- **部署文档**: /Users/weiweicai/vs code/eukbin/galaxy/DEPLOYMENT_COMPLETE.md

### 在线资源
- **EukBin GitHub**: (如果有公开仓库)
- **Galaxy 帮助**: https://help.galaxyproject.org/
- **BUSCO 文档**: https://busco.ezlab.org/

### 日志文件位置
```
Galaxy 测试:
  - Galaxy 任务详情页面

命令行运行:
  - eukbin_workflow_*/bwa.log
  - eukbin_workflow_*/busco.log
  - eukbin_workflow_*/eukbin.log
  - eukbin_workflow_*/workflow_summary.txt
```

---

## ✅ 成功标准

### Galaxy 测试成功
- [ ] Complete binning 产生 2-3 个 bins
- [ ] bin_assignments.tsv 包含所有 5 个 contigs
- [ ] Evaluate bins 生成质量报告
- [ ] Compare tools 生成对比表格

### 完整流程成功
- [ ] 每个步骤都生成预期输出
- [ ] 至少有 1-2 个 HQ 或 MQ bins
- [ ] pipeline_stats.json 显示合理指标
- [ ] bins/*.fa 文件非空

---

## 🔄 更新日志

**2026-02-11**: 初始版本
- 创建测试数据集
- 编写完整流程文档
- 创建自动化脚本
- 添加 Galaxy 测试指南

---

## 📄 许可证

这些测试数据和文档可自由使用于学习和测试目的。

---

**创建者**: Claude Code
**日期**: 2026-02-11
**用途**: EukBin Galaxy 工具测试和教程
**Galaxy 地址**: http://localhost:8080
