# EukBin Galaxy Tools - Test Results

测试和验证结果总结。

**测试日期：** 2024-02-11
**Planemo 版本：** 0.75.37
**测试环境：** macOS (Darwin 25.2.0)

---

## ✅ Linting 检查结果

### 运行命令
```bash
planemo lint --skip xml_order eukbin_run.xml eukbin_evaluate.xml eukbin_report.xml
```

### 结果总览

| 工具 | 状态 | 参数数 | 输出数 | 测试数 |
|------|------|--------|--------|--------|
| eukbin_run.xml | ✅ PASS | 22 | 4 | 1 |
| eukbin_evaluate.xml | ✅ PASS | 7 | 1 | 1 |
| eukbin_report.xml | ✅ PASS | 8 | 3 | 1 |

### 详细检查项

**所有工具通过的检查：**
- ✅ TestsNoValid: 测试定义有效
- ✅ HelpPresent: 包含帮助文档
- ✅ HelpValidRST: RST 格式正确
- ✅ ToolIDValid: 工具 ID 有效
- ✅ ToolNameValid: 工具名称有效
- ✅ ToolProfileValid: Profile 版本正确 (21.05)
- ✅ ToolVersionValid: 版本号正确 (0.1.0+galaxy0)
- ✅ CommandInfo: 命令定义完整
- ✅ CitationsFound: 包含引用信息

**无错误、无警告！**

---

## 📊 工具详情

### 1. eukbin_run.xml

**功能：** 完整分箱流程 (M1-M6)

**输入参数：**
- 必需: assembly (FASTA), depth (TSV)
- 可选: BUSCO, Tiara, GFF
- 配置: 特征提取、VAE训练、精修、输出、系统参数

**输出：**
1. bin_assignments (tabular)
2. stats (json)
3. bins (FASTA collection, 可选)
4. embeddings (h5, 可选)

**测试断言：**
- assignments: 包含 "contig" 文本，4列
- stats: 包含 "n_bins" 文本

---

### 2. eukbin_evaluate.xml

**功能：** 评估已有分箱结果

**输入参数：**
- 分箱结果: TSV/CSV/FASTA (3种格式)
- 可选: BUSCO, assembly
- 工具名称

**输出：**
1. evaluation_report (txt)

**测试断言：**
- report: 包含工具名称，包含 "Bins" 相关行

---

### 3. eukbin_report.xml

**功能：** 多工具对比报告

**输入参数：**
- 多个工具结果 (repeat 参数)
- 可选: BUSCO, assembly
- 样本名称

**输出：**
1. text_report (txt)
2. summary_tsv (tabular)
3. per_bin_reports (collection)

**测试断言：**
- text_report: 包含样本名称和工具名称
- summary_tsv: 至少5列，最多7列

---

## 🔧 已修复的问题

### 问题 1: 测试断言缺失
**错误信息：**
```
WARNING: Test output defines nothing to check
```

**解决方案：**
为所有输出添加了 `<assert_contents>` 块：
- 文本匹配: `<has_text text="..."  />`
- 列数检查: `<has_n_columns n="4" />`
- 正则匹配: `<has_line_matching expression="..." />`

---

## 📝 下一步测试计划

### ✅ 已完成
- [x] XML 语法检查 (linting)
- [x] 测试断言完善
- [x] 帮助文档验证
- [x] 引用信息检查

### ⏳ 待完成

#### 1. 功能测试（需要实际数据）
```bash
planemo test eukbin_run.xml
```
**状态：** 需要 EukBin 包安装到测试环境

**需求：**
- EukBin Python 包可用
- 测试数据文件准备
- Conda 环境配置

#### 2. 本地 Galaxy 测试
```bash
planemo serve eukbin_run.xml eukbin_evaluate.xml eukbin_report.xml
```
**状态：** 需要下载 Galaxy

**预期：**
- Galaxy 在 http://localhost:9090 启动
- 工具出现在 Metagenomics 分类
- 可以手动测试工具

#### 3. ToolShed 上传
```bash
planemo shed_create --shed_target toolshed
```
**状态：** 需要 ToolShed 账号和配置

**需求：**
- ToolShed 账号注册
- API key 配置
- .shed.yml 验证

---

## 🚫 已知限制

1. **测试数据不足**
   - 当前测试数据非常小（3条 contigs）
   - 无法真正运行 EukBin pipeline
   - 只能验证 XML 结构和参数传递

2. **EukBin 包未安装**
   - Planemo 测试需要实际安装 EukBin
   - 需要配置 Conda 环境
   - 或使用 Docker 容器

3. **Galaxy 实例未配置**
   - 本地没有 Galaxy 安装
   - 无法进行交互式测试

---

## 🎯 推荐的测试策略

### 方案 A: 快速验证（本地 Galaxy）

1. **安装 Planemo 完整环境**
   ```bash
   pip install planemo
   ```

2. **启动本地 Galaxy**
   ```bash
   cd galaxy/tools
   planemo serve eukbin_run.xml
   ```

3. **手动测试**
   - 上传真实数据
   - 运行工具
   - 检查输出

**优点：** 快速、直观
**缺点：** 手动、不可自动化

---

### 方案 B: 自动化测试（Conda）

1. **创建测试环境**
   ```bash
   conda create -n eukbin-test python=3.10
   conda activate eukbin-test
   pip install planemo
   ```

2. **安装 EukBin**
   ```bash
   cd /path/to/eukbin
   pip install -e .
   ```

3. **运行自动化测试**
   ```bash
   cd galaxy/tools
   planemo test eukbin_run.xml --galaxy_branch release_21.05
   ```

**优点：** 可重复、自动化
**缺点：** 需要更多设置

---

### 方案 C: 生产部署（真实 Galaxy）

1. **上传到 ToolShed**
   - 注册账号
   - 配置 API key
   - 上传工具

2. **从 ToolShed 安装**
   - 在生产 Galaxy 中安装
   - 使用真实数据测试

3. **性能基准测试**
   - 大规模数据集
   - GPU 性能测试
   - 内存使用监控

**优点：** 真实环境
**缺点：** 需要 Galaxy 管理员权限

---

## 📧 支持

**问题报告：** https://github.com/yourusername/eukbin/issues
**Galaxy 帮助：** https://help.galaxyproject.org/

---

**最后更新：** 2024-02-11
**状态：** Linting 全部通过 ✅
