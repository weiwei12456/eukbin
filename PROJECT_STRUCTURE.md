# EukBin 项目结构

完整的项目文件组织说明。

## 📂 目录结构

```
eukbin/
├── eukbin/                          # 主要源代码
│   ├── __init__.py                  # 顶层 API 导出
│   ├── __main__.py                  # CLI 命令行入口
│   ├── pipeline.py                  # 端到端流程编排
│   │
│   ├── features/                    # M1: 特征提取
│   │   ├── __init__.py
│   │   ├── extractor.py             # 主特征提取器
│   │   ├── masking.py               # DUST 低复杂度序列屏蔽
│   │   ├── tnf.py                   # 四核苷酸频率计算
│   │   ├── coverage.py              # 覆盖度归一化
│   │   ├── gc_features.py           # GC 含量特征
│   │   └── gene_density.py          # 基因密度特征
│   │
│   ├── seeds/                       # M2: BUSCO 种子生成
│   │   ├── __init__.py
│   │   └── busco_seeds.py           # BUSCO 解析 + 约束生成
│   │
│   ├── model/                       # M3: Constrained VAE
│   │   ├── __init__.py
│   │   ├── vae.py                   # β-VAE 网络结构
│   │   └── trainer.py               # 训练器 + K-Means 聚类
│   │
│   ├── refinement/                  # M4: Ploidy-aware 精修
│   │   ├── __init__.py
│   │   └── ploidy.py                # 合并/分裂/haplotig 检测
│   │
│   └── benchmark/                   # M5: 多工具对比
│       ├── __init__.py
│       ├── runners.py               # 外部工具结果解析
│       ├── evaluator.py             # BUSCO 质量评估
│       └── report.py                # 比较报告生成
│
├── tests/                           # 测试套件 (96 tests)
│   ├── test_features.py             # 16 tests
│   ├── test_seeds.py                # 15 tests
│   ├── test_model.py                # 18 tests
│   ├── test_refinement.py           # 16 tests
│   ├── test_benchmark.py            # 20 tests
│   └── test_pipeline.py             # 11 tests
│
├── examples/                        # 使用示例
│   ├── README.md                    # 示例说明
│   ├── quickstart.sh                # Shell 脚本完整流程
│   └── api_example.py               # Python API 示例
│
├── docs/                            # 文档（未来添加）
│   └── ...
│
├── README.md                        # 完整说明文档 ⭐
├── CHANGELOG.md                     # 更新日志
├── CONTRIBUTING.md                  # 贡献指南
├── LICENSE                          # MIT 许可证
├── PROJECT_STRUCTURE.md             # 本文件
├── requirements.txt                 # Python 依赖
├── setup.py                         # 安装脚本
└── .gitignore                       # Git 忽略规则
```

---

## 📊 统计信息

### 代码行数（估算）

| 模块 | 文件数 | 代码行数 | 说明 |
|------|--------|----------|------|
| features/ | 7 | ~1,200 | 特征提取 |
| seeds/ | 2 | ~650 | BUSCO 约束生成 |
| model/ | 3 | ~700 | VAE + 训练 |
| refinement/ | 2 | ~500 | Bin 精修 |
| benchmark/ | 4 | ~850 | 对比评估 |
| pipeline.py | 1 | ~550 | 流程编排 |
| __main__.py | 1 | ~350 | CLI |
| **总计** | **20** | **~4,800** | 源代码 |
| tests/ | 6 | ~2,500 | 测试代码 |
| **全部** | **26** | **~7,300** | 代码总量 |

### 测试覆盖率

- **总测试数**: 96
- **通过率**: 100%
- **覆盖率**: ~85% (估算)

---

## 🔑 核心模块说明

### 1. **features/** - 特征提取模块

**职责**: 从 FASTA 和覆盖度文件中提取多模态特征

**主要类/函数**:
- `EukBinExtractor`: 主特征提取器
- `compute_tnf()`: Repeat-masked TNF 计算
- `read_jgi_coverage()`: JGI 覆盖度解析
- `compute_gc_features()`: GC 含量和方差
- `compute_gene_density_matrix()`: 基因密度（可选）

**输入**:
- `contigs.fa` (FASTA)
- `depth.tsv` (JGI 格式)
- `tiara_out.txt` (可选)
- `genes.gff` (可选)

**输出**:
- `EukBinFeatures` 对象（包含 TNF, coverage, GC 等）

---

### 2. **seeds/** - BUSCO 种子生成模块

**职责**: 解析 BUSCO 结果，生成约束和 bin seeds

**主要类/函数**:
- `BuscoParser`: 解析 `full_table.tsv`
- `generate_constraints()`: 生成 cannot-link/must-link
- `estimate_genome_count()`: 图着色算法估计物种数
- `find_bin_seeds()`: 贪心 Set Cover 选择种子

**输入**:
- `full_table.tsv` (BUSCO v5)

**输出**:
- `BuscoParseResult`: 所有 BUSCO hits
- `BuscoConstraints`: cannot-link pairs, anchors
- `List[BinSeed]`: bin seeds

---

### 3. **model/** - Constrained VAE 模块

**职责**: 深度表征学习 + 约束聚类

**主要类/函数**:
- `EukBinVAE`: β-VAE 网络（encoder + decoder）
- `EukBinTrainer`: 训练器（fit, get_embeddings, assign_bins）
- `cluster()`: K-Means with anchor initialization

**核心算法**:
- Loss = L_recon + β·L_KL + λ_cl·L_CL + λ_ml·L_ML
- Cannot-link: max(0, margin - ||z_i - z_j||)
- Must-link: ||z_i - z_j||²

**输入**:
- 特征矩阵 (N × D)
- 约束矩阵 (cannot-link, must-link)
- 锚点索引

**输出**:
- 潜变量嵌入 (N × latent_dim)
- 初始分箱 assignments

---

### 4. **refinement/** - 精修模块

**职责**: Bin 质量评估 + 合并/分裂/haplotig 检测

**主要类/函数**:
- `BinRefiner`: 精修主类
- `assess_bin()`: BUSCO 完整度/污染度评估
- `_run_merge()`: 合并 over-split bins
- `_run_split()`: 分裂 contaminated bins
- `detect_haplotigs()`: 单倍型 contig 检测

**精修策略**:
1. **Merge**: coverage 相关性 > 0.85 + TNF 距离 < 0.08
2. **Split**: 污染度 > 0.3 → K-Means k=2
3. **Haplotig**: coverage ~0.5×, TNF cosine > 0.92

**输入**:
- 初始 assignments
- BUSCO constraints
- 特征矩阵

**输出**:
- `RefinementResult`: 精修后 assignments + 统计

---

### 5. **benchmark/** - 基准对比模块

**职责**: 解析外部工具结果 + 质量评估 + 报告生成

**支持的工具**:
- MetaBAT2 (FASTA bins)
- MaxBin2 (FASTA bins)
- CONCOCT (CSV)
- VAMB (TSV)
- EukBin (TSV)

**主要类/函数**:
- `evaluate_bin_set()`: 单工具评估
- `compare_tools()`: 多工具对比
- `build_report()`: 生成完整报告

**输出**:
- ASCII 表格（终端友好）
- TSV 文件（后续分析）
- Per-bin 详细报告

---

### 6. **pipeline.py** - 流程编排

**职责**: 串联 M1-M6 成完整流程

**步骤**:
1. `_step1_extract_features()` → EukBinFeatures
2. `_step2_busco_seeds()` → Constraints + Seeds
3. `_step3_vae_train()` → VAE embeddings + 初始聚类
4. `_step4_refine()` → 精修后 assignments
5. `_step5_benchmark()` → 质量评估 + 外部工具对比
6. `_step6_export()` → 输出文件（TSV, FASTA, JSON）

**配置**:
- `EukBinConfig`: 所有参数配置

**结果**:
- `EukBinResult`: 完整结果容器

---

### 7. **__main__.py** - CLI 接口

**子命令**:
1. `run`: 完整分箱流程
2. `evaluate`: 评估已有分箱结果
3. `report`: 多工具对比报告

**使用方式**:
```bash
python -m eukbin run --fasta ... --depth ... --busco ...
python -m eukbin evaluate --bins ... --busco ...
python -m eukbin report --tools ... --busco ...
```

---

## 🧪 测试模块

### 测试覆盖范围

| 测试文件 | 测试数 | 覆盖模块 |
|----------|--------|----------|
| test_features.py | 16 | features/* |
| test_seeds.py | 15 | seeds/busco_seeds.py |
| test_model.py | 18 | model/* |
| test_refinement.py | 16 | refinement/ploidy.py |
| test_benchmark.py | 20 | benchmark/* |
| test_pipeline.py | 11 | pipeline.py + 集成测试 |

### 测试类型

- **单元测试**: 测试单个函数/类
- **集成测试**: 测试模块间交互
- **端到端测试**: 测试完整 pipeline

---

## 📝 文档模块

### 已完成文档

| 文件 | 说明 | 完整度 |
|------|------|--------|
| README.md | 完整使用文档 | ✅ 100% |
| CHANGELOG.md | 版本更新日志 | ✅ 100% |
| CONTRIBUTING.md | 贡献指南 | ✅ 100% |
| examples/README.md | 示例说明 | ✅ 100% |
| PROJECT_STRUCTURE.md | 本文件 | ✅ 100% |

### 未来计划

- [ ] API 文档（Sphinx）
- [ ] 教程（Jupyter Notebooks）
- [ ] 视频演示
- [ ] Galaxy Tool XML
- [ ] Docker/Singularity recipes

---

## 🔄 数据流图

```
FASTA + Depth + BUSCO
         |
         v
┌────────────────────┐
│  M1: 特征提取       │
│  - TNF (masked)    │
│  - Coverage (CLR)  │
│  - GC features     │
└────────┬───────────┘
         |
         v
┌────────────────────┐     BUSCO full_table.tsv
│  M2: BUSCO 种子    │ <───────────────┐
│  - Cannot-link     │                 │
│  - Anchor contigs  │                 │
│  - Estimate n_bins │                 │
└────────┬───────────┘                 │
         |                             │
         v                             │
┌────────────────────┐                 │
│  M3: VAE 训练      │                 │
│  - β-VAE           │                 │
│  - Contrastive loss│                 │
│  - K-Means cluster │                 │
└────────┬───────────┘                 │
         |                             │
         v                             │
┌────────────────────┐                 │
│  M4: 精修          │                 │
│  - Merge bins      │                 │
│  - Split contam.   │                 │
│  - Detect haplotig │                 │
└────────┬───────────┘                 │
         |                             │
         v                             │
┌────────────────────┐                 │
│  M5: 质量评估      │ ────────────────┘
│  - BUSCO metrics   │
│  - MIMAG tiers     │
│  - Compare tools   │
└────────┬───────────┘
         |
         v
┌────────────────────┐
│  M6: 输出          │
│  - TSV assignments │
│  - FASTA bins      │
│  - JSON stats      │
│  - Report          │
└────────────────────┘
```

---

## 🚀 快速导航

**想要...**

- 了解如何使用 → [README.md](README.md)
- 查看示例代码 → [examples/](examples/)
- 贡献代码 → [CONTRIBUTING.md](CONTRIBUTING.md)
- 查看更新历史 → [CHANGELOG.md](CHANGELOG.md)
- 理解项目结构 → 本文件
- 运行测试 → `pytest tests/`
- 安装 EukBin → `pip install -e .`

---

**项目版本**: v0.1.0
**最后更新**: 2024-02-11
**作者**: EukBin Contributors
