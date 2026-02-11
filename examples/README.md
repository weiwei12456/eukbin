# EukBin 示例和测试资源

这个目录包含 EukBin 的使用示例、测试数据和教程。

---

## 📂 目录结构

```
examples/
├── README.md              # 本文件
└── galaxy_test/           # Galaxy 工具测试和完整流程教程
    ├── 测试数据 (5个文件)
    ├── 文档 (6个文件)
    └── 自动化脚本
```

---

## 🎯 快速导航

### Galaxy 工具测试
**目录**: `galaxy_test/`

包含：
- ✅ Galaxy 界面测试指南
- ✅ 完整的测试数据集
- ✅ 从 contigs 到 bins 的完整流程文档
- ✅ 可运行的自动化脚本

**开始使用**:
```bash
cd galaxy_test
cat README.md
```

---

## 🚀 快速开始

### 测试 Galaxy 工具（5-15分钟）

```bash
# 1. 进入测试目录
cd examples/galaxy_test

# 2. 查看指南
cat GALAXY_TEST_GUIDE.md

# 3. 在 Galaxy 上传测试数据
# 文件位置: examples/galaxy_test/test_*.fa, test_*.tsv
```

---

### 运行完整流程（有真实数据）

```bash
# 1. 进入测试目录
cd examples/galaxy_test

# 2. 编辑脚本配置
nano example_workflow.sh

# 3. 运行
./example_workflow.sh
```

---

**创建日期**: 2026-02-11
**适用版本**: EukBin 0.1.0
