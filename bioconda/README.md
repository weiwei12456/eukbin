# Bioconda Recipe for EukBin

这个目录包含了 EukBin 的 bioconda recipe，用于将 EukBin 发布到 bioconda 仓库。

## 📋 文件说明

- `meta.yaml`: Bioconda recipe 主文件（定义依赖、构建、测试）

## 🚀 提交到 Bioconda 流程

### 步骤 1: Fork bioconda-recipes 仓库

1. 访问：https://github.com/bioconda/bioconda-recipes
2. 点击右上角 "Fork" 按钮
3. 将仓库 fork 到您的账号下

### 步骤 2: Clone 您的 fork

```bash
git clone https://github.com/weiwei12456/bioconda-recipes.git
cd bioconda-recipes
```

### 步骤 3: 创建新分支

```bash
git checkout -b add-eukbin
```

### 步骤 4: 复制 recipe 到正确位置

```bash
# 创建 eukbin recipe 目录
mkdir -p recipes/eukbin

# 复制 meta.yaml
cp /Users/weiweicai/vs\ code/eukbin/bioconda/meta.yaml recipes/eukbin/
```

### 步骤 5: 验证 recipe

```bash
# 安装 bioconda-utils (如果还没安装)
conda install -c conda-forge bioconda-utils

# Lint 检查
bioconda-utils lint recipes/eukbin/meta.yaml

# 本地构建测试 (可选，但强烈推荐)
bioconda-utils build recipes/eukbin/meta.yaml
```

### 步骤 6: 提交 Pull Request

```bash
git add recipes/eukbin/meta.yaml
git commit -m "Add eukbin: BUSCO-guided binning for eukaryotic metagenomes"
git push origin add-eukbin
```

然后访问您的 fork 页面，点击 "Create Pull Request"。

## ⚠️ 前置要求

在提交 bioconda recipe 之前，必须完成：

- [x] **创建 GitHub Release v0.1.0**（已完成）
- [x] **上传源码到 GitHub**（待执行）
- [ ] **确保源码 tarball 可公开访问**
  ```bash
  # 在 GitHub 上创建 Release，会自动生成：
  # https://github.com/weiwei12456/eukbin/archive/v0.1.0.tar.gz
  ```

## 📝 当前 Recipe 信息

- **包名**: eukbin
- **版本**: 0.1.0
- **SHA256**: `427e54d30c59956d7081ec949be1dfafe3f1a0090f6bc1d6eb5e6ece5dd456f5`
- **源码 URL**: https://github.com/weiwei12456/eukbin/archive/v0.1.0.tar.gz
- **维护者**: weiwei12456

## 🔍 Bioconda 审核流程

1. **自动检查**（约 10-20 分钟）
   - CI 会自动运行 lint、build、test
   - 必须全部通过才能进入人工审核

2. **人工审核**（1-2 周）
   - Bioconda 维护者会 review
   - 可能要求修改 recipe
   - 耐心等待并及时响应反馈

3. **合并**
   - 审核通过后会被合并到 main 分支
   - 自动触发构建并发布到 bioconda 频道

4. **验证**
   ```bash
   # 合并后 1-2 小时，就可以安装了
   conda install -c bioconda eukbin
   ```

## 💡 常见审核意见

### 依赖版本

如果 CI 报告依赖版本问题，可能需要调整：
- 降低最低版本要求（如 `numpy >=1.18.0` 而不是 `>=1.20.0`）
- 添加上限版本（如 `pytorch >=1.10.0,<2.0` 如果不兼容 2.0）

### 测试不足

可能需要添加更多测试：
```yaml
test:
  imports:
    - eukbin
  commands:
    - eukbin --help  # 如果支持的话
    - python -c "import eukbin; print(eukbin.__version__)"
  source_files:
    - tests/
  requires:
    - pytest
```

### License 文件

确保仓库根目录有 `LICENSE` 文件。

## 📚 参考资料

- **Bioconda 贡献指南**: https://bioconda.github.io/contributor/index.html
- **Bioconda Guidelines**: https://bioconda.github.io/contributor/guidelines.html
- **示例 recipes**: https://github.com/bioconda/bioconda-recipes/tree/master/recipes

## 🎯 后续步骤

完成 bioconda 发布后：

1. ✅ 等待 PR 合并（1-2 周）
2. ✅ 验证 conda 安装
3. ✅ 上传 Galaxy 工具到 Tool Shed
4. ✅ 用户可以在任意 Galaxy 实例搜索安装！

---

**作者**: weiwei12456
**创建日期**: 2026-02-12
