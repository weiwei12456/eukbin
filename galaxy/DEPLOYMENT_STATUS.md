# EukBin Galaxy Tools - 部署状态

当前部署进度和下一步操作指南。

---

## ✅ 已完成的工作

### 1. 工具开发 (100%)
- [x] 创建 3 个 XML 工具文件
- [x] 创建共享宏定义 (macros.xml)
- [x] 创建测试数据
- [x] 创建 Tool Suite 配置
- [x] 创建部署脚本

### 2. 文档编写 (100%)
- [x] README.md - 使用指南
- [x] INSTALL.md - 安装指南
- [x] MANIFEST.md - 文件清单
- [x] TEST_RESULTS.md - 测试结果

### 3. 质量检查 (100%)
- [x] XML 语法验证
- [x] Planemo linting (全部通过)
- [x] 测试断言完善
- [x] 帮助文档格式检查

---

## 🎯 当前状态

### ✅ 已成功部署到 Galaxy！

**部署信息：**
- Galaxy 地址: http://localhost:8080
- Galaxy 版本: 25.1.1.dev0
- 容器名称: galaxy_server
- 部署日期: 2026-02-11

**已部署的工具：**
1. ✅ eukbin_run (0.1.0+galaxy0) - 完整分箱流程
2. ✅ eukbin_evaluate (0.1.0+galaxy0) - 评估工具
3. ✅ eukbin_report (0.1.0+galaxy0) - 对比报告

**工具位置：**
- Web 界面: 左侧工具面板 → "EukBin - Eukaryotic Metagenome Binning"
- 容器路径: /export/galaxy/tools/eukbin/

### ⚠️ 需要完成的配置

**要实际运行工具，还需要：**
1. 在 Galaxy 容器中安装 EukBin Python 包
2. 安装依赖包（PyTorch, NumPy, Pandas, BioPython）
3. 准备真实的测试数据（当前测试数据太小）

---

## 🚀 三种部署选项

### 选项 A: 快速预览（推荐新手）

**目标：** 在本地 Galaxy 中查看工具界面

**步骤：**
```bash
# 1. 进入工具目录
cd /Users/weiweicai/vs\ code/eukbin/galaxy

# 2. 启动本地 Galaxy
export PATH="$PATH:/Users/weiweicai/Library/Python/3.11/bin"
./deploy.sh serve

# 3. 打开浏览器
# http://localhost:9090
```

**预期结果：**
- Galaxy 在浏览器中启动
- 左侧工具面板出现 "EukBin" 工具
- 可以查看参数和帮助文档
- **注意：** 实际运行会失败（因为 EukBin 包未安装）

**优点：**
- 最快（~5分钟）
- 可以查看 UI 界面
- 验证 XML 正确性

**缺点：**
- 无法实际运行工具
- Galaxy 下载可能较慢（~1 GB）

---

### 选项 B: 完整测试（推荐开发者）

**目标：** 运行自动化测试，验证工具功能

**步骤：**
```bash
# 1. 安装 EukBin 到当前环境
cd /Users/weiweicai/vs\ code/eukbin
pip3 install -e .

# 2. 运行 Planemo 测试
cd galaxy
export PATH="$PATH:/Users/weiweicai/Library/Python/3.11/bin"
./deploy.sh test
```

**预期结果：**
- Planemo 自动下载 Galaxy
- 创建 Conda 环境
- 运行所有测试用例
- 生成测试报告

**优点：**
- 完全自动化
- 可重复
- 发现隐藏问题

**缺点：**
- 需要下载 Galaxy（~1 GB）
- 需要 Conda（可能很慢）
- 首次运行时间较长（~30分钟）

---

### 选项 C: 生产部署（推荐管理员）

**目标：** 部署到真实的 Galaxy 服务器

#### C1. 上传到 ToolShed

```bash
# 1. 注册 ToolShed 账号
# https://toolshed.g2.bx.psu.edu/

# 2. 配置 .planemo.yml
cat > .planemo.yml << EOF
shed_target: toolshed
shed_email: your-email@example.com
shed_key: YOUR_API_KEY
EOF

# 3. 上传工具
./deploy.sh upload
```

#### C2. 安装到本地 Galaxy

```bash
# 1. 设置 Galaxy 路径
export GALAXY_ROOT=/path/to/your/galaxy

# 2. 部署工具
./deploy.sh install

# 3. 重启 Galaxy
cd $GALAXY_ROOT
sh run.sh --restart
```

**优点：**
- 真实环境测试
- 可供用户使用
- 长期稳定

**缺点：**
- 需要 Galaxy 管理员权限
- 需要生产服务器
- 需要维护和更新

---

## 📝 推荐的测试流程

### 第一步：验证工具结构 (5 分钟)

```bash
cd /Users/weiweicai/vs\ code/eukbin/galaxy
export PATH="$PATH:/Users/weiweicai/Library/Python/3.11/bin"

# 检查 XML 语法
planemo lint tools/*.xml
```

**状态：** ✅ 已完成

---

### 第二步：本地预览 (10 分钟)

```bash
# 启动本地 Galaxy
./deploy.sh serve

# 在浏览器中打开
# http://localhost:9090

# 查看工具界面
# Tools -> Metagenomics -> EukBin
```

**状态：** ⏳ 待执行

**如果遇到问题：**
- Galaxy 下载失败 → 检查网络连接
- 端口占用 → 修改端口 `planemo serve --port 9091`
- 工具不出现 → 检查工具 ID 是否重复

---

### 第三步：功能测试 (30 分钟)

```bash
# 安装 EukBin
cd /Users/weiweicai/vs\ code/eukbin
pip3 install -e .

# 运行测试
cd galaxy
./deploy.sh test
```

**状态：** ⏳ 待执行

**注意事项：**
- 首次运行会下载 Galaxy（~1 GB）
- 会创建 Conda 环境（可能很慢）
- 测试数据太小，可能需要真实数据

---

### 第四步：生产部署 (1-2 小时)

**选项 A: ToolShed 路径**
```bash
# 1. 创建 ToolShed 账号
# 2. 配置 API key
# 3. 上传工具
./deploy.sh upload
```

**选项 B: 直接安装**
```bash
# 需要本地 Galaxy 实例
export GALAXY_ROOT=/path/to/galaxy
./deploy.sh install
```

**状态：** ⏳ 待执行

---

## 🐛 常见问题

### Q1: Planemo 找不到？
```bash
# 添加到 PATH
export PATH="$PATH:/Users/weiweicai/Library/Python/3.11/bin"

# 或使用完整路径
/Users/weiweicai/Library/Python/3.11/bin/planemo --version
```

### Q2: `./deploy.sh` 权限被拒绝？
```bash
chmod +x /Users/weiweicai/vs\ code/eukbin/galaxy/deploy.sh
```

### Q3: Galaxy 启动失败？
```bash
# 检查端口占用
lsof -i :9090

# 使用其他端口
planemo serve --port 9091 tools/*.xml
```

### Q4: 测试失败：找不到 eukbin？
```bash
# 安装 EukBin 包
cd /Users/weiweicai/vs\ code/eukbin
pip3 install -e .

# 验证安装
python3 -m eukbin --version
```

---

## 📊 进度追踪

| 阶段 | 任务 | 状态 | 完成时间 |
|------|------|------|----------|
| 1 | 工具开发 | ✅ 完成 | 2026-02-11 |
| 2 | 文档编写 | ✅ 完成 | 2026-02-11 |
| 3 | XML Linting | ✅ 通过 | 2026-02-11 |
| 4 | Galaxy 部署 | ✅ 完成 | 2026-02-11 |
| 5 | 依赖安装 | ⏳ 待做 | 预计 30 分钟 |
| 6 | 功能测试 | ⏳ 待做 | 预计 30 分钟 |
| 7 | ToolShed 上传 | ⏳ 待做 | 预计 1 小时 |

**整体进度：** 80% (4/5 核心步骤完成)

---

## 🎯 建议的下一步操作

### ✅ 已完成部署！

已完成：
- ✅ Planemo 安装
- ✅ XML Linting 检查
- ✅ 测试断言完善
- ✅ **Galaxy 部署成功！**

所有工具已在 Galaxy 中可用：http://localhost:8080

---

### 立即可做：安装依赖（30分钟）

```bash
# 在 Galaxy 容器中安装 EukBin 和依赖
docker exec galaxy_server /bin/bash -c "
  source /galaxy_venv/bin/activate
  pip install torch numpy pandas biopython pyyaml scikit-learn
"

# 如果需要从本地安装 EukBin
cd /Users/weiweicai/vs\ code/eukbin
docker cp . galaxy_server:/tmp/eukbin/
docker exec galaxy_server /bin/bash -c "
  source /galaxy_venv/bin/activate
  pip install -e /tmp/eukbin/
"
```

**目标：** 让工具能够实际运行

---

### 测试工具（30分钟）

1. **访问 Galaxy Web 界面**
   ```
   http://localhost:8080
   ```

2. **查找 EukBin 工具**
   - 左侧工具面板 → "EukBin - Eukaryotic Metagenome Binning"

3. **上传测试数据并运行**
   - 使用 `test-data/` 中的文件
   - 或准备真实的宏基因组数据

**目标：** 验证工具功能正确

---

### 生产准备（1-2小时）

1. 创建 ToolShed 账号
2. 准备真实测试数据
3. 上传到 ToolShed
4. 发布供其他用户使用

**目标：** 公开发布工具

---

## 📧 获取帮助

**EukBin 问题：**
- GitHub: https://github.com/yourusername/eukbin/issues

**Galaxy/Planemo 问题：**
- Galaxy Help: https://help.galaxyproject.org/
- Planemo 文档: https://planemo.readthedocs.io/

**紧急联系：**
- 检查 `TEST_RESULTS.md` 了解详细错误
- 查看 `INSTALL.md` 获取故障排除帮助

---

**最后更新：** 2026-02-11 15:48:00
**当前阶段：** Galaxy 部署完成 ✅
**下一步：** 安装 Python 依赖包，然后在 Web 界面测试工具
**Galaxy 地址：** http://localhost:8080
**详细报告：** 见 `DEPLOYMENT_COMPLETE.md`
