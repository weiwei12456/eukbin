# EukBin Galaxy Tools - 部署完成报告

**部署日期：** 2026-02-11
**Galaxy 版本：** 25.1.1.dev0
**容器：** galaxy_server (quay.io/bgruening/galaxy)

---

## ✅ 部署成功！

所有 3 个 EukBin 工具已成功部署并在 Galaxy 中可用。

---

## 📦 已部署的工具

### 1. EukBin: Complete binning
- **工具 ID:** `eukbin_run`
- **版本:** 0.1.0+galaxy0
- **描述:** BUSCO-guided binning for eukaryotic metagenomes (M1-M6)
- **状态:** ✅ 已加载
- **API 端点:** http://localhost:8080/api/tools/eukbin_run

### 2. EukBin: Evaluate bins
- **工具 ID:** `eukbin_evaluate`
- **版本:** 0.1.0+galaxy0
- **描述:** Assess quality of existing binning results
- **状态:** ✅ 已加载
- **API 端点:** http://localhost:8080/api/tools/eukbin_evaluate

### 3. EukBin: Compare tools
- **工具 ID:** `eukbin_report`
- **版本:** 0.1.0+galaxy0
- **描述:** Generate comparison report for multiple binning tools
- **状态:** ✅ 已加载
- **API 端点:** http://localhost:8080/api/tools/eukbin_report

---

## 📁 部署文件位置

### 容器内部路径

```
/export/galaxy/tools/eukbin/
├── macros.xml                   # 共享宏定义
├── eukbin_run.xml               # 完整分箱流程
├── eukbin_evaluate.xml          # 评估工具
├── eukbin_report.xml            # 对比报告
└── test-data/                   # 测试数据
    ├── test_assembly.fa
    ├── test_depth.tsv
    └── test_busco.tsv
```

### 配置文件修改

1. **/etc/galaxy/tool_conf.xml**
   - 添加了 EukBin 工具段（section id="eukbin"）
   - 备份文件：`/etc/galaxy/tool_conf.xml.backup`

2. **/export/galaxy/config/galaxy.yml**
   - 启用了 `tool_config_file: tool_conf.xml`
   - 备份文件：`/export/galaxy/config/galaxy.yml.backup`

---

## 🔧 部署步骤回顾

### 1. 文件复制（已完成）
```bash
# 创建目录
docker exec galaxy_server mkdir -p /export/galaxy/tools/eukbin

# 复制 XML 文件
docker cp macros.xml galaxy_server:/export/galaxy/tools/eukbin/
docker cp eukbin_run.xml galaxy_server:/export/galaxy/tools/eukbin/
docker cp eukbin_evaluate.xml galaxy_server:/export/galaxy/tools/eukbin/
docker cp eukbin_report.xml galaxy_server:/export/galaxy/tools/eukbin/

# 复制测试数据
docker cp test-data galaxy_server:/export/galaxy/tools/eukbin/
```

### 2. 工具注册（已完成）
修改 `/etc/galaxy/tool_conf.xml`，添加：
```xml
<section id="eukbin" name="EukBin - Eukaryotic Metagenome Binning">
  <tool file="/export/galaxy/tools/eukbin/eukbin_run.xml" />
  <tool file="/export/galaxy/tools/eukbin/eukbin_evaluate.xml" />
  <tool file="/export/galaxy/tools/eukbin/eukbin_report.xml" />
</section>
```

### 3. Galaxy 重启（已完成）
```bash
docker restart galaxy_server
# 等待 Galaxy 完全启动（约 1-2 分钟）
```

### 4. 验证部署（已完成）
```bash
# 检查 Galaxy API
curl --noproxy localhost http://localhost:8080/api/version
# → {"version_major":"25.1","version_minor":"1.dev0"}

# 检查工具是否加载
curl --noproxy localhost http://localhost:8080/api/tools/eukbin_run
# → 返回工具详细信息
```

---

## 🌐 访问 Galaxy

1. **Web 界面：** http://localhost:8080
2. **工具位置：** 左侧工具面板 → "EukBin - Eukaryotic Metagenome Binning"
3. **可用工具：**
   - EukBin: Complete binning
   - EukBin: Evaluate bins
   - EukBin: Compare tools

---

## ⚠️ 注意事项

### 1. EukBin Python 包
- **状态：** ⚠️ 尚未在 Galaxy 容器中安装
- **影响：** 工具界面可见，但运行会失败
- **解决方案：**
  ```bash
  # 选项 A: 在容器中安装 EukBin
  docker exec galaxy_server pip install eukbin

  # 选项 B: 配置 Conda 环境
  # 在 macros.xml 的 <requirements> 中指定依赖
  ```

### 2. 依赖包
当前 macros.xml 中定义的依赖：
```xml
<requirement type="package" version="0.1.0">eukbin</requirement>
<requirement type="package" version="2.0.0">pytorch</requirement>
<requirement type="package" version="1.20.0">numpy</requirement>
<requirement type="package" version="1.3.0">pandas</requirement>
```

**建议：** 配置 Galaxy 使用 Conda 自动安装这些依赖。

### 3. GPU 支持
- **当前状态：** 默认使用 CPU
- **如需 GPU：**
  - 确保容器有 GPU 访问权限
  - 在工具参数中选择 "cuda" 设备

---

## 🧪 下一步测试

### 测试步骤

1. **访问 Galaxy Web 界面**
   ```
   http://localhost:8080
   ```

2. **查找 EukBin 工具**
   - 在左侧工具面板搜索 "EukBin"
   - 或展开 "EukBin - Eukaryotic Metagenome Binning" 分类

3. **上传测试数据**
   - 使用 `test-data/` 中的文件
   - 或准备真实的宏基因组数据

4. **运行工具**
   - 填写必需参数
   - 提交任务
   - 查看结果

### 预期问题

⚠️ **第一次运行会失败**，因为：
1. EukBin Python 包未安装
2. PyTorch 等依赖未安装

**解决方案：**
```bash
# 在容器中安装 EukBin
docker exec galaxy_server /bin/bash -c "
  source /galaxy_venv/bin/activate
  pip install eukbin torch numpy pandas biopython
"
```

---

## 📊 部署统计

| 项目 | 状态 | 数量 |
|------|------|------|
| XML 工具文件 | ✅ 已部署 | 3 |
| 共享宏文件 | ✅ 已部署 | 1 |
| 测试数据文件 | ✅ 已部署 | 3 |
| 工具已加载 | ✅ 成功 | 3/3 |
| API 验证 | ✅ 通过 | 3/3 |
| 依赖安装 | ⚠️ 待完成 | 0/5 |

---

## 🔄 维护和更新

### 更新工具

1. **修改本地 XML 文件**
   ```bash
   cd /Users/weiweicai/vs\ code/eukbin/galaxy/tools
   # 编辑 XML 文件
   ```

2. **复制到容器**
   ```bash
   docker cp eukbin_run.xml galaxy_server:/export/galaxy/tools/eukbin/
   ```

3. **重启 Galaxy**
   ```bash
   docker exec galaxy_server galaxyctl restart gunicorn
   ```

### 回滚更改

如果需要回滚到之前的配置：
```bash
# 恢复 tool_conf.xml
docker exec galaxy_server cp /etc/galaxy/tool_conf.xml.backup /etc/galaxy/tool_conf.xml

# 恢复 galaxy.yml
docker exec galaxy_server cp /export/galaxy/config/galaxy.yml.backup /export/galaxy/config/galaxy.yml

# 重启 Galaxy
docker restart galaxy_server
```

---

## 📧 故障排查

### 问题 1: 工具不显示

**检查：**
```bash
docker exec galaxy_server ls -la /export/galaxy/tools/eukbin/
docker exec galaxy_server cat /etc/galaxy/tool_conf.xml | grep eukbin
```

**解决：**
```bash
docker exec galaxy_server galaxyctl restart gunicorn
```

### 问题 2: 工具运行失败

**检查日志：**
```bash
docker exec galaxy_server tail -100 /home/galaxy/logs/gunicorn.log
```

**常见原因：**
- EukBin 包未安装
- 依赖包缺失
- 输入数据格式错误

### 问题 3: Galaxy 无法访问

**检查容器状态：**
```bash
docker ps | grep galaxy_server
docker exec galaxy_server galaxyctl status
```

**重启容器：**
```bash
docker restart galaxy_server
```

---

## ✅ 部署验证清单

- [x] XML 文件已复制到容器
- [x] tool_conf.xml 已更新
- [x] Galaxy 已重启
- [x] 工具已在 API 中注册
- [x] 工具面板显示正确
- [ ] 依赖包已安装（待完成）
- [ ] 工具可以成功运行（待测试）

---

## 🎉 总结

EukBin 工具套件已成功部署到 Galaxy！

- ✅ 所有 3 个工具已加载
- ✅ 工具面板正确显示
- ✅ API 端点可访问
- ⚠️ 需要安装 Python 依赖才能实际运行

**下一步：**
1. 安装 EukBin Python 包和依赖
2. 在 Galaxy Web 界面测试工具
3. 使用真实数据验证功能

---

**部署人员：** Claude Code
**最后更新：** 2026-02-11 15:48:00
**Galaxy 地址：** http://localhost:8080
