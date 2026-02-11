# EukBin Galaxy Tools - Installation Guide

Complete guide for installing and using EukBin tools in Galaxy.

---

## 📦 Installation Methods

### Method 1: Galaxy ToolShed (Recommended for Production)

**For Galaxy Administrators:**

1. **Access Galaxy Admin Interface**
   ```
   Log in as admin → Admin menu → Install and Uninstall
   ```

2. **Search for EukBin**
   ```
   Search: "eukbin"
   Filter: Metagenomics
   ```

3. **Install Suite**
   ```
   Click: "suite_eukbin" → Install
   Select tool panel section: "Metagenomics"
   ```

4. **Wait for Installation**
   - Tools will be installed via Conda
   - Dependencies will be resolved automatically
   - Check status in "Manage installed tools"

5. **Verify Installation**
   ```
   Tools → Metagenomics → EukBin
   Should see: EukBin: Complete binning, Evaluate, Compare
   ```

---

### Method 2: Manual Installation (Development/Testing)

**Prerequisites:**
- Galaxy instance with admin access
- Conda package manager configured
- Git

**Steps:**

1. **Clone EukBin Repository**
   ```bash
   cd /path/to/tools/
   git clone https://github.com/yourusername/eukbin.git
   ```

2. **Copy Tools to Galaxy**
   ```bash
   GALAXY_ROOT=/path/to/galaxy
   mkdir -p $GALAXY_ROOT/tools/eukbin
   cp eukbin/galaxy/tools/*.xml $GALAXY_ROOT/tools/eukbin/
   cp -r eukbin/galaxy/test-data $GALAXY_ROOT/tools/eukbin/
   ```

3. **Register Tools in Galaxy**

   Edit `$GALAXY_ROOT/config/tool_conf.xml`:

   ```xml
   <toolbox>
     <!-- Add this section -->
     <section id="metagenomics" name="Metagenomics">
       <tool file="eukbin/eukbin_run.xml" />
       <tool file="eukbin/eukbin_evaluate.xml" />
       <tool file="eukbin/eukbin_report.xml" />
     </section>
   </toolbox>
   ```

4. **Create Conda Environment**

   Create `$GALAXY_ROOT/tools/eukbin/conda_env.yml`:

   ```yaml
   name: eukbin
   channels:
     - conda-forge
     - bioconda
     - defaults
   dependencies:
     - python=3.10
     - numpy>=1.20.0
     - pandas>=1.3.0
     - scipy>=1.7.0
     - scikit-learn>=1.0.0
     - pytorch>=2.0.0
     - pip
     - pip:
       - /path/to/eukbin  # Or: git+https://github.com/yourusername/eukbin.git
   ```

5. **Install Dependencies**
   ```bash
   conda env create -f $GALAXY_ROOT/tools/eukbin/conda_env.yml
   ```

6. **Configure Job Runner (Optional - for GPU)**

   Edit `$GALAXY_ROOT/config/job_conf.xml`:

   ```xml
   <destinations>
     <destination id="eukbin_gpu" runner="slurm">
       <param id="nativeSpecification">
         --cpus-per-task=8 --mem=32G --gres=gpu:1 --time=24:00:00
       </param>
     </destination>
   </destinations>

   <tools>
     <tool id="eukbin_run" destination="eukbin_gpu" />
   </tools>
   ```

7. **Restart Galaxy**
   ```bash
   cd $GALAXY_ROOT
   sh run.sh --stop
   sh run.sh --daemon
   ```

---

### Method 3: Planemo (Local Testing)

**For Tool Developers:**

1. **Install Planemo**
   ```bash
   pip install planemo
   ```

2. **Navigate to Tools Directory**
   ```bash
   cd eukbin/galaxy/tools
   ```

3. **Serve Tools in Local Galaxy**
   ```bash
   planemo serve eukbin_run.xml eukbin_evaluate.xml eukbin_report.xml
   ```

4. **Access Local Galaxy**
   ```
   Open browser: http://localhost:9090
   Tools will be available immediately
   ```

---

## 🧪 Testing Installation

### Quick Test

1. **Upload Test Data**
   - Navigate to: `eukbin/galaxy/test-data/`
   - Upload files to Galaxy:
     - `test_assembly.fa`
     - `test_depth.tsv`
     - `test_busco.tsv`

2. **Run EukBin: Complete binning**
   - Select tool from Metagenomics section
   - Choose uploaded test files
   - Set parameters:
     - Epochs: 10 (for quick test)
     - Threads: 4
   - Execute

3. **Check Results**
   - Job should complete in ~2 minutes
   - Outputs: Bin assignments TSV, Statistics JSON

### Automated Testing with Planemo

```bash
cd eukbin/galaxy/tools

# Test all tools
planemo test eukbin_run.xml eukbin_evaluate.xml eukbin_report.xml

# Expected output:
# All 3 tests passed
```

---

## 🔧 Configuration

### Conda Package Resolution

**Option 1: Use Conda (Recommended)**

In `galaxy.yml`:
```yaml
conda_auto_install: true
conda_auto_init: true
conda_ensure_channels: conda-forge,bioconda,defaults
```

**Option 2: Use Containers**

In `galaxy.yml`:
```yaml
enable_beta_containers_interface: true
```

### GPU Support

**Configure SLURM for GPU Jobs:**

`job_conf.xml`:
```xml
<destination id="eukbin_gpu" runner="slurm">
  <param id="nativeSpecification">
    --partition=gpu
    --gres=gpu:tesla:1
    --cpus-per-task=8
    --mem=32G
  </param>
  <env id="CUDA_VISIBLE_DEVICES">0</env>
</destination>
```

### Memory Limits

For large datasets, increase memory allocation:

```xml
<destination id="eukbin_large" runner="slurm">
  <param id="nativeSpecification">
    --mem=128G --cpus-per-task=16
  </param>
</destination>
```

---

## 📋 Troubleshooting

### Issue 1: Tools Not Appearing

**Symptom:** EukBin tools don't show in tool panel

**Solutions:**
1. Check `tool_conf.xml` registration
2. Restart Galaxy: `sh run.sh --restart`
3. Check Galaxy logs:
   ```bash
   tail -f $GALAXY_ROOT/paster.log | grep eukbin
   ```
4. Verify XML syntax:
   ```bash
   planemo lint eukbin_run.xml
   ```

### Issue 2: Conda Environment Issues

**Symptom:** "Could not find conda environment"

**Solutions:**
1. Manually create environment:
   ```bash
   conda env create -f conda_env.yml
   ```
2. Check Conda configuration in Galaxy:
   ```yaml
   conda_prefix: /path/to/conda/envs
   ```
3. Verify Conda channels:
   ```bash
   conda config --show channels
   ```

### Issue 3: Job Fails Immediately

**Symptom:** Job turns red without running

**Solutions:**
1. Check job output/error in Galaxy history
2. Verify input file formats:
   - FASTA: Valid sequence file
   - Depth: Tab-separated, JGI format
   - BUSCO: BUSCO v5 full_table.tsv
3. Check tool requirements:
   ```bash
   conda list -n __eukbin@0.1.0
   ```

### Issue 4: Out of Memory

**Symptom:** Job fails with "MemoryError" or "Killed"

**Solutions:**
1. Reduce batch size in tool parameters
2. Increase job memory allocation:
   ```xml
   <param id="nativeSpecification">--mem=64G</param>
   ```
3. Filter short contigs: `--min-contig-len 2000`
4. Use swap space (not recommended for production)

### Issue 5: Slow Execution

**Symptom:** Job takes hours to complete

**Solutions:**
1. Enable GPU: `--device cuda` in job_conf.xml
2. Reduce epochs for testing: `--epochs 50`
3. Increase number of CPUs:
   ```xml
   <param id="nativeSpecification">--cpus-per-task=16</param>
   ```
4. Check if node is overloaded:
   ```bash
   squeue -u $USER
   top
   ```

### Issue 6: BUSCO File Not Recognized

**Symptom:** "Error parsing BUSCO file"

**Solutions:**
1. Verify BUSCO file format:
   ```bash
   head -5 full_table.tsv
   # Should have comment lines starting with #
   # Then columns: Busco id, Status, Sequence, ...
   ```
2. Check BUSCO version (must be v5):
   ```bash
   grep "BUSCO version" full_table.tsv
   ```
3. Ensure file has proper line endings:
   ```bash
   dos2unix full_table.tsv  # If from Windows
   ```

---

## 🚀 Performance Optimization

### For Small Datasets (<500 MB)

```yaml
# Tool parameters
epochs: 100
batch_size: 512
latent_dim: 16

# Job config
cpus: 4
memory: 16G
device: auto
```

### For Medium Datasets (0.5-2 GB)

```yaml
# Tool parameters
epochs: 300
batch_size: 256
latent_dim: 32

# Job config
cpus: 8
memory: 32G
device: cuda  # GPU recommended
```

### For Large Datasets (>2 GB)

```yaml
# Tool parameters
epochs: 500
batch_size: 128
latent_dim: 64

# Job config
cpus: 16
memory: 64G
device: cuda  # GPU required
time_limit: 48:00:00
```

---

## 📚 Additional Resources

- **Galaxy Training**: https://training.galaxyproject.org/
- **Tool Development**: https://planemo.readthedocs.io/
- **EukBin Documentation**: [../README.md](../README.md)
- **Community Support**: https://help.galaxyproject.org/

---

## 📧 Getting Help

**For EukBin-specific issues:**
- GitHub Issues: https://github.com/yourusername/eukbin/issues

**For Galaxy installation issues:**
- Galaxy Help Forum: https://help.galaxyproject.org/
- Gitter Chat: https://gitter.im/galaxyproject/Lobby

**For Urgent Production Issues:**
- Contact your Galaxy administrator
- Check Galaxy status: https://status.galaxyproject.org/

---

**Last Updated:** 2024-02-11
**Version:** 0.1.0
