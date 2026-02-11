# EukBin Galaxy Tools

Galaxy tool suite for EukBin - BUSCO-guided binning for eukaryotic metagenomes.

## 📦 Tool Suite Contents

### Core Tools

1. **EukBin: Complete binning** (`eukbin_run.xml`)
   - Full M1-M6 pipeline
   - Input: Assembly FASTA + Depth TSV + BUSCO (optional)
   - Output: Bin assignments, statistics, FASTA bins

2. **EukBin: Evaluate bins** (`eukbin_evaluate.xml`)
   - Quality assessment for any binning tool
   - Input: Bin assignments (TSV/CSV/FASTA)
   - Output: Quality report (HQ/MQ/LQ)

3. **EukBin: Compare tools** (`eukbin_report.xml`)
   - Multi-tool comparison report
   - Input: Multiple tool results + BUSCO
   - Output: Comparison tables, per-bin details

### Shared Resources

- **macros.xml**: Shared parameter definitions and help text
- **test-data/**: Example input files for testing
- **suite_eukbin.xml**: Tool suite definition

---

## 🚀 Installation

### Method 1: Install from Galaxy ToolShed (Recommended)

1. Log in to your Galaxy instance as admin
2. Go to **Admin** → **Install and Uninstall**
3. Search for "eukbin"
4. Click **Install** on the EukBin suite

### Method 2: Manual Installation (Development)

```bash
# Copy tools to Galaxy's tool directory
cp -r galaxy/tools/* $GALAXY_ROOT/tools/eukbin/

# Add to tool_conf.xml
vim $GALAXY_ROOT/config/tool_conf.xml
```

Add to `tool_conf.xml`:

```xml
<section id="metagenomics" name="Metagenomics">
  <tool file="eukbin/eukbin_run.xml" />
  <tool file="eukbin/eukbin_evaluate.xml" />
  <tool file="eukbin/eukbin_report.xml" />
</section>
```

### Method 3: Using Planemo (Testing)

```bash
# Install planemo
pip install planemo

# Test tools locally
cd galaxy/tools
planemo test eukbin_run.xml --galaxy_branch release_21.05

# Serve tools in local Galaxy
planemo serve eukbin_run.xml eukbin_evaluate.xml eukbin_report.xml
```

---

## 📋 Usage Guide

### Workflow 1: Complete Binning Pipeline

**Step 1: Prepare inputs**

- **Assembly FASTA**: Metagenomic assembly (e.g., from metaSPAdes)
- **Depth file**: JGI format from `jgi_summarize_bam_contig_depths`
- **BUSCO results**: Run BUSCO tool first with `eukaryota_odb10`

**Step 2: Run EukBin**

1. Select **EukBin: Complete binning** tool
2. Upload/select input files
3. Configure parameters (or use defaults):
   - **Quick test**: epochs=50
   - **Standard**: epochs=300 (recommended)
   - **High-quality**: epochs=1000
4. Click **Execute**

**Step 3: Review outputs**

- `Bin assignments TSV`: Main binning results
- `Statistics JSON`: Quality metrics, runtime
- `FASTA bins collection`: Individual bin sequences

---

### Workflow 2: Compare Multiple Binning Tools

**Step 1: Run different binning tools**

Run these tools on the same assembly:
- EukBin (this suite)
- MetaBAT2
- MaxBin2
- VAMB

**Step 2: Generate comparison report**

1. Select **EukBin: Compare tools**
2. Add each tool's results:
   - Tool name: e.g., "EukBin", "MetaBAT2"
   - Results file: TSV/CSV/FASTA bins
3. Provide BUSCO and assembly files
4. Click **Execute**

**Step 3: Analyze results**

Review the comparison table to see:
- Which tool produces the most HQ bins
- Average completeness and contamination
- Per-bin quality details

---

### Workflow 3: Evaluate External Bins

**Step 1: Import binning results**

Upload results from any binning tool:
- MetaBAT2 bins (FASTA directory)
- CONCOCT results (CSV)
- VAMB clusters (TSV)

**Step 2: Run evaluation**

1. Select **EukBin: Evaluate bins**
2. Choose bin format (TSV/CSV/FASTA)
3. Upload bin files
4. Provide BUSCO and assembly
5. Click **Execute**

**Step 3: Check quality**

Review the report for:
- Total bins and quality tiers
- Completeness/contamination statistics
- Recommendations for refinement

---

## 📊 Example Galaxy Workflows

### Full Eukaryotic Metagenome Analysis

```
Raw Reads (FASTQ)
    ↓
[fastp] Quality Control
    ↓
[metaSPAdes] Assembly
    ↓
[BWA-MEM] Read Mapping
    ↓
[jgi_summarize_bam_contig_depths] Calculate Depth
    ↓
[BUSCO] Marker Gene Identification
    ↓
[EukBin: Complete binning] ← Main Tool
    ↓
[CheckM2/GUNC] Quality Check (optional)
    ↓
Refined Bins (FASTA)
```

### Multi-Tool Comparison Workflow

```
Assembly + Depth + BUSCO
    ↓
├─ [EukBin: Complete binning]
├─ [MetaBAT2]
├─ [MaxBin2]
└─ [VAMB]
    ↓
All Results → [EukBin: Compare tools]
    ↓
Comparison Report (TSV + TXT)
```

---

## 🔧 Parameter Recommendations

### Data Size-Based Settings

| Assembly Size | Epochs | Batch Size | Expected Time |
|---------------|--------|------------|---------------|
| < 500 MB      | 100    | 512        | 15-30 min     |
| 0.5-2 GB      | 300    | 256        | 1-2 hours     |
| > 2 GB        | 500    | 128        | 3-6 hours     |

### Species Complexity

| Estimated Species | lambda_cl | cl_margin | Notes |
|-------------------|-----------|-----------|-------|
| 2-5               | 2.0       | 4.0       | Default |
| 5-10              | 3.0       | 5.0       | Stronger constraints |
| >10               | 4.0       | 6.0       | Very strong constraints |

### Hardware Configuration

Galaxy job configuration recommendations:

```xml
<!-- In job_conf.xml -->
<tool id="eukbin_run" destination="eukbin_gpu">
  <param id="GALAXY_SLOTS">8</param>
</tool>

<destination id="eukbin_gpu" runner="slurm">
  <param id="nativeSpecification">
    --mem=32000 --cpus-per-task=8 --gres=gpu:1
  </param>
</destination>
```

---

## 🧪 Testing

### Test Tools with Planemo

```bash
# Test single tool
planemo test eukbin_run.xml

# Test all tools
planemo test eukbin_run.xml eukbin_evaluate.xml eukbin_report.xml

# Lint tools
planemo lint eukbin_run.xml
```

### Manual Testing

1. Start local Galaxy with Planemo:
   ```bash
   planemo serve eukbin_run.xml
   ```

2. Open browser: `http://localhost:9090`

3. Upload test data from `test-data/`

4. Run tools and verify outputs

---

## 📝 Tool Development

### Adding New Features

1. **Edit XML file**:
   ```bash
   vim tools/eukbin_run.xml
   ```

2. **Add parameter to macros.xml**:
   ```xml
   <xml name="new_param">
     <param name="new_feature" type="boolean" ... />
   </xml>
   ```

3. **Update command section**:
   ```xml
   #if $new_param.new_feature:
       --enable-new-feature
   #end if
   ```

4. **Test changes**:
   ```bash
   planemo test eukbin_run.xml
   ```

### Tool Versioning

Update versions in:
- `macros.xml`: `@TOOL_VERSION@` and `@VERSION_SUFFIX@`
- Each tool XML: version attribute
- `suite_eukbin.xml`: suite version

---

## 🐛 Troubleshooting

### Common Issues

**Issue 1: Tool not appearing in Galaxy**

- Check `tool_conf.xml` registration
- Restart Galaxy: `sh run.sh --restart`
- Check Galaxy logs: `tail -f paster.log`

**Issue 2: Job fails immediately**

- Check tool requirements are installed
- Verify conda environment: `conda list -n __eukbin@0.1.0`
- Check job logs in Galaxy history

**Issue 3: Out of memory**

- Reduce `--batch-size`
- Increase job memory allocation
- Filter short contigs: `--min-contig-len 2000`

**Issue 4: Slow execution**

- Use GPU: `--device cuda`
- Reduce epochs for testing: `--epochs 50`
- Check Galaxy job queue status

---

## 📚 Resources

- **EukBin Documentation**: [README.md](../README.md)
- **Galaxy Tool Development**: https://planemo.readthedocs.io/
- **Galaxy IUC Standards**: https://galaxy-iuc-standards.readthedocs.io/
- **Galaxy ToolShed**: https://toolshed.g2.bx.psu.edu/

---

## 🤝 Contributing

To contribute Galaxy tool improvements:

1. Fork the repository
2. Make changes in `galaxy/tools/`
3. Test with Planemo
4. Submit Pull Request

See [CONTRIBUTING.md](../CONTRIBUTING.md) for general contribution guidelines.

---

## 📧 Support

- **GitHub Issues**: https://github.com/yourusername/eukbin/issues
- **Galaxy Help**: https://help.galaxyproject.org/
- **Galaxy Gitter**: https://gitter.im/galaxyproject/Lobby

---

**Version**: 0.1.0
**Last Updated**: 2024-02-11
**Maintainer**: EukBin Contributors
