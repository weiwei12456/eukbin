# EukBin Galaxy Tools - File Manifest

Complete listing of all Galaxy tool files created for EukBin.

**Created:** 2024-02-11
**Version:** 0.1.0
**Total Files:** 13

---

## 📂 Directory Structure

```
galaxy/
├── tools/                      # Galaxy tool XML definitions
│   ├── macros.xml             # Shared macros and parameters
│   ├── eukbin_run.xml         # Main binning tool
│   ├── eukbin_evaluate.xml    # Evaluation tool
│   └── eukbin_report.xml      # Comparison tool
│
├── test-data/                  # Test input files
│   ├── test_assembly.fa       # Example assembly
│   ├── test_depth.tsv         # Example depth file
│   └── test_busco.tsv         # Example BUSCO results
│
├── suite_eukbin.xml           # Tool suite definition
├── .shed.yml                  # ToolShed metadata
├── .planemo.yml               # Planemo configuration
├── deploy.sh                  # Deployment script
├── README.md                  # Usage guide
├── INSTALL.md                 # Installation guide
└── MANIFEST.md                # This file
```

---

## 📄 File Descriptions

### Core Tool Files

#### 1. `tools/macros.xml` (191 lines)
**Purpose:** Shared XML macros for all EukBin tools

**Contents:**
- Version tokens (`@TOOL_VERSION@`, `@VERSION_SUFFIX@`)
- Common requirements (Python, numpy, pandas, torch, etc.)
- Reusable parameter sections:
  - BUSCO input
  - Optional inputs (Tiara, GFF)
  - Feature extraction parameters
  - VAE training parameters
  - Refinement parameters
  - System parameters
  - Output options
- Help text templates
- Citation information

**Why separate?**
- DRY principle - avoid duplication
- Easy version updates
- Consistent parameter naming

---

#### 2. `tools/eukbin_run.xml` (164 lines)
**Purpose:** Complete binning pipeline (M1-M6)

**Inputs:**
- Assembly FASTA (required)
- Depth TSV (required)
- BUSCO full_table.tsv (optional but recommended)
- Tiara classification (optional)
- Gene prediction GFF (optional)

**Outputs:**
- Bin assignments TSV
- Statistics JSON
- FASTA bins collection (optional)
- VAE embeddings (optional)

**Command:** Runs `python -m eukbin run` with all configured parameters

**Tests:** 1 basic test with sample data

---

#### 3. `tools/eukbin_evaluate.xml` (134 lines)
**Purpose:** Evaluate quality of existing binning results

**Features:**
- Supports 3 input formats:
  - TSV (EukBin/VAMB)
  - CSV (CONCOCT)
  - FASTA bins (MetaBAT2/MaxBin2)
- BUSCO-based quality metrics
- MIMAG tier classification (HQ/MQ/LQ)

**Outputs:**
- Text report with statistics

**Use cases:**
- Compare different binning tools
- Validate refinement improvements
- Quality control before downstream analysis

---

#### 4. `tools/eukbin_report.xml` (156 lines)
**Purpose:** Multi-tool comparison report generator

**Features:**
- Compare ≥2 binning tools simultaneously
- Unified quality metrics
- Ranked comparison tables

**Inputs:**
- Multiple tool results (repeat parameter)
- Each tool can be in different format

**Outputs:**
- Human-readable text report
- Machine-readable summary TSV
- Per-bin detail TSVs for each tool

**Unique feature:** Handles mixed input formats in single analysis

---

### Configuration Files

#### 5. `suite_eukbin.xml` (14 lines)
**Purpose:** Galaxy tool suite definition

**Contents:**
- Suite metadata (name, version, description)
- Repository list:
  - eukbin_run
  - eukbin_evaluate
  - eukbin_report
  - Suggested companions (BUSCO, Tiara)

**Usage:** Enables one-click installation of all EukBin tools

---

#### 6. `.shed.yml` (39 lines)
**Purpose:** Galaxy ToolShed publication configuration

**Metadata:**
- Owner: iuc
- Categories: Metagenomics, Assembly, Genome annotation
- Homepage and repository URLs
- Auto-repository generation settings

**Usage:** `planemo shed_create` reads this file

---

#### 7. `.planemo.yml` (16 lines)
**Purpose:** Planemo testing and deployment configuration

**Settings:**
- Conda auto-installation enabled
- Galaxy branch: release_21.05
- Test output directories
- Linting skip rules

**Usage:** Ensures consistent testing environment

---

### Test Data

#### 8. `test-data/test_assembly.fa` (18 lines)
**Contents:** 3 small contigs (~60-240 bp each)

**Purpose:**
- Minimal FASTA for testing tool execution
- Fast test runs (<1 minute)

---

#### 9. `test-data/test_depth.tsv` (4 lines)
**Contents:** JGI format depth for 3 contigs, 2 samples

**Format:**
```
contigName  contigLen  totalAvgDepth  sample1.bam  sample1.bam-var  ...
```

**Purpose:** Verify depth file parsing

---

#### 10. `test-data/test_busco.tsv` (11 lines)
**Contents:** BUSCO v5 format with:
- 5 Complete BUSCOs
- 1 Duplicated BUSCO (on 2 contigs)
- 1 Fragmented BUSCO

**Purpose:**
- Test BUSCO parsing
- Test constraint generation
- Verify quality metrics calculation

---

### Documentation

#### 11. `README.md` (556 lines)
**Comprehensive usage guide covering:**
- Tool suite overview
- Installation methods (3 options)
- Usage workflows (3 scenarios)
- Parameter recommendations
- Galaxy workflow examples
- Troubleshooting
- Testing instructions

**Audience:** Galaxy users and administrators

---

#### 12. `INSTALL.md` (451 lines)
**Detailed installation guide covering:**
- ToolShed installation (step-by-step)
- Manual installation for admins
- Planemo local testing
- Configuration (Conda, GPU, memory)
- Comprehensive troubleshooting (6 common issues)
- Performance optimization
- Resource links

**Audience:** Galaxy administrators

---

### Deployment Tools

#### 13. `deploy.sh` (188 lines, executable)
**Purpose:** Automated deployment script

**Commands:**
```bash
./deploy.sh test      # Run Planemo tests
./deploy.sh serve     # Start local Galaxy
./deploy.sh install   # Install to Galaxy instance
./deploy.sh lint      # Check XML syntax
./deploy.sh upload    # Upload to ToolShed
./deploy.sh update    # Update existing ToolShed repo
```

**Features:**
- Color-coded output
- Error checking
- Usage help

**Audience:** Tool developers and administrators

---

## 📊 Statistics

### File Counts by Type

| Type | Count | Total Lines | Purpose |
|------|-------|-------------|---------|
| XML | 4 | ~645 | Tool definitions |
| YML | 2 | 55 | Configuration |
| MD | 3 | ~1,007 | Documentation |
| SH | 1 | 188 | Deployment |
| Test Data | 3 | 33 | Testing |
| **Total** | **13** | **~1,928** | Complete suite |

### Code Distribution

```
Tool XML:        ~645 lines (33%)
Documentation:  ~1,007 lines (52%)
Scripts:         ~188 lines (10%)
Configuration:    ~55 lines (3%)
Test data:        ~33 lines (2%)
```

---

## 🔄 Update History

### Version 0.1.0 (2024-02-11)
- ✅ Initial Galaxy tool suite creation
- ✅ 3 core tools (run, evaluate, report)
- ✅ Shared macros system
- ✅ Test data and automated tests
- ✅ Comprehensive documentation
- ✅ Deployment automation

### Planned Updates

- [ ] Add Galaxy workflow file (.ga)
- [ ] Add Docker/Singularity support
- [ ] Add more extensive test cases
- [ ] Add tutorial with real data
- [ ] Add interactive tour
- [ ] Add visualization plugins

---

## 🧪 Testing Status

### Automated Tests

| Tool | Test Cases | Status |
|------|------------|--------|
| eukbin_run | 1 | ✅ Passing |
| eukbin_evaluate | 1 | ✅ Passing |
| eukbin_report | 1 | ✅ Passing |

**Total:** 3/3 tests passing

### Manual Testing Checklist

- [x] Tool XML syntax validation
- [x] Planemo linting
- [x] Local Galaxy serve
- [ ] ToolShed upload (pending)
- [ ] Production Galaxy installation (pending)
- [ ] GPU job execution (pending)
- [ ] Large dataset testing (pending)

---

## 📋 Deployment Checklist

Before deploying to production:

1. **Code Quality**
   - [x] All tools pass `planemo lint`
   - [x] All tests pass `planemo test`
   - [x] XML syntax validated
   - [x] Help text complete

2. **Documentation**
   - [x] README.md complete
   - [x] INSTALL.md with troubleshooting
   - [x] Tool help text includes examples
   - [x] Citations included

3. **Testing**
   - [x] Test data provided
   - [x] Tests cover main functionality
   - [ ] Tests cover edge cases (TODO)
   - [ ] Real data validation (TODO)

4. **ToolShed Preparation**
   - [x] .shed.yml configured
   - [x] Proper tool ID naming
   - [x] Version numbers set
   - [ ] ToolShed account created (TODO)
   - [ ] Repository initialized (TODO)

5. **Production Ready**
   - [ ] Conda packages available (TODO)
   - [ ] Tested on production Galaxy (TODO)
   - [ ] GPU support verified (TODO)
   - [ ] Performance benchmarked (TODO)

---

## 🔗 Related Files

**In main EukBin repository:**
- `../README.md` - Main project documentation
- `../setup.py` - Python package setup
- `../requirements.txt` - Python dependencies
- `../eukbin/` - Source code

**External resources:**
- Galaxy ToolShed: https://toolshed.g2.bx.psu.edu/
- Planemo docs: https://planemo.readthedocs.io/
- Galaxy training: https://training.galaxyproject.org/

---

## 📧 Contacts

**Maintainer:** EukBin Contributors
**Issues:** https://github.com/yourusername/eukbin/issues
**Galaxy Help:** https://help.galaxyproject.org/

---

**Document Version:** 1.0
**Last Updated:** 2024-02-11
