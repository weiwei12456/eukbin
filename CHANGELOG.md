# Changelog

All notable changes to EukBin will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2024-02-11

### Added
- 🎉 Initial release of EukBin
- **Module 1**: Feature extraction (TNF, coverage, GC, gene density)
  - Repeat-masked TNF with DUST algorithm
  - Multi-sample coverage normalization
  - GC content and variance features
  - Gene density from GFF files
  - Tiara integration for organelle filtering
- **Module 2**: BUSCO-guided seed generation
  - BUSCO full_table.tsv parser
  - Cannot-link constraint generation from Duplicated BUSCOs
  - Must-link constraint for BUSCO fragments
  - Graph coloring for genome count estimation
  - Greedy set cover for bin seed selection
- **Module 3**: Constrained VAE
  - β-VAE with KL warmup
  - Contrastive loss (cannot-link hinge + must-link L2)
  - K-Means clustering with BUSCO anchor initialization
  - Multi-device support (CPU/CUDA/MPS)
- **Module 4**: Ploidy-aware refinement
  - Over-split bin merging (coverage + TNF similarity)
  - Contamination splitting (BUSCO within-bin duplication)
  - Haplotig detection (0.5× coverage + high TNF similarity)
  - BUSCO-based quality assessment
- **Module 5**: Multi-tool benchmark
  - Support for MetaBAT2, MaxBin2, CONCOCT, VAMB formats
  - MIMAG quality tiering (HQ/MQ/LQ)
  - Comparison report generation (ASCII + TSV)
- **Module 6**: End-to-end pipeline
  - Complete M1→M6 workflow orchestration
  - CLI with `run`, `evaluate`, `report` subcommands
  - JSON statistics export
  - Optional FASTA bins output
  - Optional VAE embeddings export

### Testing
- ✅ 96 comprehensive unit tests (100% pass rate)
  - 16 tests for feature extraction
  - 15 tests for BUSCO seed generation
  - 18 tests for VAE model and training
  - 16 tests for refinement algorithms
  - 20 tests for benchmark comparison
  - 11 tests for pipeline integration

### Documentation
- 📚 Complete README with examples
- 📖 API documentation in docstrings
- 💡 Usage examples for all subcommands
- ❓ FAQ section
- 🔬 Complete workflow example

### Performance
- 🚀 GPU acceleration support (CUDA/MPS)
- 💾 Memory-efficient processing
- ⚡ Multi-threading for I/O operations
- 📊 Typical runtime: 10-60 minutes for medium datasets

## [Unreleased]

### Planned Features
- [ ] Galaxy tool wrapper
- [ ] Docker/Singularity containers
- [ ] Interactive visualization dashboard
- [ ] Support for metaT (metatranscriptome) data
- [ ] Taxonomic classification integration
- [ ] Automated parameter tuning
- [ ] Bin dereplication
- [ ] Comparative genomics module

### Possible Enhancements
- [ ] Graph neural networks for bin refinement
- [ ] Transformer-based sequence embedding
- [ ] Active learning for semi-supervised binning
- [ ] Integration with CheckM2/GUNC
- [ ] Long-read assembly support (Nanopore/PacBio)

---

## Version History

- **v0.1.0** (2024-02-11): Initial release

---

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for development guidelines.

## Citation

If you use EukBin in your research, please cite:

```
Your Name et al. (2024). EukBin: A BUSCO-guided binning tool for
eukaryotic metagenomes. [Journal/Preprint]
```
