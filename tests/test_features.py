"""
test_features.py — 特征提取模块单元测试

运行方式：
  cd /Users/weiweicai/vs\ code/eukbin
  python -m pytest tests/test_features.py -v
  或直接：
  python tests/test_features.py
"""

import sys
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import tempfile
import pytest


# ──────────────────────────────────────────────────────────────
# Test: masking.py
# ──────────────────────────────────────────────────────────────

def test_dust_low_complexity():
    """低复杂度序列（AAAAAAA...）应该得到高 DUST 分数。"""
    from eukbin.features.masking import dust_score
    low_seq = "A" * 200
    scores = dust_score(low_seq, window=64)
    assert scores.mean() > 2.0, f"低复杂度序列 DUST 分数应 >2.0，得到 {scores.mean():.3f}"
    print(f"  ✓ 低复杂度 DUST 分数: {scores.mean():.3f}")


def test_dust_high_complexity():
    """高复杂度序列应该得到低 DUST 分数。"""
    from eukbin.features.masking import dust_score
    np.random.seed(42)
    bases = list("ACGT")
    high_seq = ''.join(np.random.choice(bases, 500))
    scores = dust_score(high_seq, window=64)
    assert scores.mean() < 2.0, f"高复杂度序列 DUST 分数应 <2.0，得到 {scores.mean():.3f}"
    print(f"  ✓ 高复杂度 DUST 分数: {scores.mean():.3f}")


def test_mask_low_complexity():
    """掩蔽函数应正确标记低复杂度区域。"""
    from eukbin.features.masking import mask_low_complexity
    # 拼接：高复杂度 + 低复杂度 + 高复杂度
    np.random.seed(42)
    high = ''.join(np.random.choice(list("ACGT"), 300))
    low  = "AAAAAAAAATTTTTTTTT" * 20  # 360 bp 低复杂度
    high2 = ''.join(np.random.choice(list("ACGT"), 300))
    seq = high + low + high2

    masked_seq, mask = mask_low_complexity(seq, dust_threshold=2.0)
    masked_frac = 1 - mask.mean()
    print(f"  ✓ 掩蔽比例: {masked_frac:.2%}（期望约 37%）")
    assert 0.2 < masked_frac < 0.7, f"掩蔽比例异常: {masked_frac:.2%}"
    assert masked_seq.count('N') > 0, "掩蔽序列中应有 N"


def test_masking_stats():
    """统计函数应正确计算掩蔽比例。"""
    from eukbin.features.masking import masking_stats
    mask = np.array([True] * 80 + [False] * 20)
    stats = masking_stats("A" * 100, mask)
    assert stats["masked_fraction"] == 0.2
    assert stats["retained_length"] == 80
    assert stats["usable"] == True
    print(f"  ✓ 掩蔽统计正确")


# ──────────────────────────────────────────────────────────────
# Test: tnf.py
# ──────────────────────────────────────────────────────────────

def test_canonical_kmers_count():
    """规范化 4-mer 应该恰好有 136 个。"""
    from eukbin.features.tnf import CANONICAL_4MERS, N_TNF
    assert N_TNF == 136, f"期望 136 个规范化 4-mer，得到 {N_TNF}"
    assert len(CANONICAL_4MERS) == 136
    print(f"  ✓ 规范化 4-mer 数量: {N_TNF}")


def test_tnf_sum_to_one():
    """归一化 TNF 向量的总和应约等于 1。"""
    from eukbin.features.tnf import compute_tnf
    np.random.seed(42)
    seq = ''.join(np.random.choice(list("ACGT"), 1000))
    tnf = compute_tnf(seq)
    assert tnf is not None
    assert abs(tnf.sum() - 1.0) < 1e-5, f"TNF 总和 = {tnf.sum():.6f}（期望 ≈1.0）"
    assert tnf.shape == (136,)
    print(f"  ✓ TNF 形状: {tnf.shape}，总和: {tnf.sum():.6f}")


def test_tnf_masked_vs_unmasked():
    """掩蔽后的 TNF 与全序列 TNF 应该不同（重复区被排除）。"""
    from eukbin.features.tnf import compute_tnf
    np.random.seed(42)
    high = ''.join(np.random.choice(list("ACGT"), 500))
    low  = "AAAA" * 125  # 500 bp 纯 A
    seq = high + low

    tnf_full = compute_tnf(seq, mask=None)
    mask = np.array([True] * 500 + [False] * 500)
    tnf_masked = compute_tnf(seq, mask=mask)

    assert not np.allclose(tnf_full, tnf_masked), "掩蔽前后 TNF 应该不同"
    print(f"  ✓ 掩蔽 TNF ≠ 全序列 TNF（差值 L2: {np.linalg.norm(tnf_full - tnf_masked):.4f}）")


def test_tnf_matrix():
    """批量 TNF 矩阵应有正确形状。"""
    from eukbin.features.tnf import compute_tnf_matrix
    np.random.seed(42)
    contigs = {
        f"ctg_{i}": ''.join(np.random.choice(list("ACGT"), 2000))
        for i in range(5)
    }
    ids, matrix, stats = compute_tnf_matrix(contigs, min_contig_len=1000)
    assert len(ids) == 5
    assert matrix.shape == (5, 136)
    print(f"  ✓ TNF 矩阵形状: {matrix.shape}")


def test_clr_transform():
    """CLR 变换后每行均值应为 0。"""
    from eukbin.features.tnf import clr_transform
    X = np.random.dirichlet(np.ones(136), size=10).astype(np.float32)
    clr = clr_transform(X)
    row_means = clr.mean(axis=1)
    assert np.allclose(row_means, 0, atol=1e-5), f"CLR 行均值应为 0，得到 {row_means[:3]}"
    print(f"  ✓ CLR 变换行均值: {row_means.mean():.2e}")


# ──────────────────────────────────────────────────────────────
# Test: gc_features.py
# ──────────────────────────────────────────────────────────────

def test_gc_content_pure_gc():
    """纯 GC 序列的 GC 含量应为 1.0。"""
    from eukbin.features.gc_features import gc_content
    seq = "GCGCGCGCGCGC"
    assert gc_content(seq) == 1.0
    print(f"  ✓ 纯 GC 序列 GC 含量: {gc_content(seq):.2f}")


def test_gc_content_pure_at():
    """纯 AT 序列的 GC 含量应为 0.0。"""
    from eukbin.features.gc_features import gc_content
    seq = "ATATATAT"
    assert gc_content(seq) == 0.0
    print(f"  ✓ 纯 AT 序列 GC 含量: {gc_content(seq):.2f}")


def test_gc_features_shape():
    """GC 特征向量形状应为 (9,)。"""
    from eukbin.features.gc_features import compute_gc_features
    np.random.seed(42)
    seq = ''.join(np.random.choice(list("ACGT"), 5000))
    feats = compute_gc_features(seq)
    assert feats.shape == (9,), f"期望 (9,)，得到 {feats.shape}"
    assert not np.any(np.isnan(feats)), "GC 特征不应有 NaN"
    print(f"  ✓ GC 特征形状: {feats.shape}，值范围: [{feats.min():.3f}, {feats.max():.3f}]")


# ──────────────────────────────────────────────────────────────
# Test: coverage.py
# ──────────────────────────────────────────────────────────────

def test_normalize_coverage_clr():
    """CLR 归一化后每行均值应约为 0。"""
    from eukbin.features.coverage import normalize_coverage
    cov = np.array([[1.0, 2.0, 3.0],
                    [10.0, 10.0, 10.0],
                    [0.1, 5.0, 0.5]], dtype=np.float32)
    norm = normalize_coverage(cov, method="clr")
    assert norm.shape == cov.shape
    row_means = norm.mean(axis=1)
    assert np.allclose(row_means, 0, atol=1e-5)
    print(f"  ✓ CLR 覆盖度归一化正确，形状: {norm.shape}")


def test_detect_high_coverage_outliers():
    """高覆盖度检测应找出线粒体候选。"""
    from eukbin.features.coverage import detect_high_coverage_outliers
    ids = [f"ctg_{i}" for i in range(10)]
    # ctg_5 覆盖度异常高（100x vs 其他 1x）
    cov = np.ones((10, 2), dtype=np.float32)
    cov[5] = [100.0, 100.0]
    outliers = detect_high_coverage_outliers(ids, cov, outlier_factor=10.0)
    assert "ctg_5" in outliers, f"ctg_5 应被检测为异常，得到 {outliers}"
    print(f"  ✓ 高覆盖度检测：找到 {len(outliers)} 个异常 contig: {outliers}")


def test_coverage_jgi_file():
    """测试 JGI 格式覆盖度文件读取。"""
    from eukbin.features.coverage import read_jgi_coverage
    content = (
        "contigName\tcontigLen\ttotalAvgDepth\tsample1.bam\tsample1.bam-var\n"
        "ctg_1\t5000\t10.5\t10.5\t2.3\n"
        "ctg_2\t3000\t5.2\t5.2\t1.1\n"
        "ctg_3\t8000\t20.1\t20.1\t4.5\n"
    )
    with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv', delete=False) as f:
        f.write(content)
        tmp_path = f.name

    try:
        ids, cov, var = read_jgi_coverage(tmp_path)
        assert len(ids) == 3
        assert cov.shape == (3, 1)
        assert var is not None and var.shape == (3, 1)
        print(f"  ✓ JGI 覆盖度读取：{len(ids)} contigs，{cov.shape[1]} 样本")
    finally:
        os.unlink(tmp_path)


# ──────────────────────────────────────────────────────────────
# Test: extractor.py（端到端集成测试）
# ──────────────────────────────────────────────────────────────

def _make_test_fasta(n_contigs=5, length=3000, seed=42):
    """生成测试 FASTA 文件。"""
    np.random.seed(seed)
    lines = []
    for i in range(n_contigs):
        seq = ''.join(np.random.choice(list("ACGT"), length))
        lines.append(f">contig_{i+1}\n{seq}\n")
    return ''.join(lines)


def _make_test_coverage(contig_ids, n_samples=2):
    """生成测试 JGI 覆盖度文件。"""
    lines = ["contigName\tcontigLen\ttotalAvgDepth"]
    for i, cid in enumerate(contig_ids):
        cov_vals = "\t".join([f"{(i+1)*2.0}" for _ in range(n_samples)])
        var_vals = "\t".join([f"0.5" for _ in range(n_samples)])
        lines.append(f"{cid}\t3000\t{(i+1)*2.0}\t{cov_vals}\t{var_vals}")

    # 重新构建 header
    header = "contigName\tcontigLen\ttotalAvgDepth"
    for j in range(n_samples):
        header += f"\tsample{j+1}.bam\tsample{j+1}.bam-var"
    lines[0] = header
    return '\n'.join(lines)


def test_end_to_end_extraction():
    """端到端特征提取测试（无 Tiara，无 GFF）。"""
    from eukbin.features.extractor import EukBinExtractor

    contig_ids = [f"contig_{i+1}" for i in range(5)]

    with tempfile.NamedTemporaryFile(mode='w', suffix='.fa',
                                     delete=False) as f:
        f.write(_make_test_fasta(n_contigs=5, length=3000))
        fasta_path = f.name

    with tempfile.NamedTemporaryFile(mode='w', suffix='.tsv',
                                     delete=False) as f:
        f.write(_make_test_coverage(contig_ids, n_samples=2))
        cov_path = f.name

    try:
        extractor = EukBinExtractor(
            min_contig_len=1000,
            use_tiara_filter=False,
        )
        features = extractor.extract(
            fasta_file=fasta_path,
            depth_file=cov_path,
            depth_format="jgi",
        )

        assert features.n_contigs == 5
        assert features.tnf.shape == (5, 136)
        assert features.gc.shape == (5, 9)
        assert features.coverage.shape[0] == 5
        assert features.gene_density is None
        assert not np.any(np.isnan(features.combined_features))

        print(f"  ✓ 端到端提取成功")
        print(f"    contig 数: {features.n_contigs}")
        print(f"    特征维度: {features.feature_dim}")
        print(f"    TNF 形状: {features.tnf.shape}")
        print(f"    覆盖度形状: {features.coverage.shape}")
        print(f"    GC 形状: {features.gc.shape}")
        print(f"    合并特征形状: {features.combined_features.shape}")
    finally:
        os.unlink(fasta_path)
        os.unlink(cov_path)


# ──────────────────────────────────────────────────────────────
# 运行所有测试
# ──────────────────────────────────────────────────────────────

if __name__ == "__main__":
    import traceback

    tests = [
        # masking
        test_dust_low_complexity,
        test_dust_high_complexity,
        test_mask_low_complexity,
        test_masking_stats,
        # tnf
        test_canonical_kmers_count,
        test_tnf_sum_to_one,
        test_tnf_masked_vs_unmasked,
        test_tnf_matrix,
        test_clr_transform,
        # gc
        test_gc_content_pure_gc,
        test_gc_content_pure_at,
        test_gc_features_shape,
        # coverage
        test_normalize_coverage_clr,
        test_detect_high_coverage_outliers,
        test_coverage_jgi_file,
        # end-to-end
        test_end_to_end_extraction,
    ]

    passed = 0
    failed = 0
    print("\n" + "=" * 60)
    print("EukBin 特征提取模块测试")
    print("=" * 60)

    for test_fn in tests:
        name = test_fn.__name__
        print(f"\n▶ {name}")
        try:
            test_fn()
            passed += 1
        except Exception as e:
            print(f"  ✗ 失败: {e}")
            traceback.print_exc()
            failed += 1

    print("\n" + "=" * 60)
    print(f"结果：{passed} 通过，{failed} 失败")
    print("=" * 60)
    sys.exit(0 if failed == 0 else 1)
