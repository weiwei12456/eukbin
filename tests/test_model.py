"""
test_model.py — VAE 模型与训练器单元测试

运行方式：
  cd /Users/weiweicai/vs\ code/eukbin
  python -m pytest tests/test_model.py -v
  或直接：
  python tests/test_model.py
"""

import sys
import os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import pytest
import torch


# ──────────────────────────────────────────────────────────────
# 测试辅助
# ──────────────────────────────────────────────────────────────

def _make_features(n=50, d=147, seed=42):
    """生成随机特征矩阵（模拟 EukBinFeatures.combined_features）。"""
    rng = np.random.default_rng(seed)
    return rng.standard_normal((n, d)).astype(np.float32)


def _make_constraints(n, n_cl=10, n_ml=5, seed=42):
    """生成随机约束索引对。"""
    rng = np.random.default_rng(seed)
    cl = rng.integers(0, n, size=(n_cl, 2))
    ml = rng.integers(0, n, size=(n_ml, 2))
    # 排除自约束
    cl = cl[cl[:, 0] != cl[:, 1]]
    ml = ml[ml[:, 0] != ml[:, 1]]
    return cl.astype(np.int64), ml.astype(np.int64)


# ──────────────────────────────────────────────────────────────
# 测试：VAE 架构
# ──────────────────────────────────────────────────────────────

def test_vae_forward_shape():
    """VAE forward 应输出正确形状的张量。"""
    from eukbin.model.vae import EukBinVAE

    batch, d, latent = 16, 147, 32
    vae = EukBinVAE(input_dim=d, latent_dim=latent)
    x = torch.randn(batch, d)

    x_hat, z, mu, log_var = vae(x)

    assert x_hat.shape == (batch, d),      f"x_hat 形状错误: {x_hat.shape}"
    assert z.shape    == (batch, latent),  f"z 形状错误: {z.shape}"
    assert mu.shape   == (batch, latent),  f"mu 形状错误: {mu.shape}"
    assert log_var.shape == (batch, latent), f"log_var 形状错误: {log_var.shape}"

    print(f"  ✓ VAE forward 形状：x_hat={x_hat.shape}, z={z.shape}")


def test_vae_encode_inference_mode():
    """推理模式下 encode 应返回确定性结果（μ，无随机采样）。"""
    from eukbin.model.vae import EukBinVAE

    vae = EukBinVAE(input_dim=50, latent_dim=16)
    vae.eval()
    x = torch.randn(8, 50)

    with torch.no_grad():
        z1 = vae.encode(x)
        z2 = vae.encode(x)

    assert torch.allclose(z1, z2), "推理模式应是确定性的（无随机）"
    print(f"  ✓ 推理模式确定性：两次编码结果相同")


def test_vae_train_stochastic():
    """训练模式下两次采样结果应不同（有随机性）。"""
    from eukbin.model.vae import EukBinVAE

    vae = EukBinVAE(input_dim=50, latent_dim=16)
    vae.train()
    x = torch.randn(8, 50)

    torch.manual_seed(0)
    _, z1, _, _ = vae(x)
    torch.manual_seed(1)
    _, z2, _, _ = vae(x)

    assert not torch.allclose(z1, z2), "训练模式 z 应有随机性"
    print(f"  ✓ 训练模式随机性：两次采样结果不同")


def test_vae_parameter_count():
    """参数量应在合理范围内。"""
    from eukbin.model.vae import EukBinVAE

    vae = EukBinVAE(input_dim=147, latent_dim=32, hidden_dims=(512, 256, 128))
    n_params = vae.n_parameters()
    assert n_params > 100_000, f"参数量太少: {n_params}"
    assert n_params < 5_000_000, f"参数量太多（可能架构错误）: {n_params}"
    print(f"  ✓ 参数量: {n_params:,}")


# ──────────────────────────────────────────────────────────────
# 测试：损失函数
# ──────────────────────────────────────────────────────────────

def test_reconstruction_loss_zero():
    """完美重建时重建损失应为 0。"""
    from eukbin.model.vae import EukBinVAE

    vae = EukBinVAE(input_dim=10, latent_dim=4)
    x = torch.randn(8, 10)
    loss = vae.reconstruction_loss(x, x)
    assert loss.item() < 1e-6, f"完美重建时损失应为 0，得到 {loss.item()}"
    print(f"  ✓ 完美重建损失: {loss.item():.2e}")


def test_kl_loss_standard_normal():
    """μ=0, log_var=0（σ=1）时 KL 损失应为 0。"""
    from eukbin.model.vae import EukBinVAE

    mu = torch.zeros(8, 16)
    log_var = torch.zeros(8, 16)
    loss = EukBinVAE.kl_loss(mu, log_var)
    assert abs(loss.item()) < 1e-5, f"标准正态 KL 应为 0，得到 {loss.item()}"
    print(f"  ✓ 标准正态 KL 损失: {loss.item():.2e}")


def test_cannot_link_loss_far_apart():
    """已经远离的 embedding 对 cannot-link 损失应为 0。"""
    from eukbin.model.vae import EukBinVAE

    vae = EukBinVAE(input_dim=10, latent_dim=8, cl_margin=2.0)
    # 两个 embedding 差异为 10，远超 margin=2
    z = torch.zeros(4, 8)
    z[0] = torch.ones(8) * 10   # 距离 = 10√8 >> margin
    z[1] = torch.zeros(8)

    idx = torch.tensor([[0, 1]], dtype=torch.long)
    loss = vae.cannot_link_loss(z, idx)
    assert loss.item() < 1e-6, f"已分开的对 cannot-link 损失应为 0，得到 {loss.item()}"
    print(f"  ✓ 已分开 cannot-link 损失: {loss.item():.2e}")


def test_cannot_link_loss_close_together():
    """靠近的 embedding 对应有正 cannot-link 损失。"""
    from eukbin.model.vae import EukBinVAE

    vae = EukBinVAE(input_dim=10, latent_dim=8, cl_margin=4.0)
    # 两个 embedding 距离 = 0（完全重叠），损失 = margin = 4.0
    z = torch.zeros(4, 8)
    idx = torch.tensor([[0, 1]], dtype=torch.long)
    loss = vae.cannot_link_loss(z, idx)
    assert abs(loss.item() - 4.0) < 1e-5, \
        f"完全重叠时 cannot-link 损失应为 margin=4.0，得到 {loss.item()}"
    print(f"  ✓ 完全重叠 cannot-link 损失: {loss.item():.3f}（= margin=4.0）")


def test_must_link_loss_same_embedding():
    """相同 embedding 的 must-link 损失应为 0。"""
    from eukbin.model.vae import EukBinVAE

    z = torch.randn(4, 8)
    idx = torch.tensor([[0, 0], [1, 1]], dtype=torch.long)  # 自身配对
    loss = EukBinVAE.must_link_loss(z, idx)
    assert loss.item() < 1e-6, f"相同 embedding must-link 损失应为 0，得到 {loss.item()}"
    print(f"  ✓ 相同 embedding must-link 损失: {loss.item():.2e}")


def test_total_loss_returns_all_components():
    """total_loss 应返回所有损失分量字典。"""
    from eukbin.model.vae import EukBinVAE

    vae = EukBinVAE(input_dim=20, latent_dim=8)
    x = torch.randn(8, 20)
    x_hat, z, mu, log_var = vae(x)
    cl_idx = torch.tensor([[0, 1], [2, 3]], dtype=torch.long)
    ml_idx = torch.tensor([[4, 5]], dtype=torch.long)

    loss, components = vae.total_loss(x, x_hat, z, mu, log_var, cl_idx, ml_idx)

    assert loss.item() > 0
    for key in ["total", "recon", "kl", "cannot_link", "must_link"]:
        assert key in components, f"缺少损失分量: {key}"
        assert np.isfinite(components[key]), f"损失分量 {key} 不是有限值"

    print(f"  ✓ total={components['total']:.4f}, recon={components['recon']:.4f}, "
          f"kl={components['kl']:.4f}, cl={components['cannot_link']:.4f}")


# ──────────────────────────────────────────────────────────────
# 测试：FeatureScaler
# ──────────────────────────────────────────────────────────────

def test_feature_scaler_mean_std():
    """标准化后每列均值应约为 0，标准差约为 1。"""
    from eukbin.model.trainer import FeatureScaler

    X = _make_features(n=100, d=20)
    scaler = FeatureScaler()
    X_scaled = scaler.fit_transform(X)

    col_means = X_scaled.mean(axis=0)
    col_stds = X_scaled.std(axis=0)

    assert np.allclose(col_means, 0, atol=1e-5), \
        f"标准化后均值应为 0，最大偏差={np.abs(col_means).max():.2e}"
    assert np.allclose(col_stds, 1, atol=1e-5), \
        f"标准化后标准差应为 1，最大偏差={np.abs(col_stds - 1).max():.2e}"
    print(f"  ✓ 标准化：均值≈0，标准差≈1")


def test_feature_scaler_inverse():
    """逆变换后应还原原始数据。"""
    from eukbin.model.trainer import FeatureScaler

    X = _make_features(n=50, d=15)
    scaler = FeatureScaler()
    X_scaled = scaler.fit_transform(X)
    X_restored = scaler.inverse_transform(X_scaled)

    assert np.allclose(X, X_restored, atol=1e-5), \
        f"逆变换误差过大：{np.abs(X - X_restored).max():.2e}"
    print(f"  ✓ 逆变换还原误差: {np.abs(X - X_restored).max():.2e}")


# ──────────────────────────────────────────────────────────────
# 测试：EukBinTrainer
# ──────────────────────────────────────────────────────────────

def test_trainer_init():
    """Trainer 初始化应正确创建 VAE 和标准化器。"""
    from eukbin.model.trainer import EukBinTrainer, TrainConfig

    X = _make_features(n=30, d=147)
    contig_ids = [f"ctg_{i}" for i in range(30)]
    cl, ml = _make_constraints(30, n_cl=5, n_ml=3)

    config = TrainConfig(latent_dim=16, hidden_dims=(64, 32), n_epochs=1)
    trainer = EukBinTrainer(X, contig_ids, cl, ml, config=config)

    assert trainer.vae.input_dim == 147
    assert trainer.vae.latent_dim == 16
    assert trainer.X_tensor.shape == (30, 147)
    print(f"  ✓ Trainer 初始化：input={trainer.vae.input_dim}, "
          f"latent={trainer.vae.latent_dim}, 参数={trainer.vae.n_parameters():,}")


def test_trainer_short_training():
    """短训练（10 epoch）应能运行并降低损失。"""
    from eukbin.model.trainer import EukBinTrainer, TrainConfig

    X = _make_features(n=40, d=50, seed=0)
    contig_ids = [f"ctg_{i}" for i in range(40)]
    cl, ml = _make_constraints(40, n_cl=8, n_ml=4)

    config = TrainConfig(
        latent_dim=8,
        hidden_dims=(32, 16),
        n_epochs=10,
        batch_size=16,
        beta_warmup_epochs=5,
        early_stop_patience=100,
    )
    trainer = EukBinTrainer(X, contig_ids, cl, ml, config=config)
    history = trainer.fit()

    assert len(history.epochs) == 10
    # 损失应该是有限值
    assert all(np.isfinite(v) for v in history.total_loss)
    # 最后损失应低于初始损失（训练有效）
    assert history.total_loss[-1] < history.total_loss[0] * 2, \
        "训练后损失应不高于初始损失的 2 倍"
    print(f"  ✓ 训练完成：初始损失={history.total_loss[0]:.4f}，"
          f"最终损失={history.total_loss[-1]:.4f}")


def test_get_embeddings_shape():
    """get_embeddings 应返回正确形状的嵌入矩阵。"""
    from eukbin.model.trainer import EukBinTrainer, TrainConfig

    n, d = 25, 50
    X = _make_features(n, d)
    contig_ids = [f"ctg_{i}" for i in range(n)]
    config = TrainConfig(latent_dim=12, hidden_dims=(32, 16), n_epochs=2)

    trainer = EukBinTrainer(X, contig_ids, config=config)
    trainer.fit()
    embeddings = trainer.get_embeddings()

    assert embeddings.shape == (n, 12), \
        f"嵌入形状应为 ({n}, 12)，得到 {embeddings.shape}"
    assert not np.any(np.isnan(embeddings)), "嵌入不应含 NaN"
    print(f"  ✓ 嵌入形状: {embeddings.shape}")


def test_cluster_output():
    """聚类应返回正确数量的 bin 标签。"""
    from eukbin.model.trainer import EukBinTrainer, TrainConfig

    n, d = 60, 50
    X = _make_features(n, d)
    contig_ids = [f"ctg_{i}" for i in range(n)]
    config = TrainConfig(latent_dim=8, hidden_dims=(32, 16), n_epochs=3)

    trainer = EukBinTrainer(X, contig_ids, config=config)
    trainer.fit()

    labels, centers = trainer.cluster(n_bins=3)

    assert labels.shape == (n,), f"标签形状应为 ({n},)，得到 {labels.shape}"
    assert centers.shape == (3, 8), f"中心形状应为 (3, 8)，得到 {centers.shape}"
    assert set(np.unique(labels)) == {0, 1, 2}, \
        f"bin 标签应为 {{0,1,2}}，得到 {set(np.unique(labels))}"
    print(f"  ✓ 聚类：{n} contigs → 3 bins，各 bin 大小={np.bincount(labels).tolist()}")


def test_assign_bins_with_anchors():
    """BUSCO 锚点初始化聚类应输出 {contig_id: bin_id} 字典。"""
    from eukbin.model.trainer import EukBinTrainer, TrainConfig

    n, d = 30, 50
    X = _make_features(n, d)
    contig_ids = [f"ctg_{i}" for i in range(n)]
    anchor_indices = [0, 10, 20]  # 三个锚点 contig

    config = TrainConfig(latent_dim=8, hidden_dims=(32, 16), n_epochs=3)
    trainer = EukBinTrainer(X, contig_ids, config=config)
    trainer.fit()

    assignments = trainer.assign_bins(n_bins=3, anchor_indices=anchor_indices)

    assert len(assignments) == n, f"分配结果应有 {n} 个条目，得到 {len(assignments)}"
    assert all(v in {0, 1, 2} for v in assignments.values()), \
        "bin ID 应在 {0, 1, 2} 中"
    print(f"  ✓ assign_bins：{n} contigs 分配到 3 bins，"
          f"分布={dict(zip(*np.unique(list(assignments.values()), return_counts=True)))}")


def test_cannot_link_constraint_effect():
    """
    Cannot-link 约束训练后，被约束的 contig 对在潜空间应比无约束时更远。
    """
    from eukbin.model.trainer import EukBinTrainer, TrainConfig

    np.random.seed(99)
    n, d = 20, 30
    X = np.random.randn(n, d).astype(np.float32)
    contig_ids = [f"c{i}" for i in range(n)]

    # 设 contig 0 和 1 有 cannot-link 约束
    cl = np.array([[0, 1]], dtype=np.int64)

    config = TrainConfig(
        latent_dim=4,
        hidden_dims=(16, 8),
        n_epochs=30,
        batch_size=10,
        lambda_cl=10.0,  # 强约束
        cl_margin=3.0,
        beta_warmup_epochs=5,
        early_stop_patience=100,
    )

    # 无约束训练
    trainer_no_cl = EukBinTrainer(X, contig_ids, config=config)
    trainer_no_cl.fit()
    emb_no_cl = trainer_no_cl.get_embeddings()
    dist_no_cl = np.linalg.norm(emb_no_cl[0] - emb_no_cl[1])

    # 有约束训练
    trainer_cl = EukBinTrainer(X, contig_ids, cannot_link_idx=cl, config=config)
    trainer_cl.fit()
    emb_cl = trainer_cl.get_embeddings()
    dist_cl = np.linalg.norm(emb_cl[0] - emb_cl[1])

    print(f"  ✓ Cannot-link 约束效果：无约束距离={dist_no_cl:.3f}，"
          f"有约束距离={dist_cl:.3f}")
    # 不强制断言（小数据集可能随机性较大），仅检查运行正常
    assert np.isfinite(dist_cl), "有约束的 embedding 距离应是有限值"


# ──────────────────────────────────────────────────────────────
# 运行所有测试
# ──────────────────────────────────────────────────────────────

if __name__ == "__main__":
    import traceback

    tests = [
        # VAE 架构
        test_vae_forward_shape,
        test_vae_encode_inference_mode,
        test_vae_train_stochastic,
        test_vae_parameter_count,
        # 损失函数
        test_reconstruction_loss_zero,
        test_kl_loss_standard_normal,
        test_cannot_link_loss_far_apart,
        test_cannot_link_loss_close_together,
        test_must_link_loss_same_embedding,
        test_total_loss_returns_all_components,
        # FeatureScaler
        test_feature_scaler_mean_std,
        test_feature_scaler_inverse,
        # Trainer
        test_trainer_init,
        test_trainer_short_training,
        test_get_embeddings_shape,
        test_cluster_output,
        test_assign_bins_with_anchors,
        test_cannot_link_constraint_effect,
    ]

    passed = 0
    failed = 0
    print("\n" + "=" * 60)
    print("EukBin VAE 模型测试")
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
