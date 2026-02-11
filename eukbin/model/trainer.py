"""
trainer.py — EukBin VAE 训练循环与 BUSCO 引导聚类

训练流程：
  1. 数据预处理（特征标准化）
  2. VAE 训练（含 BUSCO 约束损失）
  3. 提取潜变量空间嵌入
  4. BUSCO 锚点初始化 → K-Means 聚类
  5. 后处理（重新分配边界 contig）

使用示例：
  trainer = EukBinTrainer(vae, features, constraints)
  trainer.fit(n_epochs=100, n_bins=5)
  bins = trainer.assign_bins()
"""

import numpy as np
import logging
import time
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import torch
import torch.nn as nn
from torch.utils.data import DataLoader, TensorDataset

from .vae import EukBinVAE

logger = logging.getLogger(__name__)


# ──────────────────────────────────────────────────────────────
# 训练配置
# ──────────────────────────────────────────────────────────────

@dataclass
class TrainConfig:
    """VAE 训练超参数配置。"""
    # 模型架构
    latent_dim: int = 32
    hidden_dims: Tuple[int, ...] = (512, 256, 128)
    dropout: float = 0.1

    # 损失权重
    beta: float = 1.0         # KL 权重（β-VAE）
    lambda_cl: float = 2.0    # Cannot-link 损失权重
    lambda_ml: float = 0.5    # Must-link 损失权重
    cl_margin: float = 4.0    # Cannot-link 排斥间距

    # 训练过程
    n_epochs: int = 300
    batch_size: int = 256
    learning_rate: float = 1e-3
    weight_decay: float = 1e-4
    lr_patience: int = 20      # ReduceLROnPlateau patience
    early_stop_patience: int = 50

    # β 预热（逐渐增大 KL 权重，避免 posterior collapse）
    beta_warmup_epochs: int = 50

    # 随机种子
    seed: int = 42

    # 设备
    device: str = "auto"       # "auto" / "cpu" / "cuda" / "mps"


@dataclass
class TrainHistory:
    """训练历史记录。"""
    epochs: List[int] = field(default_factory=list)
    total_loss: List[float] = field(default_factory=list)
    recon_loss: List[float] = field(default_factory=list)
    kl_loss: List[float] = field(default_factory=list)
    cl_loss: List[float] = field(default_factory=list)
    ml_loss: List[float] = field(default_factory=list)
    lr: List[float] = field(default_factory=list)

    def append(self, epoch: int, losses: dict, lr: float):
        self.epochs.append(epoch)
        self.total_loss.append(losses["total"])
        self.recon_loss.append(losses["recon"])
        self.kl_loss.append(losses["kl"])
        self.cl_loss.append(losses["cannot_link"])
        self.ml_loss.append(losses["must_link"])
        self.lr.append(lr)

    def last_n_avg(self, n: int = 5) -> float:
        if not self.total_loss:
            return float("inf")
        return np.mean(self.total_loss[-n:])


# ──────────────────────────────────────────────────────────────
# 数据预处理
# ──────────────────────────────────────────────────────────────

class FeatureScaler:
    """
    特征标准化（Z-score per column）。
    训练时 fit，推理时 transform。
    """

    def __init__(self):
        self.mean_: Optional[np.ndarray] = None
        self.std_: Optional[np.ndarray] = None

    def fit_transform(self, X: np.ndarray) -> np.ndarray:
        self.mean_ = X.mean(axis=0)
        self.std_ = X.std(axis=0)
        self.std_[self.std_ < 1e-8] = 1.0  # 避免除零
        return ((X - self.mean_) / self.std_).astype(np.float32)

    def transform(self, X: np.ndarray) -> np.ndarray:
        assert self.mean_ is not None, "需要先调用 fit_transform"
        return ((X - self.mean_) / self.std_).astype(np.float32)

    def inverse_transform(self, X: np.ndarray) -> np.ndarray:
        assert self.mean_ is not None
        return (X * self.std_ + self.mean_).astype(np.float32)


# ──────────────────────────────────────────────────────────────
# 训练器
# ──────────────────────────────────────────────────────────────

class EukBinTrainer:
    """
    EukBin VAE 训练器。

    负责：
      1. 自动创建 EukBinVAE 模型
      2. 数据标准化
      3. 训练循环（含 β 预热和早停）
      4. 提取潜变量嵌入
      5. BUSCO 锚点初始化的 K-Means 聚类

    Args:
        features:          shape=(N, D) 的合并特征矩阵（来自 EukBinFeatures）
        contig_ids:        长度 N 的 contig ID 列表
        cannot_link_idx:   shape=(M, 2) cannot-link 行索引对（来自 BUSCO）
        must_link_idx:     shape=(K, 2) must-link 行索引对（可选）
        anchor_contig_idx: 锚点 contig 的行索引列表（用于初始化聚类中心）
        config:            TrainConfig 对象
    """

    def __init__(
        self,
        features: np.ndarray,
        contig_ids: List[str],
        cannot_link_idx: Optional[np.ndarray] = None,
        must_link_idx: Optional[np.ndarray] = None,
        anchor_contig_idx: Optional[List[int]] = None,
        config: Optional[TrainConfig] = None,
    ):
        self.config = config or TrainConfig()
        self.contig_ids = contig_ids
        self.anchor_contig_idx = anchor_contig_idx or []

        # 设备选择
        self.device = self._select_device(self.config.device)
        logger.info(f"使用设备: {self.device}")

        # 设置随机种子
        torch.manual_seed(self.config.seed)
        np.random.seed(self.config.seed)

        # 特征标准化
        self.scaler = FeatureScaler()
        X_scaled = self.scaler.fit_transform(features)
        self.X_tensor = torch.from_numpy(X_scaled).to(self.device)

        # 约束索引 → Tensor
        self.cannot_link_idx = self._to_idx_tensor(cannot_link_idx)
        self.must_link_idx = self._to_idx_tensor(must_link_idx)

        # 创建 VAE
        input_dim = features.shape[1]
        cfg = self.config
        self.vae = EukBinVAE(
            input_dim=input_dim,
            latent_dim=cfg.latent_dim,
            hidden_dims=cfg.hidden_dims,
            dropout=cfg.dropout,
            beta=cfg.beta,
            lambda_cl=cfg.lambda_cl,
            lambda_ml=cfg.lambda_ml,
            cl_margin=cfg.cl_margin,
        ).to(self.device)

        logger.info(
            f"EukBinVAE 初始化：input_dim={input_dim}, "
            f"latent_dim={cfg.latent_dim}, "
            f"参数量={self.vae.n_parameters():,}"
        )

        self.history = TrainHistory()
        self._embeddings: Optional[np.ndarray] = None  # 训练后的潜变量嵌入

    # ── 训练 ──────────────────────────────────────────────────

    def fit(self) -> TrainHistory:
        """
        运行完整训练循环。

        Returns:
            TrainHistory 对象
        """
        cfg = self.config
        optimizer = torch.optim.Adam(
            self.vae.parameters(),
            lr=cfg.learning_rate,
            weight_decay=cfg.weight_decay,
        )
        scheduler = torch.optim.lr_scheduler.ReduceLROnPlateau(
            optimizer, mode='min', factor=0.5,
            patience=cfg.lr_patience, min_lr=1e-5,
        )

        # 构建 DataLoader
        dataset = TensorDataset(
            self.X_tensor,
            torch.arange(len(self.X_tensor), device=self.device),
        )
        loader = DataLoader(
            dataset,
            batch_size=cfg.batch_size,
            shuffle=True,
            drop_last=(len(dataset) > cfg.batch_size),
        )

        best_loss = float("inf")
        no_improve = 0
        t0 = time.time()

        for epoch in range(1, cfg.n_epochs + 1):
            # β 预热：前 beta_warmup_epochs 个 epoch 线性增加 β
            if cfg.beta_warmup_epochs > 0:
                beta_scale = min(1.0, epoch / cfg.beta_warmup_epochs)
                self.vae.beta = cfg.beta * beta_scale
            else:
                self.vae.beta = cfg.beta

            epoch_losses = self._train_epoch(loader, optimizer)

            scheduler.step(epoch_losses["total"])
            current_lr = optimizer.param_groups[0]['lr']
            self.history.append(epoch, epoch_losses, current_lr)

            # 早停检查
            if epoch_losses["total"] < best_loss - 1e-4:
                best_loss = epoch_losses["total"]
                no_improve = 0
            else:
                no_improve += 1

            # 日志（每 10 epoch 打印一次）
            if epoch % 10 == 0 or epoch == 1:
                elapsed = time.time() - t0
                logger.info(
                    f"Epoch {epoch:4d}/{cfg.n_epochs}  "
                    f"loss={epoch_losses['total']:.4f}  "
                    f"recon={epoch_losses['recon']:.4f}  "
                    f"kl={epoch_losses['kl']:.4f}  "
                    f"cl={epoch_losses['cannot_link']:.4f}  "
                    f"lr={current_lr:.2e}  "
                    f"[{elapsed:.0f}s]"
                )

            if no_improve >= cfg.early_stop_patience:
                logger.info(
                    f"早停触发：连续 {cfg.early_stop_patience} epoch 无改善，"
                    f"在 epoch {epoch} 停止"
                )
                break

        total_time = time.time() - t0
        logger.info(f"训练完成：{len(self.history.epochs)} epochs，耗时 {total_time:.1f}s")

        # 训练结束后提取嵌入
        self._embeddings = self.get_embeddings()
        return self.history

    def _train_epoch(
        self,
        loader: DataLoader,
        optimizer: torch.optim.Optimizer,
    ) -> dict:
        """运行一个 epoch，返回平均损失字典。"""
        self.vae.train()
        sum_losses: Dict[str, float] = {
            "total": 0, "recon": 0, "kl": 0,
            "cannot_link": 0, "must_link": 0,
        }
        n_batches = 0

        for x_batch, idx_batch in loader:
            optimizer.zero_grad()

            x_hat, z, mu, log_var = self.vae(x_batch)

            # 从全局约束中筛选本 batch 内有效的约束对
            cl_idx = self._filter_constraints(
                self.cannot_link_idx, idx_batch
            )
            ml_idx = self._filter_constraints(
                self.must_link_idx, idx_batch
            )

            loss, losses = self.vae.total_loss(
                x_batch, x_hat, z, mu, log_var,
                cannot_link_idx=cl_idx,
                must_link_idx=ml_idx,
            )

            loss.backward()
            # 梯度裁剪防止爆炸
            nn.utils.clip_grad_norm_(self.vae.parameters(), max_norm=5.0)
            optimizer.step()

            for k in sum_losses:
                sum_losses[k] += losses[k]
            n_batches += 1

        return {k: v / n_batches for k, v in sum_losses.items()}

    def _filter_constraints(
        self,
        global_idx: Optional[torch.Tensor],
        batch_idx: torch.Tensor,
    ) -> Optional[torch.Tensor]:
        """
        将全局约束索引映射到当前 batch 的本地索引。

        只保留两个端点都在当前 batch 中的约束对，
        并将全局行索引转换为 batch 内的局部索引。
        """
        if global_idx is None or global_idx.shape[0] == 0:
            return None

        # batch_idx: batch 中每个样本的全局行索引
        # 构建 全局索引 → batch 内局部索引 的映射
        batch_set = {idx.item(): local for local, idx in enumerate(batch_idx)}

        local_pairs = []
        for pair in global_idx:
            a, b = pair[0].item(), pair[1].item()
            if a in batch_set and b in batch_set:
                local_pairs.append([batch_set[a], batch_set[b]])

        if not local_pairs:
            return None

        return torch.tensor(local_pairs, dtype=torch.long, device=self.device)

    # ── 推理与聚类 ────────────────────────────────────────────

    @torch.no_grad()
    def get_embeddings(self) -> np.ndarray:
        """
        提取所有 contig 的潜变量嵌入（推理模式，返回 μ）。

        Returns:
            embeddings: shape=(N, latent_dim)
        """
        self.vae.eval()
        embeddings = []
        batch_size = 512

        for start in range(0, len(self.X_tensor), batch_size):
            x_batch = self.X_tensor[start: start + batch_size]
            mu = self.vae.encode(x_batch)
            embeddings.append(mu.cpu().numpy())

        return np.vstack(embeddings)

    def cluster(
        self,
        n_bins: int,
        anchor_indices: Optional[List[int]] = None,
        n_init: int = 10,
    ) -> Tuple[np.ndarray, np.ndarray]:
        """
        在潜变量空间做 K-Means 聚类，支持 BUSCO 锚点初始化。

        Args:
            n_bins:         目标 bin 数
            anchor_indices: 锚点 contig 的行索引（用作初始聚类中心）
            n_init:         K-Means 随机初始化次数

        Returns:
            labels:   shape=(N,) 每个 contig 的 bin 编号（0-based）
            centers:  shape=(n_bins, latent_dim) 聚类中心
        """
        from sklearn.cluster import KMeans, MiniBatchKMeans

        if self._embeddings is None:
            self._embeddings = self.get_embeddings()

        Z = self._embeddings

        # BUSCO 锚点初始化：用锚点 contig 的嵌入作为初始中心
        init_centers = None
        if anchor_indices and len(anchor_indices) >= n_bins:
            # 从锚点中选 top-n_bins 个（按 anchor_score 已排序）
            selected = anchor_indices[:n_bins]
            init_centers = Z[selected]
            logger.info(f"K-Means 使用 {len(selected)} 个 BUSCO 锚点初始化")
        elif anchor_indices and len(anchor_indices) > 0:
            # 锚点数少于 n_bins：用锚点 + k-means++ 补充
            init_centers = self._mixed_init(Z, anchor_indices, n_bins)
            logger.info(
                f"K-Means 混合初始化：{len(anchor_indices)} 个 BUSCO 锚点 + "
                f"{n_bins - len(anchor_indices)} 个 k-means++ 补充"
            )

        use_mini = Z.shape[0] > 50000
        kmeans_cls = MiniBatchKMeans if use_mini else KMeans
        base_kwargs = {"random_state": self.config.seed}
        if use_mini:
            base_kwargs["batch_size"] = 1024

        if init_centers is not None:
            kmeans = kmeans_cls(
                n_clusters=n_bins,
                init=init_centers,
                n_init=1,
                **base_kwargs,
            )
        else:
            kmeans = kmeans_cls(
                n_clusters=n_bins,
                init='k-means++',
                n_init=n_init,
                **base_kwargs,
            )

        labels = kmeans.fit_predict(Z)
        centers = kmeans.cluster_centers_

        # 统计各 bin 大小
        bin_sizes = np.bincount(labels, minlength=n_bins)
        logger.info(
            f"K-Means 聚类完成：{n_bins} bins，"
            f"大小={bin_sizes.tolist()}"
        )

        return labels, centers

    @staticmethod
    def _mixed_init(
        Z: np.ndarray,
        anchor_indices: List[int],
        n_clusters: int,
    ) -> np.ndarray:
        """
        K-Means 混合初始化：
          已有锚点作为前 k 个中心，
          用 k-means++ 策略补充剩余中心。
        """
        from sklearn.utils import check_random_state

        rng = check_random_state(42)
        centers = list(Z[anchor_indices])

        # k-means++ 补充
        n_extra = n_clusters - len(centers)
        all_indices = set(range(len(Z)))
        used = set(anchor_indices)
        candidates = list(all_indices - used)

        for _ in range(n_extra):
            if not candidates:
                break
            # 计算到已有中心的最小距离
            c = np.array(centers)
            dists = np.array([
                min(np.sum((Z[j] - ci) ** 2) for ci in c)
                for j in candidates
            ])
            probs = dists / dists.sum()
            chosen = rng.choice(candidates, p=probs)
            centers.append(Z[chosen])
            candidates.remove(chosen)

        return np.array(centers)

    # ── 结果导出 ──────────────────────────────────────────────

    def assign_bins(
        self,
        n_bins: int,
        anchor_indices: Optional[List[int]] = None,
    ) -> Dict[str, int]:
        """
        完整流程：聚类 → 返回 {contig_id: bin_id} 字典。

        Args:
            n_bins:         目标 bin 数
            anchor_indices: BUSCO 锚点行索引

        Returns:
            assignments: {contig_id: bin_id}
        """
        labels, _ = self.cluster(n_bins, anchor_indices)
        return {cid: int(labels[i]) for i, cid in enumerate(self.contig_ids)}

    # ── 工具方法 ──────────────────────────────────────────────

    @staticmethod
    def _select_device(device_str: str) -> torch.device:
        """自动选择可用设备。"""
        if device_str == "auto":
            if torch.cuda.is_available():
                return torch.device("cuda")
            if hasattr(torch.backends, "mps") and torch.backends.mps.is_available():
                return torch.device("mps")
            return torch.device("cpu")
        return torch.device(device_str)

    def _to_idx_tensor(
        self, idx: Optional[np.ndarray]
    ) -> Optional[torch.Tensor]:
        """将 numpy 约束矩阵转为 device 上的 LongTensor。"""
        if idx is None or idx.shape[0] == 0:
            return None
        return torch.from_numpy(idx).long().to(self.device)

    def save_embeddings(self, path: str):
        """将潜变量嵌入保存为 .npz 文件。"""
        if self._embeddings is None:
            self._embeddings = self.get_embeddings()
        np.savez_compressed(
            path,
            embeddings=self._embeddings,
            contig_ids=np.array(self.contig_ids, dtype=str),
        )
        logger.info(f"嵌入已保存到 {path}.npz")

    def save_model(self, path: str):
        """保存模型权重。"""
        torch.save({
            "state_dict": self.vae.state_dict(),
            "config": self.config,
            "scaler_mean": self.scaler.mean_,
            "scaler_std": self.scaler.std_,
        }, path)
        logger.info(f"模型已保存到 {path}")
