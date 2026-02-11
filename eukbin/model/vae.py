"""
vae.py — EukBin 约束变分自编码器（Constrained VAE）

架构概览：
  输入 x: (batch, D)   D = 136(TNF) + S(coverage) + 9(GC) [+ 5(gene density)]

  编码器：
    Linear(D, 512) → BN → ReLU
    Linear(512, 256) → BN → ReLU
    Linear(256, 128) → BN → ReLU
    → μ(128, latent_dim),  log σ²(128, latent_dim)

  重参数化采样：z = μ + ε * σ,  ε ~ N(0, I)

  解码器（镜像）：
    Linear(latent_dim, 128) → BN → ReLU
    Linear(128, 256) → BN → ReLU
    Linear(256, 512) → BN → ReLU
    Linear(512, D)

约束损失（BUSCO 引导）：
  L_cannot_link = Σ max(0, margin - ||z_i - z_j||)  ← 不同物种排斥
  L_must_link   = Σ ||z_i - z_j||²                  ← 同物种吸引

总损失：
  L = L_recon + β·L_KL + λ_cl·L_cannot + λ_ml·L_must
"""

import torch
import torch.nn as nn
import torch.nn.functional as F
from typing import Optional, Tuple


# ──────────────────────────────────────────────────────────────
# 构建块
# ──────────────────────────────────────────────────────────────

def _mlp_block(in_dim: int, out_dim: int, dropout: float = 0.1) -> nn.Sequential:
    """Linear → BatchNorm1d → ReLU → Dropout 标准块。"""
    return nn.Sequential(
        nn.Linear(in_dim, out_dim),
        nn.BatchNorm1d(out_dim),
        nn.ReLU(inplace=True),
        nn.Dropout(p=dropout),
    )


# ──────────────────────────────────────────────────────────────
# 编码器
# ──────────────────────────────────────────────────────────────

class EukBinEncoder(nn.Module):
    """
    VAE 编码器：输入特征 → (μ, log σ²)。

    隐藏层尺寸 512 → 256 → 128，然后分叉输出 μ 和 log_var。
    """

    def __init__(
        self,
        input_dim: int,
        latent_dim: int = 32,
        hidden_dims: Tuple[int, ...] = (512, 256, 128),
        dropout: float = 0.1,
    ):
        super().__init__()
        self.input_dim = input_dim
        self.latent_dim = latent_dim

        # 构建隐藏层
        layers = []
        prev = input_dim
        for h in hidden_dims:
            layers.append(_mlp_block(prev, h, dropout))
            prev = h
        self.hidden = nn.Sequential(*layers)

        # 输出 μ 和 log σ²
        self.fc_mu = nn.Linear(prev, latent_dim)
        self.fc_log_var = nn.Linear(prev, latent_dim)

    def forward(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        """
        Returns:
            mu:      shape=(batch, latent_dim)
            log_var: shape=(batch, latent_dim)
        """
        h = self.hidden(x)
        return self.fc_mu(h), self.fc_log_var(h)


# ──────────────────────────────────────────────────────────────
# 解码器
# ──────────────────────────────────────────────────────────────

class EukBinDecoder(nn.Module):
    """
    VAE 解码器：z → 重建输入特征。
    隐藏层镜像编码器（逆序）。
    """

    def __init__(
        self,
        latent_dim: int,
        output_dim: int,
        hidden_dims: Tuple[int, ...] = (128, 256, 512),
        dropout: float = 0.1,
    ):
        super().__init__()
        self.latent_dim = latent_dim
        self.output_dim = output_dim

        layers = []
        prev = latent_dim
        for h in hidden_dims:
            layers.append(_mlp_block(prev, h, dropout))
            prev = h
        self.hidden = nn.Sequential(*layers)

        # 最终线性层还原输入维度（不加激活，由损失函数决定）
        self.fc_out = nn.Linear(prev, output_dim)

    def forward(self, z: torch.Tensor) -> torch.Tensor:
        """
        Returns:
            x_hat: shape=(batch, output_dim)
        """
        h = self.hidden(z)
        return self.fc_out(h)


# ──────────────────────────────────────────────────────────────
# 约束 VAE
# ──────────────────────────────────────────────────────────────

class EukBinVAE(nn.Module):
    """
    EukBin 约束变分自编码器。

    在标准 VAE 损失基础上增加：
      - Cannot-link 排斥损失（BUSCO Duplicated 约束）
      - Must-link 吸引损失（同 bin 约束，可选）

    参数说明：
      input_dim:    输入特征维度（通常 145~160）
      latent_dim:   潜在空间维度（推荐 32~64）
      beta:         KL 权重（β-VAE，>1 促进解纠缠）
      lambda_cl:    Cannot-link 损失权重
      lambda_ml:    Must-link 损失权重
      cl_margin:    Cannot-link 排斥间距
    """

    def __init__(
        self,
        input_dim: int,
        latent_dim: int = 32,
        hidden_dims: Tuple[int, ...] = (512, 256, 128),
        dropout: float = 0.1,
        beta: float = 1.0,
        lambda_cl: float = 1.0,
        lambda_ml: float = 0.5,
        cl_margin: float = 2.0,
    ):
        super().__init__()
        self.input_dim = input_dim
        self.latent_dim = latent_dim
        self.beta = beta
        self.lambda_cl = lambda_cl
        self.lambda_ml = lambda_ml
        self.cl_margin = cl_margin

        self.encoder = EukBinEncoder(input_dim, latent_dim, hidden_dims, dropout)
        self.decoder = EukBinDecoder(
            latent_dim, input_dim,
            hidden_dims=tuple(reversed(hidden_dims)),
            dropout=dropout,
        )

    def reparameterize(
        self, mu: torch.Tensor, log_var: torch.Tensor
    ) -> torch.Tensor:
        """重参数化采样：z = μ + ε·σ"""
        if self.training:
            std = torch.exp(0.5 * log_var)
            eps = torch.randn_like(std)
            return mu + eps * std
        else:
            return mu  # 推理时直接用均值

    def forward(
        self, x: torch.Tensor
    ) -> Tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """
        Returns:
            x_hat:   重建输入 shape=(batch, input_dim)
            z:       采样潜变量 shape=(batch, latent_dim)
            mu:      均值 shape=(batch, latent_dim)
            log_var: 对数方差 shape=(batch, latent_dim)
        """
        mu, log_var = self.encoder(x)
        z = self.reparameterize(mu, log_var)
        x_hat = self.decoder(z)
        return x_hat, z, mu, log_var

    def encode(self, x: torch.Tensor) -> torch.Tensor:
        """仅编码，返回潜变量均值（用于聚类/推理）。"""
        mu, _ = self.encoder(x)
        return mu

    # ── 各损失分量 ──────────────────────────────────────────────

    @staticmethod
    def reconstruction_loss(
        x: torch.Tensor,
        x_hat: torch.Tensor,
    ) -> torch.Tensor:
        """MSE 重建损失（逐特征，然后对 batch 取均值）。"""
        return F.mse_loss(x_hat, x, reduction='mean')

    @staticmethod
    def kl_loss(
        mu: torch.Tensor,
        log_var: torch.Tensor,
    ) -> torch.Tensor:
        """标准 KL 散度：KL[q(z|x) || p(z)]。"""
        # = -0.5 * Σ(1 + log σ² - μ² - σ²)，对 batch 取均值
        return -0.5 * torch.mean(
            1 + log_var - mu.pow(2) - log_var.exp()
        )

    def cannot_link_loss(
        self,
        z: torch.Tensor,
        cannot_link_idx: torch.Tensor,
    ) -> torch.Tensor:
        """
        Cannot-link 排斥损失（hinge margin loss）。

        对每对 (i, j) ∈ cannot_link：
          loss = max(0, margin - ||z_i - z_j||₂)
        当两个 embedding 距离超过 margin 时不产生梯度。

        Args:
            z:               shape=(batch, latent_dim)
            cannot_link_idx: shape=(M, 2)，行索引对
        """
        if cannot_link_idx.shape[0] == 0:
            return z.new_zeros(1).squeeze()

        idx_i = cannot_link_idx[:, 0]
        idx_j = cannot_link_idx[:, 1]

        zi = z[idx_i]  # (M, latent_dim)
        zj = z[idx_j]

        dist = torch.norm(zi - zj, dim=1)  # (M,)
        loss = F.relu(self.cl_margin - dist)
        return loss.mean()

    @staticmethod
    def must_link_loss(
        z: torch.Tensor,
        must_link_idx: torch.Tensor,
    ) -> torch.Tensor:
        """
        Must-link 吸引损失（平方距离）。

        对每对 (i, j) ∈ must_link：
          loss = ||z_i - z_j||₂²
        """
        if must_link_idx.shape[0] == 0:
            return z.new_zeros(1).squeeze()

        idx_i = must_link_idx[:, 0]
        idx_j = must_link_idx[:, 1]

        zi = z[idx_i]
        zj = z[idx_j]

        return (zi - zj).pow(2).sum(dim=1).mean()

    def total_loss(
        self,
        x: torch.Tensor,
        x_hat: torch.Tensor,
        z: torch.Tensor,
        mu: torch.Tensor,
        log_var: torch.Tensor,
        cannot_link_idx: Optional[torch.Tensor] = None,
        must_link_idx: Optional[torch.Tensor] = None,
    ) -> Tuple[torch.Tensor, dict]:
        """
        计算总损失并返回各分量字典。

        Returns:
            loss:   总损失（标量）
            losses: 各分量 dict（用于日志记录）
        """
        l_recon = self.reconstruction_loss(x, x_hat)
        l_kl = self.kl_loss(mu, log_var)

        l_cl = torch.zeros(1, device=z.device).squeeze()
        if cannot_link_idx is not None and cannot_link_idx.shape[0] > 0:
            l_cl = self.cannot_link_loss(z, cannot_link_idx)

        l_ml = torch.zeros(1, device=z.device).squeeze()
        if must_link_idx is not None and must_link_idx.shape[0] > 0:
            l_ml = self.must_link_loss(z, must_link_idx)

        loss = (
            l_recon
            + self.beta * l_kl
            + self.lambda_cl * l_cl
            + self.lambda_ml * l_ml
        )

        return loss, {
            "total": loss.item(),
            "recon": l_recon.item(),
            "kl":    l_kl.item(),
            "cannot_link": l_cl.item(),
            "must_link":   l_ml.item(),
        }

    def n_parameters(self) -> int:
        """返回可训练参数总数。"""
        return sum(p.numel() for p in self.parameters() if p.requires_grad)
