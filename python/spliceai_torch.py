"""Exact PyTorch implementation of official Illumina SpliceAI-10k (5-model ensemble).

Loads weights directly from the official Keras HDF5 files
(`data/models/spliceai/spliceai{1..5}.h5`) without requiring TensorFlow/Keras.
Architecture and hyperparameters verified directly against `model_config` in
`spliceai1.h5`:
  - 4 stages x 4 pre-activation Residual Units (BN(eps=1e-3) -> ReLU -> Conv1d)
  - Stage (kernel, dilation): (11, 1), (11, 4), (21, 10), (41, 25)
  - Skip accumulator projected via 1x1 convs after input projection and each stage
  - Symmetric crop of 5,000 bp on each side -> 1x1 output conv -> softmax([neither, acceptor, donor])
  - Exact SpliceAI one-hot channel order: A=0, C=1, G=2, T=3, N/other=[0,0,0,0]
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterable, Sequence

import h5py
import numpy as np
import torch
import torch.nn as nn
import torch.nn.functional as F

# Fast ASCII -> one-hot lookup table (256, 4)
_ONEHOT_LUT = np.zeros((256, 4), dtype=np.float32)
_ONEHOT_LUT[ord("A")] = [1.0, 0.0, 0.0, 0.0]
_ONEHOT_LUT[ord("a")] = [1.0, 0.0, 0.0, 0.0]
_ONEHOT_LUT[ord("C")] = [0.0, 1.0, 0.0, 0.0]
_ONEHOT_LUT[ord("c")] = [0.0, 1.0, 0.0, 0.0]
_ONEHOT_LUT[ord("G")] = [0.0, 0.0, 1.0, 0.0]
_ONEHOT_LUT[ord("g")] = [0.0, 0.0, 1.0, 0.0]
_ONEHOT_LUT[ord("T")] = [0.0, 0.0, 0.0, 1.0]
_ONEHOT_LUT[ord("t")] = [0.0, 0.0, 0.0, 1.0]

STAGES = (
    (11, 1),
    (11, 4),
    (21, 10),
    (41, 25),
)
FLANK = 5000


def one_hot_encode(seq: str) -> np.ndarray:
    """Encode DNA string of length L into float32 array of shape (4, L)."""
    arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    return _ONEHOT_LUT[arr].T.copy()


def _load_conv1d(layer: nn.Conv1d, mw: h5py.Group, name: str) -> None:
    g = mw[name][name]
    # Keras kernel shape: (K, C_in, C_out) -> PyTorch (C_out, C_in, K)
    kernel = np.array(g["kernel:0"], dtype=np.float32)
    bias = np.array(g["bias:0"], dtype=np.float32)
    w_pt = np.transpose(kernel, (2, 1, 0)).copy()
    assert tuple(w_pt.shape) == tuple(layer.weight.shape), (
        f"{name}: expected {tuple(layer.weight.shape)}, got {tuple(w_pt.shape)}"
    )
    assert tuple(bias.shape) == tuple(layer.bias.shape), (
        f"{name}: bias expected {tuple(layer.bias.shape)}, got {tuple(bias.shape)}"
    )
    with torch.no_grad():
        layer.weight.copy_(torch.from_numpy(w_pt))
        layer.bias.copy_(torch.from_numpy(bias))


def _load_bn1d(layer: nn.BatchNorm1d, mw: h5py.Group, name: str) -> None:
    g = mw[name][name]
    gamma = np.array(g["gamma:0"], dtype=np.float32)
    beta = np.array(g["beta:0"], dtype=np.float32)
    mean = np.array(g["moving_mean:0"], dtype=np.float32)
    var = np.array(g["moving_variance:0"], dtype=np.float32)
    with torch.no_grad():
        layer.weight.copy_(torch.from_numpy(gamma))
        layer.bias.copy_(torch.from_numpy(beta))
        layer.running_mean.copy_(torch.from_numpy(mean))
        layer.running_var.copy_(torch.from_numpy(var))


class ResidualUnit(nn.Module):
    def __init__(self, channels: int, kernel_size: int, dilation: int) -> None:
        super().__init__()
        pad = (kernel_size - 1) * dilation // 2
        self.bn1 = nn.BatchNorm1d(channels, eps=1e-3, momentum=0.01)
        self.conv1 = nn.Conv1d(channels, channels, kernel_size, padding=pad, dilation=dilation)
        self.bn2 = nn.BatchNorm1d(channels, eps=1e-3, momentum=0.01)
        self.conv2 = nn.Conv1d(channels, channels, kernel_size, padding=pad, dilation=dilation)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        h = self.conv1(F.relu(self.bn1(x)))
        h = self.conv2(F.relu(self.bn2(h)))
        return x + h


class SpliceAI10k(nn.Module):
    """Single Illumina SpliceAI-10k model matching Keras `spliceai{1..5}.h5`."""

    def __init__(self, channels: int = 32) -> None:
        super().__init__()
        self.conv_in = nn.Conv1d(4, channels, kernel_size=1)
        self.skip_in = nn.Conv1d(channels, channels, kernel_size=1)

        self.stages = nn.ModuleList()
        self.skips = nn.ModuleList()
        for k, d in STAGES:
            blocks = nn.ModuleList([ResidualUnit(channels, k, d) for _ in range(4)])
            self.stages.append(blocks)
            self.skips.append(nn.Conv1d(channels, channels, kernel_size=1))

        self.conv_out = nn.Conv1d(channels, 3, kernel_size=1)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        """Input: (B, 4, L + 10000). Output: softmax probs (B, 3, L)."""
        h = self.conv_in(x)
        skip = self.skip_in(h)
        for blocks, skip_proj in zip(self.stages, self.skips):
            for blk in blocks:
                h = blk(h)
            skip = skip + skip_proj(h)
        skip = skip[:, :, FLANK:-FLANK]
        logits = self.conv_out(skip)
        return F.softmax(logits, dim=1)

    @classmethod
    def from_keras_h5(cls, path: str | Path, device: str | torch.device = "cuda") -> "SpliceAI10k":
        model = cls(channels=32)
        with h5py.File(str(path), "r") as f:
            mw = f["model_weights"]
            _load_conv1d(model.conv_in, mw, "conv1d_1")
            _load_conv1d(model.skip_in, mw, "conv1d_2")

            conv_idx = 3
            bn_idx = 1
            for s_idx in range(4):
                for blk in model.stages[s_idx]:
                    _load_bn1d(blk.bn1, mw, f"batch_normalization_{bn_idx}")
                    bn_idx += 1
                    _load_conv1d(blk.conv1, mw, f"conv1d_{conv_idx}")
                    conv_idx += 1
                    _load_bn1d(blk.bn2, mw, f"batch_normalization_{bn_idx}")
                    bn_idx += 1
                    _load_conv1d(blk.conv2, mw, f"conv1d_{conv_idx}")
                    conv_idx += 1
                _load_conv1d(model.skips[s_idx], mw, f"conv1d_{conv_idx}")
                conv_idx += 1

            assert conv_idx == 39 and bn_idx == 33, f"Unexpected indices: conv={conv_idx}, bn={bn_idx}"
            _load_conv1d(model.conv_out, mw, "conv1d_39")

        model.eval()
        return model.to(device)


class SpliceAIEnsemble:
    """5-model official Illumina SpliceAI-10k ensemble on GPU/CPU."""

    def __init__(
        self,
        model_dir: str | Path = "data/models/spliceai",
        device: str | None = None,
    ) -> None:
        if device is None:
            device = "cuda" if torch.cuda.is_available() else "cpu"
        self.device = torch.device(device)
        mdir = Path(model_dir)
        self.models = [
            SpliceAI10k.from_keras_h5(mdir / f"spliceai{i}.h5", device=self.device)
            for i in range(1, 6)
        ]

    @torch.inference_mode()
    def predict_batch_tensor(self, x: torch.Tensor) -> np.ndarray:
        """Run all 5 models on tensor (B, 4, L_in) -> averaged probs (B, L_in-10000, 3)."""
        x_dev = x.to(self.device, non_blocking=True)
        acc = None
        for m in self.models:
            p = m(x_dev)  # (B, 3, L_out)
            acc = p if acc is None else (acc + p)
        acc = (acc / float(len(self.models))).permute(0, 2, 1).contiguous()
        return acc.cpu().numpy()

    def predict_sequences(
        self,
        seqs: Sequence[str],
        batch_size: int = 32,
    ) -> np.ndarray:
        """Predict fixed-length sequences (each of length L + 10000).

        Returns float32 array of shape (N, L, 3) with channels [neither, acceptor, donor].
        """
        n = len(seqs)
        if n == 0:
            return np.zeros((0, 0, 3), dtype=np.float32)
        l_in = len(seqs[0])
        l_out = l_in - 2 * FLANK
        assert l_out > 0, f"Sequence length {l_in} must exceed {2 * FLANK}"
        out = np.empty((n, l_out, 3), dtype=np.float32)
        for start in range(0, n, batch_size):
            end = min(start + batch_size, n)
            batch_np = np.stack([one_hot_encode(s) for s in seqs[start:end]], axis=0)
            out[start:end] = self.predict_batch_tensor(torch.from_numpy(batch_np))
        return out

    def predict_gene(
        self,
        flanked_seq: str,
        flank_left: int = FLANK,
        flank_right: int = FLANK,
        chunk_size: int = 5000,
        batch_size: int = 16,
    ) -> np.ndarray:
        """Predict all base positions inside a gene given a strand-oriented sequence
        containing `flank_left` upstream bases and `flank_right` downstream bases.

        If `flank_left < 5000` or `flank_right < 5000` (near chromosome boundary),
        zero-pads with `N` automatically to preserve exact gene-body coordinates.
        Returns float32 array of shape (L_gene, 3).
        """
        if flank_left < FLANK:
            flanked_seq = ("N" * (FLANK - flank_left)) + flanked_seq
            flank_left = FLANK
        if flank_right < FLANK:
            flanked_seq = flanked_seq + ("N" * (FLANK - flank_right))
            flank_right = FLANK

        # Trim any extra flank beyond 5000 so index 0 of gene is at exact index FLANK
        extra_l = flank_left - FLANK
        extra_r = flank_right - FLANK
        if extra_l > 0:
            flanked_seq = flanked_seq[extra_l:]
        if extra_r > 0:
            flanked_seq = flanked_seq[:-extra_r]

        l_gene = len(flanked_seq) - 2 * FLANK
        assert l_gene > 0, f"Invalid gene length {l_gene}"

        # Encode entire flanked gene once as (4, l_gene + 2*FLANK)
        enc = one_hot_encode(flanked_seq)
        out = np.empty((l_gene, 3), dtype=np.float32)

        starts = list(range(0, l_gene, chunk_size))
        n_chunks = len(starts)
        # Group full-size chunks together for fast batched GPU inference
        full_starts = [s for s in starts if s + chunk_size <= l_gene]
        tail_starts = [s for s in starts if s + chunk_size > l_gene]

        for i in range(0, len(full_starts), batch_size):
            bs = full_starts[i : i + batch_size]
            batch_np = np.stack(
                [enc[:, s : s + chunk_size + 2 * FLANK] for s in bs], axis=0
            )
            preds = self.predict_batch_tensor(torch.from_numpy(batch_np))
            for j, s in enumerate(bs):
                out[s : s + chunk_size] = preds[j]

        for s in tail_starts:
            seg = enc[:, s : l_gene + 2 * FLANK]
            preds = self.predict_batch_tensor(torch.from_numpy(seg[None, :, :]))
            out[s:l_gene] = preds[0]

        return out
