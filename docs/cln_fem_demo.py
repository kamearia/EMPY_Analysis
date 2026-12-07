#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
CLN法 FEMデモ（円柱 Eモード、A法）

CLN法デモページ https://kamearia.github.io/EMPY_Analysis/ の FEM デモと
同じ計算を行う Python スクリプトです。

円断面を P1 三角形要素で分割し、静的な A 法の解
    -∇²A = μJ ,  A = 0 (r = a)
を繰り返して CLN の素子値を求めます（buildCLN_A と同じ漸化式）:
    J_n = σ R_{n-1} E_{n-1}
    A_n = A_n^raw + A_{n-2},   H_n = H_n^raw + H_{n-2}
    L_n = ∫ μ H_n² = (A_n^T K A_n / μ) / (2πa)
    E_{n+1} = -A_n / L_n + E_{n-1}
    R_n = 1 / ∫ σ E_n² ,  ∫ は (1/2πa)∫ dΩ の Vintegrate

使い方:  python cln_fem_demo.py
必要:    numpy, scipy, matplotlib
"""

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.tri import Triangulation

# 日本語フォントを1つだけ選ぶ（候補リスト指定は findfont 警告の元）
_avail = {f.name for f in font_manager.fontManager.ttflist}
for _cand in ("Yu Gothic", "Meiryo", "MS Gothic", "Noto Sans CJK JP", "IPAexGothic"):
    if _cand in _avail:
        plt.rcParams["font.family"] = _cand
        break

# ---------------- パラメータ ----------------
a = 0.01          # 円柱半径 [m]
sigma = 1.0e6     # 導電率 [S/m]
mu = 4e-7 * np.pi  # 透磁率 [H/m]
nmax = 9          # 最大段
NR_LIST = (10, 20, 40)  # メッシュ密度（半径方向の分割数）


# ---------------- メッシュ（単位円盤、極座標格子） ----------------
def fem_mesh(nr):
    nth = nr * 4
    nodes = [(0.0, 0.0)]
    for i in range(1, nr + 1):
        for j in range(nth):
            th = 2 * np.pi * j / nth
            nodes.append((i / nr * np.cos(th), i / nr * np.sin(th)))
    nodes = np.array(nodes)

    def nid(i, j):
        return 1 + (i - 1) * nth + (j % nth)

    tris = [(0, nid(1, j), nid(1, j + 1)) for j in range(nth)]
    for i in range(1, nr):
        for j in range(nth):
            tris.append((nid(i, j), nid(i + 1, j), nid(i + 1, j + 1)))
            tris.append((nid(i, j), nid(i + 1, j + 1), nid(i, j + 1)))
    return nodes, np.array(tris)


def fem_assemble(nodes, tris):
    """P1 剛性行列 K（∫∇φ·∇φ）と質量行列 M（∫φφ）を単位円盤上で組み立てる。"""
    N = len(nodes)
    rows, cols, kvals, mvals = [], [], [], []
    for i1, i2, i3 in tris:
        (x1, y1), (x2, y2), (x3, y3) = nodes[i1], nodes[i2], nodes[i3]
        d = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
        area = abs(d) / 2
        g = np.array([[y2 - y3, x3 - x2],
                      [y3 - y1, x1 - x3],
                      [y1 - y2, x2 - x1]]) / d
        idx = (i1, i2, i3)
        for p in range(3):
            for q in range(3):
                rows.append(idx[p]); cols.append(idx[q])
                kvals.append(area * g[p] @ g[q])
                mvals.append(area / 12 * (2 if p == q else 1))
    K = sp.csr_matrix((kvals, (rows, cols)), shape=(N, N))
    M = sp.csr_matrix((mvals, (rows, cols)), shape=(N, N))
    return K, M


def fem_h_theta(nodes, tris, A, mu, a):
    """節点 Hθ（要素勾配の面積平均）。H = (1/μ)(∂A/∂y, -∂A/∂x)、物理座標で割る。"""
    N = len(nodes)
    hx = np.zeros(N); hy = np.zeros(N); w = np.zeros(N)
    for i1, i2, i3 in tris:
        (x1, y1), (x2, y2), (x3, y3) = nodes[i1], nodes[i2], nodes[i3]
        d = (x2 - x1) * (y3 - y1) - (x3 - x1) * (y2 - y1)
        area = abs(d) / 2
        g = np.array([[y2 - y3, x3 - x2],
                      [y3 - y1, x1 - x3],
                      [y1 - y2, x2 - x1]]) / d
        idx = (i1, i2, i3)
        gx = sum(g[p][0] * A[idx[p]] for p in range(3))
        gy = sum(g[p][1] * A[idx[p]] for p in range(3))
        for i in idx:
            hx[i] += gy / mu * area
            hy[i] += -gx / mu * area
            w[i] += area
    r = np.hypot(nodes[:, 0], nodes[:, 1])
    ht = np.zeros(N)
    nz = r > 1e-12
    ht[nz] = (-(hx[nz] / w[nz]) * nodes[nz, 1] + (hy[nz] / w[nz]) * nodes[nz, 0]) / (r[nz] * a)
    return ht


# ---------------- CLN 構築（A法） ----------------
def fem_cln(nr, a, sigma, mu, nmax):
    nodes, tris = fem_mesh(nr)
    K, M = fem_assemble(nodes, tris)
    N = len(nodes)
    free = np.where(np.hypot(nodes[:, 0], nodes[:, 1]) < 0.999999)[0]
    Kff = K[free][:, free].tocsc()
    vint = 2 * np.pi * a

    E = {0: np.ones(N)}
    H, Aall, R, L = {}, {}, {}, {}
    R[0] = vint / (sigma * (E[0] @ (M @ E[0])) * a * a)
    for n in range(1, nmax + 1, 2):
        J = sigma * R[n - 1] * E[n - 1]
        rhs = mu * a * a * (M @ J)[free]
        Araw = np.zeros(N)
        Araw[free] = spla.spsolve(Kff, rhs)
        Hraw = fem_h_theta(nodes, tris, Araw, mu, a)
        A = Araw + (Aall[n - 2] if n > 1 else 0.0)
        Hn = Hraw + (H[n - 2] if n > 1 else 0.0)
        Aall[n], H[n] = A, Hn
        L[n] = (A @ (K @ A)) / mu / vint
        if n + 1 <= nmax:
            En = -A / L[n] + E[n - 1]
            E[n + 1] = En
            R[n + 1] = vint / (sigma * (En @ (M @ En)) * a * a)
    return nodes, tris, E, H, R, L


def analytic_RL(a, sigma, mu, nmax):
    """円柱 E モードの解析解: R[2k]=(4k+2)/(aσ), L[2k+1]=aμ/(4k+4)。"""
    R = {2 * k: (4 * k + 2) / (a * sigma) for k in range(nmax // 2 + 1)}
    L = {2 * k + 1: a * mu / (4 * k + 4) for k in range((nmax + 1) // 2)}
    return R, L


def z_ladder(s, R, L):
    elems = []
    for k in sorted(set(R) | set(L)):
        if k in R:
            elems.append(("R", R[k] + 0j))
        if k in L:
            elems.append(("L", s * L[k]))
    t = elems[-1][1]
    for typ, v in reversed(elems[:-1]):
        t = v + t if typ == "R" else 1 / (1 / v + 1 / t)
    return t


def z_exact_cylE(s, a, sigma, mu):
    from scipy.special import iv
    g = np.sqrt(s * mu * sigma)
    return (g / sigma) * iv(0, g * a) / iv(1, g * a)


# ---------------- 実行 ----------------
def main():
    Ra, La = analytic_RL(a, sigma, mu, nmax)
    results = {}
    for nr in NR_LIST:
        nodes, tris, E, H, R, L = fem_cln(nr, a, sigma, mu, nmax)
        results[nr] = (nodes, tris, E, H, R, L)
        print(f"\n=== メッシュ a/{nr} ===")
        print("段   κ_R(FEM)  κ_R(解析)   誤差      κ_L(FEM)  κ_L(解析)   誤差")
        for k in range(nmax + 1):
            kr = f"{R[k] * a * sigma:9.3f}" if k in R else " " * 9
            kra = f"{Ra[k] * a * sigma:9.3f}" if k in Ra else " " * 9
            re_ = f"{abs(R[k] - Ra[k]) / Ra[k] * 100:6.2f}%" if k in R else " " * 7
            kl = f"{a * mu / L[k]:9.3f}" if k in L else " " * 9
            kla = f"{a * mu / La[k]:9.3f}" if k in La else " " * 9
            le_ = f"{abs(L[k] - La[k]) / La[k] * 100:6.2f}%" if k in L else " " * 7
            print(f"{k:2d}  {kr} {kra} {re_}   {kl} {kla} {le_}")

    # ---- 図: 場分布（最も細かいメッシュ）と Z(f) ----
    nr = NR_LIST[-1]
    nodes, tris, E, H, R, L = results[nr]
    tri = Triangulation(nodes[:, 0] * a, nodes[:, 1] * a, tris)
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.6))
    for ax, (F, ttl, cmap) in zip(
        axes[:2],
        [(E[2], "E$_2$ [V/m]", "Reds"), (H[3], "H$_3$ [A/m]", "Blues")],
    ):
        cf = ax.tripcolor(tri, np.abs(F), cmap=cmap, shading="gouraud")
        ax.triplot(tri, color="0.7", lw=0.2)
        ax.set_aspect("equal")
        ax.set_title(ttl)
        fig.colorbar(cf, ax=ax, shrink=0.85)

    f0 = 1 / (np.pi * mu * sigma * a * a)
    f = np.logspace(np.log10(f0) - 3, np.log10(f0) + 4, 300)
    s = 2j * np.pi * f
    zl = np.array([z_ladder(si, R, L) for si in s])
    ze = z_exact_cylE(s, a, sigma, mu)
    axes[2].loglog(f, np.abs(ze), "k-", lw=2, label="厳密解")
    axes[2].loglog(f, np.abs(zl), "r--", lw=2, label=f"FEM ラダー (a/{nr})")
    axes[2].set_xlabel("f [Hz]")
    axes[2].set_ylabel("|Z| [Ω]")
    axes[2].set_title("インピーダンス Z(f)")
    axes[2].legend()
    axes[2].grid(True, which="both", alpha=0.3)
    err = np.max(np.abs(zl - ze) / np.abs(ze)) * 100
    print(f"\nZ(f) 最大相対誤差（表示範囲）: {err:.2f}%")
    # 誤差グラフ（s0=0 ラダーと s0 ラダー）
    s0 = 2 * np.pi * 1.0e5
    _, _, Rs, Ls = fem_s0_ladder(nr, a, sigma, mu, s0)
    zs = np.array([z_s0_ladder(si, s0, Rs, Ls) for si in s])
    fig2, ax2 = plt.subplots(figsize=(7, 4.2))
    ax2.loglog(f, np.abs(zl - ze) / np.abs(ze) * 100, "r--", lw=2, label="s0=0 ラダー")
    ax2.loglog(f, np.abs(zs - ze) / np.abs(ze) * 100, "b-", lw=2, label="s0 ラダー (f0=10⁵ Hz)")
    ax2.axvline(1.0e5, color="b", ls=":", lw=1)
    ax2.set_xlabel("f [Hz]")
    ax2.set_ylabel("相対誤差 [%]")
    ax2.set_title("Z(f) 相対誤差")
    ax2.legend()
    ax2.grid(True, which="both", alpha=0.3)
    # 実軸上の Z(s) と相対誤差
    sr = np.logspace(np.log10(2 * np.pi * f0) - 3, np.log10(2 * np.pi * f0) + 4, 300)
    zlr = np.array([z_ladder(v + 0j, R, L).real for v in sr])
    zer = z_exact_cylE(sr + 0j, a, sigma, mu).real
    zsr = np.array([z_s0_ladder(v + 0j, s0, Rs, Ls).real for v in sr])
    fig3, (ax3, ax4) = plt.subplots(1, 2, figsize=(11, 4.2))
    ax3.loglog(sr, zer, "k-", lw=2, label="厳密解")
    ax3.loglog(sr, zlr, "r--", lw=2, label="s0=0 ラダー")
    ax3.loglog(sr, zsr, "b-", lw=2, label="s0 ラダー")
    ax3.axvline(s0, color="b", ls=":", lw=1)
    ax3.set_xlabel("s [1/s]"); ax3.set_ylabel("Z [Ω]")
    ax3.set_title("実軸上の Z(s)"); ax3.legend(); ax3.grid(True, which="both", alpha=0.3)
    ax4.loglog(sr, np.abs(zlr - zer) / zer * 100, "r--", lw=2, label="s0=0 ラダー")
    ax4.loglog(sr, np.abs(zsr - zer) / zer * 100, "b-", lw=2, label="s0 ラダー")
    ax4.axvline(s0, color="b", ls=":", lw=1)
    ax4.set_xlabel("s [1/s]"); ax4.set_ylabel("相対誤差 [%]")
    ax4.set_title("実軸上の相対誤差"); ax4.legend(); ax4.grid(True, which="both", alpha=0.3)
    plt.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
    s0_demo()


# ---------------- s0 展開（Type 2） ----------------
def fem_s0_ladder(nr, a, sigma, mu, s0, ncoef=12):
    """モーメント場から Z(s) の Taylor 係数を求め、Cauer 展開で Type 2 梯子を得る。

    u_0: (∇²-γ²)u_0=0, u_0(a)=1
    u_k: (∇²-γ²)u_k=μσ u_{k-1}, u_k(a)=0   (γ²=s0 μσ)
    u_k'(a) は積分恒等式 u_k'(a)=[γ²∫u_k+μσ∫u_{k-1}]/(2πa) で求める。
    Z(s)=sμ/u'(a) の Taylor 係数 F_k から Cauer 展開:
    Z(w)=R0+1/(1/(wL1)+1/(R2+...)), w=s-s0。
    """
    nodes, tris = fem_mesh(nr)
    K, M = fem_assemble(nodes, tris)
    N = len(nodes)
    r = np.hypot(nodes[:, 0], nodes[:, 1])
    free = np.where(r < 0.999999)[0]
    bnd = np.where(r >= 0.999999)[0]
    Hm = (K + s0 * mu * sigma * a * a * M).tocsc()
    Hff = Hm[free][:, free]
    U = []
    u0 = np.zeros(N); u0[bnd] = 1.0
    u0[free] = spla.spsolve(Hff, -(Hm[free][:, bnd] @ u0[bnd]))
    U.append(u0)
    for k in range(1, ncoef):
        uk = np.zeros(N)
        uk[free] = spla.spsolve(Hff, -(mu * sigma * a * a * (M @ U[-1]))[free])
        U.append(uk)
    ones = np.ones(N)
    integ = [float(ones @ (M @ u)) * a * a for u in U]
    up = np.array([(s0 * mu * sigma * integ[k]
                    + (mu * sigma * integ[k - 1] if k > 0 else 0.0)) / (2 * np.pi * a)
                   for k in range(ncoef)])
    inv = np.zeros(ncoef); inv[0] = 1 / up[0]
    for k in range(1, ncoef):
        inv[k] = -sum(up[j] * inv[k - j] for j in range(1, k + 1)) / up[0]
    F = np.array([mu * (s0 * inv[k] + (inv[k - 1] if k > 0 else 0.0)) for k in range(ncoef)])
    R, L = {}, {}
    c = F.copy(); stage = 0
    while len(c) >= 2 and stage <= 10:
        R[stage] = c[0]
        G = c[1:]; L1 = G[0]; L[stage + 1] = L1
        denom = -G[1:]; num = G * L1
        Z2 = np.zeros(len(denom))
        for k in range(len(denom)):
            Z2[k] = (num[k] - sum(denom[j] * Z2[k - j] for j in range(1, k + 1))) / denom[0]
        c = Z2; stage += 2
    return U, F, R, L


def z_s0_ladder(s, s0, R, L):
    elems = []
    for k in sorted(set(R) | set(L)):
        if k in R:
            elems.append(("R", R[k] + 0j))
        if k in L:
            elems.append(("L", (s - s0) * L[k]))
    t = elems[-1][1]
    for typ, v in reversed(elems[:-1]):
        t = v + t if typ == "R" else 1 / (1 / v + 1 / t)
    return t


def s0_demo():
    f0 = 1.0e5
    s0 = 2 * np.pi * f0
    print(f"\n=== s0 展開（Type 2、f0={f0:.0e} Hz） ===")
    for nr in NR_LIST:
        U, F, R, L = fem_s0_ladder(nr, a, sigma, mu, s0)
        ze0 = z_exact_cylE(s0 + 0j, a, sigma, mu).real
        print(f"a/{nr}: Z(s0) FEM={F[0]:.6e} 厳密解={ze0:.6e} 誤差={abs(F[0]-ze0)/ze0*100:.3f}%")
        print("  R:", " ".join(f"{R[k]:.4e}" for k in sorted(R)))
        print("  L:", " ".join(f"{L[k]:.4e}" for k in sorted(L)))
        for f in (1e4, 3e4, 1e5, 3e5, 1e6):
            s = 2j * np.pi * f
            zl = z_s0_ladder(s, s0, R, L)
            ze = z_exact_cylE(s, a, sigma, mu)
            print(f"    f={f:.0e} Z相対誤差={abs(zl-ze)/abs(ze)*100:.3f}%")
