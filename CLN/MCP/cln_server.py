# CLN を道具として公開する MCP サーバー
#
# 解析 CLN (平面・円柱・円柱 Hn・球, 展開点つき) と FEM CLN
# (CLN_A_Phi / CLN_T_Omega) の機能をツールとして公開する。
#
# ツール一覧:
#   run_cln_cylinder          円柱 E/H 両モードのラダー (従来互換)
#   run_cln_ladder            解析ラダー (形状・モード・n・段数を指定)
#   cln_impedance             解析の厳密 Z とラダー Z の周波数比較
#   cln_eigenfunctions        固有関数 E / H の数式 (段ごと)
#   run_cln_plane_s0          展開点つきラダー (代数抽出, Type 1 / 2)
#   run_cln_plane_s0_field    展開点つきラダー (場レベル, Kuriyama 型)
#   run_cln_plane_multi       多点近似ラダー (代数)
#   run_cln_fem               FEM ラダー (fem_ladders.json にキャッシュ)
#
# 使い方:  python cln_server.py   (stdio)
# CLN の場所は環境変数 CLN_DIR で指定する (CLN.ipynb のあるフォルダ)。
# 未指定なら、このファイルの親フォルダ (CLN フォルダそのもの) を使う。
# 標準条件: a=0.01, sigma=1e6, mu=mu0 (ノートブックの既定のまま)。
import json
import os
import re
import sys
import textwrap
import time

os.environ.setdefault("MPLBACKEND", "Agg")

from mcp.server.fastmcp import FastMCP

CLN_DIR = os.environ.get(
    "CLN_DIR",
    os.path.normpath(
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    ),
)
ANALYTIC_DIR = os.path.join(CLN_DIR, "Analytic")
FEM_DIR = os.path.join(CLN_DIR, "Fem")

mcp = FastMCP("cln")

_A = 0.01
_SIGMA = 1e6
_MU = 4e-7 * 3.141592653589793


# ----------------------------------------------------------------------
# ノートブックからクラス定義だけを読み込むヘルパ
# (使用例のセルは実行しない。%run は辿り、辿った先は全セル実行する)
# ----------------------------------------------------------------------
def _exec_code(src, ns, path):
    if not src.strip():
        return
    try:
        compile(src, path, "exec")
    except IndentationError:
        src = textwrap.dedent(src)
    exec(compile(src, path, "exec"), ns)


def _run_cells(path, ns, pred):
    nb = json.load(open(path, encoding="utf-8"))
    for i, c in enumerate(nb["cells"]):
        if c["cell_type"] != "code":
            continue
        src = "".join(c.get("source", []))
        if not pred(i, src):
            continue
        buf = []
        for line in src.splitlines():
            ls = line.strip()
            if ls.startswith("%run"):
                _exec_code("\n".join(buf), ns, path)
                buf = []
                arg = ls.split(None, 1)[1].strip()
                tgt = (eval(arg[1:-1], ns) if arg.startswith("{")
                       else arg.strip('"').strip("'"))
                _run_cells(os.path.normpath(
                    os.path.join(os.path.dirname(path), tgt)),
                    ns, lambda i, s: True)
            elif ls.startswith("%"):
                continue
            else:
                buf.append(line)
        _exec_code("\n".join(buf), ns, path)


def _class_cells(*names):
    """クラス定義と formulation の付与があるセルだけを選ぶ述語。"""
    def pred(i, s):
        if any(f"class {n}" in s for n in names):
            return True
        return bool(re.search(r"CLN_\w+\.formulation\w* =", s))
    return pred


# ----------------------------------------------------------------------
# 解析側の名前空間 (CLN + 平面・円柱・Hn・球 + 展開点)
# ----------------------------------------------------------------------
_ANA_NS = None


def _ana_ns():
    global _ANA_NS
    if _ANA_NS is not None:
        return _ANA_NS
    import IPython.display as ipd

    ipd.display = lambda *objs: None  # サーバー内では表示は捨てる
    ns = {"__name__": "__main__"}
    cwd = os.getcwd()
    try:
        os.chdir(ANALYTIC_DIR)  # ノートブック側の相対探索に合わせる
        _run_cells(os.path.join(CLN_DIR, "CLN.ipynb"), ns, lambda i, s: True)
        for fname, cls in [("CLN_Plane.ipynb", "CLN_Plane"),
                           ("CLN_Cylinder.ipynb", "CLN_Cylinder"),
                           ("CLN_Cylinder_Hn.ipynb", "CLN_Cylinder_Hn"),
                           ("CLN_Sphere.ipynb", "CLN_Sphere")]:
            _run_cells(os.path.join(ANALYTIC_DIR, fname), ns,
                       _class_cells(cls))
        os.chdir(CLN_DIR)
        _run_cells(os.path.join(CLN_DIR, "CLN_Extention.ipynb"), ns,
                   lambda i, s: "class CLN_Extention" in s or "_find_up" in s)
    finally:
        os.chdir(cwd)
    _ANA_NS = ns
    return ns


# ----------------------------------------------------------------------
# FEM 側の名前空間 (定式化ごとに分ける)
# ----------------------------------------------------------------------
_FEM_CLS = {}
_FEM_MODELS = None


def _fem_models():
    global _FEM_MODELS
    if _FEM_MODELS is None:
        import importlib.util

        spec = importlib.util.spec_from_file_location(
            "Models", os.path.join(FEM_DIR, "Models.py"))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _FEM_MODELS = mod
    return _FEM_MODELS


def _fem_cls(form):
    if form in _FEM_CLS:
        return _FEM_CLS[form]
    import IPython.display as ipd

    ipd.display = lambda *objs: None
    ns = {"__name__": "__main__"}
    cwd = os.getcwd()
    try:
        os.chdir(FEM_DIR)
        _run_cells(os.path.join(FEM_DIR, form + ".ipynb"), ns,
                   lambda i, s: f"class {form}" in s or "_find_up" in s
                   or i == 0)
    finally:
        os.chdir(cwd)
    _FEM_CLS[form] = ns[form]
    return ns[form]


# ----------------------------------------------------------------------
# 共通ヘルパ
# ----------------------------------------------------------------------
def _num(v, obj):
    """sympy 式を標準条件 (a, sigma, mu) で数値化する。"""
    subs = {s: {"a": _A, "sigma": _SIGMA, "mu": _MU, "mur": 1.0}[s.name]
            for s in v.free_symbols if s.name in ("a", "sigma", "mu", "mur")}
    return float(v.subs(subs))


def _fmt_ladder(R, L, obj):
    def fmt(d):
        return ", ".join(f"{k}: {d[k]} = {_num(d[k], obj):.6g}"
                         for k in sorted(d))
    return f"R = {fmt(R)}\nL = {fmt(L)}"


def _ladder_Z(Rn, Ln, s):
    """数値ラダーの入力インピーダンスを連分数で評価する。

    Cauer 梯子では R が直列腕、L が並列腕。初段は 0 段目の素子で決まる
    (E モードは直列 R から、H モードは並列 L から始まる)。
    これはクラス自身の plot_Z_stages の約束 (shunt_first = 0 in L) と同じ。
    """
    stages = sorted(set(Rn) | set(Ln))

    def val(k):
        return Rn[k] if k in Rn else s * Ln[k]

    Z = val(stages[-1])
    for k in reversed(stages[:-1]):
        v = val(k)
        Z = v + Z if k in Rn else v * Z / (v + Z)
    return Z


_ANA_BUILT = {}


def _build_ana(shape, mode, n, nmax):
    """解析クラスを構築して (obj, R, L, E, H, Z) を返す。結果は保持する。"""
    key = (shape, mode, n, nmax)
    if key in _ANA_BUILT:
        return _ANA_BUILT[key]
    ns = _ana_ns()
    if shape == "plane":
        obj = ns["CLN_Plane"](mode)
        t = obj.buildCLN("E_H", nmax)
    elif shape == "cylinder":
        obj = ns["CLN_Cylinder"](mode)
        t = obj.buildCLN("E_H", nmax)
    elif shape == "cylinder_hn":
        obj = ns["CLN_Cylinder_Hn"]("H", n)
        try:
            t = obj.buildCLN("E_H", nmax)
        except Exception:
            t = obj.buildCLN("T", nmax)
    elif shape == "sphere":
        obj = ns["CLN_Sphere"]("H", n)
        t = obj.buildCLN("A", nmax)
    else:
        raise ValueError(f"shape は plane / cylinder / cylinder_hn / sphere "
                         f"のいずれか: {shape}")
    out = (obj, t[0], t[1], t[-3], t[-2], t[-1])
    _ANA_BUILT[key] = out
    return out


def _exact_Z(obj, Zsym, f):
    """厳密 Z (周波数 f [Hz])。calc_exact_Z を優先し、だめなら Z 式を代入。"""
    import math

    try:
        return complex(obj.calc_exact_Z(2 * math.pi * f))
    except Exception:
        subs = {s: {"a": _A, "sigma": _SIGMA, "mu": _MU, "mur": 1.0,
                    "s": 2j * math.pi * f}[s.name]
                for s in Zsym.free_symbols
                if s.name in ("a", "sigma", "mu", "mur", "s")}
        return complex(Zsym.subs(subs))


def _parse_freqs(freqs):
    return [float(x) for x in str(freqs).split(",") if x.strip()]


_SHAPE_JA = {"plane": "平面", "cylinder": "円柱",
             "cylinder_hn": "円柱 Hn", "sphere": "球"}


def _title(shape, mode, n):
    if shape == "cylinder_hn":
        return f"円柱 Hn (n={n})"
    if shape == "sphere":
        return f"球 H{n}0 (n={n})"
    return f"{_SHAPE_JA[shape]} {mode} モード"


# ----------------------------------------------------------------------
# 解析ツール
# ----------------------------------------------------------------------
@mcp.tool()
def run_cln_cylinder() -> str:
    """円柱導体の CLN ラダーを E モードと H モードで計算します (8段, a=0.01, sigma=1e6, mu=mu0)。"""
    lines = []
    for mode in ("E", "H"):
        obj, R, L, E, H, Z = _build_ana("cylinder", mode, 1, 8)
        lines.append(f"[{mode} mode] " + _fmt_ladder(R, L, obj).replace("\n", "\n[" + mode + " mode] "))
    return "\n".join(lines)


@mcp.tool()
def run_cln_ladder(shape: str = "cylinder", mode: str = "E", n: int = 1,
                   nmax: int = 8) -> str:
    """解析 CLN のラダー (R, L) を計算します。

    shape: plane (平面) / cylinder (円柱) / cylinder_hn (円柱 Hn) /
           sphere (球 Hnm)
    mode: plane と cylinder は E / H。cylinder_hn と sphere は H 固定で、
          n が次数 (sphere は H{n}0、n=1 が一様場)。
    標準条件 a=0.01, sigma=1e6, mu=mu0。数式と数値の両方を返します。
    """
    obj, R, L, E, H, Z = _build_ana(shape, mode, n, nmax)
    return f"[{_title(shape, mode, n)}] {nmax}段\n" + _fmt_ladder(R, L, obj)


@mcp.tool()
def cln_impedance(shape: str = "cylinder", mode: str = "E", n: int = 1,
                  nmax: int = 8,
                  freqs: str = "1,10,100,1000,10000,100000") -> str:
    """解析の厳密インピーダンス Z と、ラダー (nmax 段) の Z を周波数ごとに
    比較します。freqs はカンマ区切りの周波数 [Hz]。"""
    import math

    obj, R, L, E, H, Z = _build_ana(shape, mode, n, nmax)
    Rn = {k: _num(v, obj) for k, v in R.items()}
    Ln = {k: _num(v, obj) for k, v in L.items()}
    lines = [f"[{_title(shape, mode, n)}] 厳密 Z と {nmax} 段ラダー Z",
             "f [Hz] | Z_exact | Z_ladder | 相対差"]
    for f in _parse_freqs(freqs):
        ze = _exact_Z(obj, Z, f)
        zl = _ladder_Z(Rn, Ln, 2j * math.pi * f)
        rel = abs(zl - ze) / abs(ze) if ze != 0 else float("nan")
        lines.append(f"{f:g} | {ze.real:.6g}{ze.imag:+.6g}j | "
                     f"{zl.real:.6g}{zl.imag:+.6g}j | {rel:.3g}")
    return "\n".join(lines)


@mcp.tool()
def cln_eigenfunctions(shape: str = "cylinder", mode: str = "E", n: int = 1,
                       nmax: int = 8) -> str:
    """CLN の固有関数 E / H を段ごとの数式で返します
    (plot_EH や displayE / displayH が描く中身そのものです)。
    球と Hn の H は (Hr 成分, Hθ 成分) の組で返します。"""
    obj, R, L, E, H, Z = _build_ana(shape, mode, n, nmax)

    def one(d, name):
        out = []
        for k in sorted(d):
            v = d[k]
            if hasattr(v, "shape") and getattr(v, "ndim", 0) > 0:
                out.append(f"{name}[{k}] = (Hr: {v[0]}, Hθ: {v[1]})")
            else:
                out.append(f"{name}[{k}] = {v}")
        return out

    lines = [f"[{_title(shape, mode, n)}] 固有関数"]
    lines += one(E, "E")
    lines += one(H, "H")
    return "\n".join(lines)


# ----------------------------------------------------------------------
# 展開点つき (CLN_Extention、平面 E モード)
# ----------------------------------------------------------------------
def _ext():
    # CLN_Extention は汎用クラス (抽象) なので、平面クラスと組み合わせ、
    # 形状パラメータ (geom / port) を宣言して使う (平面 E モード)。
    ns = _ana_ns()
    if "_PlaneExt" not in ns:
        class PlaneExt(ns["CLN_Plane"], ns["CLN_Extention"]):
            def __init__(self, mode="E", params=None):
                super().__init__(mode, params)
                self.geom_p, self.geom_nu, self.geom_m0 = 0, 0, 0
                self.port_alpha = "s_mu"
                self.port_num, self.port_den = "U", "DU"
                self.port_sign = 1

        ns["_PlaneExt"] = PlaneExt
    return ns["_PlaneExt"]("E")


def _fmt_elems(elems):
    out = []
    for i, (t, v) in enumerate(elems):
        c = complex(v)
        s = f"{c.real:.6g}" if abs(c.imag) < 1e-12 * max(1.0, abs(c.real)) \
            else f"{c.real:.6g}{c.imag:+.6g}j"
        out.append(f"{i}: {t} = {s}")
    return ", ".join(out)


@mcp.tool()
def run_cln_plane_s0(s0: float = 0.0, n_elem: int = 9,
                     ltype: int = 2) -> str:
    """平面 E モードの展開点つきラダーを代数抽出します (CLN_Extention)。

    s0: 展開点 (実数)。ltype=2 は Z の展開 (初段 Rp = Z(s0))、
    ltype=1 は Z/s の展開 (初段 L0 = Z(s0)/s0、s0 は 0 でない実数)。
    素子値はすべて正になります。s0=0 では移行した場の展開が退化する
    (同次解の境界汎関数が 0 になる) ため、s=0 の級数から抽出した
    通常の CLN を返します。
    """
    if s0 == 0:
        if ltype == 1:
            return "Type 1 (Z/s の展開) は s0=0 では定義できません。"
        ext = _ext()
        elems = ext.buildCLN_multi([(0.0, n_elem)])
        return (f"[平面 E, s0=0 = 通常の CLN] {len(elems)} 素子\n"
                + _fmt_elems(elems))
    ext = _ext()
    elems = ext.buildCLN_s0(s0, n_elem=n_elem, ltype=ltype)
    return (f"[平面 E, 展開点 s0={s0:g}, Type {ltype}] {n_elem} 素子\n"
            + _fmt_elems(elems))


@mcp.tool()
def run_cln_plane_s0_field(s0: float = 0.0, n_elem: int = 9) -> str:
    """平面 E モードの展開点つきラダーを場レベルで抽出します
    (CLN_Extention の buildCLN_A_s0、Kuriyama 型の Lanczos 形式)。
    s0=0 では移行した場の展開が退化するため使えません
    (s0=0 は通常の CLN そのものです)。"""
    if s0 == 0:
        return ("s0=0 では場レベルの移行展開が退化します。"
                "s0=0 の梯子は通常の CLN (run_cln_ladder の plane E) です。")
    ext = _ext()
    elems = ext.buildCLN_A_s0(s0, n_elem=n_elem)
    return (f"[平面 E, 展開点 s0={s0:g}, 場レベル] {n_elem} 素子\n"
            + _fmt_elems(elems))


@mcp.tool()
def run_cln_plane_multi(points: str = "0:9") -> str:
    """平面 E モードの多点近似ラダーを代数抽出します (CLN_Extention)。

    points は "展開点:係数個数" をカンマで並べたもの。
    例: "0:5,1000:4" は s=0 で 5 個、s=1000 で 4 個の Taylor 係数を
    同時に合わせる (素子数は合計個数)。既定 "0:9" は通常の CLN。
    """
    pc = []
    for part in str(points).split(","):
        a, b = part.split(":")
        pc.append((float(a), int(b)))
    ext = _ext()
    elems = ext.buildCLN_multi(pc)
    return (f"[平面 E, 多点 {points}] {len(elems)} 素子\n"
            + _fmt_elems(elems))


# ----------------------------------------------------------------------
# FEM ツール (CLN_A_Phi / CLN_T_Omega)
# ----------------------------------------------------------------------
_FEM_CASES = {  # tag: (モデルクラス名, モード)
    "cyl_E": ("Cylinder_Model", "E"),
    "cyl_H": ("Cylinder_Model", "H"),
    "cyl_Hn": ("Cylinder_Model", "Hn"),
    "sph_H10": ("Sphere_Model", "H10"),
    "sph8_H10": ("Sphere_One_eighth_Model", "H10"),
}
_FEM_CACHE = os.path.join(FEM_DIR, "fem_ladders.json")


def _fem_tag(shape, mode):
    if shape == "cylinder":
        return {"E": "cyl_E", "H": "cyl_H", "Hn": "cyl_Hn"}[mode]
    if shape == "sphere":
        return "sph_H10"
    if shape == "sphere_one_eighth":
        return "sph8_H10"
    raise ValueError(f"shape は cylinder / sphere / sphere_one_eighth: {shape}")


def _fem_ladder(form, tag, nmax, fe_order, use_cache):
    """(R, L, 出所) を返す。出所は 'cache' か 'built'。"""
    cacheable = (nmax == 8 and fe_order == 3)
    cache = {}
    if os.path.exists(_FEM_CACHE):
        cache = json.load(open(_FEM_CACHE))
    if use_cache and cacheable and form in cache and tag in cache[form]:
        d = cache[form][tag]
        return ({int(k): float(v) for k, v in d["R"].items()},
                {int(k): float(v) for k, v in d["L"].items()}, "cache")
    Models = _fem_models()
    model_name, mode = _FEM_CASES[tag]
    obj = _fem_cls(form)(getattr(Models, model_name)(), mode=mode)
    obj.Build(nmax=nmax, feOrder=fe_order)
    R = {int(k): float(v) for k, v in obj.R.items()}
    L = {int(k): float(v) for k, v in obj.L.items()}
    if cacheable:
        cache.setdefault(form, {})[tag] = {"R": R, "L": L}
        json.dump(cache, open(_FEM_CACHE, "w"), indent=1)
    return R, L, "built"


@mcp.tool()
def run_cln_fem(formulation: str = "A_Phi", shape: str = "cylinder",
                mode: str = "E", nmax: int = 8, fe_order: int = 3,
                use_cache: bool = True, freqs: str = "") -> str:
    """FEM で CLN ラダーを構築します (CLN_A_Phi / CLN_T_Omega)。

    formulation: A_Phi / T_Omega。shape: cylinder (mode E / H / Hn) /
    sphere (mode H10) / sphere_one_eighth (1/8 球、mode H10)。
    標準条件 (nmax=8, fe_order=3) の結果は Fem/fem_ladders.json に
    キャッシュされ、あれば読み込みます。無ければ構築に数分かかります。
    freqs を渡すと、解析の厳密 Z との比較も付けます。
    """
    form = {"A_Phi": "CLN_A_Phi", "T_Omega": "CLN_T_Omega",
            "CLN_A_Phi": "CLN_A_Phi", "CLN_T_Omega": "CLN_T_Omega"}[formulation]
    tag = _fem_tag(shape, mode)
    t0 = time.time()
    R, L, src = _fem_ladder(form, tag, nmax, fe_order, use_cache)
    dt = time.time() - t0
    head = (f"[{form} / {_title(shape if shape != 'sphere_one_eighth' else 'sphere', mode, 1)}"
            f"{' (1/8球)' if shape == 'sphere_one_eighth' else ''}] "
            f"{nmax}段, feOrder={fe_order}, "
            f"{'キャッシュから読み込み' if src == 'cache' else f'構築 {dt:.0f} 秒'}")
    lines = [head,
             "R = " + ", ".join(f"{k}: {R[k]:.6g}" for k in sorted(R)),
             "L = " + ", ".join(f"{k}: {L[k]:.6g}" for k in sorted(L))]
    if freqs:
        import math

        ana_shape = {"cyl_E": ("cylinder", "E", 1), "cyl_H": ("cylinder", "H", 1),
                     "cyl_Hn": ("cylinder_hn", "H", 1),
                     "sph_H10": ("sphere", "H", 1),
                     "sph8_H10": ("sphere", "H", 1)}[tag]
        obj, Ra, La, E, H, Z = _build_ana(*ana_shape, 8)
        lines.append("f [Hz] | Z_exact (解析) | Z_ladder (FEM) | 相対差")
        for f in _parse_freqs(freqs):
            ze = _exact_Z(obj, Z, f)
            zl = _ladder_Z(R, L, 2j * math.pi * f)
            rel = abs(zl - ze) / abs(ze) if ze != 0 else float("nan")
            lines.append(f"{f:g} | {ze.real:.6g}{ze.imag:+.6g}j | "
                         f"{zl.real:.6g}{zl.imag:+.6g}j | {rel:.3g}")
    return "\n".join(lines)


if __name__ == "__main__":
    mcp.run()
