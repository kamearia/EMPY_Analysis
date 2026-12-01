# CLN を道具として公開する MCP サーバー
# ツール run_cln_cylinder_old: CLN_Cylinder.ipynb のクラスを使い、
# 円柱の CLN ラダー (R, L) を E / H 両モードで計算して返す。
#
# 使い方:  python cln_server.py   (stdio)
# CLN の場所は環境変数 CLN_DIR で指定する (CLN.ipynb のあるフォルダ)。
# 未指定なら、このファイルの親フォルダにある CLN Analytic フォルダ
# (../CLN Analytic、旧版のフラット配置) を使う。
import json
import os
import textwrap

os.environ.setdefault("MPLBACKEND", "Agg")

from mcp.server.fastmcp import FastMCP

CLN_DIR = os.environ.get(
    "CLN_DIR",
    os.path.normpath(
        os.path.join(
            os.path.dirname(os.path.abspath(__file__)), "..", "CLN Analytic"
        )
    ),
)
ANALYTIC_DIR = CLN_DIR  # 旧版はフラット配置

mcp = FastMCP("cln")


def _load_namespace():
    """CLN.ipynb と CLN_Cylinder.ipynb のクラス定義を実行した名前空間を返す。"""
    import IPython.display as ipd

    ipd.display = lambda *objs: None  # サーバー内では表示は捨てる

    ns = {"__name__": "__main__"}

    def exec_nb(path, skip_run_line=False):
        nb = json.load(open(path))
        for c in nb["cells"]:
            if c["cell_type"] != "code":
                continue
            src = "".join(c["source"])
            if skip_run_line:
                src = "\n".join(
                    ln for ln in src.split("\n")
                    if not ln.strip().startswith("%run")
                )
            if src.strip():
                exec(compile(textwrap.dedent(src), path, "exec"), ns)

    cwd = os.getcwd()
    os.chdir(ANALYTIC_DIR)  # ノートブック側の相対探索に合わせる
    try:
        exec_nb(os.path.join(CLN_DIR, "CLN.ipynb"))
        exec_nb(os.path.join(ANALYTIC_DIR, "CLN_Cylinder.ipynb"),
                skip_run_line=True)
    finally:
        os.chdir(cwd)
    return ns


_NS = None


def _get_ns():
    global _NS
    if _NS is None:
        _NS = _load_namespace()
    return _NS


def _fmt(d, cln):
    parts = []
    for k in sorted(d):
        v = d[k]
        num = float(v.subs(cln.subs_parameters))
        parts.append(f"{k}: {v} = {num:.6g}")
    return ", ".join(parts)


@mcp.tool()
def run_cln_cylinder_old() -> str:
    """円柱導体の CLN ラダーを E モードと H モードで計算します (8段, a=0.01, sigma=1e6, mu=mu0)。"""
    ns = _get_ns()
    CLN_Cylinder = ns["CLN_Cylinder"]
    lines = []
    for mode in ("E", "H"):
        cln = CLN_Cylinder(mode)
        if mode == "E":
            cln.formulationE()
        else:
            cln.formulationH()
        R, L, E, H, Z = cln.buildCLN("E_H", nmax=8)
        lines.append(f"[{mode} mode] R = {_fmt(R, cln)}")
        lines.append(f"[{mode} mode] L = {_fmt(L, cln)}")
    return "\n".join(lines)


if __name__ == "__main__":
    mcp.run()
