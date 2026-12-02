# CLN MCP サーバ

CLN（Cauer Ladder Network）のノートブックを MCP の道具（ツール）として
公開するサーバ。AI クライアントから CLN の計算を呼び出せる。

## ファイル

| ファイル | 内容 |
|---|---|
| `cln_server.py` | 解析 CLN と FEM CLN の全機能を公開するサーバ（下表） |
| `test_cln_client.py` | `cln_server.py` を起動してツールを呼ぶテスト用クライアント |

## ツール一覧

| ツール | 内容 |
|---|---|
| `run_cln_ladder` | 解析ラダー。形状 plane / cylinder / cylinder_hn / sphere、モード、次数 n、段数を指定 |
| `cln_impedance` | 解析の厳密 Z とラダー Z を周波数ごとに比較 |
| `cln_eigenfunctions` | 固有関数 E / H の数式を段ごとに返す |
| `run_cln_plane_s0` | 平面 E の展開点つきラダー（代数抽出、Type 1 / 2） |
| `run_cln_plane_s0_field` | 平面 E の展開点つきラダー（場レベル、Kuriyama 型） |
| `run_cln_plane_multi` | 平面 E の多点近似ラダー（代数） |
| `run_cln_fem` | FEM ラダー（CLN_A_Phi / CLN_T_Omega、円柱 E/H/Hn・球 H10・1/8 球）。freqs を渡すと解析の厳密 Z との比較も付く |

標準条件は a=0.01, sigma=1e6, mu=mu0（ノートブックの既定のまま）。

FEM の標準条件（8段、feOrder=3）の結果は `../Fem/fem_ladders.json` に
キャッシュされ、あれば読み込みます。無ければ構築に数分かかります
（再計算したい場合はそのファイルを削除）。

展開点つきの s0=0 は移行した場の展開が退化するため、通常の CLN
（s=0 の級数からの抽出）で代替します。場レベル版は s0>0 専用です。

## 動かし方

必要なもの: Python 環境（sympy, scipy, matplotlib, ipython が入ったもの。
CLN のノートブックが動く環境そのまま使える）と、MCP ライブラリ。
FEM ツールには FEM ノートブックが動く環境（NGSolve と EMPY_Solver、
include/MatrixSolver.py）も必要。

```
pip install "mcp<2"
python test_cln_client.py
```

サーバ単体では `python cln_server.py`（stdio で待ち受ける）。

JupyterLab のターミナルから動かすときは、使う Python 環境の
python.exe を直接指定するのが確実（PowerShell では venv の
activate が効かないことがある）。例（env2604 の場合）:

```
C:\EMPY\EMPY_Analysis\env2604\Scripts\python.exe test_cln_client.py
```

JupyterLab のノートブックのセルから呼ぶときは、別プロセスで実行する
（セル内では asyncio がそのまま動かないため）。出力は capture_output で
受け取ること（子プロセスの出力はセルには直接出ない）。文字コードは
cp932 で受けないと日本語が文字化けする。

```python
import sys, subprocess
r = subprocess.run([sys.executable, "test_cln_client.py"],
                   cwd=r"C:\EMPY\EMPY_Analysis\CLN\MCP",
                   capture_output=True, text=True,
                   encoding="cp932", errors="replace")
print(r.stdout)
```

## CLN の場所

サーバは CLN のノートブックの場所を環境変数 `CLN_DIR` で受け取る
（`CLN.ipynb` のあるフォルダ）。未指定のときの既定は、このファイルの
親フォルダ（CLN フォルダそのもの）。

解析側のノートブックはサーバ起動時に読み込む（数秒）。FEM 側は
初回のツール呼び出し時に読み込む。
