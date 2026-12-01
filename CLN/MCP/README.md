# CLN MCP サーバ

CLN（Cauer Ladder Network）のノートブックを MCP の道具（ツール）として
公開するサーバ。AI クライアントから CLN の計算を呼び出せる。

## ファイル

| ファイル | 内容 |
|---|---|
| `cln_server.py` | 現行の CLN（`../CLN` フォルダ）を使うサーバ。ツール `run_cln_cylinder` |
| `cln_server_old.py` | 旧版のフラット配置（`../CLN Analytic` フォルダ）を使うサーバ。ツール `run_cln_cylinder_old` |
| `test_cln_client.py` | `cln_server.py` を起動してツールを呼ぶテスト用クライアント |

どちらのサーバも、円柱の CLN ラダー（R, L）を E / H 両モードで計算して返す。
結果は両者で一致する。

## 動かし方

必要なもの: Python 環境（sympy, scipy, matplotlib, ipython が入ったもの。
CLN のノートブックが動く環境そのまま使える）と、MCP ライブラリ。

```
pip install "mcp<2"
python test_cln_client.py
```

サーバ単体では `python cln_server.py`（stdio で待ち受ける）。

## CLN の場所

サーバは CLN のノートブックの場所を環境変数 `CLN_DIR` で受け取る
（`CLN.ipynb` のあるフォルダ）。未指定のときの既定は、
このファイルからの相対位置で `cln_server.py` が `../CLN`、
`cln_server_old.py` が `../CLN Analytic`。

初回呼び出し時はノートブックの読み込みに数十秒かかる。
