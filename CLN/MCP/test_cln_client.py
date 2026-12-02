# cln_server.py を起動してツールを呼ぶテスト用クライアント
# 解析ラダー・インピーダンス・展開点つき・FEM の各ツールを一通り呼ぶ。
import asyncio
import os
import sys

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

CALLS = [
    ("run_cln_ladder", {"shape": "cylinder", "mode": "E"}),
    ("run_cln_ladder", {"shape": "cylinder", "mode": "H"}),
    ("run_cln_ladder", {"shape": "plane", "mode": "E"}),
    ("run_cln_ladder", {"shape": "sphere", "n": 1}),
    ("cln_impedance", {"shape": "cylinder", "mode": "E",
                       "freqs": "1,100,10000"}),
    ("run_cln_plane_s0", {"s0": 1000.0, "ltype": 1}),
    ("run_cln_plane_multi", {"points": "0:9"}),
    # FEM はキャッシュ (Fem/fem_ladders.json) があれば即答する。
    # 無い場合は構築に数分かかる。
    ("run_cln_fem", {"formulation": "A_Phi", "shape": "cylinder",
                     "mode": "E"}),
]


async def main() -> None:
    env = dict(os.environ)
    # CLN の場所はサーバ側の既定 (このファイルの親フォルダ = CLN フォルダ)
    # が使われる。変えたいときは環境変数 CLN_DIR をここで指定する。
    params = StdioServerParameters(
        command=sys.executable, args=["cln_server.py"], env=env
    )
    async with stdio_client(params) as (read, write):
        async with ClientSession(read, write) as session:
            await session.initialize()
            tools = await session.list_tools()
            print("使えるツール:", [t.name for t in tools.tools])
            for name, args in CALLS:
                print(f"\n===== {name} {args} =====")
                r = await session.call_tool(name, args)
                print(r.content[0].text)


if __name__ == "__main__":
    asyncio.run(main())
