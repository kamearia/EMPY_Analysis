# cln_server.py を起動して run_cln_cylinder を呼ぶテスト用クライアント
import asyncio
import os
import sys

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client


async def main() -> None:
    env = dict(os.environ)
    # CLN の場所はサーバ側の既定 (親フォルダ = CLN フォルダ) が使われる。
    # 変えたいときは環境変数 CLN_DIR をここで指定する。
    params = StdioServerParameters(
        command=sys.executable, args=["cln_server.py"], env=env
    )
    async with stdio_client(params) as (read, write):
        async with ClientSession(read, write) as session:
            await session.initialize()
            tools = await session.list_tools()
            print("使えるツール:", [t.name for t in tools.tools])
            r = await session.call_tool("run_cln_cylinder", {})
            print(r.content[0].text)


if __name__ == "__main__":
    asyncio.run(main())
