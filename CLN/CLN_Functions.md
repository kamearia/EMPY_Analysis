# CLN クラス群 機能説明

Cauer Ladder Network（CLN）法のプログラム一式の構成と、各クラスの機能をまとめる。
対象は本フォルダ（`CLN/`）のノートブック群である。

## ファイル構成

| ファイル | 内容 |
|---|---|
| `CLN.ipynb` | 基底クラス `CLN` と、表示・プロット用メソッド群 |
| `CLN_Extention.ipynb` | 展開点付き CLN の基底クラス `CLN_Extention` |
| `Analytic/CLN_Plane.ipynb` | 平板クラス `CLN_Plane` |
| `Analytic/CLN_Cylinder.ipynb` | 円柱クラス `CLN_Cylinder` |
| `Analytic/CLN_Cylinder_Hn.ipynb` | 円柱 Hn クラス `CLN_Cylinder_Hn` |
| `Analytic/CLN_Sphere.ipynb` | 球クラス `CLN_Sphere` |
| `Fem/Models.py` | FEM 用メッシュモデル（後述） |
| `Fem/CLN_Fem.ipynb` | FEM 共通基底 `CLN_Fem` |
| `Fem/CLN_A_Phi.ipynb` | A−φ 定式化 `CLN_A_Phi` |
| `Fem/CLN_T_Omega.ipynb` | T−Ω 定式化 `CLN_T_Omega` |
| `Fem/CLN_Type2.ipynb` | FEM 展開点付き `CLN_Type2`, `CLN_Type2_A` |
| `Fem/CLN_Type2_T.ipynb` | T 法版 `CLN_Type2_T` |
| `Fem/CLN_Extension_Type2_A_Phi.ipynb` | `CLN_Type2_A_Phi` |

メソッドの一部は、クラス本体とは別のセルで関数として定義し、
`CLN.plot_Z = plot_Z` のように後からクラスへ付ける方式になっている
（`plot_Z`, `plot_Z_stages`, `draw_causer_circuit`, `draw_tile_map`,
`plot_arrows`, `remove_divergence` など）。

## 共通の使い方

```python
cln = CLN_Cylinder('E')              # モードとパラメータを指定
cln.formulationE()                   # 定式化（解析解・支配方程式を表示）
R, L, E, H, Z = cln.buildCLN('E_H', nmax=8)   # ラダー構築
cln.plot_Z(Z)                        # インピーダンスの周波数特性
cln.plot_EH()                        # 固有関数の分布
cln.displayZ(Z)                      # Z_CLN(s) を連分数形で表示
```

- パラメータは `params` 辞書で上書きできる。既定値は
  `a = 0.01`（半径または半厚）, `sigma = 1e6` S/m, `mur = 1`。
- `buildCLN(variable, nmax=8, by_integ=False)` の `variable` は構築法の選択：
  - `'E_H'`：静電場・静磁場ステップの繰り返し（E/H 法）。戻り値 `(R, L, E, H, Z)`
  - `'A'`：A 法（ベクトルポテンシャル経由）。戻り値 `(R, L, A, E, H, Z)`
  - `'T'`：T 法。戻り値 `(R, L, T, E, H, Z)`
- 結果は戻り値のほか、属性 `self.R, self.L, self.E, self.H, self.Z` にも残る。
  いずれも**段番号をキーとする辞書**である。
- 段番号の規則：E モードでは E が偶数段・H が奇数段、H モードではその逆。
  R は E 型段、L は H 型段に対応する（E モードでは R が偶数、L が奇数）。

## 基底クラス CLN（CLN.ipynb）

サブクラスが形状ごとの静場ソルバ
（`solveAmpere`, `solveFaraday`）と
エネルギー内積（`Vintegrate`, `We`, `Wh`）を実装し、
基底クラスがそれらを使ってラダーを組み立てる。
A 法・T 法の静場ソルバ `solveCurlCurl_A` / `solveCurlCurl_T` は
基底クラスに共通化されており、サブクラスは方程式の係数・境界条件・
場の構成だけを与える（後述）。

### 構築

| メソッド | 機能 |
|---|---|
| `buildCLN(variable, nmax, by_integ)` | 構築法を振り分ける入口 |
| `buildCLN_E_H(nmax, by_integ)` | E/H 法による構築 |
| `buildCLN_A(nmax, by_integ)` | A 法による構築 |
| `buildCLN_T(nmax, by_integ)` | T 法による構築 |
| `calc_exact_Z(omega)` | 厳密解 Z の数値評価（記号式を lambdify） |
| `get_exact_Z_symbolic()` | 厳密解 Z の記号式（サブクラスが実装） |
| `displayParameters()` | パラメータ表示 |

### 静場ソルバ（A 法・T 法）

静的ステップの解法はコンストラクタ引数 `solver` で切り替える
（全解析クラス共通、A 法・T 法とも）。

| メソッド | 機能 |
|---|---|
| `solveCurlCurl_A(J, Es, Hs=0)` | A 法。`self.solver` で下の2つを振り分ける入口 |
| `solveCurlCurl_Series_A(J, Es, Hs=0)` | 単項式級数（未定係数法）による解法。`solver='series'`（既定）。静的方程式 $A_z'' + (p/x) A_z' + (q/x^2) A_z = -\mu J$ を特解 d x^(m+2) と同次解の正則解の和で解く。失敗時は dsolve 版へフォールバック |
| `solveCurlCurl_Dsolve_A(J, Es, Hs=0)` | dsolve による解法。`solver='dsolve'`。基底クラス版は Ampere＋Faraday の2段構え。CLN_Cylinder_Hn / CLN_Sphere は2階方程式を直接 dsolve する版に差し替え |
| `_A_series_params()` | 方程式の (p, q) を返す（サブクラスが実装）。平板 (0,0)、円柱 E (1,0) / H (1,−1)、円柱 Hn (1,−n²)、球 (2,−n(n+1)) |
| `_A_series_bc(Az, Es, Hs)` | 未定係数を決める境界条件のリスト（サブクラスが実装） |
| `_A_series_H(Az)` | Az から H を構成する（サブクラスが実装） |
| `solveCurlCurl_T(B, Es, Hs=0)` | T 法。`self.solver` で下の2つを振り分ける入口 |
| `solveCurlCurl_Series_T(B, Es, Hs=0)` | 単項式級数による解法。`solver='series'`（既定）。Faraday＋Ampere の2ステップを級数で解く。失敗時は dsolve 版へフォールバック |
| `solveCurlCurl_Dsolve_T(B, Es, Hs=0)` | dsolve による解法。`solver='dsolve'`。Faraday＋Ampere の2段構え（従来の実装） |
| `_T_series_faraday(B, Es)` | Faraday ステップ（curl E = −B）を級数で解く（サブクラスが実装） |
| `_T_series_ampere(J, Hs)` | Ampere ステップ（curl T = J）を級数で解く（サブクラスが実装）。Hn・球は A 法と同型の2階方程式を `_series_ode_solve` で解く |
| `_series_ode_solve(rhs, p, q, bc_eqs)` | $y'' + (p/x) y' + (q/x^2) y = \mathrm{rhs}$ の単項式 ansatz 共通カーネル |
| `_series_integrate(expr, x)` / `_series_integrate_r(expr, x)` | 単項式ごとの積分 ∫expr dx / (1/x)∫x·expr dx |
| `_vintegrate_mono(integrand, wpower)` | $\int_0^a \mathrm{integrand} \cdot x^{\mathrm{wpower}} dx$ を単項式ごとに計算する（解析クラスの `Vintegrate` が使う。単項式の和でない場合は None を返し、`sp.integrate` に落とす） |
| `_mono_terms(expr, x)` | 式を x の単項式の (係数, 指数) リストに分解する

### 表示・プロット

| メソッド | 機能 |
|---|---|
| `plot_Z(Z, freq_list=None)` | Z の周波数特性。厳密解と CLN を重ねる。H / H10 モードでは実効透磁率 μ_r = Z/(s·a·μ) で表示 |
| `plot_Z_stages(nmax, freq_list, R_dict, L_dict)` | 段数を 0…nmax で打ち切った各 Z をまとめて比較 |
| `plot_EH(z_points=200)` | 固有関数 E, H の ξ 分布。球・Hn では Hθ（実線）と Hr（破線）を併記 |
| `plot_arrows(e_stage, h_stage, elev, azim, save)` | 固有関数を形状の投影図上に矢印で描く（後述） |
| `displayZ(Z)` | Z_CLN(s) を R_c = 1/(aσ), L_c = aμ と κ 一覧つきの連分数形で表示 |
| `displayE(E)` / `displayH(H)` | 固有関数を多項式形で表示 |
| `DisplayLR()` | R, L の一覧表示 |
| `draw_causer_circuit(nmax)` | Cauer ラダー回路図を描く |
| `draw_tile_map(R_dict, L_dict, nmax, freq, s0, title)` | インピーダンスのタイルマップを描く |

## 解析クラス（Analytic/）

### CLN_Plane（平板）

- 座標は厚さ方向 x（半厚 a、中心 0）。モード `'E'` / `'H'`。
- `formulationE`（A 法）/ `formulationH`（T 法）が解析解を与える。
  厳密解は E モードで Z = (k/σ)coth(ka)、H モードで (k/σ)tanh(ka)（k = √(sμσ)）。
- 固有関数は ξ の多項式（例：E モードで E_0 = 1, H_1 = x/a,
  E_2 = −1/2 + 3x²/(2a²)）。

### CLN_Cylinder（円柱）

- 座標は半径 r。モード `'E'` / `'H'`（軸対称）。
- 厳密解はベッセル関数形：E モード Z = (k/σ)I_0(ka)/I_1(ka)、
  H モード Z = (k/σ)I_1(ka)/I_0(ka)。
- 固有関数の例（E モード）：E_0 = 1, H_1 = r/a, E_2 = −1 + 2r²/a²,
  H_3 = −2r/a + 3r³/a³。

### CLN_Cylinder_Hn（円柱 Hn）

- 横磁界（断面内の一様磁界）に対するモード。`CLN_Cylinder_Hn('H', n_theta)`。
- 角度依存は E_z = e(r)cos(nθ), H_r = Hr(r)sin(nθ), H_θ = Hθ(r)cos(nθ)。
  H の各段は `(Hr, Hθ, 0)` の配列で保持される。
- 静場ソルバは全解析クラス共通で `solver='series'`（単項式級数、既定）または `'dsolve'`。
- 厳密解は Z = (k/σ)I_n(ka)/I_n'(ka)。

### CLN_Sphere（球）

- `CLN_Sphere('H', n_sph)`。H モードのみ。族の名前は Hnm で、
  ラダーは n のみで決まる（m は角度パターンのみ）。
  一様磁界の場合は H10（n=1）。
- 角度依存はルジャンドル関数：H_r ∝ P_n(cosθ), H_θ ∝ w(θ) = dP_n/dθ、
  E_φ ∝ w(θ)。H の各段は `(Hr, Hθ, 0)` の配列、E は φ 成分の
  動径プロファイル（例：n=1 で E_1 = r/a、n=2 で E_1 = r²/a²）。
- 厳密解は球ベッセル関数形
  Z = sμa·j_n(κa) / (κa·j_{n−1}(κa) − n·j_n(κa))、κ = √(−sμσ)。

## 展開点付き CLN（CLN_Extention）

`CLN_Extention(CLN)` は、上の解析クラスを形状ごとに継承して使う
（内部で級数計算を行う汎用実装を含む）。

| メソッド | 機能 |
|---|---|
| `buildCLN_s0(s0, n_elem=9, order=16, dps=70, source='field', ltype=2)` | 実軸上の展開点 s0 で Z を展開。`ltype=2` が Type 2（Z 自体を展開、初段 R_p = Z(s0)）、`ltype=1` が Type 1（Z/s を展開、初段 L_0 = Z(s0)/s0） |
| `buildCLN_A_s0(...)` | 場レベルの展開点付き構築（Kuriyama らの方式） |
| `buildCLN_multi(pc, dps=70)` | 代数的な多点展開（pc は展開点と要素数の指定） |
| `buildCLN_A_multi(pts, n_a, ...)` | 場レベルの多点展開 |
| `Z_s0(s, n_elem)` / `Z_multi(s)` / `Z_A_multi(s)` | 構築したラダーの Z 評価 |
| `plot_Z_s0(freq_list, counts)` | 要素数を変えた Z_s0 の比較プロット |
| `plot_Z_s0_real(s_list, nmax)` | 実軸上での Z の比較 |
| `display_s0()` / `display_multi()` / `display_A_s0()` / `display_A_multi()` | 構築結果の表示 |
| `exact_Z_mp()` | 多倍長精度（mpmath）による厳密解 Z |
| `taylor_Z_field(s0, order, M)` | 場の Taylor 係数（級数項数 M=40 が既定） |

## FEM クラス（Fem/）

### Models.py

| クラス | 内容 |
|---|---|
| `Meshed_Model` | メッシュモデルの基底 |
| `Cylinder_Model` | 円柱導体モデル。境界は側面 `conductorBND`、底面 `in`、上面 `out` |
| `Sphere_Model` | 球モデル（全面 `conductorBND`） |
| `Sphere_One_eighth_Model` | 球の 1/8（第一オクタント）モデル。切断面 `cutX/cutY/cutZ` |

### CLN_Fem（共通基底）

- `Build(nmax=8, feOrder=3, out=None, **kwargs)` が入口。
  結果は戻り値ではなく属性（R, L, E, H, Z）に格納される。
- `Vintegrate`, `Rcross`, `Lcross`：エネルギー内積と段間の直交性計算。
- `CheckOrthogonality()`：固有関数の直交性チェック。
- `formulation()`：厳密解 Z（球では besseli を使用）。

### CLN_A_Phi / CLN_T_Omega

- それぞれ A−φ / T−Ω 定式化で静場ステップを FEM で解く。
  `buildCLN` が両モード（E/H）・Hn・球を共通に処理する。
- A_Phi：`solveCurlCurl_A` + `solveDivJ`（ゲージ）。
  T_Omega：`solveDivB`（初期 H）+ `solveCurlCurl_T`。

### CLN_Type2 系（FEM 展開点付き）

- `CLN_Type2(CLN_Extention)`：FEM の場を使った展開点付き CLN。
  `Build`, `SolveInitial`, `SolveStage`, `Gauging` ほか、
  表示用に `PlotImpedanceGraph`, `DrawLadderCurcuit`, `DrawImpedanceMap`,
  `plot_EH` を持つ。
- `CLN_Type2_A`（A 法）、`CLN_Type2_T`（T 法）、`CLN_Type2_A_Phi` が派生。
- 注意：Type 2 の T 法は s0 が小さいと収束が非常に悪い。
  s0 = 0 では `CLN_T_Omega`（通常の CLN）を使うこと。

## plot_arrows（固有関数の矢印図）

`cln.plot_arrows(e_stage, h_stage)` で、buildCLN 済みの固有関数の組を
形状の投影図（3D 表示）の上に矢印で描く。

- 色は場で分ける：E は赤、H は青。符号は矢印の向きで表す。
- 式（動径プロファイル）は図の下にキャプションとして表示する。
- 対応形状：平板（E/H）、円柱（E/H、Hn）、球（H、m=0）。
  段の偶奇が分布の偶奇に対応し、偶数段の場が軸方向、
  奇数段の場が直交方向になるよう自動で振り分ける。
- 球と Hn では H の (Hr, Hθ) 両成分を角度パターンと合成して描く。
- `save='file.png'` を付けると図をファイルにも保存する。
- 使用例：円柱 E で `plot_arrows(0, 1)` / `plot_arrows(2, 3)`、
  円柱 H・球・Hn で `plot_arrows(1, 0)`。
