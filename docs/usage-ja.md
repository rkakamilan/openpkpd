# OpenPKPD 使い方ガイド（日本語）

OpenPKPD は、決定論的な薬物動態（PK）・薬力学（PD）計算を行う Python ツールキットです。
1〜3 コンパートメントの mammillary（乳頭状）モデルで IV ボーラス・定速点滴・経口一次吸収
（ラグタイム対応）・反復投与をシミュレートし、ノンコンパートメント解析（NCA）、
有界非線形フィッティング、モデル診断・比較、科学プロット、そしてローカル stdio MCP
サーバー（8 ツール）を提供します。

英語版の詳細ガイドは [installation-usage.md](installation-usage.md)、
数式・採択基準・検証内容は [scientific-methods.md](scientific-methods.md) を参照してください。

## 目次

1. [単位の規約](#単位の規約)
2. [インストール](#インストール)
3. [PK シミュレーション](#pk-シミュレーション)
4. [反復投与](#反復投与)
5. [任意時刻・任意投与スケジュール（simulate_compartments）](#任意時刻任意投与スケジュールsimulate_compartments)
6. [ノンコンパートメント解析（NCA）](#ノンコンパートメント解析nca)
7. [PD シミュレーション](#pd-シミュレーション)
8. [モデルフィッティング](#モデルフィッティング)
9. [モデル比較と診断](#モデル比較と診断)
10. [プロット生成](#プロット生成)
11. [MCP サーバーとしての利用（Claude Desktop など）](#mcp-サーバーとしての利用claude-desktop-など)
12. [制限事項と注意](#制限事項と注意)
13. [トラブルシューティング](#トラブルシューティング)

## 単位の規約

全ツール共通で以下の単位を使います。単位変換は行われないため、入力前に揃えてください。

| 量 | 単位 |
|---|---|
| 用量 | mg |
| 時間 | h（時間） |
| 濃度 | mg/L |
| クリアランス（CL, Q） | L/h |
| 分布容積（Vc, Vp） | L |
| 吸収速度定数（ka）・λz | 1/h |
| AUC | mg·h/L |
| AUMC | mg·h²/L |

数値は有限値のみ。時間は非負かつ狭義単調増加、濃度・用量は非負、
モデルパラメータ（CL・V・ka・投与間隔など）は正の値が必要です。
不正な入力は黙って補正されず、`ValueError` で明示的に拒否されます。

## インストール

Python 3.11 以上が必要です。ランタイム依存は NumPy・SciPy・Matplotlib・公式 MCP Python SDK
（stable 2.x 系）のみで、データベースや認証、ネットワークサービスは不要です。

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e '.[test]'
python -m pip check
```

動作確認:

```sh
pytest -q
python examples/reproduce.py
python examples/modeling.py
```

ライブラリとしてだけ使う場合は `'.[test]'` の代わりに `.` をインストールします。
ホームディレクトリが読み取り専用の環境では、Python や MCP クライアントの起動前に
書き込み可能なグラフィックスキャッシュを指定してください:

```sh
export MPLCONFIGDIR=/tmp/openpkpd-matplotlib
export XDG_CACHE_HOME=/tmp/openpkpd-cache
```

## PK シミュレーション

`simulate_pk(dose_mg, clearance_L_h, volume_L, ...)` は単回投与の濃度推移を返します。

```python
from openpkpd import simulate_pk

# IV ボーラス 100 mg、CL 5 L/h、Vc 50 L（AUCinf = 20 mg·h/L）
iv = simulate_pk(100, 5, 50)

# 経口投与（F=0.8、ka=1.2 /h、ラグタイム 0.5 h）
oral = simulate_pk(100, 5, 50, bioavailability=0.8, ka_per_h=1.2,
                   route="oral", lag_time_h=0.5)

# 2 時間点滴 + 2 コンパートメント（Q 10 L/h、Vp 100 L）
infusion = simulate_pk(100, 5, 50, route="infusion", infusion_duration_h=2,
                       n_compartments=2, q_L_h=10, vp_L=100)
```

主な引数:

| 引数 | 既定値 | 説明 |
|---|---|---|
| `route` | `"iv"` | `"iv"` / `"infusion"` / `"oral"` |
| `duration_h` / `n_points` | 24.0 / 201 | 0 から duration までの等間隔サンプリング |
| `n_compartments` | 1 | 1〜3。2C は `q_L_h`・`vp_L`、3C は `q2_L_h`・`vp2_L`・`q3_L_h`・`vp3_L` が必須 |
| `bioavailability` | 1.0 | (0, 1]。IV 系ルートでは 1 のみ許容 |
| `ka_per_h` / `lag_time_h` | — / 0.0 | 経口のみ。IV 系に指定するとエラー |
| `infusion_duration_h` | — | `route="infusion"` のとき必須 |

戻り値は dict で、`time_h`・`concentration_mg_L`・コンパートメント内薬物量・
マスバランス（depot・未吸収・未利用分・消失量）・`aucinf_mg_h_L`・`cmax_mg_L`・
`tmax_h`・`units`・`assumptions` を含みます。

ピーク値の性質に注意してください。1 コンパートメントの IV/経口では解析的な単回投与
ピーク（`peak_source: "analytical single-dose peak"`）ですが、多コンパートメント一般
ではサンプリング点上の推定値（ピークがサンプル間に落ちる可能性あり）です。
`peak_source` フィールドでどちらかを確認できます。

## 反復投与

`simulate_multiple_doses(dose_mg, clearance_L_h, volume_L, dose_interval_h, n_doses, ...)`
は等用量・等間隔の反復投与を重ね合わせで計算します。引数体系は `simulate_pk` と同じです。

```python
from openpkpd import simulate_multiple_doses

# 3 コンパートメント、100 mg を 12 時間ごとに 6 回
three = simulate_multiple_doses(100, 5, 50, 12, 6, n_compartments=3,
                                q2_L_h=10, vp2_L=100, q3_L_h=3, vp3_L=60)
```

⚠ IV ボーラスでは投与時刻ちょうどのサンプルは**投与直後**の値です（トラフ値ではありません）。
戻り値の `aucinf_mg_h_L` は予定された**全投与**の総曝露であり、サンプリング期間を超えた
投与分も含みます。

## 任意時刻・任意投与スケジュール（simulate_compartments）

サンプリング時刻や投与時刻を自由に指定したい場合は低水準 API を使います。

```python
from openpkpd import simulate_compartments

result = simulate_compartments(
    time_h=[0, 0.5, 1, 2, 4, 8, 12, 24],
    dose_mg=100,
    parameters={"CL": 5, "Vc": 50, "Q": 10, "Vp": 100},
    n_compartments=2, route="iv",
    dose_times_h=[0, 12],   # 任意の投与時刻（狭義単調増加）
)
```

`parameters` のキーはモデルごとに固定です:

| モデル | 必須キー |
|---|---|
| 1C | `CL`, `Vc` |
| 2C | `CL`, `Vc`, `Q`, `Vp` |
| 3C | `CL`, `Vc`, `Q2`, `Vp2`, `Q3`, `Vp3` |
| 経口（追加） | `ka`、任意で `lag_time_h` |

余分なキー・不足キーはエラーになります。計算は行列指数関数による厳密解で、
ka = ke のような固有ベクトル特異点でも破綻しません。消失は中央コンパートメント
からのみ起こります。

## ノンコンパートメント解析（NCA）

`calculate_nca(time_h, concentration_mg_L, ...)` は**実測値のみ**から NCA 指標を計算します。
C0 の逆外挿やサンプル範囲外の補間は一切行いません。

```python
from openpkpd import calculate_nca

nca = calculate_nca(
    [0, 1, 2, 4, 8, 16, 24, 48],
    [2, 1.81, 1.64, 1.34, 0.899, 0.404, 0.181, 0.0165],
    route="iv", dose_mg=100,
    integration_method="linear_up_log_down",
    terminal_selection="auto",
)
```

### 積分法

- `"linear"`（既定）: 全区間で線形台形。
- `"linear_up_log_down"`: 濃度下降区間（0 < C₁ < C₀）は対数台形、それ以外は線形。

### 終末相の選択（`terminal_selection`）

- `"fixed"`（既定）: 末尾 `terminal_points` 点（3 以上）。
- `"auto"`: Cmax 以降（点滴なら点滴終了以降）の下降末尾ウィンドウのうち、
  調整済み対数線形 R² を最大化するものを採択。
- `"manual"`: `terminal_indices` に**元の入力行の 0 始まり行番号**を指定
  （BLQ 除外後の行番号ではない点に注意）。

採択基準は「3 点以上・狭義単調減少・負の傾き・R² ≥ 0.90」。満たさない場合、
λz・半減期・AUCinf は `None` となり、理由が `terminal_diagnostics` と `warnings` に入ります。
この閾値はスクリーニング規則であり、規制上の受け入れ基準ではありません。

### BLQ（定量下限未満）の扱い

BLQ は数値から推測されません。`blq`（行ごとの bool 配列）で明示指定し、
`blq_rule` で処理を選びます:

- `"exclude"`（既定）: 該当行を除外（残りの点を補間則でつなぐ）。
- `"zero"`: 0 に置換。
- `"half_lloq"`: LLOQ/2 に置換（正の `lloq_mg_L` が必須）。

### 外挿と保留（withholding）の規則

- AUCinf / AUMCinf は外挿割合がそれぞれ **20% 以下**のときのみ報告。
- 単回投与の総曝露指標（AUCinf、MRT、CL、Vz、Vss）は**時刻 0 からのサンプリング**が前提。
- 算出できない指標は `None` で返り、理由が `warnings` に記録されます。
- 経口では CL/F・Vz/F（apparent）として `apparent_clearance_L_h`・`apparent_vz_L` に入ります。

### 反復投与区間の指標

`dose_interval_h`（と任意の `interval_start_h`）を与えると AUCtau を計算します。
**区間の両端ちょうどに実測サンプルが必要**で、補間で端点を作りません。
`steady_state=True` を明示したときのみ Ctrough・Cavg・変動指数を報告します
（定常状態は利用者の宣言であり、ツールは判定しません）。区間終端のサンプルを
Ctrough と呼ぶには、それが**次回投与前（predose）**であることが前提です。
累積率は `first_interval_auc_mg_h_L`（初回投与の同一区間 AUC）を与えたときのみ計算します。

## PD シミュレーション

`simulate_pd(concentrations, emax, ec50, ...)` は濃度—効果関係を計算します。

```python
from openpkpd import simulate_pd

pd = simulate_pd([0, 2, 10], emax=80, ec50=2)                     # Emax モデル
pd_sig = simulate_pd([0, 2, 10], emax=80, ec50=2,
                     baseline=5, hill_coefficient=2,
                     model="sigmoid_emax")                         # シグモイド Emax
```

E = baseline + Emax·C/(EC50+C)、またはシグモイド形 E = baseline + Emax·Cʰ/(EC50ʰ+Cʰ)。
即時平衡を仮定し、効果遅延・耐性・効果部位コンパートメントはありません。

## モデルフィッティング

`fit_pk_model(time_h, concentration_mg_L, dose_mg, initial_parameters, ...)` は
SciPy の有界最小二乗で濃度（対数濃度ではない）をフィットします。

```python
import numpy as np
from openpkpd import fit_pk_model

t = np.linspace(0, 24, 30)
c = 2*np.exp(-0.1*t) + np.random.default_rng(7).normal(0, 0.01, t.size)

fit1 = fit_pk_model(t, c, 100, {"CL": 4, "Vc": 40})
fit2 = fit_pk_model(t, c, 100, {"CL": 4, "Vc": 40, "Q": 5, "Vp": 30},
                    n_compartments=2)
```

主な引数:

- `initial_parameters`: フィットする全パラメータの初期値（キーは
  [simulate_compartments](#任意時刻任意投与スケジュールsimulate_compartments) の表と同じ）。
  `lag_time_h` を初期値に**含めたときだけ**ラグもフィットされます（含めなければ 0 固定）。
- `bounds`: `{"CL": [0.1, 30]}` のように `[下限, 上限]` を指定。初期値は範囲内に。
- `weighting`:
  - `"uniform"`（既定）: 等分散ガウス誤差（スケール未知）。
  - `"known_sigma"`: 観測ごとの既知の絶対標準偏差（`sigma_mg_L` が必須）。
  - `"relative"`: 観測値を重みとする**記述的** WLS。正規化尤度を持たないため
    AIC/AICc/BIC は**出ません**し、モデル比較にも使えません。
- `dose_times_h`: 反復等用量の投与時刻。省略時は時刻 0 の単回投与。
- `bioavailability`: 経口で F が外部から既知の場合に指定。**指定しない経口フィットは
  CL/F・Vc/F など apparent（見かけ）値**を推定し、結果にその旨が明記されます。
  F を他のパラメータと同時推定することはありません。

戻り値には推定値・標準誤差・95% 信頼区間・共分散・残差・収束情報・識別可能性診断
（ヤコビアンのランク・条件数・境界到達パラメータ）・対数尤度・AIC/AICc/BIC が入ります。
信頼区間は局所線形化による条件付き近似で、信頼できないフィット
（非収束・ランク落ち・条件数 > 1e8・境界到達）では**保留**されます。
収束と最小 AIC は科学的妥当性を意味しない、という注意が結果に常に付きます。

## モデル比較と診断

```python
from openpkpd import compare_pk_models, diagnose_pk_fit

comparison = compare_pk_models([fit1, fit2])
diagnostics = diagnose_pk_fit(fit1)
```

- `compare_pk_models` は**同一の観測・投与・誤差モデル**のフィット同士だけを比較します
  （データのフィンガープリントで照合され、違えばエラー）。`relative` 重み付けの
  フィットは比較不可。ΔAIC が各行に付きますが、AIC が出ないフィットの行は
  診断情報のみ残り、ランク付けされません。
- `diagnose_pk_fit` は残差構造（RMSE・平均残差・一次自己相関・Durbin–Watson）と
  パラメータの正値性を要約します。正値性チェックは生理学的妥当性の代わりには
  なりません。

## プロット生成

```python
from openpkpd import generate_pk_plots

plots = generate_pk_plots(fit1, comparison)
# PNG ファイルも保存したい場合:
plots = generate_pk_plots(fit1, comparison,
                          output_directory="/tmp/openpkpd-plots", dpi=150)
```

シミュレーション結果またはフィット結果（`profile`）と `compare_pk_models` の結果
（`comparison`）の一方または両方を渡せます。生成されるのは:

- 濃度—時間プロファイル（線形・片対数）。フィットなら実測点も重ねて表示。
- フィット時: 残差 vs 時間、実測 vs 予測。
- 比較時: ΔAIC と RMSE の棒グラフ。

画像は base64 エンコードされた PNG として返り（`images[*].data_base64`）、
外部ホスティングは不要です。片対数パネルでは濃度 0 の点は（ε を代入せず）
除外され、その旨が `warnings` に報告されます。`dpi` は 72〜300 の整数。

## MCP サーバーとしての利用（Claude Desktop など）

インストールすると `openpkpd-mcp` コマンド（ローカル stdio MCP サーバー）が
使えるようになります。HTTP サーバーではなく、MCP ホストが子プロセスとして起動して
stdin/stdout で通信します。手動で単体起動するものではありません。

### Claude Desktop の設定

**Settings → Developer → Edit Config** で `mcpServers` に追加します
（パスは自分の環境の絶対パスに置き換え）:

```json
{
  "mcpServers": {
    "openpkpd": {
      "command": "/absolute/path/to/openpkpd/.venv/bin/openpkpd-mcp",
      "args": [],
      "env": {
        "MPLCONFIGDIR": "/tmp/openpkpd-matplotlib",
        "XDG_CACHE_HOME": "/tmp/openpkpd-cache"
      }
    }
  }
}
```

Windows では `command` を `C:\\Users\\YOUR_NAME\\openpkpd\\.venv\\Scripts\\openpkpd-mcp.exe`
のような JSON エスケープ済みパスにし、キャッシュは `%TEMP%` 配下などに向けます。
保存して Claude Desktop を再起動し、`openpkpd` が接続され **8 ツール**が
列挙されることを確認してください。

### 提供される 8 ツール

| ツール | 内容 |
|---|---|
| `simulate_pk` | 1〜3 コンパートメント単回投与シミュレーション |
| `simulate_multiple_doses` | 反復等用量シミュレーション |
| `simulate_pd` | Emax / シグモイド Emax 効果計算 |
| `calculate_nca` | 実測データの NCA（診断・警告付き） |
| `fit_pk_model` | 有界非線形フィッティング |
| `compare_pk_models` | 同一データ・同一尤度のフィット比較 |
| `diagnose_pk_fit` | フィット信頼性の診断 |
| `generate_pk_plots` | PNG 埋め込みの科学プロット |

数値ツールは単位と仮定を含む構造化結果を返し、プロットツールは PNG 画像ブロックを
埋め込みで返します。

### 自然言語での依頼のコツ

投与経路・用量・モデルパラメータ・サンプリング期間・欲しい出力を単位付きで
明示します。例:

> CL 5 L/h、Vc 50 L で 100 mg を 2 時間かけて点滴静注。2 コンパートメント
> （Q 10 L/h、Vp 100 L）で 24 時間まで 2 時間ごとの濃度と仮定を報告して。

観測データは `time_h` と `concentration_mg_L` の同じ長さのペア配列で渡します。
ヘッダー行・単位の文字列・欠損値を数値配列に混ぜないでください。OpenPKPD は
文脈から用量や試験デザインを**推測しません**。足りないパラメータは科学的に
正当化できる値を利用者が与える必要があります。

## 制限事項と注意

- モデルは固定パラメータの線形 PK・中央コンパートメントからの消失・一次吸収を仮定します。
- 疎・ノイズの多い終末相、経口のフリップフロップ、未知の F、末梢ラベルの入れ替わり
  （3C）、不十分なサンプリングは識別を妨げることがあります。結果の
  `warnings` / `identifiability` を必ず確認してください。
- 打ち切りデータのフィッティング、母集団（population）モデリング、プロファイル
  尤度区間、臨床バリデーションは提供しません。
- 本ソフトウェアは研究・教育・開発用です。**個別患者の臨床投与設計の推奨は行いません。**

## トラブルシューティング

- **MCP サーバーが起動しない**: 設定した絶対パスが存在するか
  （`test -x .venv/bin/openpkpd-mcp`）、同じ仮想環境にインストールが完了しているか、
  Claude Desktop を実行するアカウントがプロジェクトの読み取りとキャッシュディレクトリ
  への書き込みをできるかを確認。依存関係を変更したら同じ仮想環境で再インストールし、
  MCP ホストを再起動します。
- **Matplotlib 関連のエラー（読み取り専用ホームなど）**: `MPLCONFIGDIR` と
  `XDG_CACHE_HOME` を書き込み可能なディレクトリに設定してから起動。
- **`ValueError` が出る**: 入力検証による意図的な拒否です。メッセージが示す条件
  （単位・正値・単調増加・パラメータキーの過不足・ルートとパラメータの整合）を
  修正してください。黙ったフォールバックはありません。
- **指標が `None` で返る**: エラーではなく、科学的根拠が足りないための保留です。
  `terminal_diagnostics` と `warnings` に理由が記録されています。
