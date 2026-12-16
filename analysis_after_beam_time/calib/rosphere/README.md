# ROSPHERE の γ 線エネルギー校正

`analysis_after_beam_time` で ROOT を起動します。第1引数が Cs、第2引数が Co のラン番号です。

```cpp
.x calib/calibrate_rosphere.C+(76,67)
.x calib/calibrate_rosphere.C+(76,67,true)
```

- 1行目は Cs-137 の 0.661657 MeV と Co-60 の 1.173228、1.332492 MeV で一次校正します。
- 2行目は上記の一次校正を行い、4.438 MeV と、条件を満たす場合に限り 8.999 MeV を加えて二次校正します。C1 は未使用です。

引数をすべて指定する例です。第4引数は解析済みの run ファイルの場所、第5引数は高エネルギー線源の場所、第6引数は新しく作る出力先です。

```cpp
.x calib/calibrate_rosphere.C+(76,67,true,"../analysis/rootfile","data/Po-Be-Ni_run","calib/rosphere/results/test01")
```

既存ディレクトリには上書きしません。入力の run0076.root と run0067.root には tree の id_labr と adc_labr が必要です。Po-Be-Ni は指定ディレクトリ直下の全 ROOT ファイルから ROSPHERE の各グループの adc ヒストを合算します。ADC は 0–16000 の1000ビンです。線源以外のファイルは混ぜないでください。

## 出力

通常は results/Cs0076_Co0067 または results/Cs0076_Co0067_PoBeNi 以下に作ります。今回の検証結果は results/verified/ 以下にあります。

- fits.pdf は検出器ごとのピーク、校正曲線、残差です。赤線が校正対象、緑線がエスケープ候補です。
- fits.root は検出器ごとのディレクトリに元のヒスト、関数、校正グラフ、残差、キャンバス fits を保存します。
- peaks.tsv はフィットを試みたピークの中心値、誤差、幅、収束状態、採用の有無と残差です。used は表示中の最終校正式に使った点を示します。
- calib_param.txt は一次係数です。高エネルギー校正時の coefficients.tsv は二次係数です。scheme は採用点数で、0 は未使用または失敗です。Ni を採用できない場合は4点、4.438 MeV が不合格なら二次係数は無効です。
- 採用する場合は analysis_config.hpp の rosphere_calibration に選んだ表のパスを設定し、make analyzer を実行します。

## ピークの選択

各ピークはガウス関数と一次背景でフィットします。Co の高い方は低い方から予想した ADC の近傍に限定します。一次校正は ADC 誤差を用い、二次校正は各点の重みを等しくします。
Ni は4点校正で 7–9.28 MeV の候補を探索します。全吸収とエスケープ候補の有意性がともに5以上で、間隔が4点校正で 0.39–0.63 MeV、5点校正で 0.42–0.60 MeV となる組のうち最高エネルギーの候補を採ります。エスケープ候補は同定の補助にのみ使います。近接線の混入までは識別できないため、採用前にスペクトルを確認してください。

実装は input.hpp に入力、fit.hpp にピーク選択と校正、report.hpp に表示と保存を分けています。元の Cs・Co 処理は ../labr/log/run0067_run0076_fit.C、比較した高エネルギー係数は ../labr/param/Cs_Co_4438_Ni_pair_candidates/coefficients.tsv です。
