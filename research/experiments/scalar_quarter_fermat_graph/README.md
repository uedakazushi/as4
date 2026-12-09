# Fermat 一点射影の残余計算（未解決の実験）

二主チャートの正則性・排除は未解決。本ディレクトリを分類定理の証拠に用いていない。
`degree_four_span_probe.py` は五つの固定有理模型で、原始八次Pfaffianの次数四係数空間に
対称Pfaffianと一次式の積が入る次元を正確に計算する。二主チャートの試点では8本・9本の必要一次式を得たが、有限試点から全域を結論しない。

`residue_reduction.py` は公開済みの全値九次元核を読み、分母を既知の単位パラメータだけで払って
全495個の八次PfaffianをFLINT多変数多項式として再構成する。
その次数四係数ベクトルを、明記した単位だけをピボットに使って還元する。
局所化多項式演算は、既存のGaussian有理関数バックエンドと独立に56件・168件照合した。
実験結果は二主チャートで151・181ピボットの後に単位ピボットがなくなり、
残余像はいずれも九次元となった。これだけでは排除できない。時間を延ばして同じ単位ピボット手順を繰り返しても改善しない。

意図した判定は、全元PfaffianのイデアルをI、対称PfaffianをPとして、
P*v_j-R_jがIに入るように全9座標を還元し、P(R_0,...,R_8)=0を示すことである。
成立すれば三次斉次性からP^4がIに入り、P非零の階数六候補を排除できる。
現在の単位ピボット還元では成立を示せていない。
次は残る係数ベクトルをQQ[x,y]の加群として処理するか、非単位係数を持つ関係も組み合わせる。
補助的な係数体での像の因数分解に任意分母を使う場合でも、最終P(R)=0を既知単位だけで分母を払った多項式恒等式として確認する必要がある。

再生（リポジトリルートから）：

```bash
.venv/bin/python research/experiments/scalar_quarter_fermat_graph/degree_four_span_probe.py
.venv/bin/python research/experiments/scalar_quarter_fermat_graph/residue_reduction.py two_mixed_open
.venv/bin/python research/experiments/scalar_quarter_fermat_graph/residue_reduction.py three_mixed
```

全て厳密演算で、浮動小数点や有限体の仮定には依存しない。出力はworkへ保存する。
