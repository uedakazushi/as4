# v19後の作業：全域rankの停滞と比率根の射影化

2026-11-11 JST。分類到達点はv19。以下は新しい全域分類定理ではない。

## 元Qの全域rank

`first_I_uniform_cubic_rank.py` はS21単元だけを使う行消去を試した。
単独の単元pivotではQ2の11段で止まり、単変数Bezout行結合で12段、
二変数の列イデアルから正の行結合を得て13段まで進んだ。
続く二列の小さいGroebner探索は各30秒上限で停止した。
全15/117段の証明書はなく、S21全域のQ2/Q3rankは結論しない。
行結合を追加する方法は元行空間に属する行を追加するので正しいが、
元行列の一つの単元小行列式を構成したと読み替えない。

別方法 `first_I_quadratic_minor_probe.py` は15次小行列式をBareiss法で厳密計算した。
得た一個は双次数(37,21)、360項、S21単元ではなかった。
その記録は `research/experiments/checkpoint_20261111_uniform_rank/quadratic_minor_report.json`。
中間pivotの非単元性ではなく最終detを検査したが、全域rank証明には届いていない。
これらの停止を名前だけ変えて繰り返さない。

## 比率根が無限遠に移る閉係数

v19の比率pencilを `E^h(s,t)=s E1+t E0` と斉次化する。
三例外の根は `(s:t)=(-beta_i:alpha_i)` であり、alpha_i=0もこの表示で扱える。
元のkernel_imagesと全65正所属恒等式は多項式frameで与えられている。
その正規化m1をMとすると、実際のm0,m1はいずれもパラメータ多項式倍のMである。
従ってM=0から両標識が零になるために、そのパラメータ倍が非零である必要はない。
同様に、Praw=lambda*Pnormalizedなので、P可逆候補ではPnormalizedも非零となる。
Pの正規化倍の非消滅を独立に仮定する必要はない。

反射後の第2、第3根が無限遠になる元の係数はそれぞれ

* tau=(1+2k-3k²)/k;
* tau=(8+4k)/(1+k)。

F15/F38との交点をこの有理表示で厳密に一変数化し、
S21外と既証の三乗根枝を除くと、既約数体の次数は順に21,44,20,50となった。
合計135係数対候補であり、同型類数ではない。
全係数は `research_inputs/first_I_projective_infinity_intersections.json`。
AS排除自体はこの計算だけから結論しない。

`first_I_reflected_regular_points.pencil_gates(...,projective=True)` は
斉次根を直接使い、無限遠rank6やraw m1内容の非消滅を追加仮定しない。
有限体の一般点で第2根・第3根が無限遠になる二例は検査を通過した。
`first_I_projective_infinity_points.py` で四数体ごとの正則性証拠を探索中。
成功した場合は、数体の既約性と非零整数証拠、元の標数零恒等式を合成して、
それらの全閉係数対をAS排除する本文・検算器を作る。

v19の全19必要検証は `build/cloud-codex/20261111T155827_task_6e67e858/report.json` でPASS。
現行四PDF・日付付きPDF・再開bundleも更新済み。
