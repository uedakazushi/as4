from pathlib import Path
import json
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(10,771)
section=r'''
\clearpage
\section*{単元を与える線形汎関数による源の分裂}
二つの担体を使う135本の源変換を実適用した。
全17514変更成分と642不変成分、三標的不変を別に確認し、実子削除後にも再生成した。
標準保存量は3530182503から2995141573バイト、分子項数は23166620から19299929へ減った。
源154本、行130本、作業消去10回は変わらず、源加減算は771回となった。
元の全源の行列は保持している。

複数の座標を同時に使う消去について、次の初等的な分裂を利用できる。
可換環 $R$、$D\in R^n$ と $R$ 線形汎関数 $\varphi:R^n\to R$ に対し、
$p=\varphi(D)\in R^\times$ が既知なら、
\[
 \Pi(V)=V-p^{-1}\varphi(V)D
\]
は $\Pi^2=\Pi$、$\Pi D=0$、$\varphi\Pi=0$ を満たす。
実際、$\varphi(D)=p$ を代入すれば各式を直接確認でき、
\[
 R^n=RD\oplus\ker\varphi
\]
となる。$D,C_1,\ldots,C_m$ が源の生成系なら、
\[
 T\in RD+\sum_i RC_i
 \quad\Longleftrightarrow\quad
 \Pi T\in\sum_i R\Pi C_i .
\]
左から右は $\Pi$ の線形性による。逆は $T-\Pi T=p^{-1}\varphi(T)D$ から従う。
$D$ を既存の源から係数1の可逆な源変換で作る場合も同じである。
個々の $\varphi$ の係数を単元と仮定する必要はなく、逆にするのは既知の $p$ だけである。

第十消去後の実源1464では、三つの実分子の $\mathbb Q[\tau]$ 線形結合が
$\tau$ になることを厳密に確認した。
実成分の有理定数と既知単元の冪を係数へ移すことで、上記の汎関数を得る。
前処理を挟む場合は、その提供源を用いて前の列を正確に復元してから評価できる。

新しい見積り器は、全源・標的の出力を標準符号化して項数・保存量・ハッシュを数える。
二小例で別の記号計算と全数値が一致し、実行列を出力しないことと負例十件の拒否も確認した。
この段階では大行列の実消去を完了とせず、全出力照合と削除後の再生成を別に必要とする。
またこの形の消去は元の全座標を保持するので、通常の一行削除とは区別する。
元の全309座標の三標的零と完全分類は未完である。
'''
for f in ['as4_plan_ja_20261024_v1.tex','work/8361_original_S21_short_integer_quotient_units.tex']:
 p=Path(f);s=p.read_text();assert section not in s;p.write_text(s.replace('\\end{document}',section+'\n\\end{document}'))
for src,dst in [('work/8382_exact_Git_app_checkpoint.py','work/8392_exact_Git_app_checkpoint.py'),('work/8382_upload_exact_Git_app_checkpoint.js','work/8392_upload_exact_Git_app_checkpoint.js')]:Path(dst).write_text(Path(src).read_text().replace('8382','8392'))
Path('work/8392_transfer_uploaded_blobs.json').write_text('{}\n')
