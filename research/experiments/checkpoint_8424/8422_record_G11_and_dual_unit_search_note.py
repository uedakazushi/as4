from pathlib import Path
import json
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'],c['candidate_pool_completed_functional_splits'])==(11,772,1)
section=r'''
\clearpage
\section*{補助行を使う第十一消去と双対の単元探索}
補助行追加後の実行列に通常消去を適用し、全16899変更成分の整数係数恒等式、
全18026出力成分の独立照合、実出力削除後の再生成を確認した。
全体の保存量・項数・ハッシュは、先の線形汎関数による見積りと一致した。
153源130行、分子21640491項、標準保存量3494322096バイトである。
作業の単元消去は11回で、そのうち1回は補助行を経由する。
源加減算は772回であり、元の全行列の消去回数160は変わらない。
三標的はまだ非零である。

核の二座標を整理した後の一行について、全源・全標的を含めて共通内容を試算した。
共通因子は1であり、予測する削減は43658項と2233065バイトであった。
新たな単元成分はこの試算からは得られず、大行列の座標圧縮は適用していない。
共通因子の試算値や一行の費用差を、行列全体の実再生成や所属証明と同一視しない。

次の探索では、源を合成する方向と、座標を合成する方向を区別する。
固定した一つの源 $D$ の実成分を
\[
 D_i=q_iS^{e_i}N_i\quad(q_i\in\mathbb Q^\times)
\]
と書く。もし多項式係数 $w_i$ と既知単元 $U$ について
\[
 \sum_i w_iN_i=U
\]
を厳密に得れば、
\[
 \psi(V)=\sum_i\frac{w_i}{q_iS^{e_i}}V_i
 \quad\hbox{は}\quad\psi(D)=U
\]
を満たす。係数は元の局所化環に属し、未知の $N_i$ は逆にしていない。
従って同じ分裂・補助行の方法を、源自体を先に合成せずに利用できる。
二変数多項式の最大公約数が1であることだけでは、この単元恒等式を結論しない。
実際の全係数恒等式と実成分への結び付きが必要である。

作業行列での単元探索と、完全な元の309座標における三標的零の最終確認を区別する。
完全分類と一般の必要条件の証明は、引き続き未完である。
'''
for f in ['as4_plan_ja_20261024_v1.tex','work/8361_original_S21_short_integer_quotient_units.tex']:
 p=Path(f);s=p.read_text();assert section not in s;p.write_text(s.replace('\\end{document}',section+'\n\\end{document}'))
for src,dst in [('work/8414_exact_Git_app_checkpoint.py','work/8423_exact_Git_app_checkpoint.py'),('work/8414_upload_exact_Git_app_checkpoint.js','work/8423_upload_exact_Git_app_checkpoint.js')]:Path(dst).write_text(Path(src).read_text().replace('8414','8423'))
Path('work/8423_transfer_uploaded_blobs.json').write_text('{}\n')
