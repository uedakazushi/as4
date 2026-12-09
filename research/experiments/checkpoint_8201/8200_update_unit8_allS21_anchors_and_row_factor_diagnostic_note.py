from pathlib import Path
import json,shutil
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(8,85)
for name in ['8186_all_S21_anchor_certificate','8194_row_factor_divisibility_certificate']:assert json.load(open('work/'+name+'.json'))['status'].startswith('PASS_')
diag=json.load(open('work/8195_actual_full_row_factor_preview.json'));assert diag['accepted_rows']==0 and all(x['first_bad_source']==55 for x in diag['rows'])
extra=r'''
\clearpage
\section{既知因子積を係数に持つ単元合成}
$R=\mathbb Q[k,\tau,S_{21}^{-1}]$ とし、ある座標の実源成分を $b_j=u_jN_j$ とする。
多項式係数 $a_j$ について $\sum_j a_jN_j=U$ が既知単元であり、
一つの係数 $a_A$ も $R$ の既知単元なら、源の置換
\[
 D=C_A+\sum_{j\ne A}\frac{a_j u_A}{a_Au_j}C_j
\]
は $R$ の源初等操作である。その座標は $(u_A/a_A)U$ で既知単元となる。
この証明では $a_A$ が $k,\tau$ の単項式である必要はなく、
二十一の宣言済み因子の任意の積でよい。
未知の $N_j$ を逆転する操作は含まない。

実装では、係数多項式から二十一因子を厳密に除き、
非零の有理定数が残った場合だけ、その因子分解を再構成して単元と認識する。
独立の係数環の因子表との一致、以前の四つの単項式係数の場合の
操作記録の同一性も確認した。
この拡張が必要な小例として、$W=\tau+7$ とし、
\[
 N_1=2(k+1)W-1,\qquad N_2=-2(k-1)W+1
\]
を取ると
\[
 \frac{k-1}{2}N_1+\frac{k+1}{2}N_2=1
\]
となる。以前の単項式係数に限定した探索はこの同じ入力の恒等式を見逃したが、
拡張後は $k-1$ と $k+1$ を含む係数を認識した。
実源の置換、全実出力照合、実子削除後の別ファイルへの再構成、
元の全座標での三標的零まで小例で検証した。

実際の作業用行列では、前節で構成した源182の既知単元を用いる第八段を実適用した。
全18926成分、12768個の変更成分の整数恒等式を照合し、
実子削除後の全1409596986バイトの再構成も通過した。
事前の全列見積りと全出力のハッシュ、項数、バイト数、操作記録が一致した。
156源、132行、17792428項となり、三標的は各132座標で非零であった。

続く源の前処理では、直前の消去の寄与を相殺する62候補を独立に照合し、
源の項数と標準保存バイト数が両方減る59個を選んだ。
実際の60項の源加算を全出力照合と実子削除後の再構成で確認した結果、
全項数は16873154、全バイト数は1351749026となった。
三標的の列は全く変更しなかった。作業用の単元消去は八段、源加算は累計85項である。
全677源の親の十一段とは別に記録し、元の全座標での標的零は引き続き必要である。

\clearpage
\section{小さい分子の共通因子と全源での割切り検査}
第八段後の小さい分子について、次数四までの係数、二十一因子の係数単元、
699個の既知単元標的を使う探索では、新しい単元合成は得られなかった。
同じ小分子の集合の係数次数を繰り返し上げる前に、各行の最大公約因子を厳密に調べた。
抽出された39行は全て、各行の小分子に共通の非単元因子を持っていた。
従って、この小分子の集合だけを使う多項式結合では、単元を得られない。
これは抽出対象となった部分集合についての制約である。

\begin{lemma}
$R$ 上の列 $C_j,T$ の各座標が $C_{j,i}=d_i C'_{j,i}$, $T_i=d_i T'_i$ と
正確に因数分解されるとする。
$T'=\sum_j\lambda_j C'_j$ が $R$ の係数で成立すれば、
$T=\sum_j\lambda_j C_j$ も成立する。
$R$ が整域で $d_i$ が非零なら、逆方向も成立する。
\end{lemma}
\begin{proof}
各座標の等式へ $d_i$ を掛けると前向きの結論が従う。
逆方向では $d_i$ が零因子でないことから差を消去する。
前向きの証明に $d_i^{-1}$ を操作係数として入れる必要はない。
多項式 $d_i$ が零となるパラメータ値を追加で除外することもない。
\end{proof}

この操作を使えるか、39個の原始整数係数の共通因子について、
全156源と三標的の実データで厳密な多項式除算を試した。
全入力のハッシュと標準再符号化を確認した結果、
39個全てで最初の大きな源55の成分が割り切れなかった。
全源・全標的で割り切れると認められた行は零であり、行変換は適用しなかった。
検証器の小例では、全て割り切れる場合、源で失敗する場合、
全源で成功して標的だけで失敗する場合を独立の有理係数計算と照合した。

現在の小分子抽出は64項、次数12までに制限していた。
前処理後も、この抽出結果の成分は前処理前と同一であり、既知単元成分は零だった。
次は大きめの分子と各実成分の項数・次数を読み、
共通因子を破る生成元を含む候補探索へ進む。
抽出上限や探索の不成功を、全源加群への非所属や一般の必要性の否定とはみなさない。
完全分類は引き続き未解決である。
'''
shutil.copy2('as4_plan_ja_20261024_v1.pdf','work/8200_before_main.pdf');shutil.copy2('work/8180_original_S21_pool_seven_units_zero_aux_and_rank_diagnostic.pdf','work/8200_before_aux.pdf')
for source,dest in [('as4_plan_ja_20261024_v1.tex','as4_plan_ja_20261024_v1.tex'),('work/8180_original_S21_pool_seven_units_zero_aux_and_rank_diagnostic.tex','work/8200_original_S21_pool_unit8_all_unit_anchors_and_row_factor_diagnostic.tex')]:
 s=Path(source).read_text();assert '既知因子積を係数に持つ単元合成'not in s;Path(dest).write_text(s.replace('\\end{document}',extra+'\n\\end{document}'))
print('VERIFIED_G8_PRECONDITIONER_ALL_S21_ANCHORS_AND_FACTOR_DIAGNOSTIC_NOTE_WRITTEN')
