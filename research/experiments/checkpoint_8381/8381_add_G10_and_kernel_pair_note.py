from pathlib import Path
section=r'''
\clearpage
\section*{第十消去と零の補助源の再構成}
前節で見積もった一行消去を実行した。全17907変更成分の整数係数恒等式、
全18156出力成分の独立照合、実子削除後の全再生成を確認した。
154源130行、分子23166620項、標準保存量3530182503バイトとなり、
全体のハッシュも事前の数え上げに一致した。
圧縮保存量は1548989143バイト、全手順の所要時間は約692秒である。
作業部分の消去回数は10、源の加減算は501回であり、
元の全行列の証明済み消去回数160とは区別する。三標的はまだ非零である。

次の補助源のため、可換環 $R$ 上の列に関する補題を示す。
$U_B,U_C\in R^\times$ とし、既知の関係
\[
 U_BaB+U_CbC+\sum_i\alpha_i C_i=0
\]
を持つとする。$ua+vb=1$ を満たす $u\in R^\times,v\in R$ が分かれば、
二回の源変換で零の列を作れる。実際、まず
\[
 C'=C-\frac vu\frac{U_B}{U_C}B
\]
と置く。関係に代入し $u/U_B$ 倍すると、
\[
 B'=B+\frac{uU_C}{U_B}bC'
       +\frac u{U_B}\sum_i\alpha_i C_i=0
\]
を得る。各回では変更先以外の提供源を固定するので、どちらも可逆である。
未知の非単元 $a,b$ の逆元は使わない。
特に $a,b\in\mathbb Q[\kappa]$ が比例しない一次式で、両方の一次係数が非零なら、
$u,v\in\mathbb Q^\times$ を係数比較で求められる。

この二段変換を非自明な局所化係数付きの小例で検証した。
全源・標的の別の記号計算、各段の実出力の独立照合、実子削除後の再生成を行い、
最後の列が実際に零となることを確認した。大行列での費用判定と適用は別の課題である。
また作業投影での零を元の省略座標の零とはみなさない。
元の全309座標の三標的零と完全分類は引き続き未完である。
'''
for f in ['as4_plan_ja_20261024_v1.tex','work/8361_original_S21_short_integer_quotient_units.tex']:
 p=Path(f);s=p.read_text();assert section not in s;p.write_text(s.replace('\\end{document}',section+'\n\\end{document}'))
for src,dst in [('work/8370_exact_Git_app_checkpoint.py','work/8382_exact_Git_app_checkpoint.py'),('work/8370_upload_exact_Git_app_checkpoint.js','work/8382_upload_exact_Git_app_checkpoint.js')]:Path(dst).write_text(Path(src).read_text().replace('8370','8382'))
Path('work/8382_transfer_uploaded_blobs.json').write_text('{}\n')
# Existing proven arithmetic, with the newer complete graph loader only.
s=Path('work/8291_run_verified_compressed_source_preconditioner.py').read_text().replace("import_module('8144_nested_candidate_pool_compressed_loader')","import_module('8334_zero_aux_aware_nested_compressed_loader')").replace('8291','8380')
Path('work/8380_run_verified_compressed_source_preconditioner.py').write_text(s)
