from pathlib import Path
import json
chain=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));count=chain['completed_unit_pivots_from_original_PL_root'];active=chain['active_prefix'];R=json.load(open(active+'_report.json'));identities=379761+1048023+sum(json.load(open(x['producer_certificate']))['all_changed_actual_cell_ZZ_identities']for x in chain['cycles']);snapshot={'completed_pivots_from_original_root':count,'output_sources':R['output_source_count'],'output_rows':R['output_rows'],'target_rows':R['target_rows'],'target_unknown_numerator_terms':R['target_unknown_numerator_terms'],'all_changed_cell_ZZ_identities_including_first_direct_pivot':identities,'all_targets_zero':R['all_targets_zero'],'active_prefix':active,'active_raw_sha256':R['output_raw_sha256'],'active_literal_replay':chain['active_literal_replay_certificate']};Path('work/7801_S21_batch_PDF_snapshot.json').write_text(json.dumps(snapshot,indent=2)+'\n')
section=r'''
\clearpage
\section{一般係数の複数段消去と演算記録の再生}
\label{sec:S21-batch-literal-replay}
\begin{lemma}
$R$を可換環、$C_1,\ldots,C_n,T\in R^m$とする。
ある源$C_a$の座標$d$が単元$p$なら
\[
 G(v)=v-v_dp^{-1}C_a,\qquad G(v)_d=0
\]
と置く。このとき、座標$d$を除く射影を$\pi$として
\[
 T\in\sum_j RC_j\quad\Longleftrightarrow\quad
 \pi G(T)\in\sum_{j\ne a}R\pi G(C_j).
\]
\end{lemma}
\begin{proof}
$G(C_a)=0$と線形性から左から右が従う。
逆に、右辺の同じ係数で$G(T)$を表示し、
各列の恒等式$v=G(v)+v_dp^{-1}C_a$を戻せば、$T$は元の源の線形結合になる。
$G(v)$は座標$d$が零なので、射影は情報を失わない。
未知の係数を逆元とする必要はなく、$R$の整域性も使わない。
\end{proof}

この操作を$S_{21}$の係数環上で繰り返す。
ピボットは既知因子だけと非零有理数から成る源係数に限り、
標的を源のピボットにしない。
列の多項式項数と行の項数から変更量を見積もり、軽いピボットを先に選ぶ。
時間・メモリ制限は完了した段の間で判定し、途中の演算を完了扱いしない。

各段のピボット列と変更列の係数を文字通り保存する。
別の再生検証器は、実際の現時点の源と保存列の一致、単元性、
$\lambda_jp=(C_j)_d$、全変更成分の整数恒等式を確認する。
変更しない成分は文字通りコピーし、最終出力の全成分も再生結果と照合する。
入力・演算記録・出力の全RAWハッシュと厳密gzip終端を検査する。
小例は別の有理式実装でも逆変換を再生し、正しい新ハッシュを与えた
実演算係数の改変を拒否した。

保存時点では、元848源・516語行から通算COUNT回の単元消去を完了し、
残余はSOURCES源、ROWS語行、三標的である。
初段を含めCHECKS本の変更成分の整数恒等式を確認し、
各バッチを文字通り再生して入力・出力の一致を確認した。
三標的の非零行数はTARGETROWSであり、まだ源所属や零化を結論しない。
これは元の標的の源所属を保つ一般係数での加群同値である。
完全分類と一般係数面のAS排除は未完、正式AS主張数は791件のままである。
'''
section=section.replace('TARGETROWS','、'.join(map(str,R['target_rows']))).replace('COUNT',str(count)).replace('SOURCES',str(R['output_source_count'])).replace('ROWS',str(R['output_rows'])).replace('CHECKS',str(identities))
assert 'TARGETROWS'not in section and 'TARGET'not in section
Path('work/7801_S21_batch_progress_section.tex').write_text(section)
s=Path('work/7793_original_S21_unit_pivot_methods.tex').read_text().replace('\\end{document}',section+'\n\\end{document}');Path('work/7801_original_S21_verified_batch_methods.tex').write_text(s)
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text().replace('\\end{document}',section+'\n\\end{document}');p.write_text(s);print('S21_BATCH_PDF_SOURCES_PREPARED',count,R['output_rows'])
