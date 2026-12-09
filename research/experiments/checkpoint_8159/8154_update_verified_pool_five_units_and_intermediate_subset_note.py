from pathlib import Path
import json,shutil
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert c['candidate_pool_completed_unit_pivots']==5 and c['candidate_pool_source_AXPY_operations']==7
last=c['cycles'][-1];assert last['kind']=='candidate_source_subset35' and last['output_source_count']==159
for key in ['literal_replay_certificate','literal_restore_certificate']:assert json.load(open(last[key]))['status'].startswith('PASS_')
assert json.load(open('work/8145_intermediate_source_subset_certificate.json'))['status'].startswith('PASS_')
assert json.load(open('work/8141_nonunit_row_positive_circuit_certificate.json'))['status'].startswith('PASS_')
extra=r'''
\clearpage
\section{五段の作業用消去と途中での生成元の選択}
全源の親を十一段の検証済み像に固定したまま、作業用部分加群では
単元消去を五段まで進めた。追加した三段も、実出力全体の独立照合と、
検証済み出力を削除した後の別ファイルへの全バイト再構成を通過した。
四源の合成に続く一段では、源1408の既知単元を用いた。
さらに五源を合成し、源1277の座標8606711824を単元として用いた。
この最後の段では、24356個の実出力成分と19162個の変更成分の整数恒等式を照合した。

\begin{center}
\small
\begin{tabular}{lrrrr}
\toprule
作業段階 & 源数 & 支持行数 & 分子項数 & 非圧縮バイト数\\
\midrule
選択直後 &209&140&13535208&820894155\\
二段後 &207&138&13214061&798649137\\
三段後 &206&137&14303081&882057777\\
四段後 &205&136&14155680&872058372\\
五段後 &204&135&16530567&1089577933\\
途中選択後 &159&135&13720561&900692753\\
\bottomrule
\end{tabular}
\end{center}

計算量の増加に対し、現在の作業源を再び部分集合へ制限した。
二つの有限体での軽い基底候補、十六の軽い冗長源、四つの零補助源を取り、
次の九源の単元合成で使う源を全て保持するため四源を加えた。
有限体での源と標的を加えた階数はいずれも135だったが、
これは候補の選択に使っただけで、標数零の階数上界ではない。
選択した源と三標的の全座標を維持し、選ばなかった源も含む全入力を読み込んだ。
実出力の全成分照合、実子の削除後の別ファイルへの再構成、
全バイトのハッシュと封印を確認してから、作業用の親キャッシュだけを退役した。
全677源の検証済み親と、全ての操作記録は保持している。

この途中選択は消去一段として数えない。
作業用の単元消去は五段、源への加算の項数は七であり、
全源の十一段と混同しない。三標的は選択の前後で全く同じ列であり、
各135座標で非零、分子項数は159964、169932、148632のままである。
元の全309座標での三標的の零化と一般の必要性は未達である。

\begin{lemma}
作業源への初等操作と単元消去から作る正の所属用回路には、
任意の途中段階での作業源の部分集合への制限を挿入できる。
元の全座標で三標的の最終値が零なら、元の源加群への所属が従う。
\end{lemma}
\begin{proof}
取り除いた作業源を以後の供給源として使わない。
残す各作業源の元の列に関する表示と、標的と元の標的の差の源表示は維持される。
全座標用回路では使い終えたpivot源を保存し、残す源への未処理の更新は使用前に実行する。
取り除いた源への未処理更新は、その源が以後使われないので実行する必要がない。
この不変量と元の全座標での最終零から結論が従う。
全源加群との一致や、失敗時の非所属は主張しない。
\end{proof}

実装の小例では、第一の消去後に未処理更新を持つ源を取り除き、
残す源への更新を実行して第二の消去を行った。
入れ子の選択像と消去の記録だけから全データを再構成でき、
独立の全座標計算と既存の全座標用検証器の両方で三標的の零を確認した。
標的、既に消去した源、存在しない源、重複した源を選ぶ改変は拒否された。
'''
extra+='\n\\clearpage\n'+Path('work/8141_nonunit_row_elimination_lemma.tex').read_text()
old='見積りの計算では実出力行列を保存せず、次の実出力照合と削除後の復元は未実行である。'
new='見積りの計算では実出力行列を保存しなかった。実適用と独立検証の結果は次節に記す。'
shutil.copy2('as4_plan_ja_20261024_v1.pdf','work/8154_before_main.pdf');shutil.copy2('work/8130_original_S21_verified_source_pool_and_units.pdf','work/8154_before_aux.pdf')
for source,dest in [('as4_plan_ja_20261024_v1.tex','as4_plan_ja_20261024_v1.tex'),('work/8130_original_S21_verified_source_pool_and_units.tex','work/8154_original_S21_pool_five_units_and_nonunit_rows.tex')]:
 s=Path(source).read_text();assert old in s and '五段の作業用消去と途中での生成元の選択'not in s
 Path(dest).write_text(s.replace(old,new).replace('\\end{document}',extra+'\n\\end{document}'))
print('VERIFIED_FIVE_POOL_UNITS_INTERMEDIATE_SOURCE_SUBSET_AND_NONUNIT_LEMMA_NOTE_WRITTEN')
