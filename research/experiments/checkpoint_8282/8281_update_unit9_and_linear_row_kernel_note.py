from pathlib import Path
import json,shutil
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(9,167)
last=c['cycles'][-1];assert last['all_changed_cell_ZZ_identities']==17820
for name in ['8277_linear_carrier_unit_inverse_certificate','8278_two_generator_row_kernel_certificate']:assert json.load(open('work/'+name+'.json'))['status'].startswith('PASS_')
extra=r'''
\clearpage
\section*{第九段の実検証と残る非単元の行}
前節で選んだ小さい単元源について、第九段の実構築を既存の資源上限のまま完了した。
全標準出力は3097858897バイト、圧縮後は1382574733バイトとなり、
1536MiBの物理上限内に収まった。
全出力のハッシュ、項数、保存量、操作記録は、事前の全列見積りと一致した。

別の検証器で全18375成分を比較し、17820個の変更成分の整数恒等式を確認した。
続いて、実際の圧縮子を閉じ、親と操作記録だけから新しい子へ全列を再生成した。
全標準バイト列と全圧縮バイト列の双方が一致した。
保持用ファイルも独立に再展開し、長さ、ハッシュ、チェックサム、末尾を確認した。
この全検証を通過してから作業用の計算状態を更新した。

現在の作業用部分加群は155源、131行、26622993項で、
単元消去九段、源加算累計167項となった。
三標的は各131行で非零であり、項数は309479、322929、293625である。
元の全源の基準計算や、凍結した全源探索の段数へ、この九段を加算しない。
元の全309座標の標的零も、依然として別に必要である。

新しい既知単元成分は零だった。
行変換後の全源と三標的について、以前の39個の共通因子候補の割切りも再検査した。
通過した一行は既に削った零行だけであり、新たに非零行を割れる場合はなかった。
従って、この検査だけから座標の共通因子除去は適用しない。

次の三節は、単元合成だけに限定せず、一次担体を含む行イデアルを処理するための補題である。
二つの実際の小分子への一致、正の係数付き恒等式、
仮定を落とすと失敗する閉点の反例を独立の厳密計算で確認した。
実大行列での新しい非単元行の消去は、まだ実装・検証していない。
一般の必要性と完全分類は未解決である。
'''
for f in ['8277_general_linear_carrier_unit_inverse_lemma.tex','8278_coprime_two_generator_row_kernel_lemma.tex','8279_linear_carrier_row_ideal_structure.tex']:
 extra+='\n\\clearpage\n'+Path('work/'+f).read_text()
shutil.copy2('as4_plan_ja_20261024_v1.pdf','work/8281_before_main.pdf')
shutil.copy2('work/8273_original_S21_three_source_pair_unit.pdf','work/8281_before_aux.pdf')
for source,dest in [('as4_plan_ja_20261024_v1.tex','as4_plan_ja_20261024_v1.tex'),('work/8273_original_S21_three_source_pair_unit.tex','work/8281_original_S21_unit9_and_linear_row_kernel.tex')]:
 s=Path(source).read_text();assert '第九段の実検証と残る非単元の行'not in s
 Path(dest).write_text(s.replace('\\end{document}',extra+'\n\\end{document}'))
print('UNIT9_AND_LINEAR_ROW_KERNEL_NOTE_APPENDED')
