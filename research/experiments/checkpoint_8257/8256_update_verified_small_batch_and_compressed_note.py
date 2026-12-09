from pathlib import Path
import json,shutil
c=json.load(open('work/8121_sparse_source_candidate_chain.json'));assert(c['candidate_pool_completed_unit_pivots'],c['candidate_pool_source_AXPY_operations'])==(8,163)
assert json.load(open('work/8249_pool_compressed_snapshot_certificate.json'))['status'].startswith('PASS_')
extra=r'''
\clearpage
\section*{小さな源前処理と圧縮した全列の検証}
消去後の大きさを基準に前処理を選ぶ比較器を、小例の実際の二段階操作と照合した。
全出力、項数、標準保存量が一致し、行を相殺しない候補、標的を源に使う候補、
単元の構成源を変更する候補、誤った入力ハッシュを拒否した。
実大行列での全比較は時間またはメモリの所定の上限で停止したため、
残った100個の個別比較は候補選択の参考にとどめ、全体の検証完了とはしなかった。

そこから四つの源だけを選び、再び全入力を読んで、全実成分と標準保存量を計算した。
各操作の寄与は、変更しない保護源だけを使うため独立に合計できる。
四源の一括操作は、項数を85258項、保存量を6322388バイト減らすと予測された。
この36項の源加算を実際に適用し、全528個の整数恒等式、全出力照合、
実子削除後の全再生成、全ハッシュの一致を確認した。
作業用部分加群は156源、132行、16717423項、1344865048バイトとなった。
単元消去八段、源加算累計163項であり、三標的の列は変更していない。

単元の構成に使う五源は前処理から保護した。
その実成分を新しい全入力ハッシュで再抽出し、係数恒等式を再検証した上で、
第九段の全出力量をもう一度計算した。
結果は131行、29560082項、3599704098バイトで、
四源の前処理による減少量は、前の個別比較からの予測と一致した。
これも実出力を保存しない見積りであり、所属や消去完了の証明ではない。

この保存量は展開したままの作業領域を超えるため、既に小例で検証した圧縮方式を使う。
圧縮によって保持する座標や係数を減らすことはない。
全標準バイト列を再展開して、全実成分、長さ、ハッシュ、末尾を照合する。
さらに実際の圧縮子を閉じた後、元の親と操作記録だけから新しい子へ再生成する。
作業用の親だけを回収できる範囲制限も小例で確認し、全源の凍結親は保持する。
本保存時点の大出力の実検証は進行中であり、第九段の達成はまだ宣言しない。
元の全309座標での三標的零、一般係数の必要性、完全分類は未解決である。
'''
shutil.copy2('as4_plan_ja_20261024_v1.pdf','work/8256_before_main.pdf')
shutil.copy2('work/8240_original_S21_low_degree_quotient_relations.pdf','work/8256_before_aux.pdf')
for source,dest in [('as4_plan_ja_20261024_v1.tex','as4_plan_ja_20261024_v1.tex'),('work/8240_original_S21_low_degree_quotient_relations.tex','work/8256_original_S21_source_preconditioner_and_compressed_proof.tex')]:
 s=Path(source).read_text();assert '小さな源前処理と圧縮した全列の検証'not in s
 Path(dest).write_text(s.replace('\\end{document}',extra+'\n\\end{document}'))
print('SMALL_SOURCE_BATCH_AND_COMPRESSED_PROOF_NOTE_APPENDED')
