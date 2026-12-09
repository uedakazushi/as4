from pathlib import Path
import json
chain=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));R=json.load(open(chain['active_prefix']+'_report.json'));old=json.load(open('work/7835_S21_progress_PDF_snapshot.json'));V=json.load(open(chain['active_literal_replay_certificate']));W=json.load(open(chain['cycles'][-1]['literal_restore_certificate']));assert chain['completed_unit_pivots_from_original_PL_root']==150 and W['output_raw_sha256']==R['output_raw_sha256'] and V['actual_output_cells_exactly_compared']==217581
zz=379761+json.load(open('work/7799_original_PL_S21_batch10_literal_replay.json'))['all_changed_cell_ZZ_identities']+sum(json.load(open(x['literal_replay_certificate']))['all_changed_cell_ZZ_identities']for x in chain['cycles']);assert zz==24498801
prior=Path('work/7835_updated_S21_batch_progress_section.tex').read_text();section=prior.replace('通算149回','通算150回').replace('残余は699源、333語行','残余は698源、332語行').replace('24302605本','24498801本').replace('三標的の非零行数は333、333、333','三標的の非零行数は332、332、332');Path('work/7843_updated_S21_batch_progress_section.tex').write_text(section)
prior_unit=Path('work/7835_source_unitizer_section.tex').read_text();unit=prior_unit.replace('149段後の実行列で','初等変換を行う直前の149段時点の実行列で').replace('最新の全219088係数','この時点の全219088係数')
oldpara='これは係数候補と初等変換補題の確認であり、保存時点では列全体の置換をまだ実行していない。\n次は全成分の恒等式、文字通りの変換係数、実入力・出力の一致を検証する必要がある。\n三標的の源所属、一般係数でのAS排除、完全分類は引き続き未完了である。'
newpara=r'''この候補から源158を実際に初等変換し、語49で単元消去を一段行った。
別プログラムが、初等変換の308式とGauss変更成分の195888式を整数多項式で確認し、
実出力の全217581成分を照合した。
構成源、初等変換係数、全Gauss係数を別形式の演算記録に保存する。
検証済みだが未採用の候補出力を削除してから、元入力とこの記録だけで出力を復元し、
全RAWハッシュの一致を確認した後に正本を進めた。
元の848源から通算150段、残698源・332語行で、三標的はまだ非零である。

行列は列ごとに読み、ピボットと現在の列だけを保持する。
実測メモリは生成時23.1MiB、全出力照合時28.1MiB、復元時23.2MiB以下であった。
出力項数39152432、時間・出力項数・空き容量の制限は別に監視する。
以前の行列全体を保持する実装の項数制限と、数学的な単元不存在を区別する。
三標的の源所属、一般係数でのAS排除、完全分類は引き続き未完了である。'''
assert oldpara in unit;unit=unit.replace(oldpara,newpara);Path('work/7843_verified_source_unitizer_section.tex').write_text(unit)
s=Path('work/7835_original_S21_elementary_source_methods.tex').read_text();assert prior in s and prior_unit in s;s=s.replace(prior,section).replace(prior_unit,unit);Path('work/7843_original_S21_streamed_compound_methods.tex').write_text(s)
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();assert prior in s and prior_unit in s;s=s.replace(prior,section).replace(prior_unit,unit);p.write_text(s)
snap=dict(completed_pivots_from_original_root=150,completed_nontrivial_source_AXPY_operations=1,output_sources=R['output_source_count'],output_rows=R['output_rows'],target_rows=R['target_rows'],target_unknown_numerator_terms=R['target_unknown_numerator_terms'],all_changed_cell_ZZ_identities_including_first_direct_pivot=zz,all_targets_zero=R['all_targets_zero'],active_prefix=chain['active_prefix'],active_raw_sha256=R['output_raw_sha256'],active_literal_replay=chain['active_literal_replay_certificate'],active_literal_restore=chain['cycles'][-1]['literal_restore_certificate'],total_unknown_numerator_terms=R['output_unknown_numerator_terms']);Path('work/7843_S21_progress_PDF_snapshot.json').write_text(json.dumps(snap,indent=2)+'\n');print('COMPOUND_VERIFIED_PDFS_PREPARED')
