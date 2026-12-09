from pathlib import Path
import json
chain=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));R=json.load(open(chain['active_prefix']+'_report.json'));old=json.load(open('work/7843_S21_progress_PDF_snapshot.json'));count=chain['completed_unit_pivots_from_original_PL_root'];assert count>=151 and R['output_source_count']==848-count
zz=379761+json.load(open('work/7799_original_PL_S21_batch10_literal_replay.json'))['all_changed_cell_ZZ_identities']+sum(json.load(open(x['literal_replay_certificate']))['all_changed_cell_ZZ_identities']for x in chain['cycles']);prior=Path('work/7843_updated_S21_batch_progress_section.tex').read_text();section=prior.replace('通算150回','通算'+str(count)+'回').replace('残余は698源、332語行','残余は'+str(R['output_source_count'])+'源、'+str(R['output_rows'])+'語行').replace('24498801本',str(zz)+'本').replace('三標的の非零行数は332、332、332','三標的の非零行数は'+'、'.join(map(str,R['target_rows'])))
if R['all_targets_zero']:
 section=section.replace('まだ源所属や零化を結論しない。','係数加群での元三標的の源所属に到達した。元のAS表示への結合は別の証明課題である。')
Path('work/7855_updated_S21_batch_progress_section.tex').write_text(section)
prior_unit=Path('work/7843_verified_source_unitizer_section.tex').read_text();unit=prior_unit
extra=r'''この後、元の源が既知単元を持つ場合の通常消去も列単位で実装した。
通常の記録形式23と複合形式22を区別して再生し、初回の実通常演算でも
全出力の照合と削除後の全RAW復元を確認した。
以後の各段も、全入力・演算記録・出力と全変更成分の整数恒等式を照合し、
再生に必要な文字通りの演算記録を保持する。
'''
needle='三標的の源所属、一般係数でのAS排除、完全分類は引き続き未完了である。';assert unit.count(needle)==1;unit=unit.replace(needle,extra+needle);Path('work/7855_streamed_plain_and_compound_section.tex').write_text(unit)
s=Path('work/7843_original_S21_streamed_compound_methods.tex').read_text();assert prior in s and prior_unit in s;s=s.replace(prior,section).replace(prior_unit,unit);Path('work/7855_original_S21_streamed_plain_methods.tex').write_text(s)
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();assert prior in s and prior_unit in s;s=s.replace(prior,section).replace(prior_unit,unit);p.write_text(s)
restored=[x for x in chain['cycles']if 'literal_restore_certificate'in x];last=restored[-1];snap=dict(completed_pivots_from_original_root=count,completed_nontrivial_source_AXPY_operations=chain.get('source_AXPY_operations_completed',1),output_sources=R['output_source_count'],output_rows=R['output_rows'],target_rows=R['target_rows'],target_unknown_numerator_terms=R['target_unknown_numerator_terms'],all_changed_cell_ZZ_identities_including_first_direct_pivot=zz,all_targets_zero=R['all_targets_zero'],active_prefix=chain['active_prefix'],active_raw_sha256=R['output_raw_sha256'],active_literal_replay=chain['active_literal_replay_certificate'],last_actual_literal_restore=last['literal_restore_certificate'],last_actual_literal_restore_cycle=last['index'],total_unknown_numerator_terms=R['output_unknown_numerator_terms']);Path('work/7855_S21_progress_PDF_snapshot.json').write_text(json.dumps(snap,indent=2)+'\n');print('PREPARED_STREAMED_PLAIN_PROGRESS',count,R['output_rows'],zz)
