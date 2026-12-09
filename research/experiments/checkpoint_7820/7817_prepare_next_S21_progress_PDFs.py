from pathlib import Path
import json
chain=json.load(open('work/7800_verified_S21_original_L_batch_chain.json'));R=json.load(open(chain['active_prefix']+'_report.json'));old=json.load(open('work/7810_S21_progress_PDF_snapshot.json'));count=chain['completed_unit_pivots_from_original_PL_root']
assert count>old['completed_pivots_from_original_root'] and R['output_source_count']==848-count
verified=379761+json.load(open('work/7799_original_PL_S21_batch10_literal_replay.json'))['all_changed_cell_ZZ_identities']
for x in chain['cycles']:
 v=json.load(open(x['literal_replay_certificate']));assert v['status'].startswith('PASS_INDEPENDENT_LITERAL_S21_TRACE_');verified+=v['all_changed_cell_ZZ_identities']
prior=Path('work/7810_updated_S21_batch_progress_section.tex').read_text();section=prior.replace('通算'+str(old['completed_pivots_from_original_root'])+'回','通算'+str(count)+'回').replace('残余は'+str(old['output_sources'])+'源、'+str(old['output_rows'])+'語行','残余は'+str(R['output_source_count'])+'源、'+str(R['output_rows'])+'語行').replace(str(old['all_changed_cell_ZZ_identities_including_first_direct_pivot'])+'本',str(verified)+'本').replace('三標的の非零行数は'+'、'.join(map(str,old['target_rows'])),'三標的の非零行数は'+'、'.join(map(str,R['target_rows'])))
if R['all_targets_zero']:
 section=section.replace('まだ源所属や零化を結論しない。','残余は全て零となった。元の係数表示への結合は次の証明課題である。')
Path('work/7817_updated_S21_batch_progress_section.tex').write_text(section)
s=Path('work/7810_original_S21_closed_domain_batch_methods.tex').read_text();assert prior in s;s=s.replace(prior,section);Path('work/7817_original_S21_verified_progress_methods.tex').write_text(s)
p=Path('as4_plan_ja_20261024_v1.tex');s=p.read_text();assert prior in s;s=s.replace(prior,section);p.write_text(s)
snapshot=dict(completed_pivots_from_original_root=count,output_sources=R['output_source_count'],output_rows=R['output_rows'],target_rows=R['target_rows'],target_unknown_numerator_terms=R['target_unknown_numerator_terms'],all_changed_cell_ZZ_identities_including_first_direct_pivot=verified,all_targets_zero=R['all_targets_zero'],active_prefix=chain['active_prefix'],active_raw_sha256=R['output_raw_sha256'],active_literal_replay=chain['active_literal_replay_certificate'])
Path('work/7817_S21_progress_PDF_snapshot.json').write_text(json.dumps(snapshot,indent=2)+'\n');print('PREPARED_S21_PROGRESS',count,R['output_rows'],verified)
