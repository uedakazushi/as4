from pathlib import Path
import json
scan=json.load(open('work/6754_stalled_QQ_unitizer_scan.json'));scores=json.load(open('work/6755_stalled_actual_unitizer_scores.json'))
assert scores['matrix_was_not_mutated_or_reexported']
choice=min(scores['candidates'],key=lambda c:(c['target_unknown_terms_after_single_pivot'],c['new_pivot_score'],c['candidate_index']))
i=choice['candidate_index'];c=scan['candidates'][i];assert choice['all_actual_column_word_rows_ZZ_identity_verified']==333 and choice['actual_new_column_nonpivot_plus_one_rejected']
lines=['1',f"{c['word_row']} {c['target_parameter_monomial_packed']} {c['nonzero_weights']}"]
for w in c['weights']:lines.append(' '.join([str(w['source_key']),w['source_column_weight_QQscalar'],*map(str,w['source_column_weight_known_factor_powers'])]))
Path('work/6758_selected_stalled_unitizer_weights.txt').write_text('\n'.join(lines)+'\n')
Path('work/6758_selected_stalled_unitizer.json').write_text(json.dumps(dict(status='SELECTED_EXACT_ACTUAL_SOURCE_UNITIZER_AFTER_ORDINARY_UNIT_EXHAUSTION',input=scan['input_compact_source'],input_sha256=scan['input_compact_source_sha256'],candidate_index=i,witness=c,cost=choice,scope='Choice only; subsequent full-column reconstruction and independent ZZ checks mandatory before Gaussian use.'),indent=2)+'\n');print('selected',i,'target after first pivot',choice['target_unknown_terms_after_single_pivot'])
