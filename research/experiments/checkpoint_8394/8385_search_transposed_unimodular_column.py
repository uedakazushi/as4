from pathlib import Path
import json,subprocess
fresh=json.load(open('work/8375_G10_expanded_numerators.json'));rr=[r for r in fresh['records']if r['source']==1464]
assert len(rr)==4
pseudo=dict(input_raw_sha256=fresh['input_raw_sha256'],records=[dict(r,source=i,word=1)for i,r in enumerate(rr)],original_source=1464,original_row_words=[r['word']for r in rr],mapping=rr)
Path('work/8385_transposed_source1464.json').write_text(json.dumps(pseudo,indent=2)+'\n')
subprocess.run(['.venv/bin/python','work/8184_find_all_S21_anchor_unit_combinations.py','work/8385_transposed_source1464.json','work/8385_source1464_functional_search.json','2'],check=True,timeout=100)
d=json.load(open('work/8385_source1464_functional_search.json'))
for c in d['candidates']:
 print('FOUND_TRANSPOSED_UNIT',c['target_unit_polynomial'],'anchors',c['unit_anchor_source'],'sources',c['source_count'])
 for x in c['coefficients']:print('row',rr[x['source']]['word'],'weight',x['polynomial_weight'])
