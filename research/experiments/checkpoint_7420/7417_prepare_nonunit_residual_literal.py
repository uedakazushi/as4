from pathlib import Path
import json
r=json.load(open('work/7413_unit_elimination_residual.json'))['residual'][0];assert r['support']==153 and r['unknown_numerator_gcd']=='1';terms=r['terms'];chosen=min(terms,key=lambda x:(len(x['coefficient']['N']),len(x['coefficient']['q']),x['word']));drop=chosen['word'];lines=['1',str(len(terms))+' '+str(drop)]
for x in terms:
 c=x['coefficient'];lines.append(str(x['word'])+' '+c['q']+' '+c['N'].replace(' ','').replace('**','^')+' '+' '.join(map(str,c['powers'])))
Path('work/7417_nonunit_residual_literal_relation.txt').write_text('\n'.join(lines)+'\n');Path('work/7417_nonunit_residual_candidate.json').write_text(json.dumps(dict(status='EXACT_UNIT_GJ_RESIDUAL_CANDIDATE_GLOBAL_FULL_ACTUAL_PENDING',support=len(terms),drop=drop,coefficient=chosen['coefficient'],all_previously_projected_rows_zero=True,scope='One residual relation after known-unit GJ. A nonunit drop is not treated as a unit; any later inverse would require exact polynomial divisibility and coefficient-domain projection semantics.'),indent=2)+'\n');print('RESIDUAL_NONUNIT_DROP',chosen,flush=True)
