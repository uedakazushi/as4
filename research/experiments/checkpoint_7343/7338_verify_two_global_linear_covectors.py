from pathlib import Path
import json,hashlib,subprocess
D=json.load(open('work/7337_degree1_raw.json'));assert D['modular_nullity']==2 and len(D['accepted'])==2;lines=['2'];details=[]
for r in D['accepted']:
 units=[x for x in r['weights']if x['coefficient_has_one_monomial_known_unit']];chosen=units[0]if units else r['weights'][0];drop=chosen['word'];lines.append(f'{len(r["weights"])} {drop}');details.append(dict(support=len(r['weights']),drop=drop,drop_has_monomial_known_unit=bool(units)))
 for x in r['weights']:lines.append(str(x['word'])+' '+x['coefficient_q']+' '+x['coefficient_unknown_numerator'].replace(' ','').replace('**','^')+' '+' '.join(map(str,x['coefficient_known_factor_powers'])))
Path('work/7338_two_global_linear_literal_row_relations.txt').write_text('\n'.join(lines)+'\n');Path('work/7338_two_global_linear_verification_plan.json').write_text(json.dumps(dict(status='TWO_LINEAR_GLOBAL_SOURCE_ANCHOR_RELATIONS_FULL_AUGMENTED_VERIFICATION_PENDING',details=details,source='work/7337_degree1_raw.json'),indent=2)+'\n');print(details,flush=True)
