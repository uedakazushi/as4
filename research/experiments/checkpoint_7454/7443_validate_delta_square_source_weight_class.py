from pathlib import Path
from flint import fmpz_mpoly
from fractions import Fraction
import json,hashlib
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);d=json.load(open('work/7444_actual_delta_squared_source_combination.json'))['winner'];assert d and d['Macaulay_multiplier_degree_bound']==4;target=fmpz_mpoly(d['target_known_unit'],ctx);assert target==sf[4]**2
classes=[];lines=[str(len(d['weights']))]
for x in d['weights']:
 N=fmpz_mpoly(x['unknown_numerator'],ctx);rem=N
 for F in sf:
  while rem and rem.total_degree()>0:
   q,r=divmod(rem,F)
   if r:break
   rem=q
 unit=bool(rem)and rem.total_degree()==0;classes.append(dict(source_key=x['source_key'],weight_known_unit=unit,weight_numerator_degree=int(N.total_degree()),weight_unknown_remainder=str(rem)));lines.append(str(x['source_key'])+' '+x['q']+' '+x['unknown_numerator'].replace(' ','')+' '+' '.join(map(str,x['known_factor_powers'])))
assert not any(x['weight_known_unit']for x in classes);Path('work/7443_delta_square_actual_source_weights.txt').write_text('\n'.join(lines)+'\n');report=dict(status='PASS_EXACT_ROW_UNIT_TARGET_DELTA_SQUARED_ALL_FIVE_SOURCE_WEIGHTS_NONUNIT_REDUNDANT_SOURCE_ENGINE_REQUIRED',row=d['row'],target_known_factor_powers=[0,0,0,0,2]+[0]*10,weight_classes=classes,all_original_sources_must_be_retained=True,original_row_QQ_FLINT_and_independent_Sympy_checked=d['independent_Sympy_QQ_identity'],full_source_vector_verification_pending=True,scope='Row-coordinate witness and exact known-unit classification only. Replacing/deleting any one original source would lack the unit determinant condition. Use redundant-source projection lemma and full forward/inverse verification.');Path('work/7443_delta_square_source_weight_classification.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],flush=True)
# Full retained-row source frame: original unit row relation drops are already absent in candidate261.
current=json.load(open('work/7437_actual_nonunit_domain_row_projection_report.json'));words=sorted(x['row']for x in json.load(open('work/7430_actual262_source_ideal_pool.json'))['pools']if x['row']!=2097169);assert len(words)==261;manifest=[str(len(d['weights']))]
for x in d['weights']:manifest.append(str(x['source_key'])+' '+str(len(words))+' '+' '.join(map(str,words)))
Path('work/7445_selected_five_actual_source_rows.txt').write_text('\n'.join(manifest)+'\n')
s=Path('work/7318_extract_selected_raw_source_cells.cpp').read_text().replace('7318_hashed_gzip_input.hpp','7346_strict_hashed_gzip_input.hpp').replace('As4GzipInput zin','As4StrictGzipInput zin');Path('work/7445_strict_extract_selected_actual_source_cells.cpp').write_text(s)
