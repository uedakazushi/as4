from pathlib import Path
from fractions import Fraction
from math import lcm
import json,time,hashlib
start=time.monotonic();h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);oldpath='work/7318_actual_parent_selected_source_frame.bin.gz';old=decode(oldpath);prefix='work/7302_actual_polynomial_division_batch';lam=decode(prefix+'_op_0_multipliers.bin.gz');cp=decode(prefix+'_op_0_pivot.bin.gz')[1633];needed={};selected=json.load(open('work/7310_selected_new_row_candidates.json'))
for rec in selected:
 for key in rec['anchor_source_keys']:needed.setdefault(key,set()).update(rec['rows'])
finite=json.load(open('work/7310_current_candidate_finite_matrix.json'));P=finite['prime'];K=finite['kappa'];T=finite['tau'];fv={w:dict(zip(finite['keys'],row))for w,row in zip(finite['word_rows'],finite['row_values'])};sfv=[int(F.to_dict().get((0,0),0))for F in []];sfv=[int(F.subs({k:K,t:T}))for F in [S.sympify(x,locals={'k':k,'tau':t})for x in json.load(open('work/7172_fifteen_known_AS_unit_inventory.json'))['unit_factors']]];frame=[];checked=0
for key,words in sorted(needed.items()):
 values=[];lambda_row=lam[key];assert len(lambda_row)<=1;lambda_value=next(iter(lambda_row.values()),None)
 for word in sorted(words):
  pieces=[]
  if word in old[key]:pieces.append(old[key][word])
  if lambda_value and word in cp:
   q,e,N=lambda_value;cq,ce,CN=cp[word];pieces.append((-q*cq,[a+b for a,b in zip(e,ce)],N*CN))
  if not pieces:assert fv[word][key]==0;checked+=1;continue
  minimum=[min(e[i]for q,e,N in pieces)for i in range(15)];den=lcm(*(q.denominator for q,e,N in pieces));total=ctx.constant(0)
  for q,e,N in pieces:
   term=N*(den//q.denominator*q.numerator)
   for F,a,m in zip(sf,e,minimum):term*=F**(a-m)
   total+=term
  q=Fraction(1,den);terms=total.to_dict();v=q.numerator*pow(q.denominator,-1,P)%P
  for F,e in zip(sfv,minimum):v=v*pow(F,e,P)%P
  val=sum(int(co)*pow(K,a,P)*pow(T,b,P)for(a,b),co in terms.items())%P;assert v*val%P==fv[word][key],(key,word);checked+=1
  if total:values.append(dict(word=word,q=str(q),powers=minimum,numerator_terms=[[int(a)|(int(b)<<8),str(co)]for(a,b),co in terms.items()]))
 frame.append(dict(key=key,values=values))
paths=[oldpath,'work/7318_actual_parent_selected_source_frame.json',prefix+'_op_0_multipliers.bin.gz',prefix+'_op_0_pivot.bin.gz','work/7310_current_candidate_finite_matrix.json','work/7310_selected_new_row_candidates.json'];r=dict(status='PASS_EXACT_SELECTED_CANDIDATE_SOURCE_CELLS_PARENT_MINUS_LITERAL_LAMBDA_CP_AND_ALL_ANCHOR_FINITE_VALUES_MATCH',frame=frame,sources=len(frame),all_selected_anchor_cells=checked,actual_parent_full_RAW_SHA_and_CRC_verified_by='work/7318_actual_parent_selected_source_frame.json',source='candidate_after_7302_one_exact_pivot_before_full_binary_inverse',all_actual_augmented_columns_checked=False,artifact_hashes={p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()for p in paths},scope='Exact source-only candidate frame. Not a characteristic-zero row relation or full module membership proof.',seconds=time.monotonic()-start);Path('work/7319_current_candidate_anchor_source_frame.json').write_text(json.dumps(r,indent=2,default=int)+'\n');print(r['status'],checked,r['seconds'],flush=True)
