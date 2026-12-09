from pathlib import Path
from fractions import Fraction
from math import lcm
import json,time
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);Cp=decode('work/7302_actual_polynomial_division_batch_op_0_pivot.bin.gz')[1633];pr=268439584;assert Cp[pr][0]==1 and not any(Cp[pr][1])and Cp[pr][2]==1;D=json.load(open('work/7320_seven_low_degree_modular_row_proposals.json'));records=[];lines=[str(len(D['records']))]
for rec in D['records']:
 c=rec['exact_source_anchor_proposal'];terms=[]
 for w,text in zip(c['rows'],c['coefficients']):
  if w in Cp:
   q,e,N=Cp[w];terms.append((q,e,N*pol(text)))
 minimum=[min(e[i]for q,e,N in terms)for i in range(15)];den=lcm(*(q.denominator for q,e,N in terms));total=ctx.constant(0)
 for q,e,N in terms:
  p=N*(den//q.denominator*q.numerator)
  for F,a,m in zip(sf,e,minimum):p*=F**(a-m)
  total+=p
 count=len(c['rows'])+(1 if total else 0);drop=c['rows'][0];lines.append(f'{count} {drop}')
 for w,text in zip(c['rows'],c['coefficients']):lines.append(f'{w} 1 '+text.replace(' ','')+' '+' '.join(['0']*15))
 if total:
  text=str(-total).replace(' ','');lines.append(f'{pr} {Fraction(1,den)} '+text+' '+' '.join(map(str,minimum)))
 records.append(dict(candidate_index=rec['candidate_index'],child_support=len(c['rows']),parent_support=count,pivot_pr_added=bool(total),child_covector_on_applied_pivot_column_is_zero=not bool(total),parent_added_pivot_coefficient_numerator=str(-total),parent_added_pivot_coefficient_q=str(Fraction(1,den)),parent_added_pivot_coefficient_powers=minimum,child_drop=drop,source_anchors_only_verified=True,all_augmented_verification_pending=True))
Path('work/7322_parent_lifted_three_literal_row_relations.txt').write_text('\n'.join(lines)+'\n');Path('work/7322_parent_lifted_three_row_relations.json').write_text(json.dumps(dict(status='EXACT_CANDIDATE_COVECTOR_PULLBACK_THROUGH_LITERAL_UNIT_PIVOT_ALL_ACTUAL_AUGMENTED_CHECK_PENDING',records=records,formula='L_parent(v)=ell(v-v_r*Cp), Cp_r=1. Child ell follows from full parent L and ell(Cp)-Cp_r*ell(Cp)=0; all Gaussian changes separately verified.',scope='Constructed candidate relations only, not permission to delete rows.'),indent=2,default=int)+'\n');print([(r['child_support'],r['parent_support'],r['child_covector_on_applied_pivot_column_is_zero'])for r in records])
