from pathlib import Path
from fractions import Fraction
from math import gcd,isqrt
import json,time
start=time.monotonic();D=json.load(open('work/7394_projected270_degree3_ten_point_full.json'));R=json.load(open('work/7394_projected270_degree3_ten_point_restriction.json'));assert D['complete_modular_kernel']==R['complete_modular_kernel'];P=D['prime'];bound=isqrt(P//2);accepted=[];failed=[]
def rr(a):
 if not a:return Fraction(0)
 r0,r1=P,a;t0,t1=0,1
 while abs(r1)>bound:q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
 if not t1 or abs(t1)>bound or gcd(r1,t1)!=1:return None
 c=Fraction(r1,t1);return c if(c.numerator-a*c.denominator)%P==0 else None
for j,col in enumerate(D['complete_modular_kernel']):
 co=['0']*D['variables'];bad=None
 for i,v in col:
  q=rr(v)
  if q is None:bad=i;break
  co[i]=str(q)
 if bad is None:
  wordsupport=len({i//len(D['monomials'])for i,v in col});accepted.append(dict(kernel_column=j,QQ_coefficients=co,support=wordsupport,exact_anchor_ZZ_verification_pending=True,all_actual_augmented_verification_pending=True))
 else:failed.append(dict(kernel_column=j,unreconstructed_coordinate=bad))
accepted.sort(key=lambda x:(x['support'],x['kernel_column']));r={k:D[k]for k in ['degree','strategy','variables','monomials','known_unit_row_weights','source_anchors']};r.update(status='DEGREE3_ALL_MODULAR_COLUMNS_SINGLE_PRIME_QQ_CANDIDATES_ONLY_EXACT_ANCHOR_AND_FULL_ACTUAL_PENDING',reconstructed=accepted,failed=failed,direct_and_cached_kernel_equal=True,seconds=time.monotonic()-start);Path('work/7395_all_degree3_QQ_candidates.json').write_text(json.dumps(r,indent=2)+'\n');print('ALL_DEGREE3_QQ',[(x['kernel_column'],x['support'])for x in accepted],'failed',len(failed),flush=True)
