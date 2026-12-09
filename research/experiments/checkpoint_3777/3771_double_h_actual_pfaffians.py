from pathlib import Path
import sys,json,sympy as S,itertools,functools,time
from sympy.polys.rings import ring
from flint import fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());lin=json.loads(Path('work/3754_homogeneous_axis_V.json').read_text());h=S.Symbol('hh');alpha=S.real_root(S.Rational(-1,2),3);K=S.QQ.algebraic_field(S.I,alpha);a=K.from_sympy(alpha);xx=K.one/a-a*a;pc=fmpq_mpoly_ctx.get(('x','y','t'));PR,T=ring('T',K)
def evh(q):
 n,d=S.cancel(S.sympify(q,locals={'hh':h})).as_numer_denom()
 def ev(p):return sum((K.convert(c)*a**int(m[0])for m,c in S.Poly(p,h,domain=S.QQ).terms()),K.zero)
 return ev(n)/ev(d)
def model(sv,rv,fv):
 V=[PR(evh(row[0])*sv+evh(row[2])*rv)+PR(evh(row[1]))*fv for row in lin['V']];C=[[PR.zero]*12 for _ in range(12)]
 for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
  co=PR.zero
  for p,v in zip(row,V):
   val=sum((K.convert(S.Rational(str(c)))*xx**int(m[0])for m,c in fmpq_mpoly(p,pc).to_dict().items()if not m[1]and not m[2]),K.zero);co+=PR(val)*v
  C[i][j]=co;C[j][i]=-co
 @functools.lru_cache(None)
 def pf(ix):
  if not ix:return PR.one
  return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),PR.zero)
 G=PR.zero;nonzero=0;degrees={}
 for ix in itertools.combinations(range(12),8):
  p=pf(ix)
  if p:
   nonzero+=1;G=p if not G else G.gcd(p);degrees[str(p.degree())]=degrees.get(str(p.degree()),0)+1
 G=G.monic()if G else G;return C,{'nonzero_eight_pf':nonzero,'gcd':str(G),'gcd_coefficients':{str(m[0]):[str(v)for v in c.to_list()]for m,c in G.to_dict().items()},'degree_histogram':degrees}
C,rec=model(K.one,-K.one,T);print('DOUBLE_H_AFFINE_LINE_ORIGINAL_ALL495_PF',rec,flush=True)
Ci,ri=model(K.zero,K.zero,PR.one);print('DOUBLE_H_INFINITY_ORIGINAL_ALL495_PF',ri,flush=True)
Path('work/3771_double_h_actual_pfaffians.json').write_text(json.dumps({'status':'EXACT_ALL495_PF_ON_SPECIAL_CONIC_LINE','affine_line':rec,'infinity':ri,'seconds':time.monotonic()-st},indent=2)+'\n')
