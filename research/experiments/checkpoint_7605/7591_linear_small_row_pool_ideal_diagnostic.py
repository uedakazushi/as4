from pathlib import Path
import json,time
from flint import fmpz_mpoly
h=Path('work/7306_actual_two_source_polynomial_completion_independent.py').read_text();exec(h[:h.index("prefix='work/7302")]);start=time.monotonic();D=json.load(open('work/7554_exact_lazy230_saved_source_pool.json'));row=next(r for r in D['pools']if r['row']==302055424);small=next(e for e in row['entries']if e['source_key']==260);assert small['N']=='8*tau-173';v=S.Rational(173,8);g=S.Poly(0,k,domain='QQ');steps=[]
for e in row['entries']:
 F=fmpz_mpoly(e['N'],ctx);U=S.Poly.from_dict({tuple(map(int,m)):int(c)for m,c in F.to_dict().items()},(k,t),domain='QQ');r=S.Poly(U.as_expr().subs(t,v),k,domain='QQ');g=S.gcd(g,r).monic()if(g or r)else g;steps.append(dict(source_key=e['source_key'],remainder_degree=int(r.degree())if r else -1,partial_univariate_gcd=str(g.as_expr())));print('LINEAR_ROW_QUOTIENT_GCD',e['source_key'],g.degree(),flush=True)
 if g.is_one:break
F=S.Poly(1,k,domain='QQ')
for f in sf:
 U=S.Poly.from_dict({tuple(map(int,m)):int(c)for m,c in f.to_dict().items()},(k,t),domain='QQ');F*=S.Poly(U.as_expr().subs(t,v),k,domain='QQ')
rem=F.rem(g)if not g.is_one else S.Poly(0,k,domain='QQ');nilpotence=None;power=S.Poly(1,k,domain='QQ')
for j in range(1,int(g.degree())+2):
 power=(power*rem).rem(g)
 if power.is_zero:nilpotence=j;break
R=dict(status='EXACT_LINEAR_ROW_SAVED_POOL_QUOTIENT_IDEAL_DIAGNOSTIC_EXPLICIT_SOURCE_WEIGHTS_PENDING',row=row['row'],linear_generator=small['N'],substitution=str(v),steps=steps,final_univariate_gcd=str(g.as_expr()),ideal_already_QQ_unit=g.is_one,known_SF_product_nilpotence=nilpotence,seconds=time.monotonic()-start,scope='Bounded saved actual source pool only, not all634columns. An ideal diagnostic is not an adopted Gaussian pivot: explicit source weights and full vector certificate still required.');Path('work/7591_linear_small_row_pool_ideal_diagnostic.json').write_text(json.dumps(R,indent=2)+'\n');print('LINEAR_ROW_POOL_DIAGNOSTIC',g.is_one,nilpotence,R['seconds'],flush=True)
