from pathlib import Path
import json,time
import sympy as S
from flint import fmpq_mpoly,fmpq_mpoly_ctx,fmpq,fmpq_poly
st=time.monotonic();pc=fmpq_mpoly_ctx.get(('u','t'),ordering='lex');U,T=pc.gens();Z=pc.constant(0);us=S.Symbol('u');cases=json.load(open('work/5466_main_closed_exception_cases.json'))['cases'];gg={};exec(Path('work/5452_main_finite_exception_bound.py').read_text().split('badsets=')[0],gg);allowed=sorted(gg['allowedset']);out=[]
def rat(co):return S.Rational(int(co.numerator),int(co.denominator))
for ci,c in enumerate(cases):
 if c['kind']!='vertical':continue
 qq=list(map(S.Rational,c['q']));a=-qq[1]/(2*qq[2]);b=S.sqrt(4*qq[0]*qq[2]-qq[1]**2)/(2*qq[2]);assert b.is_Rational and b>0;at=a+S.I*b
 def sym(pp):return S.Poly(sum(rat(co)*us**int(ex[0])*at**int(ex[1])for ex,co in pp.to_dict().items()),us,domain=S.QQ_I)
 hp=sym(fmpq_mpoly(c['h'],pc)).monic();original=hp;removed=[]
 def lift(poly):
  result=Z
  for (j,),co in poly.rep.to_dict().items():
   real=S.Rational(int(co.x.numerator),int(co.x.denominator));imag=S.Rational(int(co.y.numerator),int(co.y.denominator));c0=real-imag*a/b;c1=imag/b
   if c0:result+=fmpq(int(c0.p),int(c0.q))*U**int(j)
   if c1:result+=fmpq(int(c1.p),int(c1.q))*U**int(j)*T
  return result
 for fstr in allowed:
  ap=sym(fmpq_mpoly(fstr,pc))
  while (g:=hp.gcd(ap)).degree()>0:removed.append({'allowed_factor':fstr,'divisor':str(lift(g))});hp=hp.exquo(g)
 reduced=lift(hp);reconstructed=hp
 for row in removed:reconstructed*=sym(fmpq_mpoly(row['divisor'],pc))
 assert reconstructed==original
 out.append({'case_index':ci,'q':c['q'],'h':str(reduced),'u_degree':int(hp.degree()),'removed_known_or_excluded_factors':removed})
 print('VERTICAL_REDUCTION',ci,'degree',original.degree(),'->',hp.degree(),'removed',len(removed),flush=True)
Path('work/5468_main_vertical_case_reduction.json').write_text(json.dumps({'cases':out,'seconds':time.monotonic()-st},indent=2)+'\n')
