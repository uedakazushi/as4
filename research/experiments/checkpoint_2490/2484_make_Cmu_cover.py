from pathlib import Path
src=Path('work/2431_binary_T2_old_B_candidate_cover.py').read_text();header=src[:src.index('flags=json.loads')];header=header.replace('K=s.QQ.algebraic_field(s.I,s.sqrt(2))','K=s.QQ.algebraic_field(s.sqrt(10+6*s.sqrt(2)))').replace('ii=K.from_sympy(s.I);tt=K.from_sympy(s.sqrt(2));delta=K.from_sympy(s.I*s.sqrt(2));assert s.expand(K.ext.as_expr()-(s.I+s.sqrt(2)))==0','ii=K.zero;tt=K.from_sympy(s.sqrt(10+6*s.sqrt(2)));delta=K.one;assert K.mod.degree()==4');header=header.replace("def mapB(c):return eb(","def mapB(c):\n assert not c.imag\n return eb(")
setup='''case_results=[]
for label in ['mu_zero','mu_nonzero']:
 T=tt*tt;eta=tt*(T-4)/2*(-1 if label=='mu_zero'else1);S=1-T if label=='mu_zero'else59*T-1091;Fr=NativeQuadraticFunctionField(Adapter(),S);rr=Fr.generator;mu=Fr.zero if label=='mu_zero'else Fr(tt*(T-19)/2);E=Fr;E.convert=lambda v:E(K.convert(v))
 def mapH(co):return mapB(co.a)+eta*mapB(co.b)
 def mapF(co):return Fr(mapH(co.a))+rr*Fr(mapH(co.b))
 assert Fr(mapH(ns['S']))==rr*rr
'''.replace('else1','else 1').replace('else59','else 59')
body=src[src.index(' from functools import lru_cache'):];body=body.replace('T=E.convert(2)','T=E(tt*tt)').replace('assert lam==4*mu+tt','assert lam==-(T-6)*(mu+tt/4)').replace('assert Ad==E.convert(-10)and Cmu==E.convert(-8)','assert Ad and not Cmu and T*T-20*T+28==E.zero').replace('assert Ad and Cmu and T-4','assert Ad and T-4 and T-2').replace('E.convert(-4608)','2304*(T-4)*(4*T-7)').replace('assert ff and gg','assert ff.norm()and gg.norm()')
i=body.index(" flag=next(c for c in flags['results']");end=body.index(' _,rank=nmod_mat',i);body=body[:i]+''' from flint import nmod_poly
 embedding=None
 for prime in list(s.primerange(1000,30000)):
  roots=[(-int(q[0])*pow(int(q[1]),-1,prime))%prime for q,e in nmod_poly([28,0,-20,0,1],prime).factor()[1]if q.degree()==1]
  if not roots:continue
  tm=roots[0]
  def sampleK(co):
   out=0
   for a in co.to_list():out=(out*tm+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
   return out
  try:
   rs=s.sqrt_mod(sampleK(S),prime,all_roots=True)
   if len(rs)!=2:continue
   rm=int(rs[0])
   for q in sources:
    for co in q.values():sampleK(co.a);sampleK(co.b)
  except(ValueError,ZeroDivisionError):continue
  embedding=[int(prime),tm,rm];break
 assert embedding
 def sample(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime
'''+body[end:]
body=body.replace("flag['nonzero_pivot_norms']","'not_checked_here'");body=body.replace('2431_binary_T2_old_B_candidate_cover','2484_binary_Cmu_candidate_cover').replace('T2_OLD_B','Cmu').replace("'case':label,'status':'PASS'","'case':label,'embedding':embedding,'status':'PASS'")
Path('work/2484_binary_Cmu_candidate_cover.py').write_text(header+setup+body)
