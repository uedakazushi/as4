from pathlib import Path
s=Path('work/4522_commutative_r2_P2L.py').read_text();s=s.replace('import json,itertools,time','import json,itertools,time,sys\nimport sympy as S\nsys.path.insert(0,"code")\nfrom exact_multivariate_hilbert import FractionField,Fraction,quotient')
a=s.index('st=time.monotonic();');b=s.index('mult={1:',a)
head='''st=time.monotonic();D=json.load(open('work/4508_discriminant_mu3_sources.json'));src=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));qq,*w=src.gens();K=FractionField((S.Symbol('qq'),))
class ParamPoly:
 def __init__(self,p):
  dd={}
  for m,c in p.to_dict().items():dd.setdefault(m[1:],{})[(int(m[0]),)]=c
  self.dd={m:Fraction(K,K.ctx.from_dict(co),K.onepoly)for m,co in dd.items()}
 def to_dict(self):return self.dd
allF=[fmpq_mpoly(z,src)for z in D['Pf']];pr=Path('work/4506_discriminant_mu3_PL_pivots.txt').read_text().splitlines();selected=[int(z.split()[0])-675 for z in pr[1:]if int(z.split()[0])>=675];Q=[ParamPoly(fmpq_mpoly(z,src))for z in D['Q']];F=[ParamPoly(allF[j])for j in selected];P=fmpq_mpoly(D['P'],src);q=qq;L=[w[0]-2*w[4],2*q*(q+1)*w[1]+(1-7*q*q)*w[3]-q*q*w[8],2*(q+1)*w[2]+(-5*q*q-6*q+5)*w[3]+q*q*w[8],(-q*q-4*q+3)*w[3]+4*(q+1)*w[5]+q*q*w[8],(q*q+4*q-3)*w[3]+4*q*(q+1)*w[6]-q*q*w[8],w[7]-q*w[4]]
'''
s=s[:a]+head+s[b:];s=s.replace('fmpq(1)','K.one').replace('fmpq(0)','K.zero');a=s.index(' data=[r for r in data if r];M=');b=s.index(' for row in data:',a)
s=s[:a]+''' data=[r for r in data if r];coordinates,free,piv=quotient(dict(enumerate(data)),ncols,K);rank=len(piv);co=[coordinates[j]for j in range(ncols)]
'''+s[b:]
s=s.replace('poly=P**power*l;acc={}','poly=ParamPoly(P**power*l);acc={}')
s=s.replace("'EXACT_CLOSED_R2_COMMUTATIVE_QUOTIENT'","'EXACT_GENERIC_QQ_Q_COMMUTATIVE_QUOTIENT'").replace('4522_commutative_r2_P2L.json','4523_commutative_generic_P2L.json')
# Check every original degree-four Pfaffian, including those omitted from discovery.
pos=s.index('results=[]');s=s[:pos]+'''for pfindex,pfpoly in enumerate(allF):
 acc={}
 for ex,c in ParamPoly(pfpoly).to_dict().items():addmul(acc,image_monomial(ex),c)
 assert not any(acc.values()),('OMITTED_ORIGINAL_PF_NOT_ZERO',pfindex)
print('PASS_ALL495_ORIGINAL_PF_IN_ACTUAL_GRADED_QUOTIENT',time.monotonic()-st,flush=True)
'''+s[pos:]
Path('work/4523_commutative_generic_P2L.py').write_text(s)
print('PREPARED_GENERIC_QQ_Q_GRADED_QUOTIENT')
