from pathlib import Path
import json,itertools,time,sys
import sympy as S
sys.path.insert(0,"code")
from exact_multivariate_hilbert import FractionField,Fraction,quotient
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();D=json.load(open('work/4508_discriminant_mu3_sources.json'));src=fmpq_mpoly_ctx.get(('qq',)+tuple('w'+str(j)for j in range(9)));qq,*w=src.gens();K=FractionField((S.Symbol('qq'),))
class ParamPoly:
 def __init__(self,p):
  dd={}
  for m,c in p.to_dict().items():dd.setdefault(m[1:],{})[(int(m[0]),)]=c
  self.dd={m:Fraction(K,K.ctx.from_dict(co),K.onepoly)for m,co in dd.items()}
 def to_dict(self):return self.dd
allF=[fmpq_mpoly(z,src)for z in D['Pf']];pr=Path('work/4506_discriminant_mu3_PL_pivots.txt').read_text().splitlines();selected=[int(z.split()[0])-675 for z in pr[1:]if int(z.split()[0])>=675];Q=[ParamPoly(fmpq_mpoly(z,src))for z in D['Q']];F=[ParamPoly(allF[j])for j in selected];P=fmpq_mpoly(D['P'],src);q=qq;L=[w[0]-2*w[4],2*q*(q+1)*w[1]+(1-7*q*q)*w[3]-q*q*w[8],2*(q+1)*w[2]+(-5*q*q-6*q+5)*w[3]+q*q*w[8],(-q*q-4*q+3)*w[3]+4*(q+1)*w[5]+q*q*w[8],(q*q+4*q-3)*w[3]+4*q*(q+1)*w[6]-q*q*w[8],w[7]-q*w[4]]
mult={1:[{j:K.one}for j in range(9)]};dims=[1,9];basis={0:[(0,)*9],1:[tuple(int(k==j)for k in range(9))for j in range(9)]};records=[]
def addmul(out,row,coef):
 for j,v in row.items():out[j]=out.get(j,K.zero)+coef*v

def image_monomial(ex):
 row={0:K.one};degree=0
 for letter,e in enumerate(ex):
  for _ in range(e):
   degree+=1;out={}
   for b,c in row.items():addmul(out,mult[degree][9*b+letter],c)
   row={j:c for j,c in out.items()if c}
 return row
for degree in range(2,8):
 ncols=9*dims[-1];data=[]
 for b in range(dims[degree-2]):
  for i,j in itertools.combinations(range(9),2):
   row={}
   for a,c in mult[degree-1][9*b+i].items():row[9*a+j]=row.get(9*a+j,K.zero)+c
   for a,c in mult[degree-1][9*b+j].items():row[9*a+i]=row.get(9*a+i,K.zero)-c
   data.append({k:c for k,c in row.items()if c})
 for poly in (Q if degree==2 else F if degree==4 else []):
  row={}
  for ex,c in poly.to_dict().items():
   letter=next(j for j,e in enumerate(ex)if e);prefix=list(ex);prefix[letter]-=1
   for a,v in image_monomial(prefix).items():row[9*a+letter]=row.get(9*a+letter,K.zero)+c*v
  data.append({j:c for j,c in row.items()if c})
 data=[r for r in data if r];coordinates,free,piv=quotient(dict(enumerate(data)),ncols,K);rank=len(piv);co=[coordinates[j]for j in range(ncols)]
 for row in data:
  acc={}
  for j,c in row.items():addmul(acc,co[j],c)
  assert not any(acc.values())
 mult[degree]=co;dims.append(len(free));new=[]
 for col in free:
  b,letter=divmod(col,9);ex=list(basis[degree-1][b]);ex[letter]+=1;new.append(tuple(ex))
 basis[degree]=new
 for j,ex in enumerate(new):assert image_monomial(ex)=={j:K.one}
 records.append({'degree':degree,'matrix_shape':[len(data),ncols],'rank':rank,'quotient_dimension':len(free)});print('EXACT_COMMUTATIVE_DEGREE',degree,'dimension',len(free),'seconds',time.monotonic()-st,flush=True)
for pfindex,pfpoly in enumerate(allF):
 acc={}
 for ex,c in ParamPoly(pfpoly).to_dict().items():addmul(acc,image_monomial(ex),c)
 assert not any(acc.values()),('OMITTED_ORIGINAL_PF_NOT_ZERO',pfindex)
print('PASS_ALL495_ORIGINAL_PF_IN_ACTUAL_GRADED_QUOTIENT',time.monotonic()-st,flush=True)
results=[]
for power in [1,2]:
 for j,l in enumerate(L):
  poly=ParamPoly(P**power*l);acc={}
  for ex,c in poly.to_dict().items():addmul(acc,image_monomial(ex),c)
  zero_image=not any(acc.values());results.append({'P_power':power,'linear_index':j,'zero_in_exact_original_graded_quotient':zero_image});print('P_POWER_L',power,j,zero_image,flush=True)
report={'status':'EXACT_GENERIC_QQ_Q_COMMUTATIVE_QUOTIENT','dimensions':dims,'degree_records':records,'results':results,'seconds':time.monotonic()-st};Path('work/4523_commutative_generic_P2L.json').write_text(json.dumps(report,indent=2)+'\n');print('DONE',time.monotonic()-st)
