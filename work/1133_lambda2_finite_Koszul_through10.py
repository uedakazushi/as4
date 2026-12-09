import sys,json,time;sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix
from itertools import product
from flint import nmod_mat
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import quotient
prime=1009;K=s.GF(prime);start=time.monotonic();D=build_model(True,'simple3_lambda2');N=s.Integer(0);vals={int(j):s.sympify(co,locals={'n':N})for j,co in json.loads(Path('research_inputs/scalar_quarter_finite_three_simple_lambda2_main_candidates.json').read_text())[0].items()};C=D['matrix'].subs({var:vals.get(j,0)for j,var in enumerate(D['symbols'])});R=(D['frame']*C[:,:6]).applyfunc(s.expand);W=(D['frame']*C*D['frame'].T).applyfunc(s.expand)
def mod(co):
 a,b=s.cancel(co.xreplace({s.I:s.Integer(469)})).as_numer_denom();return K(int(a)*pow(int(b)%prime,-1,prime))
rels=[[(a,b,mod(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];mult={1:{i:{i:K.one}for i in range(4)}};dims=[1,4]
for n in range(2,11):
 data={}
 for prefix in range(dims[n-2]):
  for ell,rel in enumerate(rels):
   row={}
   for a,b,co in rel:
    for k,value in mult[n-1][4*prefix+a].items():row[4*k+b]=row.get(4*k+b,K.zero)+co*value
   row={k:value for k,value in row.items()if value}
   if row:data[len(rels)*prefix+ell]=row
 coord,free,piv=quotient(data,4*dims[-1],K);mult[n]=coord;dims.append(len(free));print('A_DIM',n,len(free),'SECONDS',round(time.monotonic()-start,2),flush=True)
Ecoords={0:s.ones(1,1)};words={0:[0]};edims=[1,4,6,4,1]
w=list(W)
for n in range(1,5):
 F=DomainMatrix.from_Matrix(s.Matrix(4**n,4**(4-n),w).applyfunc(lambda co:int(mod(co)))).convert_to(K);_,rr=F.transpose().rref();B=F.extract(list(rr),list(range(F.shape[1])));_,cc=B.rref();Ecoords[n]=(F.extract(list(range(F.shape[0])),list(cc))*B.extract(list(range(len(rr))),list(cc)).inv()).to_Matrix();words[n]=list(rr);assert len(rr)==edims[n]
left={}
for n in range(4):
 for l in range(4):left[n,l]=[[int(mod(Ecoords[n+1][l*4**n+word,j]))%prime for j in range(edims[n+1])]for word in words[n]]
reports=[]
for total in range(2,11):
 matrices={};ranks={};shapes={}
 for i in range(max(1,total-4),total+1):
  k=total-i;rows=edims[k+1]*dims[i-1]if k<4 else 0;cols=edims[k]*dims[i];shapes[i]=cols
  if rows==0:ranks[i]=0;continue
  entries=[[0]*cols for _ in range(rows)]
  for previous in range(dims[i-1]):
   for l in range(4):
    aa=mult[i][4*previous+l]
    for u,co in aa.items():
     for e in range(edims[k]):
      for ee,ce in enumerate(left[k,l][e]):
       if ce:entries[ee*dims[i-1]+previous][e*dims[i]+u]=(entries[ee*dims[i-1]+previous][e*dims[i]+u]+int(co)*ce)%prime
  matrices[i]=nmod_mat(entries,prime);ranks[i]=matrices[i].rank()
 for i in matrices:
  if i-1 in matrices:assert not any(matrices[i-1]*matrices[i]),('Notacomplex',total,i)
 homology={i:shapes[i]-ranks.get(i,0)-ranks.get(i+1,0)for i in shapes};print('KOSZUL_TOTAL',total,'HOMOLOGY',homology,flush=True);reports.append({'total_degree':total,'ranks':ranks,'homology':homology})
Path('work/1133_lambda2_finite_Koszul_through10_report.json').write_text(json.dumps({'prime':prime,'parameter':int(N),'A_dimensions':dims,'Koszul_complex':reports},indent=2)+'\n')
