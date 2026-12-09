import sys,json
sys.path.insert(0,'code')
import sympy as s
from itertools import product
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from exact_multivariate_hilbert import hilbert
a,b,c,d=Y;out=[]
for x,y in [(0,0),(1,1),(1,0),(0,1),(2,3)]:
 data=reconstruct([a*b+c*d,a*c+b*d+x*c*d,a*d+b*d+y*c*d,b*b,c*c,d*d],bordered=False)
 v=data['symbols'];sub={v[j]:int(j==8) for j in range(9)}
 PS=s.factor(data['SS_Pfaffian'].subs(sub))
 mon=tuple(4 if j==8 else 0 for j in range(9))
 bad=sum(1 for ix in __import__('itertools').combinations(range(12),8) if data['pfaffian_function'](ix).get(mon,0)!=0)

 print('params',x,y,'PS',PS,'badPf',bad,flush=True)
 row={'parameters':[x,y],'PS':str(PS),'nonzero8Pf':bad}
 if PS and not bad:
  C=s.zeros(12)
  for co,(j,k) in zip(data['kernel']*s.Matrix([int(j==8) for j in range(9)]),PAIRS):C[j,k]=co;C[k,j]=-co
  W=(data['frame']*C*data['frame'].T).applyfunc(s.expand);R=s.Matrix.hstack(*W.columnspace());K=s.QQ_I
  relations=lambda RR:[[(j,k,K.from_sympy(s.expand(RR[4*j+k,col]))) for j,k in product(range(4),repeat=2) if RR[4*j+k,col]!=0] for col in range(RR.cols)]
  H,st=hilbert(relations(R),K,6);HE,est=hilbert(relations(s.Matrix.hstack(*R.T.nullspace())),K,5);row.update({'HA':H,'HE':HE});print('H',H,'E',HE,flush=True)
 out.append(row);open('work/1797_two_mixed_numeric_candidates.json','w').write(json.dumps(out,indent=2)+'\n')
