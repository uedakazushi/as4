import sys,json,time,math
from pathlib import Path
from itertools import product
sys.path.insert(0,'code')
import sympy as s
from scalar_quarter_finite_three_model import build_model
from exact_multivariate_hilbert import quotient
D=build_model(False,'double3_lambda101');v=D['symbols'];values={1:1,2:1,3:-1,4:-s.Rational(4,3),5:-s.Rational(2,3),7:-s.Rational(2,3),8:s.Rational(8,9),10:s.Rational(2,3),11:s.Rational(1,3),12:-2,13:s.Rational(1,3)};C=D['matrix'].subs({var:values.get(j,0)for j,var in enumerate(v)});R=(D['frame']*C[:,:6]).applyfunc(s.expand);K=s.QQ_I;relations=[[(a,b,K.from_sympy(R[4*a+b,j]))for a,b in product(range(4),repeat=2)if R[4*a+b,j]!=0]for j in range(6)];mult={i:{i:K.one}for i in range(4)};dims=[1,4];reports=[];start=time.monotonic()
for n in range(2,10):
 data={}
 for pre in range(dims[n-2]):
  for ell,relation in enumerate(relations):
   row={}
   for i,j,co in relation:
    for k,val in mult[4*pre+i].items():row[4*k+j]=row.get(4*k+j,K.zero)+co*val
   row={j:co for j,co in row.items()if co}
   if row:data[len(relations)*pre+ell]=row
 shape=(len(relations)*dims[n-2],4*dims[n-1]);mult,free,piv=quotient(data,shape[1],K);dims.append(len(free));reports.append({'degree':n,'dimension':len(free),'expected':math.comb(n+3,3),'shape':shape});print(n,len(free),'EXPECTED',math.comb(n+3,3),'ELAPSED',round(time.monotonic()-start,2),flush=True);Path('work/1011_double101_core_hilbert_report.json').write_text(json.dumps({'dimensions':dims,'stages':reports,'scope':'Finite-degree Hilbert computation only;not Koszul/AS proof.'},indent=2)+'\n')
 if len(free)!=math.comb(n+3,3):break
