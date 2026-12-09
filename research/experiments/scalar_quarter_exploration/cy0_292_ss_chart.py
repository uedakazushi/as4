import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
x,y=s.symbols('x y');zz=s.symbols('z:10');vars_=[zz[j]for j in [0,1,2,3,5,7,9]];src=json.load(open('work/284_six_charts.json'))[0];B=s.Matrix(src['B11']);D=s.diag(*([1]*5+[-s.I]*6));C=(4*x*(y-1)*D*B*D).applyfunc(s.cancel);assert all(s.denom(v)==1 for v in C)
rr,*_=ring(vars_,s.QQ[x,y]);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
def remove_units(p):
 co,primitive=p.primitive()
 return primitive.as_expr(),rr.domain.to_sympy(co)
indices=[ix for ix in combinations(range(11),8)if pf(ix)];polys=[];contents=[]
for ix in indices:
 p,co=remove_units(pf(ix));polys.append(p);contents.append(co)
rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[];hc=[]
for k in range(6):
 h,co=remove_units(sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero));H.append(h);hc.append(co)
Path('work/292_ss_chart.json').write_text(json.dumps({'variables':list(map(str,vars_)),'C':C.tolist(),'pf_indices':indices,'pfaffians':list(map(str,polys)),'pf_contents':list(map(str,contents)),'H':list(map(str,H)),'H_contents':list(map(str,hc))},indent=2,default=str)+'\n')
base='ring r=(0,x,y),('+','.join(map(str,vars_))+'),dp;\nshort=0;option(redSB);option(redTail);\nideal I='+','.join(str(p).replace('**','^')for p in polys)+';\nideal H='+','.join(str(p).replace('**','^')for p in H)+';\nprint("SS_DATA_READY");\n'
Path('work/292_ss_data.sing').write_text(base)
Path('work/292_ss_degree4.sing').write_text('< "work/292_ss_data.sing";\ndegBound=4;ideal G=std(I);print("SS_DEGREE4_GB_READY");print(size(G));write("work/292_ss_degree4_gb.txt",G);quit;\n')
print('SS_CHART_READY',len(indices),'H0=',s.factor(H[0]),flush=True)
