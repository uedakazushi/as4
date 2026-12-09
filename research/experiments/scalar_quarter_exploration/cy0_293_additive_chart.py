import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
x,y=s.symbols('x y');z=s.symbols('z:10');vs=[z[j]for j in [0,1,2,3,5,7,9]];B=s.Matrix(json.load(open('work/284_six_charts.json'))[0]['B11']).subs(y,x+1);D=s.diag(*([1]*5+[-s.I]*6));C=(4*x*x*D*B*D).applyfunc(s.cancel);assert all(s.denom(v)==1 for v in C);print('C_READY',flush=True)
rr,*_=ring(vs,s.QQ[x]);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
@lru_cache(None)
def pf(ix):
 if not ix:return rr.one
 return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
indices=[ix for ix in combinations(range(11),8)if pf(ix)];pp=[];pc=[]
for n,ix in enumerate(indices):
 co,p=pf(ix).primitive();pp.append(p.as_expr());pc.append(rr.domain.to_sympy(co))
 if n%50==0:print('PF',n,flush=True)
rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[];HC=[]
for k in range(6):
 co,h=sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive();HH.append(h.as_expr());HC.append(rr.domain.to_sympy(co))
Path('work/293_additive_chart.json').write_text(json.dumps({'variables':list(map(str,vs)),'C':C.tolist(),'B11':B.tolist(),'pf_indices':indices,'pfaffians':list(map(str,pp)),'pf_contents':list(map(str,pc)),'H':list(map(str,HH)),'H_contents':list(map(str,HC))},indent=2,default=str)+'\n')
base='LIB "primdec.lib";\nring r=(0,x),('+','.join(map(str,vs))+'),dp;\nshort=0;option(redSB);option(redTail);\nideal I='+','.join(str(p).replace('**','^')for p in pp)+';\nideal H='+','.join(str(p).replace('**','^')for p in HH)+';\nprint("ADDITIVE_DATA_READY");\n';Path('work/293_additive_data.sing').write_text(base)
cmd='''< "work/293_additive_data.sing";
ideal G=std(I);print("ADDITIVE_GB_READY");print(size(G));print(dim(G));int a;ideal J;string ss;
for(a=1;a<=3;a++){print("SAT "+string(a));J=sat(I,ideal(H[a]));print(J);ss="work/293_additive_sat"+string(a-1)+".txt";write(ss,J);}
quit;
''';Path('work/293_additive_saturations.sing').write_text(cmd);print('ADDITIVE_CHART_READY',flush=True)
