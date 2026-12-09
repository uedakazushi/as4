import json,sympy as s
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
xx=s.symbols('xi:10');rec=json.loads(Path('work/327_N3_c_100_pf.json').read_text());sub={xx[j]:0 for j in[2,6,9]};C=s.Matrix(rec['Cr']).subs(sub);B=C[[1,3,6,10],[0,2,4,7,8]];vs=[v for v in xx if v not in sub];
P=[s.expand(s.sympify(v).subs(sub))for v in rec['pfaffians']];P=[v for v in P if v!=0];H=[s.expand(s.sympify(v).subs(sub))for v in rec['H']];normals=[];targets=[];min3=[]
for ix in combinations(range(5),3):
 nn=[s.expand((-1)**j*B[[k for k in range(4)if k!=j],list(ix)].det())for j in range(4)];normals.append(nn);targets.append(s.expand(nn[0]*nn[3]+nn[1]*nn[2]));min3.extend(nn)
mon=sorted(set(m for v in min3+H for m,co in s.Poly(v,*vs).terms()));A=s.Matrix([[s.Poly(v,*vs).coeff_monomial(m)for v in min3]for m in mon]);HH=s.Matrix([[s.Poly(v,*vs).coeff_monomial(m)for v in H]for m in mon]);R,piv=A.row_join(HH).rref();print('H_IN_MIN3',A.rank(),A.row_join(HH).rank(),flush=True)
def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,m)if e)or'1')for m,co in s.Poly(v,*vs).terms())or'0'
Path('work/328_c100_block_cert.sing').write_text('ring r=0,('+','.join(map(str,vs))+'),dp;short=0;option(redSB);option(redTail);ideal I='+','.join(sf(v)for v in P)+';ideal G=std(I);ideal T='+','.join(sf(v)for v in targets)+';int j,e;for(j=1;j<=size(T);j++){for(e=1;e<=3;e++){if(reduce(T[j]^e,G)==0){print("NORMAL_QUAD "+string(j)+" "+string(e));break;}}}quit;\n')
Path('work/328_c100_block_cert.json').write_text(json.dumps({'B':[[str(v)for v in row]for row in B.tolist()],'P':list(map(str,P)),'H':list(map(str,H)),'normals':[[str(v)for v in row]for row in normals],'targets':list(map(str,targets))},indent=2)+'\n')
