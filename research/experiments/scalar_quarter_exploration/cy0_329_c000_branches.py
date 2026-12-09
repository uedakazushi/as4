import json,sympy as s
from pathlib import Path
xx=s.symbols('xi:10');rec=json.loads(Path('work/327_N3_c_000_pf.json').read_text())
for name,sub,gs in [('xi2',{xx[2]:1},[xx[j]for j in[4,6,8,9]]),('xi6',{xx[2]:0,xx[9]:0,xx[6]:1},[xx[j]for j in[4,5,8]])]:
 vs=[v for v in xx if v not in sub];P=[s.expand(s.sympify(v).subs(sub))for v in rec['pfaffians']];H=[s.expand(s.sympify(v).subs(sub))for v in rec['H']]
 def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,m)if e)or'1')for m,co in s.Poly(v,*vs).terms())or'0'
 data='ring r=0,('+','.join(map(str,vs))+'),dp;short=0;option(redSB);option(redTail);ideal I='+','.join(sf(v)for v in P)+';ideal H='+','.join(sf(v)for v in H)+';ideal L='+','.join(sf(v)for v in gs)+';\n'
 Path('work/329_c000_'+name+'_data.sing').write_text(data);Path('work/329_c000_'+name+'_inspect.sing').write_text('< "work/329_c000_'+name+'_data.sing";ideal G=std(I);int j,k,e;for(j=1;j<=size(L);j++){for(k=1;k<=6;k++){for(e=1;e<=4;e++){if(reduce((L[j]*H[k])^e,G)==0){print("PRODUCT "+string(j)+" "+string(k)+" "+string(e));break;}}}}quit;\n')
