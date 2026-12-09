import json,sympy as s
from pathlib import Path
rec=json.loads(Path('work/327_N3_c_011_pf.json').read_text());xx=s.symbols('xi:7')
for name,sub,targets in [('mid',{xx[5]:0,xx[6]:1},[xx[1]*(2*xx[1]-1)*s.sympify(rec['H'][j])for j in[1,2]]),('zero',{xx[5]:0,xx[6]:1,xx[1]:0},[xx[3],xx[4]]),('half',{xx[5]:0,xx[6]:1,xx[1]:s.Rational(1,2)},[2*xx[3]-1,xx[2]-3*xx[4]])]:
 vs=[v for v in xx if v not in sub];P=[s.expand(s.sympify(v).subs(sub))for v in rec['pfaffians']];targets=[s.expand(v.subs(sub))for v in targets]
 def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,m)if e)or'1')for m,co in s.Poly(v,*vs).terms())or'0'
 data='ring r=0,('+','.join(map(str,vs))+'),dp;short=0;option(redSB);option(redTail);ideal I='+','.join(sf(v)for v in P)+';ideal T='+','.join(sf(v)for v in targets)+';'
 Path('work/330_c011_'+name+'_data.sing').write_text(data);Path('work/330_c011_'+name+'_inspect.sing').write_text('< "work/330_c011_'+name+'_data.sing";ideal G=std(I);int j,e;for(j=1;j<=size(T);j++){for(e=1;e<=4;e++){if(reduce(T[j]^e,G)==0){print("POWER "+string(j)+" "+string(e));break;}}}quit;\n')
