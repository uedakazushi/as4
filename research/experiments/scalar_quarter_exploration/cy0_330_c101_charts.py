import json,sympy as s
from pathlib import Path
rec=json.loads(Path('work/327_N3_c_101_pf.json').read_text());xx=s.symbols('xi:10');H=list(map(s.sympify,rec['H']))
spec=[('global',{},[g*h for g in[xx[4],xx[6],xx[9]]for h in H]),('open',{xx[4]:0,xx[6]:0,xx[9]:0,xx[8]:1},[g*h for g in[xx[7]+5,3*xx[2]+19*xx[3],3*xx[1]+2,34*xx[3]**2+3*xx[0]-26*xx[5]]for h in H]),('closed',{xx[4]:0,xx[6]:0,xx[9]:0,xx[8]:0,xx[7]:1},[xx[1]*(2*xx[1]+1)*H[j]for j in[1,2]]),('zero',{xx[4]:0,xx[6]:0,xx[9]:0,xx[8]:0,xx[7]:1,xx[1]:0},[xx[3],xx[5]]),('half',{xx[4]:0,xx[6]:0,xx[9]:0,xx[8]:0,xx[7]:1,xx[1]:-s.Rational(1,2)},[(xx[2]+xx[3])*H[1]])]
for name,sub,targets in spec:
 vs=[v for v in xx if v not in sub];P=[s.expand(s.sympify(v).subs(sub))for v in rec['pfaffians']];T=[s.expand(v.subs(sub))for v in targets]
 def sf(v):return '+'.join('('+str(co)+')*'+('*'.join(str(x)+'^'+str(e)for x,e in zip(vs,m)if e)or'1')for m,co in s.Poly(v,*vs).terms())or'0'
 data='ring r=0,('+','.join(map(str,vs))+'),dp;short=0;option(redSB);option(redTail);ideal I='+','.join(sf(v)for v in P)+';ideal T='+','.join(sf(v)for v in T)+';';Path('work/330_c101_'+name+'_data.sing').write_text(data);Path('work/330_c101_'+name+'_inspect.sing').write_text('< "work/330_c101_'+name+'_data.sing";ideal G=std(I);int j,e;for(j=1;j<=ncols(matrix(T));j++){for(e=1;e<=5;e++){if(reduce(T[j]^e,G)==0){print("POWER "+string(j)+" "+string(e));break;}}}quit;\n')
Path('work/330_c101_chart_specs.json').write_text(json.dumps([{'name':name,'sub':{str(k):str(v)for k,v in sub.items()},'targets':list(map(str,targets))}for name,sub,targets in spec],indent=2)+'\n')
