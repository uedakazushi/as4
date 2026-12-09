import sympy as s,json,re
from pathlib import Path
k,t,b=s.symbols('k t b');v=s.symbols('v:15');z,y=s.symbols('z y');loc={str(q):q for q in[*v,z,y]};text=Path('work/1489_lambda3_corner_F0_nonzero.out').read_text();gs=[s.sympify(line.split('=',1)[1].replace('^','**'),locals=loc)for line in text.splitlines()if re.match(r'G\[\d+\]=',line)];j=t/(4*k);h=k-j;V8=-1/(2*k);summ=2*b*j+4*j*j-4;diff=b*(V8-2*k);A=s.cancel((summ+diff)/2);B=s.cancel((summ-diff)/2);values={v[7]:b,v[8]:V8,v[9]:2*k,v[10]:h,v[13]:j,v[11]:A,v[12]:B,v[14]:t,y:1/b,z:1/(4*j*diff)};pol=[]
for idx,q in enumerate(gs):
 if q.has(z)and not values[z]:continue
 val=s.factor(s.cancel(q.subs(values,simultaneous=True)));num,den=val.as_numer_denom()
 if val:pol.append(num);print('EQUATION',idx+1,s.factor(num),flush=True)
G=s.groebner(pol,b,t,k,order='lex');print('LEX',list(G),flush=True);Path('work/1493_lambda3_onezero_F0_corner_parametrized.json').write_text(json.dumps({'substitutions':{str(q):str(val)for q,val in values.items()},'equations':list(map(str,pol)),'lex':list(map(str,G))},indent=2)+'\n')
