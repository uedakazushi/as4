import json,sympy as s,time
from pathlib import Path
j=json.load(open('work/281_cycle_samples.json'));t=s.symbols('t:7');x=s.Symbol('x');t0,t1,t2,t3,t4,t5,t6=t;mm=list(map(s.sympify,json.load(open('work/281_cycle_symmetric_minors.json'))['symmetric5_minors']));out=[]
for val in[2,1,-1,s.Rational(1,2)]:
 rec=next(c for c in j if c['x']==str(val));G=s.groebner(list(map(s.sympify,rec['GB'])),*t,extension=s.I);F=val*(t2-t5)*t6-t3*t4;H=val*t0*t5-t1*(t2-t3);res=[]
 for name,p in[('F',F),('H',H)]:
  powers=[]
  for k in[2,3,4]:
   yes=G.reduce(s.expand(p**k))[1]==0;powers.append(yes)
  print(val,name,powers,flush=True);res.append(powers)
 GG=s.groebner(list(G)+[F,H],*t,extension=s.I);bad=[]
 for idx,m in enumerate(mm):
  if GG.reduce(s.expand(m.subs(x,val)))[1]!=0:bad.append(idx)
 print(val,'addFH','GB',len(GG),'bad minors',len(bad),flush=True)
 out.append({'x':str(val),'F_H_powers234':res,'with_FH_GB':list(map(str,GG)),'bad_minors':bad});Path('work/281_cycle_radical_probe.json').write_text(json.dumps(out,indent=2)+'\n')
