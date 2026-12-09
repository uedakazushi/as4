from pathlib import Path
import json,sympy as s,time
for name in ['C000','C001','L000','L001','Kz']:
 r=json.load(open('work/361_D1_sq_'+name+'_pf.json'));n=len(r['N']);zz=s.symbols('xi:'+str(n));k=s.Symbol('k');dom=s.QQ.frac_field(k)if name.startswith('L')else s.QQ;P=list(set(s.sympify(p)for p in r['pfaffians']));print('START',name,'n',n,'P',len(P),flush=True);start=time.monotonic();G=s.groebner(P,*zz,domain=dom,order='grevlex');print('GB',name,len(G.polys),'seconds',time.monotonic()-start,flush=True)
 for j,h in enumerate(r['H']):
  h=s.sympify(h)
  if h:
   rem=G.reduce(h*h)[1];print(name,'H',j+1,'squarezero',rem==0,flush=True)
 Path('work/361_'+name+'_gb.json').write_text(json.dumps(dict(name=name,domain=str(dom),polys=[str(p.as_expr())for p in G.polys]),indent=2)+'\n')
