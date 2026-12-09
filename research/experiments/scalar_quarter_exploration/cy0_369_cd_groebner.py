import sympy as s,json,time
for name,pars in [('C',s.symbols('q0',seq=True)),('D',s.symbols('p0 q0',seq=True))]:
 r=json.load(open('work/369_D1_cd_'+name+'_pf.json'));z=s.symbols('xi:4');P=list(set(s.sympify(p)for p in r['pfaffians']));dom=s.QQ.frac_field(*pars);start=time.monotonic();G=s.groebner(P,*z,domain=dom,order='grevlex');print('GB',name,len(G.polys),time.monotonic()-start,flush=True)
 for j,h in enumerate(r['H']):
  h=s.sympify(h)
  if h:print(name,'H',j+1,'squarezero',G.reduce(h*h)[1]==0,flush=True)
