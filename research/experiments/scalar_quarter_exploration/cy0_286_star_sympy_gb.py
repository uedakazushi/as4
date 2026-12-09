import json,time,sympy as s
from pathlib import Path
r=next(r for r in json.load(open('work/286_adapted_small_supports.json')) if r['case']=='star');u=list(map(s.Symbol,r['variables']));pp=list(map(s.sympify,r['pf8']));hh=list(map(s.sympify,r['H']));start=time.monotonic();print('START_GB',flush=True);G=s.groebner(pp,*u,order='grevlex',domain=s.QQ);print('GB_DONE',len(G),time.monotonic()-start,flush=True)
for j,p in [(0,2),(5,3)]:print('MEMBER',j,p,G.reduce(s.expand(hh[j]**p))[1]==0,time.monotonic()-start,flush=True)
Path('work/286_star_sympy_gb.json').write_text(json.dumps({'basis':list(map(str,G)),'H0_squared':G.reduce(s.expand(hh[0]**2))[1]==0,'H5_cubed':G.reduce(s.expand(hh[5]**3))[1]==0},indent=2)+'\n')
