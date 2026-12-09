import json,sympy as z
from pathlib import Path
r,s,A,C,b,p,c,h,k=z.symbols('r s A C b p c h k');lv={str(q):q for q in(r,s,A,C,b,p,c,h,k)};data=json.loads(Path('work/1367_lambda3_Dzero_new_linear_reduction_report.json').read_text());cs=A*(1-s)/(4*s);js=-A/4+(1+s)*b/2;hs=cs+A/2+(1+s)*b/2+1/b;ps=z.cancel((-A-2*js-2*cs)/(s+1));ks=hs+js+cs;su={r:-1,C:0,c:cs,h:hs,p:ps,k:ks};out=[]
for i,q in enumerate(data['constraints']):
 qq=z.factor(z.sympify(q,locals=lv).subs(su,simultaneous=True));out.append(str(qq));print('RMINUS1_J',i,qq,flush=True)
Path('work/1394_lambda3_axis010_rminus1_boundary_report.json').write_text(json.dumps({'scope':'Flag010,r=-1,usingnewBline/J3/EandL1minus;alllowdenforcedsafe','constraints':out,'p_solution':str(ps),'h_solution':str(hs)},indent=2)+'\n')
