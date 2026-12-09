import json,time,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
j=json.load(open('work/281_cycle_pf.json'));tt=s.symbols('t:7');x=s.Symbol('x');field=s.QQ_I.frac_field(x);pp=[s.Poly(s.sympify(p),*tt,domain=field)for p in j['pf8']];mons=sorted(set(m for p in pp for m in p.monoms()),reverse=True);mi={m:i for i,m in enumerate(mons)};data={i:{mi[m]:field.from_sympy(c)for m,c in p.terms()if c}for i,p in enumerate(pp)};D=DomainMatrix(data,(len(pp),len(mons)),field);start=time.monotonic();print('shape',D.shape,flush=True);rr,piv=D.rref();print('rref rank',len(piv),'seconds',time.monotonic()-start,flush=True);mat=rr.to_Matrix();out=[]
for row in range(len(piv)):
 e=sum(mat[row,k]*s.prod(t**v for t,v in zip(tt,m))for k,m in enumerate(mons)if mat[row,k]);out.append(e);print(s.factor(e),flush=True)
Path('work/281_cycle_quartic_span.json').write_text(json.dumps({'monomials':mons,'pivot_columns':piv,'quartic_span_rref':list(map(str,out))},indent=2)+'\n')
