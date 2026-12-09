import json,time,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
j=json.load(open('work/281_cycle_polynomial_pf.json'));t=s.symbols('t:7');x=s.Symbol('x');t0,t1,t2,t3,t4,t5,t6=t;field=s.QQ_I.frac_field(x);F=x*(t2-t5)*t6-t3*t4;H=x*t0*t5-t1*(t2-t3);expr=list(map(s.sympify,j['pf8']))+[s.expand(F*F),s.expand(H*H)];pp=[s.Poly(p,*t,domain=field)for p in expr];mons=sorted(set(m for p in pp for m in p.monoms()),reverse=True);mi={m:i for i,m in enumerate(mons)};data={mi[m]:{}for m in mons}
for col,p in enumerate(pp):
 for m,c in p.terms():
  if c:data[mi[m]][col]=field.from_sympy(c)
D=DomainMatrix(data,(len(mons),167),field);start=time.monotonic();rr,piv=D.rref();print('rank',len(piv),'target_piv',[k for k in piv if k>=165],'seconds',time.monotonic()-start,flush=True);assert all(k<165 for k in piv);R=rr.to_Matrix();w=s.zeros(165,2)
for i,k in enumerate(piv):
 for col in range(2):w[k,col]=s.cancel(R[i,165+col])
WD=DomainMatrix.from_Matrix(w).convert_to(field);assert (D.extract(range(len(mons)),range(165))*WD-D.extract(range(len(mons)),[165,166])).is_zero_matrix
records=[]
for col,Q in enumerate([F,H]):
 den=s.factor(s.lcm([s.denom(e)for e in w[:,col]]));print('target',Q,'den',den,'nonzero',sum(bool(e)for e in w[:,col]),flush=True);records.append({'quadric':str(Q),'denominator':str(den),'pf8_linear_combination':[str(e)for e in w[:,col]]})
Path('work/281_cycle_quadratic_witness.json').write_text(json.dumps(records,indent=2)+'\n')
