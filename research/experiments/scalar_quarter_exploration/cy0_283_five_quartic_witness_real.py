import json,time,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
x=s.Symbol('x');t=s.symbols('t:7');field=s.QQ.poly_ring(x)
pp=list(map(s.sympify,json.load(open('work/283_five_polynomial_pf.json'))['pf8']));hh=list(map(s.sympify,json.load(open('work/283_five_commutator_cubics.json'))['six_cubics']))
ann=json.load(open('work/283_five_linear_annihilators.json'))[1]['coordinate_linear_annihilators']
labels=[(j,k)for j in range(6)for k in range(7)if ann[j][k]];targets=[s.expand(t[k]*hh[j])for j,k in labels]
units=[s.I if s.expand(q/s.I).is_real is True else 1 for q in pp]
# Every Pfaffian has a fixed real/imaginary parity.
units=[s.I if any(s.im(c)!=0 for c in s.Poly(q,*t,x).coeffs())else s.S.One for q in pp]
normpp=[s.expand(q/u)for q,u in zip(pp,units)];normtargets=[s.expand(q/s.I)for q in targets]
pol=[s.Poly(q,*t,domain=field)for q in normpp+normtargets];mons=sorted(set(m for q in pol for m in q.monoms()),reverse=True);mi={m:i for i,m in enumerate(mons)};data={}
for col,q in enumerate(pol):
 for mon,c in q.terms():
  if c:data.setdefault(mi[mon],{})[col]=field.from_sympy(c)
L=DomainMatrix(data,(len(mons),len(pol)),field);print('shape',L.shape,'targets',len(targets),flush=True);start=time.monotonic();R,den,piv=L.rref_den(method='FF');R=R.to_field().mul(R.domain.get_field().one/R.domain.get_field().convert(den));print('rref',time.monotonic()-start,'rank',len(piv),'extra',[v for v in piv if v>=165],flush=True);assert all(k<165 for k in piv);L=L.to_field();field=field.get_field();M=R.to_Matrix();W=s.zeros(165,len(targets))
for i,k in enumerate(piv):
 for col in range(len(targets)):W[k,col]=s.cancel(M[i,165+col])
assert (L.extract(range(len(mons)),range(165))*DomainMatrix.from_Matrix(W).convert_to(field)-L.extract(range(len(mons)),range(165,len(pol)))).is_zero_matrix
W=s.Matrix(165,len(targets),lambda k,j:s.cancel(s.I*W[k,j]/units[k]))
dens=sorted(set(str(s.factor(s.denom(q)))for q in W if q));print('denominators',dens,flush=True)
out={'coefficient_field':'QQ(i)(x)','target_labels':labels,'denominators':dens,'targets':[{'target':str(q),'combination':[str(W[k,col])for k in range(165)]}for col,q in enumerate(targets)]}
Path('work/283_five_quartic_witness_real.json').write_text(json.dumps(out,indent=2)+'\n')
for j,h in enumerate(hh):assert s.expand(h.subs({v:0 for v,ok in zip(t,ann[j])if ok}))==0
print('GENERIC_CUBIC_VANISHING_PASS',flush=True)
