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
L=DomainMatrix(data,(len(mons),len(pol)),field);print('full shape',L.shape,flush=True)
num=DomainMatrix.from_Matrix(L.to_Matrix().subs(x,2)).convert_to(s.QQ)
cols=list(num.extract(range(len(mons)),range(165)).rref()[1]);rows=list(num.extract(range(len(mons)),cols).transpose().rref()[1]);assert len(cols)==len(rows)==90
Msmall=L.extract(rows,cols+list(range(165,len(pol))));print('reduced shape',Msmall.shape,flush=True)
from sympy.polys.domains import QQ
cached=json.loads(Path('work/283_five_interpolation_values.json').read_text());assert cached['cols']==cols and cached['rows']==rows
oldD=x**4*(x*x-1)**4;D=(x*(x*x-1)*(3*x+1)*(x**4-2*x**3-2*x*x-2*x+1))**2;N=len(cached['values'])
values=[[QQ.from_sympy(s.sympify(z)*D.subs(x,n)/oldD.subs(x,n))for z in row]for n,row in enumerate(cached['values'],2)]
V=DomainMatrix([[QQ.convert(n**j)for j in range(N)]for n in range(2,2+N)],(N,N),QQ);C=V.inv().matmul(DomainMatrix(values,(N,90*34),QQ)).to_list();Wpoly=s.zeros(165,34)
for j in range(90*34):Wpoly[cols[j//34],j%34]=sum((QQ.to_sympy(C[k][j])*x**k for k in range(N)if C[k][j]),s.S.Zero)
print('interpolated polynomial maxdegree',max(s.degree(q,x)for q in Wpoly if q),flush=True)
DMW=DomainMatrix.from_Matrix(Wpoly).convert_to(field);assert (L.extract(range(len(mons)),range(165))*DMW-L.extract(range(len(mons)),range(165,len(pol))).mul(field.from_sympy(D))).is_zero_matrix
W=s.Matrix(165,34,lambda k,j:s.cancel(s.I*Wpoly[k,j]/(D*units[k])));dens=sorted(set(str(s.factor(s.denom(q)))for q in W if q));print('denominators',dens,flush=True)
out={'coefficient_field':'QQ(i)(x)','construction':'interpolation followed by universal polynomial identity verification; samples alone are not the proof','target_labels':labels,'denominators':dens,'targets':[{'target':str(q),'combination':[str(W[k,col])for k in range(165)]}for col,q in enumerate(targets)]}
Path('work/283_five_quartic_witness_known_den.json').write_text(json.dumps(out,indent=2)+'\n')
for j,h in enumerate(hh):assert s.expand(h.subs({v:0 for v,ok in zip(t,ann[j])if ok}))==0
print('GENERIC_CUBIC_VANISHING_PASS',flush=True)
