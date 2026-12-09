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
col_order=list(reversed(range(165)));cols=[col_order[k]for k in num.extract(range(len(mons)),col_order).rref()[1]];rows=list(num.extract(range(len(mons)),cols).transpose().rref()[1]);assert len(cols)==len(rows)==90
Msmall=L.extract(rows,cols+list(range(165,len(pol))));print('reduced shape',Msmall.shape,flush=True)
from sympy.polys.domains import QQ
D=x**4*(x*x-1)**4;N=30
SM=Msmall.to_Matrix();entries=[[(int(m[0]),QQ.from_sympy(c))for m,c in s.Poly(v,x).terms()if c]for v in SM]
values=[]
for n in range(2,2+N):
 flat=[sum((c*n**e for e,c in terms),QQ.zero)for terms in entries];num=DomainMatrix([flat[124*i:124*(i+1)]for i in range(90)],(90,124),QQ)
 Wn=num.extract(range(90),range(90)).inv().matmul(num.extract(range(90),range(90,124))).mul(QQ.convert(n**4*(n*n-1)**4));values.append([q for row in Wn.to_list()for q in row]);print('sample',n,flush=True)
Path('work/283_five_interpolation_reverse_values.json').write_text(json.dumps({'rows':rows,'cols':cols,'values':[[str(v)for v in row]for row in values]},indent=None)+'\n')
# Rational interpolation only constructs candidates; original polynomial identities certify them below.
W=s.zeros(165,34);cache={}
for j in range(90*34):
 vv=[QQ.to_sympy(values[n-2][j])/D.subs(x,n)for n in range(2,2+N)]
 if not any(vv):continue
 first=next(q for q in vv if q);key=tuple(s.cancel(q/first)for q in vv)
 if key not in cache:cache[key]=s.cancel(s.rational_interpolate(list(zip(range(2,2+N),key)),14,X=x))
 W[cols[j//34],j%34]=s.cancel(first*cache[key])
print('rational interpolated unique',len(cache),flush=True)
L=L.to_field();field=field.get_field();DMW=DomainMatrix.from_Matrix(W).convert_to(field);assert (L.extract(range(len(mons)),range(165))*DMW-L.extract(range(len(mons)),range(165,len(pol)))).is_zero_matrix
W=s.Matrix(165,34,lambda k,j:s.cancel(s.I*W[k,j]/units[k]));dens=sorted(set(str(s.factor(s.denom(q)))for q in W if q));print('denominators',dens,flush=True)
out={'coefficient_field':'QQ(i)(x)','construction':'rational interpolation followed by universal polynomial identity verification; samples alone are not the proof','target_labels':labels,'denominators':dens,'targets':[{'target':str(q),'combination':[str(W[k,col])for k in range(165)]}for col,q in enumerate(targets)]}
Path('work/283_five_quartic_witness_reverse.json').write_text(json.dumps(out,indent=2)+'\n')
for j,h in enumerate(hh):assert s.expand(h.subs({v:0 for v,ok in zip(t,ann[j])if ok}))==0
print('GENERIC_CUBIC_VANISHING_PASS',flush=True)
