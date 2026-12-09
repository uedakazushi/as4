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
import argparse
from sympy.polys.domains import QQ
parser=argparse.ArgumentParser();parser.add_argument('kind',choices=['forward','reverse']);kind=parser.parse_args().kind
cachepath=Path('work/283_five_interpolation'+('_reverse'if kind=='reverse'else '')+'_values.json');
if cachepath.exists():
 cached=json.loads(cachepath.read_text())
else:
 if kind=='reverse':
  order=list(reversed(range(165)));cols=[order[k]for k in num.extract(range(len(mons)),order).rref()[1]];rows=list(num.extract(range(len(mons)),cols).transpose().rref()[1])
 cached={'cols':cols,'rows':rows,'values':[]}
cols=cached['cols'];rows=cached['rows'];Msmall=L.extract(rows,cols+list(range(165,len(pol))));N=60;oldD=x**4*(x*x-1)**4
values=[[QQ.from_sympy(s.sympify(v))for v in row]for row in cached['values']];SM=Msmall.to_Matrix();entries=[[(int(m[0]),QQ.from_sympy(c))for m,c in s.Poly(v,x).terms()if c]for v in SM]
for n in range(2+len(values),2+N):
 flat=[sum((c*n**e for e,c in terms),QQ.zero)for terms in entries];num=DomainMatrix([flat[124*i:124*(i+1)]for i in range(90)],(90,124),QQ);Wn=num.extract(range(90),range(90)).inv().matmul(num.extract(range(90),range(90,124))).mul(QQ.convert(n**4*(n*n-1)**4));values.append([q for row in Wn.to_list()for q in row]);print('sample',n,flush=True)
cachepath.write_text(json.dumps({'rows':rows,'cols':cols,'values':[[str(v)for v in row]for row in values]},indent=None)+'\n')
raw=[[q/QQ.convert(n**4*(n*n-1)**4)for q in row]for n,row in enumerate(values,2)];VI=DomainMatrix([[QQ.convert(n**j)for j in range(N)]for n in range(2,2+N)],(N,N),QQ).inv();D=s.S.One
for iteration in range(12):
 scaled=[[q*QQ.from_sympy(D.subs(x,n))for q in row]for n,row in enumerate(raw,2)];C=VI.matmul(DomainMatrix(scaled,(N,90*34),QQ)).to_list();bad=next((j for j in range(90*34)if any(C[k][j]for k in range(N-3,N))),None)
 if bad is None:break
 data=[(n,QQ.to_sympy(row[bad]))for n,row in enumerate(raw,2)];fun=s.cancel(s.rational_interpolate(data,(N-1)//2,X=x));num,den=s.fraction(fun);new=s.lcm(s.Poly(D,x),s.Poly(den,x)).monic().as_expr();print('den upgrade',iteration,'column',bad,'rational degrees',s.degree(num,x),s.degree(den,x),'common degree',s.degree(new,x),flush=True);assert new!=D;D=new
else:raise AssertionError('denominator recovery did not stabilize')
print('common denominator',s.factor(D),flush=True);Wpoly=s.zeros(165,34)
for j in range(90*34):Wpoly[cols[j//34],j%34]=sum((QQ.to_sympy(C[k][j])*x**k for k in range(N)if C[k][j]),s.S.Zero)
DMW=DomainMatrix.from_Matrix(Wpoly).convert_to(field);assert (L.extract(range(len(mons)),range(165))*DMW-L.extract(range(len(mons)),range(165,len(pol))).mul(field.from_sympy(D))).is_zero_matrix
print('ALL_ORIGINAL_POLYNOMIAL_IDENTITIES_PASS',flush=True);W=s.Matrix(165,34,lambda k,j:s.cancel(s.I*Wpoly[k,j]/(D*units[k])));dens=sorted(set(str(s.factor(s.denom(q)))for q in W if q))
out={'coefficient_field':'QQ(i)(x)','construction':'adaptive rational interpolation followed by universal polynomial identity verification; samples alone are not the proof','target_labels':labels,'denominators':dens,'common_denominator':str(s.factor(D)),'targets':[{'target':str(q),'combination':[str(W[k,col])for k in range(165)]}for col,q in enumerate(targets)]};Path('work/283_five_quartic_witness_adaptive_'+kind+'.json').write_text(json.dumps(out,indent=2)+'\n')
for j,h in enumerate(hh):assert s.expand(h.subs({v:0 for v,ok in zip(t,ann[j])if ok}))==0
print('GENERIC_CUBIC_VANISHING_PASS',flush=True)
