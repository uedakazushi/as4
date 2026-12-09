import json,sympy as s,sys
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
sys.path.insert(0,'code')
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K
j=json.loads(Path('work/343_one_AG_edim2_pf.json').read_text());a,b,c,d=Y;z=s.symbols('xi:10');Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q))for q in j['U']],*K);F=Z*s.diag(*([1]*5+[s.I]*6))*s.Matrix(j['Cr']);k=s.Symbol('k')
sub={z[i]:0 for i in [3,4,6,7,8]};sub[z[2]]=-4+2*s.sqrt(2);sub[z[9]]=1
FF=F.subs(sub,simultaneous=True).applyfunc(s.expand);dom=s.QQ.algebraic_field(s.I,s.sqrt(2)).frac_field(z[0],z[1],z[5]);R,piv=DomainMatrix.from_Matrix(FF.T).convert_to(dom).rref();print('AC_RANK',len(piv))
for row in R.to_Matrix().tolist():
 if any(row):print([(i,s.expand(v))for i,v in enumerate(row)if v])
sub={z[6]:0,z[8]:0,z[4]:-z[7]/2};P=sorted(set(s.factor(s.sympify(p).subs(sub,simultaneous=True))for p in j['pfaffians']),key=str);print('AD_PF');print(P);print('AD_H',[s.factor(s.sympify(h).subs(sub,simultaneous=True))for h in j['H']]);FF=F.subs(sub,simultaneous=True).applyfunc(s.expand)
for c0 in range(11):
 print('AD_COL',c0,[(i,s.factor(v))for i,v in enumerate(FF[:,c0])if v])
Path('work/347_ad_F.json').write_text(json.dumps({'F':[[str(v)for v in row]for row in FF.tolist()],'sub':{str(key):str(v)for key,v in sub.items()}}))
