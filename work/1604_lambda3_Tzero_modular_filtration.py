import json,time,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
start=time.monotonic();rec=json.loads(Path('work/1323_lambda3_rational_parameter_family_report.json').read_text());pp=json.loads(Path('work/1603_lambda3_Tzero_modular_points_report.json').read_text());pr=pp['cases'][-1];prime=pr['prime'];ii=pr['i'];K=s.GF(prime);q,ss=s.symbols('q s')
def gf(expr):
 expr=s.cancel(s.sympify(expr,locals={'q':q,'s':ss}).subs({q:s.Rational(1,2),ss:s.Rational(5,3)},simultaneous=True));a,b=s.expand(expr).as_real_imag();return(int(a.p)*pow(int(a.q)%prime,-1,prime)+ii*int(b.p)*pow(int(b.q)%prime,-1,prime))%prime
W=s.Matrix([[gf(c)for c in row]for row in rec['W']]);points=[s.Matrix(p)for p in pr['points']];code=Path('work/1305_lambda3_special_modular_filtration.py').read_text();tail=code[code.index('w=list(W);dims='):];tail=tail.replace("points=[s.Matrix(p)for p in pointsrec['points']];pointrows=","pointrows=").replace("work/1305_lambda3_special_modular_filtration_report.json","work/1604_lambda3_Tzero_modular_filtration_report.json");exec(compile(tail,'1587_shared_finite_filtration_search','exec'));print('MODULAR_DISCOVERY_SECONDS',time.monotonic()-start,flush=True)
