from pathlib import Path
from itertools import combinations
import sympy as s,json
from sympy.polys.matrices import DomainMatrix as DM
x=s.symbols('x:12');rec=json.loads(Path('work/1245_lambda3_projected_kernel_CRT_certificate.json').read_text());L=[s.sympify(p,locals={str(v):v for v in x})for p in rec['linear_polynomials']];rows=[[s.Poly(s.expand(p).coeff(v),*x[:3],domain=s.QQ)for v in x[3:]]for p in L];minors={};gcd=None
for j,k in combinations(range(9),2):
 p=rows[0][j]*rows[1][k]-rows[0][k]*rows[1][j]
 if not p.is_zero:minors[j,k]=p;gcd=p if gcd is None else s.gcd(gcd,p)
print('LINEAR_MODULE_MINOR_GCD',s.factor(gcd.as_expr()),'DEGREE',gcd.total_degree(),flush=True);prim={jk:p.exquo(gcd)for jk,p in minors.items()};deg=max(p.total_degree()for p in prim.values());print('PRIMITIVE_PLUCKER_DEGREE',deg,flush=True);report={'minor_gcd':str(s.factor(gcd.as_expr())),'primitive_Plucker_degree':deg,'primitive_Plucker_coordinates':{str(jk):str(p.as_expr())for jk,p in prim.items()}};Path('work/1246_lambda3_linear_relation_module_report.json').write_text(json.dumps(report,indent=2)+'\n')
