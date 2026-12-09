from pathlib import Path
import sys,json,time
sys.path.insert(0,'code')
import sympy as S
from flint import fmpq_poly,fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
st=time.monotonic();vs=S.Symbol('v');K=GaussianMultivariateFunctionField(vs);F=IteratedQuadraticAlgebra(K,3);U=F(-7)+4*F.generator;V=F(K(vs));J=(V+1-U)/U
r=json.load(open('work/5443_zminus_third_localization.json'));D=fmpq_poly([fmpq(c)for c in r['D_coefficients']])
def pp(p):
 assert not p.imag;assert p.den.degrees()==(0,);q=p.real/p.den.leading_coefficient();d=q.to_dict();return fmpq_poly([d.get((j,),0)for j in range(int(q.degrees()[0])+1)])
evalD=F.zero
for co in reversed(D.coeffs()):evalD=evalD*J+F(K(S.Rational(int(co.numerator),int(co.denominator))))
DJ=pp(full_norm(evalD));common=D.gcd(DJ);common/=common.leading_coefficient()
polys={'alpha':-4*U+3*V-1,'xy1':V*(1+V-U)-U,'diag':U*(1+V-U)**3-V**3,'Delta':((U-V)**2-4*U)*(2*U-V+1)**2,'Gamma':((U-V)**2-8*U)*(8*U*U-8*U*V+V*V+40*U-6*V+1)}
allowed=fmpq_poly([1]);infos={}
for name,pol in polys.items():
 nn=full_norm(pol);q=pp(nn);allowed*=q;infos[name]=[str(f)for f,n in q.factor()[1]]
bad=common
while (g:=bad.gcd(allowed)).degree()>0:bad=bad//g
out={'status':'EXACT_ZMINUS_THIRD_REFLECTION_GCD','D_degree':int(D.degree()),'reflection_norm_degree':int(DJ.degree()),'common_degree':int(common.degree()),'common_factors':[[list(map(str,f.coeffs())),int(n)]for f,n in common.factor()[1]],'allowed_factors':infos,'residual_bad_degree':int(bad.degree()),'residual_bad_factors':[[list(map(str,f.coeffs())),int(n)]for f,n in bad.factor()[1]],'seconds':time.monotonic()-st};Path('work/5444_zminus_third_reflection_gcd.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
