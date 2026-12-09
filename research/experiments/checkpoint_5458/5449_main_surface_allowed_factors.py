from pathlib import Path
import sys,json,time
sys.path.insert(0,'code')
import sympy as S
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
us,ts=S.symbols('u t');K=GaussianMultivariateFunctionField(us,ts);u,t=K(us),K(ts);s=(t*t-2*t-1)/(t*t+1);v=-(s*s+2*(u-1)*s+4*u+1)/(s*s-3)
pols={'alpha':-4*u+3*v-1,'xy1':v*(1+v-u)-u,'diag':u*(1+v-u)**3-v**3,'Delta':((u-v)**2-4*u)*(2*u-v+1)**2,'Gamma':((u-v)**2-8*u)*(8*u*u-8*u*v+v*v+40*u-6*v+1),'3z1':3*(2-s*s)+s*s}
out={}
for name,p in pols.items():
 assert not p.imag
 out[name]=[str(f/f.leading_coefficient())for f,m in p.real.factor()[1]]
Path('work/5449_main_surface_allowed_factors.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
