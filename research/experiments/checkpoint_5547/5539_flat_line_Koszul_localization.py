from pathlib import Path
import sys
which=sys.argv[1]if len(sys.argv)>1 else'Z2';target={'Z2':'5537_K_deformation_Z2_flat_filtration','Z4':'5538_K_deformation_Z4_flat_filtration'}[which]
exec(Path('work/'+target+'.py').read_text())
from flint import fmpq_poly
polys={}
def put(q):
 if q and q.degrees()!=(0,):polys[str(q)]=q
def walk(v):
 if isinstance(v,GaussianMultivariateFraction):put(v.den)
 else:walk(v.a);walk(v.b)
for v in ww+[v for sp in spaces.values()for row in sp for v in row]+newpoints[0]+[v for pt in newpoints for v in pt]+[Q0.square]:walk(v)
for rows in data['representatives'].values():
 for row in rows:
  for v in row.values():walk(v)
for v in norms+[Q0.square]:
 nn=full_norm(v);walk(nn);put(nn.real*nn.real+nn.imag*nn.imag)
factors={}
for pp in polys.values():
 for f,e in pp.factor()[1]:
  if f.degrees()!=(0,):f/=f.leading_coefficient();factors[str(f)]=f
def uni(q):return fmpq_poly([q.to_dict().get((j,),0)for j in range(int(q.degrees()[0])+1)])
D=fmpq_poly([1])
for f in factors.values():D*=uni(f)
rev=fmpq_poly(list(reversed(D.coeffs())));common=D.gcd(rev);allowed=fmpq_poly([0,-1,0,1]);res=common
while(g:=res.gcd(allowed)).degree()>0:res=res//g
print('FLAT_LINE_LOCALIZATION',which,'degree',D.degree(),'factors',len(factors),'common',common,'residual',res,flush=True)
Path('work/5539_'+which+'_localization.json').write_text(json.dumps({'status':'EXACT_FLAT_LINE_FINITE_KOSZUL_LOCALIZATION','Z':which,'D_factors':list(factors),'D_coefficients':list(map(str,D.coeffs())),'reciprocal_common_coefficients':list(map(str,common.coeffs())),'residual_after_domain_coefficients':list(map(str,res.coeffs())),'seconds':time.monotonic()-st},indent=2)+'\n')
