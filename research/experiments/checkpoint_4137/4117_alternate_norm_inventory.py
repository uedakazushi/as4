from pathlib import Path
import json,time,sys
from flint import fmpq,fmpq_poly
exec(compile(Path('work/4039_t_axis_exact_setup.py').read_text(),'t_axis_setup_for_norms','exec'))
st=time.monotonic();lit=json.load(open('work/4115_t_axis_alternate_pivot_filtration.json'));aux=json.load(open('work/4040_t_axis_auxiliary_quadratic.json'))
def decb(d):
 def pp(ls):return B.context.from_dict({(int(e),):fmpq(c)for e,c in ls})
 return GaussianMultivariateFraction(B,pp(d['real']),pp(d['imag']),pp(d['den']))
def dec4(ls):return NativeQuadraticFraction(F,NativeQuadraticFraction(H,decb(ls[0]),decb(ls[1])),NativeQuadraticFraction(H,decb(ls[2]),decb(ls[3])))
polys={}
def remember(q):
 if q.is_constant():assert q;return
 q=q/q.leading_coefficient();polys[str(q)]=q

def regB(c):remember(c.den)
def regH(c):regB(c.a);regB(c.b)
def regF(c):regH(c.a);regH(c.b)
def nonzeroB(c):
 assert c;remember(c.den);remember(c.real*c.real+c.imag*c.imag)
def nonzeroH(c):regH(c);nonzeroB(c.norm())
def nonzeroF(c):regF(c);nonzeroB(c.norm().norm())
regB(H.square);regH(F.square)
for val in V:regF(val)
for row in C+frame+R:
 for val in row:regF(val)
for key in ['ell0','ell1','b','c']:regF(dec4(aux[key]))
bq,cq=dec4(aux['b']),dec4(aux['c']);Q=NativeQuadraticFunctionField(F,bq*bq-4*cq);regF(Q.square)
for row in lit['points']:
 for a,b in row:regF(dec4(a));regF(dec4(b))
setup_polys=dict(polys)
for j,nn in enumerate(lit['pivot_norms']):
 nonzeroF(dec4(nn))
 if j%20==0:print('EXACT_NORM_INVENTORY',j,'unique_polys',len(polys),'seconds',time.monotonic()-st,flush=True)
nonzeroB(decb(lit['principal_Pf_norm']));factors={}
for ss,q in polys.items():
 dd=q.to_dict();poly=fmpq_poly([dd.get((j,),fmpq(0))for j in range(int(q.degrees()[0])+1)])
 for factor,mult in poly.factor()[1]:
  factor=factor/factor[factor.degree()];factors[str(factor)]=[str(c)for c in factor.coeffs()]
print('EXACT_NORM_IRREDUCIBLE_FACTORS',len(factors),sorted((len(cs)-1 for cs in factors.values())),flush=True)
report={'status':'EXACT_NORM_FACTOR_INVENTORY_NOT_YET_UNIFORM_PROOF','base_parameter':'n with t=-n-1/n','irreducible_factors':factors,'setup_polynomials':list(setup_polys),'raw_unique_polynomials':len(polys),'seconds':time.monotonic()-st};Path('work/4117_alternate_required_norms.json').write_text(json.dumps(report,indent=2)+'\n');print('NORM_FACTORS',list(factors),flush=True)

old=json.load(open('work/4047_t_axis_required_norms.json'));olds={tuple(v)for v in old['irreducible_factors'].values()};news={tuple(v)for v in factors.values()};common=olds&news
report['common_old_n_factors']=[list(v)for v in sorted(common)];report['old_only_n_factors']=[list(v)for v in sorted(olds-news)];report['new_only_n_factors']=[list(v)for v in sorted(news-olds)]
parent=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_finite_open_and_closed_constructed_geometry.json'));co=[tuple(v)for v in parent['expected_n_factor_coefficients']];report['common_u_factors']=sorted({key for v in common for key in parent['n_factor_to_u_factor_keys'][co.index(v)]})
Path('work/4117_alternate_required_norms.json').write_text(json.dumps(report,indent=2)+'\n');print('COMMON_U_EXCLUSIONS',report['common_u_factors'],flush=True)
