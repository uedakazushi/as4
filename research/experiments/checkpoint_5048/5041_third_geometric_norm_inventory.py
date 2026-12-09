from pathlib import Path
import sys,json,time,gzip
sys.path.insert(0,str(Path('code').resolve()))
import sympy as S
from flint import fmpq_poly,fmpq_mpoly
from first_I_resonant_third_rational_model import construct_third_model
from first_I_resonant_third_degree2_Koszul import decode,encode
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
st=time.monotonic();src=construct_third_model(Path('.').resolve());lit=json.load(gzip.open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_third_uniform_Koszul_literals.json.gz','rt'));B,K,E,F=[src[k]for k in ['B','K','E','F']];Q=IteratedQuadraticAlgebra(F,decode(lit['aux_square'],F));out={};denoms={}
def pol(pp):
 d=pp.to_dict();return fmpq_poly([d.get((i,),0)for i in range(max((m[0]for m in d),default=0)+1)])
def fact(pp):return [[str(p),e]for p,e in pol(pp).factor()[1]]
def normrecord(name,v):
 n=full_norm(v);nr=n.real*n.real+n.imag*n.imag;nd=n.den*n.den;g=nr.gcd(nd);nr=nr//g;nd=nd//g;out[name]={'numerator':str(nr),'denominator':str(nd),'numerator_factors':fact(nr),'denominator_factors':fact(nd)};print('NORM',name,'degrees',pol(nr).degree(),pol(nd).degree(),'factors',[(len(f),e)for f,e in out[name]['numerator_factors']],time.monotonic()-st,flush=True)
def walk(v):
 if isinstance(v,GaussianMultivariateFraction):denoms[str(v.den)]=v.den
 else:walk(v.a);walk(v.b)
for v in src['W']:walk(v)
for row in src['R']:
 for v in row:walk(v)
for name,v in [('Y_radicand',E.square),('eta_radicand',F.square),('point_radicand',Q.square),('generator_scale_q',src['qnorm'])]:normrecord(name,v)
raw=src['original_P_recursive_norm'];print('RAW_P_TYPE',str(raw)[:150],type(raw).__name__,flush=True)
source={'R':[[encode(v)for v in row]for row in src['R']],'W':[encode(v)for v in src['W']],'s_square':lit['s_square'],'f_square':lit['f_square']}
Path('work/5041_fresh_third_source.json').write_text(json.dumps(source)+'\n')
for j,s in enumerate(denoms):out['leaf_denominator_'+str(j)]={'polynomial':s,'factors':fact(denoms[s])}
Path('work/5041_third_geometric_norm_inventory.json').write_text(json.dumps({'status':'PASS_EXACT_GEOMETRIC_NORMS_AND_SOURCE_DENOMINATORS','norms':out,'original_P_recursive_norm':raw,'original_h_denominators':src['original_h_denominators'],'seconds':time.monotonic()-st},indent=2)+'\n');print('PASS_EXACT_GEOMETRIC_NORMS_AND_SOURCE_DENOMINATORS',len(denoms),time.monotonic()-st,flush=True)
