from pathlib import Path
base=Path('work/5357_K_generic_filtration.py').read_text();point=Path('code/first_I_resonant_fzero_uniform_Koszul.py').read_text();point=point[point.index('def point_quadratic('):point.index('\ndef verify_uniform_fzero')].replace('def point_quadratic(', 'def K_point_quadratic(').replace('NativeQuadraticFunctionField(F,disc)','IteratedQuadraticAlgebra(F,disc)')
header='''"""All closed AS values on the Szero K-family, using exact generic ranks and positive local norm minors.

No finite-field zero is used for a characteristic-zero rank upper bound.
The local proof uses irreducibility and all eight split embeddings.
"""
from pathlib import Path
import json,time,itertools
import sympy as S
from flint import fmpq,fmpq_poly,nmod_poly
from first_I_tzero_Szero_K_geometry import build_Szero_K_tensors
from first_I_resonant_fzero_uniform_Koszul import echelon,null
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from exact_gaussian_multivariate_function import NativeQuadraticFraction,GaussianMultivariateFraction
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
from finite_split_fiber_product import Product
'''
prefix=base[base.index('st=time.monotonic();gl='):base.index("ref=json.load")];prefix=prefix[prefix.index("d=build_Szero_K_tensors"):].replace("build_Szero_K_tensors('.')","build_Szero_K_tensors(root)").replace('point(F,R,0)','K_point_quadratic(F,R,0)').replace(";print('POINT_READY',time.monotonic()-st,flush=True)",'').replace(";print('CYCLE_STEP',j,time.monotonic()-st,flush=True)",'').replace("print('SIX_POINTS_PASS','embedding',p,im,rm,at,qm,time.monotonic()-st,flush=True)",'')
constructor='def construct_K_filtration(root):\n st=time.monotonic()\n'+''.join(' '+line+'\n'for line in prefix.splitlines())+' return locals()\n'
# Generic exact row reconstruction and all norms are recomputed, not read as claimed truth.
generic=base[base.index("ref=json.load"):base.index("report={'status'")];generic=generic.replace("json.load(open('research_inputs/", "json.load(open(Path(root)/'research_inputs/")
generic+='''assert [list(k)for k in sorted(factors,key=lambda k:(len(k),k))]==literal['all_denominator_and_norm_factors']
assert list(map(str,D.coeffs()))==literal['D_coefficients'] and D.degree()==139 and len(factors)==17
assert result==literal['finite_filtration'] and len(norms)==197
assert [[encode(v)for v in row]for row in points]==literal['points'] and encode(Q.square)==literal['point_extension_square']
assert (d['x']*d['x']*d['y']*d['y']-4*d['x']**3-4*d['y']**3+18*d['x']*d['y']-27)==4*(d['u']+1)**2*(d['u']**2-34*d['u']+1)/(81*d['u']**2)
assert not any(D[j]for j in range(D.degree()+1)if j%3!=1)
E=fmpq_poly([D[3*j+1]for j in range(47)]);rev=fmpq_poly(list(reversed(E.coeffs())));common=E.gcd(rev);common=common/common.leading_coefficient();U=fmpq_poly([0,1]);q=U**4+8*U**3+24*U**2-8*U+2;qr=fmpq_poly(list(reversed(q.coeffs())));expected=(U*U-1)*(U*U-34*U+1)*q*qr;expected/=expected.leading_coefficient();assert common==expected
return {'status':'PASS_FRESH_K_197_GENERIC_KOSZUL_IDENTITIES_AND_FULL_LOCALIZATION','degree':139,'factor_count':17,'finite_filtration':result,'all197_exact_nonzero_norms':True,'coefficient_D':list(map(str,D.coeffs())),'reflection_common_u_factors':[[list(map(str,g.coeffs())),n]for g,n in common.factor()[1]],'all_original_denominators_and_norm_numerators_included':True,'discriminant_identity':True,'seconds':time.monotonic()-st}
'''
# Remove unused local no-op left in exploratory source.
generic=generic.replace(' def unused():pass\n','')
generic='def verify_K_generic_all_closed_open(root,model,literal):\n st=time.monotonic();d,F,R,W,Q,points,sample,p=[model[k]for k in [\'d\',\'F\',\'R\',\'W\',\'Q\',\'points\',\'sample\',\'p\']]\n'+''.join(' '+line+'\n'for line in generic.splitlines())
Path('code/first_I_tzero_Szero_K_all_closed.py').write_text(header+'\n'+point+'\n'+constructor+'\n'+generic)
print('GENERIC_HELPER_WRITTEN')
