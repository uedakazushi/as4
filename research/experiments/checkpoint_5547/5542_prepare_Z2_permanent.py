from pathlib import Path
import inspect,sys
sys.path.insert(0,'code')
from first_I_tzero_Szero_K_all_closed import K_point_quadratic
imports='''"""Flat-limit finite Koszul filtration on the K-deformation line Z=2.

The whole line is covered by an exact generic localization, reflection,
and one positive full-norm local certificate at an irreducible degree-ten
residual polynomial. Finite-field zeros never supply generic rank bounds.
"""
from pathlib import Path
import sys,time,json,itertools,functools
import sympy as S
from flint import fmpq_poly,fmpq_mpoly,nmod_poly,fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
from exact_iterated_quadratic_algebra import IteratedQuadraticAlgebra,full_norm
from first_I_K_deformation import build_K_deformation
from first_I_resonant_fzero_uniform_Koszul import null,echelon
from apolar_finite_filtration_basis_trace import certify,NonUnitPivotError
from finite_split_fiber_product import Product
'''
pf=inspect.getsource(K_point_quadratic).replace('def K_point_quadratic(F,R,chart):','def generalized_K_point_quadratic(F,R,U,kk,chart):').replace('up=[z,o,F(F.base(S.I)),z];um=[z,o,-F(F.base(S.I)),z]','up=[z,U,-2/kk,z];um=[z,U,-kk,z]')
source=Path('work/5525_generic_K_deformation_point_model.py').read_text();a=source.index('st=time.monotonic()');b=source.index('body=Path(',a);prefix=source[a:b].replace("build_K_deformation('.')","build_K_deformation(root)")
body=Path('code/first_I_K_deformation_discriminant.py').read_text().split(' oldF,oldK,oldCC=')[1].split(' assert uu==-')[0];body='oldF,oldK,oldCC='+body;body='\n'.join(l[1:]if l.startswith(' ')else l for l in body.splitlines());body=body.replace("ks=S.Symbol('k');B=GaussianMultivariateFunctionField(ks)","us,ks=S.symbols('u k');B=GaussianMultivariateFunctionField(us,ks)");a=body.index(';rad=G(B(S.I))');b=body.index('@functools.cache',a);body=body[:a]+';uu=G(B(us))\n'+body[b:];body=body.replace('Rold=[[sum((co*oldCC[j][col]for j,co in L[row]),oldzero)for col in range(6)]for row in range(16)]','LC=[[sum((co*oldCC[j][col]for j,co in L[row]),oldzero)for col in range(12)]for row in range(16)];Rold=[row[:6]for row in LC]')
suffix=source.split('exec(body)\n')[1];a=suffix.index('from first_I_tzero_Szero_K_all_closed import K_point_quadratic');b=suffix.index('Q,psi,up,um=generalized_point_quadratic',a);suffix=suffix[:a]+suffix[b:].replace('generalized_point_quadratic(F,R,0)','generalized_K_point_quadratic(F,R,U,kk,0)');code=imports+'\n'+pf+'\ndef build_gaussian_K_point_model(root):\n'+''.join(' '+l+'\n'for l in(prefix+body+'\n'+suffix+'\nreturn locals()').splitlines())
s=Path('work/5534_K_deformation_homogeneous_point_normalization.py').read_text().split('Qold=Q;')[1];s='Qold=Q;'+s;code+='\ndef build_homogeneous_K_point_model(root):\n d=build_gaussian_K_point_model(root);st=time.monotonic()\n F,U,kk,ii,Q,points,coordinate_data,W,us=[d[n]for n in [\'F\',\'U\',\'kk\',\'ii\',\'Q\',\'points\',\'coordinate_data\',\'W\',\'us\']]\n'+''.join(' '+l+'\n'for l in(s+'\nreturn locals()').splitlines())
s=Path('work/5537_K_deformation_Z2_flat_filtration.py').read_text();s=s[s.index('F0=GaussianMultivariateFunctionField(us)'):s.index("Path('work/5537_")];s=s.replace("open('research_inputs/","open(Path(root)/'research_inputs/")
code+='\ndef build_Z2_flat_K_filtration(root):\n d=build_homogeneous_K_point_model(root);st=time.monotonic()\n F,U,kk,ii,Q,points,coordinate_data,W,us,quad,val=[d[n]for n in [\'F\',\'U\',\'kk\',\'ii\',\'Q\',\'points\',\'coordinate_data\',\'W\',\'us\',\'quad\',\'val\']]\n'+''.join(' '+l+'\n'for l in(s+'\nreturn locals()').splitlines())
loc=Path('work/5539_flat_line_Koszul_localization.py').read_text().split('polys={}')[1].split("print('FLAT_LINE_LOCALIZATION'")[0];loc='polys={}'+loc
code+='\ndef Z2_flat_localization(model):\n ww,spaces,newpoints,Q0,data,norms=[model[n]for n in [\'ww\',\'spaces\',\'newpoints\',\'Q0\',\'data\',\'norms\']]\n'+''.join(' '+l+'\n'for l in loc.splitlines())+' return {\'D_factors\':list(factors),\'D_coefficients\':list(map(str,D.coeffs())),\'reciprocal_common_coefficients\':list(map(str,common.coeffs())),\'residual_after_domain_coefficients\':list(map(str,res.coeffs()))}\n'
Path('code/first_I_K_deformation_Z2_all_closed.py').write_text(code)
