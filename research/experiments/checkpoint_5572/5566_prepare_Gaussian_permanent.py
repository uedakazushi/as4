from pathlib import Path
s=Path('work/5563_Zmi_native_Gaussian_localization.py').read_text();gp=s[s.index('z=fmpq_poly()'):s.index('def uni(pp):')];fr='def fromsym'+s.split('def fromsym')[1].split('for ix,')[0];rc='def reciprocal'+s.split('def reciprocal')[1].split('star=')[0]
module='''"""Exact Gaussian polynomials over QQ using pairs of FLINT rational polynomials.

Division takes the polynomial parts of A*conj(B)/Norm(B) and checks the
remainder degree. Every exact division checks zero remainder. No modular
zero is used for division, gcd, factor support, or irreducibility.
"""
from flint import fmpq_poly,fmpq
import sympy as S
'''+gp+'\n'+fr+'\n'+rc+'''\ndef dec(record):return(fmpq_poly([fmpq(c)for c in record['real']]),fmpq_poly([fmpq(c)for c in record['imag']]))
def uni(pp):return fmpq_poly([pp.to_dict().get((j,),0)for j in range(max(0,int(pp.degrees()[0]))+1)])
''';Path('code/exact_gaussian_polynomial.py').write_text(module)
imports=Path('code/first_I_K_deformation_Zm2_all_closed.py').read_text().split('def build_Zm2_flat_K_filtration')[0].replace('All closed Z=-2 K deformations, reciprocal local covers and exact AS exclusion.','All closed Gaussian vertical K deformations over QQ(i), with opposite/conjugate transfer.')+'from exact_gaussian_polynomial import *\nfrom flint import fmpq_mpoly_ctx\n'
body=Path('work/5558_K_deformation_Zmi_flat_filtration.py').read_text();body=body[body.index('F0=GaussianMultivariateFunctionField(us)'):body.index("Path('work/5558_")];valdef='def val('+Path('work/5534_K_deformation_homogeneous_point_normalization.py').read_text().split('def val(')[1].split('newpoints=[]')[0];at=body.index('def eval_poly');body=body[:at]+valdef+body[at:];body=body.replace("open('research_inputs/","open(Path(root)/'research_inputs/")
code=imports+'def build_Zmi_flat_K_filtration(root):\n d=build_homogeneous_K_point_model(root);st=time.monotonic()\n F,U,kk,ii,Q,points,coordinate_data,W,us=[d[n]for n in [\'F\',\'U\',\'kk\',\'ii\',\'Q\',\'points\',\'coordinate_data\',\'W\',\'us\']]\n'+''.join(' '+l+'\n'for l in(body+'\nreturn locals()').splitlines())
loc=s[s.index('cache={};desired={}'):s.index("Path('work/5563_")];a=loc.index('def fromsym');b=loc.index('for ix,',a);loc=loc[:a]+loc[b:];a=loc.index('def reciprocal');b=loc.index('star=',a);loc=loc[:a]+loc[b:]
code+='\ndef build_Gaussian_Zmi_localization(model):\n st=time.monotonic();ww,spaces,newpoints,Q0,data,norms,us=[model[n]for n in [\'ww\',\'spaces\',\'newpoints\',\'Q0\',\'data\',\'norms\',\'us\']]\n'+''.join(' '+l+'\n'for l in loc.splitlines())+''' literal={'D_factors':[enc(r)for r in factors.values()],'D_degree':sum(map(deg,factors.values())),'common_factors':[enc(r)for r in common.values()],'residual_factors':[enc(r)for r in res.values()],'excluded_domain':[enc(r)for r in[r1,r2]]}
 return locals()
'''
Path('code/first_I_K_deformation_Gaussian_vertical.py').write_text(code)
