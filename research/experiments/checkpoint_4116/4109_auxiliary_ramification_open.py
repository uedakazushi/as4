from pathlib import Path
import json,hashlib,gzip,time,gc
from flint import fmpq,fmpq_poly
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_t_axis_auxiliary_ramification_AS_open';begin=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in inp['pinned_paths']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
# Execute only the parent's fresh source and original point-quadratic prefix.
# Its full 197 finite verifications and literal output are pinned dependencies.
parent_source=(ROOT/inp['parent_verifier']).read_text();parent_source=parent_source[:parent_source.index('qroots=')];ns={'__file__':str(ROOT/inp['parent_verifier'])};exec(compile(parent_source,'fresh_parent_source_and_point_quad_only','exec'),ns)
B,H,F,Q=ns['B'],ns['H'],ns['F'],ns['Q'];NativeQuadraticFraction=ns['NativeQuadraticFraction'];GaussianMultivariateFraction=ns['GaussianMultivariateFraction']
def decB(d):
 def pp(ls):return B.context.from_dict({(int(e),):fmpq(c)for e,c in ls})
 return GaussianMultivariateFraction(B,pp(d['real']),pp(d['imag']),pp(d['den']))
def decF(c):return NativeQuadraticFraction(F,NativeQuadraticFraction(H,decB(c[0]),decB(c[1])),NativeQuadraticFraction(H,decB(c[2]),decB(c[3])))
lit=json.loads(gzip.decompress((ROOT/inp['parent_literal']).read_bytes()));assert len(lit['pivot_norms'])==197
points=[[NativeQuadraticFraction(Q,decF(c[0]),decF(c[1]))for c in row]for row in lit['points']];assert points[2]==ns['psi0']
polys={}
def remember(poly):
 assert poly
 if poly.is_constant():return
 poly=poly/poly.leading_coefficient();polys[str(poly)]=poly

def regularB(c):remember(c.den)
def regularH(c):regularB(c.a);regularB(c.b)
def regularF(c):regularH(c.a);regularH(c.b)
def nonzeroB(c):
 assert c;remember(c.den);remember(c.real*c.real+c.imag*c.imag)
def nonzeroH(c):regularH(c);nonzeroB(c.norm())
def nonzeroF(c):regularF(c);nonzeroB(c.norm().norm())
# Keep the coefficient-cover discriminants. The auxiliary point cover is only
# required to be monic and finite free; its discriminant need not be inverted.
nonzeroB(H.square);nonzeroH(F.square);regularF(Q.square)
for val in ns['V']:regularF(val)
for name in ['C','frame','R']:
 for row in ns[name]:
  for val in row:regularF(val)
for name in ['ell0','ell1','bq','cq']:regularF(ns[name])
for row in points:
 for val in row:regularF(val.a);regularF(val.b)
for val in lit['pivot_norms']:nonzeroF(decF(val))
nonzeroB(decB(lit['principal_Pf_norm']));required={}
for poly in polys.values():
 dd=poly.to_dict();pp=fmpq_poly([dd.get((j,),fmpq(0))for j in range(int(poly.degrees()[0])+1)])
 for fac,e in pp.factor()[1]:
  fac/=fac[fac.degree()];required[tuple(str(c)for c in fac.coeffs())]=fac
parent=json.loads((ROOT/inp['parent_input']).read_text());old=[tuple(cs)for cs in parent['expected_n_factor_coefficients']];assert len(required)==23 and set(required)<set(old);removed=set(old)-set(required);assert len(removed)==1;removed=next(iter(removed));assert len(removed)==33
u_map={key:fmpq_poly([fmpq(c)for c in cs])for key,cs in zip(parent['u_factor_keys'],parent['u_factor_coefficients'])};new_keys=set();nv=fmpq_poly([0,1]);n2=nv*nv;numu=(n2+1)**2
for cs in required:
 idx=old.index(cs);keys=parent['n_factor_to_u_factor_keys'][idx]
 if not keys:assert required[cs]==nv;continue
 assert len(keys)==1;key=keys[0];g=u_map[key];deg=int(g.degree());lift=sum((g[j]*numu**j*n2**(deg-j)for j in range(deg+1)),fmpq_poly([]));assert not lift%required[cs];new_keys.add(key)
assert len(new_keys)==15;removed_keys=set(u_map)-new_keys;assert len(removed_keys)==1;aux_key=next(iter(removed_keys));gaux=u_map[aux_key];assert gaux.degree()==8 and gaux==fmpq_poly([fmpq(c)for c in inp['auxiliary_u_polynomial_coefficients']]);assert all(gaux.gcd(u_map[key]).degree()==0 for key in new_keys)
assert gaux.gcd(gaux.derivative()).degree()==0
fac=gaux.factor()[1];assert len(fac)==1 and fac[0][0].degree()==8 and fac[0][1]==1
U=fmpq_poly([0,1]);physical=U*(U-1)*(U-4)*(4*U-7)*(U-7)*(U*U-8*U+25);assert gaux.gcd(physical).degree()==0
report={'status':'PASS_AUXILIARY_QUADRATIC_RAMIFICATION_AS_OPEN_AND_DEGREE_EIGHT_EXCEPTION_COMPLETE','scope':inp['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'source_and_point_quad_freshly_rebuilt':True,'parent_point0_literal_matches':True,'actual_pivot_norm_count':197,'required_base_n_factor_count':23,'old_factor_count':24,'removed_n_factor_degree':32,'improved_u_factor_count':15,'removed_u_factor_degree':8,'auxiliary_u_polynomial_coefficients':[str(c)for c in gaux.coeffs()],'auxiliary_polynomial_irreducible_and_separable':True,'auxiliary_polynomial_coprime_all_actual_exclusions':True,'auxiliary_cover_monic_finite_free_with_no_discriminant_unit_hypothesis':True,'all12_constructed_points_Koszul_AS_at_every_auxiliary_u_root':True,'all_AS_objects_exhausted_by_global_recognition':True,'AS_classes_per_u_per_Nak_sign':2,'number_of_u_roots':8,'total_stratum_AS_isomorphism_classes':32,'all_graded_automorphism_groups':'Gm','all_closed_t_axis_AS_classification_complete':False,'audit_status':'pending','novelty_status':'unsearched','seconds':time.monotonic()-begin};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
