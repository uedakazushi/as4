from pathlib import Path
slug='scalar_quarter_two_point_balanced_nondeg_form_I_explicit_generic_isomorphism_quartic'
q=Path('work/3670_reflection_quadratic_descent.py').read_text();q=q[q.index('st=time.monotonic();'):q.index("out={'status'")]
# Rebuild all rotation-invariant data from literal original QQ input, rather than work discovery files.
raw=Path('work/3668_rotation_quotient_conics.py').read_text();raw=raw[raw.index("qc=fmpq_mpoly_ctx.get"):raw.index("R={'status'")]
# Original file has a preceding D assignment on the same first line: use only from qc context onward.
setup="""ROOT=Path(__file__).resolve().parents[1];SLUG='"""+slug+"""';ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for dep in inp['dependencies']:assert hashlib.sha256((ROOT/dep['path']).read_bytes()).hexdigest()==dep['sha256']
D=json.loads((ROOT/inp['dependencies'][0]['path']).read_text())
"""
raw=raw.replace("ctx=fmpq_mpoly_ctx.get", "rotctx=fmpq_mpoly_ctx.get").replace('ctx.gens()','rotctx.gens()').replace('ctx.constant','rotctx.constant')
# Preserve auxiliary/quadric source contexts; the textual replacement must not alter qc/ac APIs.
raw=raw.replace('fmpq_mpoly_rotctx','fmpq_mpoly_ctx')
raw+="\nROT={'quadrics':[str(v)for v in conics],'Delta_over_h':str(Delta),'U_numerator':str(U),'U_extra_monomial_denominator':str(Ud),'G_numerator':str(G),'G_extra_monomial_denominator':str(Gd),'J_numerator':str(JA),'J_extra_monomial_denominator':str(JAd)}\n"
q=q.replace("D=json.load(open('work/3668_rotation_quotient_conics.json'));",'D=ROT;')
# The exact coordinate transformations are invariants only as ratios; use a simpler Hilbert90 matrix.
q=q.replace('weights=[Q2(1),kk,kk*kk]','weights=[Q2(1),kk,Q2(1)]').replace("method='diag(1,k,k2)+conjugate(diag)*M'","method='diag(1,k,1)+conjugate(diag)*M'")
q=q.replace("print('MATRIX_READY',time.monotonic()-st,flush=True)",'').replace("print('EXACT_SEMILINEAR_INVOLUTION_PASS',time.monotonic()-st,flush=True)",'')
extra=Path('work/3671_explicit_quartic_descent.py').read_text();extra=extra[extra.index('eps=2*kk-DD'):extra.index("R={'status'")]
compact="""
cc=u-d-1;rho=4*cc-d*d;beta=2*cc-d*(w-2);Gamma=8*cc*(cc-d)*(w-4)-beta*beta;Sigma=beta*beta+8*cc*(d-4)*(w-4);Pi=4*cc*cc*(w-3)-4*cc*d*(3*w-10)-8*cc*(w-2)*(w-4)+d*d*(3*w*w-12*w+4)
expected=[-w*w*rho*rho*Sigma/((w-4)**2*Gamma),-4*w*w*beta*rho*rho/((w-4)*Gamma),2*w*rho*Pi/((w-4)*Gamma),4*w*beta*rho/Gamma,K(1)]
assert [a.a for a in monic]==expected and WL==[Q2(0),Q2(-1),Q2(0)]
assert C1==WW/2
# A nonzero exact resultant permits rational reconstruction of s,z from lambda.
assert res and raw[4]
report={'status':'PASS_FIRST_FORM_EXPLICIT_PRIMITIVE_GENERIC_ISOMORPHISM_QUARTIC','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'computation_status':'passed','audit_status':'pending','novelty_status':'unsearched','original_two_quadrics_rotation_quotient_terms':[len(a.to_dict())for a in conics],'fresh_original_auxiliary_reflection_matrix_exact':True,'semilinear_involution_exact':True,'reflection_upper_coordinates':['s+z','-z'],'primitive_element_invariant':'lambda=(2*k-d)*z/(2*s+z)','all_five_normalized_eliminant_coefficients_in_base':True,'compact_quartic_coefficients_exact':True,'A2_B2_resultant_nonzero_exact':True,'A2_B2_resultant_pair':res.data(),'raw_quartic_leading_coefficient_pair':raw[4].data(),'generic_AS_class_field':'K(u,d,w)[lambda]/(compact quartic)','generic_degree':4,'generic_monodromy':'S4','generic_complete_isomorphism_invariants':['u','d','w','lambda'],'argument':'Fresh rotation-invariant conics plus actual reflection give lambda invariant. Substitute s=(eps-lambda)T,z=2lambda*T. The second conic has no constant; nonzero resultant of its quadratic and linear lambda parts forces the quadratic denominator nonzero in the known degree4 field. Hence T=-B2/A2 reconstructs s,z from lambda. The first conic yields the exact quartic; after monic normalization all coefficients lie in B. It generates the known invariant field E of degree4, and its geometric monodromy is S4.','limitations':['Geometric generic constructed fixed-sign family only.','No ambient candidate exhaustion, all-closed AS regularity, or special-isomorphism classification.','Independent audit and novelty remain open.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print(report['status'],report['seconds'],flush=True)
"""
header='''"""Exact QQ derivation of a primitive quartic for generic constructed AS classes.
Rebuilds conics and reflection from original input. No work/ or modular data.
The invariant-field and generic irreducibility arguments are in the proof.
"""
from pathlib import Path
import json,hashlib,time
from sympy import QQ
from sympy.polys.fields import field
from flint import fmpq_mpoly_ctx,fmpq_mpoly
'''
# q assigns st, so preserve a single timer from before source conversion.
Path('code/verify_'+slug+'.py').write_text(header+setup+raw+q+extra+compact)
