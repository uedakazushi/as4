"""Characteristic-zero data for generic regularity via finite-flat duals.

The all-degree argument is the existing finite-flat-generic-Koszul lemma.
No claim of a single Zariski open set of Koszul fibers is made here.
"""
import json,hashlib,time
from pathlib import Path
from functools import lru_cache
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
import verify_scalar_quarter_finite_three_simple_lambda3_special_regular as special
from scalar_quarter_finite_three_simple_lambda3_axis_family import build_family
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic();D=build_family(True);K=D['field'];q,z=D['parameters'];H=q*q*z+q*q-2*q*z-2*q+z-1;J=q*z+q-z+1;AA=K.from_sympy(-4*z*z*H*H/(q*(q-1)*(z+1)*J));PP=K.from_sympy(-z*(z-1)*(q*z+q+z-1)*H**3/(4*q**3*(q-1)*(z+1)**2*J**2));assert not(D['odd_scale_squared']-AA)and not(D['PfSS_over_odd_scale']-PP);assert AA and PP
p0={q:(1-s.I)/2,z:s.Integer(3)};Q=s.QQ_I;kappa=Q.from_sympy(6-18*s.I)
@lru_cache(maxsize=2000)
def at(co):return Q.from_sympy(s.expand(s.cancel(K.to_sympy(co).subs(p0,simultaneous=True))))
assert at(D['original_r'])==Q(2)and at(D['original_T'])==Q.from_sympy(-2*s.I)and at(AA)==Q(72);assert at(PP)==Q.from_sympy(3-9*s.I)
for j,k in product(range(16),repeat=2):
 count=sum(a==3 for a in(j//4,j%4,k//4,k%4));expected=Q.from_sympy(special.W[j,k])/kappa**count;assert at(D['W_field'][16*j+k])==expected,('PositivefiberWmismatch',j,k)
WM=[[at(c)for c in D['W_field'][j*16:j*16+16]]for j in range(16)];RM=[[at(c)for c in row]for row in D['relations_field']];M=DM(WM,(16,16),Q);RR=DM(RM,(16,6),Q);assert M.rank()==6 and RR.rank()==6 and M.vstack(RR.transpose()).rank()==6;w=[c for row in WM for c in row];flatdims=[]
for degree in range(1,5):
 nc=4**(4-degree);MM=DM([w[j*nc:(j+1)*nc]for j in range(4**degree)],(4**degree,nc),Q);flatdims.append(MM.rank())
assert flatdims==[4,6,4,1];assert special.report['quadratic_dual_dimensions']==[1,4,6,4,1,0]
# A displayed common denominator proves regularity of all proposed tensors at p0.
denexpr=q*q*z**3*(z+1)*J*H**3;den=K.field.ring.from_expr(denexpr);assert at(K.from_sympy(denexpr))
for co in D['W_field']+[c for row in D['relations_field']for c in row]:assert den.exquo(co.denom)*co.denom==den
report={'status':'PASS','scope':'Geometricgenericpointofexplicitconditionalrationaltwo-parameterlambda3familyisKoszulASregular4,H=(1-t)^(-4),NakiI. NOTallparameterfibersorwholelambdaclassification.','parameters':['q','s'],'original_low':['1',str(s.factor(K.to_sympy(D['original_r']))),'s'],'original_quadratic_cover_parameter':str(s.factor(K.to_sympy(D['original_T']))),'odd_scale_squared':str(s.factor(K.to_sympy(AA))),'PfSS_over_odd_scale':str(s.factor(K.to_sympy(PP))),'full_kernel_and_all_Schur_fiveQ_256tau_reconstructed':True,'common_W_R_denominator':str(s.factor(denexpr)),'positive_fiber':{'q':'(1-i)/2','s':'3','r':'2','delta':'-2i','odd_scale_squared':'72','d_scaling_from_special':'1/(6-18i)','all_256_W_coefficients_equal':True,'apolar_ranks':flatdims,'quadratic_dual_dims':special.report['quadratic_dual_dimensions'],'Koszul_certificate':'scalar_quarter_finite_three_simple_lambda3_special_regular_certificate.json'},'proof_method':'Finite-flat-generic-Koszullemma:finitequadraticdualflatnearpositivefiberbyranksemicontinuityandapolarlowerbounds;normalizedbarcomplexrankcomparisoninEVERYinternaldegree=>genericKoszul;Frobeniusduality=>genericASregular.','W_sha256':hashlib.sha256(str(D['W']).encode()).hexdigest(),'limitations':['Nofinite-degreeHilbertextrapolationused.','Doesnotproveregularityatanyotherparticularq,s,norauniformZariskiopenofKoszulfibers.','Axiscoverage/allflags/denominatorboundaries/lowzero/fullisoAutremainopen.','Finite-threecompletedcount30/31;globalclassification,independentaudit,andnoveltysearchopen.'],'elapsed_seconds':time.monotonic()-start};(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_generic_regular_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:lambda3conditionalrationalfamilygeometricgenericKoszulASregularbyfiniteflatdual',flush=True)
