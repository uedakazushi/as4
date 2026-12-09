import runpy,json,time
from pathlib import Path
ns=runpy.run_path('work/2342_binary_tower_pfaffian_check.py');globals().update(ns)
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from sympy.polys.matrices import DomainMatrix as DM
q0=runpy.run_path('work/2243_balanced_nondeg_qzero_candidate.py');KK=q0['K'];v0K=DM.from_Matrix(q0['v']).convert_to(KK).to_list();d0=3*v0K[1][0]+2*v0K[8][0];z0=KK.one/d0;eta0=KK.from_sympy(-2*s.sqrt(7));r0=KK.from_sympy(s.I*s.sqrt(5)/3)
def mapB(co):
 def val(poly):return sum((KK.convert(s.Rational(int(c.numerator),int(c.denominator)))for mon,c in poly.to_dict().items()if not mon[0]),KK.zero)
 return(val(co.real)+KK.from_sympy(s.I)*val(co.imag))/val(co.den)
def mapH(co):return mapB(co.a)+eta0*mapB(co.b)
def mapF(co):return mapH(co.a)+r0*mapH(co.b)
def mapK(co):return sum((mapF(c)*z0**j for j,c in enumerate(co.co)),KK.zero)
assert z0**3==mapF(f);assert r0*r0==mapH(S);assert eta0*eta0==KK.convert(28)
for j in range(12):assert mapK(u[j])==v0K[j][0]*z0*z0,j
assert mapK(P);print('EXACT_SPECIALIZATION_ALL_12_COORDINATES_TO_PROVED_QZERO_AS_SEED_PASS',flush=True)
# Fresh original parameter cyclic constraints; no parameter is inverted in the kernel.
a,b,c,d=Y;quadrics=[a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+t*b*c];kernel=reconstruct_unit_kernel(quadrics,(t,),());target=s.Matrix(N);assert kernel['uniform_constraint_rank']==54 and kernel['kernel'].cols==12;assert(kernel['kernel']*target[kernel['free_rows'],:]-target).applyfunc(s.expand)==s.zeros(66,12);print('FRESH_ALL_PARAMETER_ORIGINAL_CYCLIC_KERNEL_PASS',flush=True)
frame=s.Matrix.hstack(*[tensor_quad(q)for q in quadrics],*[s.I*q for q in WEDGES]);sparse=[[(j,K(B(co)))for j,co in enumerate(row)if co]for row in frame.tolist()];wordweights=[0,-1,2,1];descended=[];startdesc=time.monotonic()
for row in range(16):
 for col in range(16):
  ww=sum((aa*C[i][j]*bb for i,aa in sparse[row]for j,bb in sparse[col]),K.zero);ii,jj=divmod(row,4);kk,ll=divmod(col,4);weight=sum(wordweights[q]for q in [ii,jj,kk,ll]);out=F.zero
  for e,co in enumerate(ww.co):
   if not co:continue
   power=e+1-weight;assert power%3==0,(row,col,e,weight);out+=co*f**(power//3)
  descended.append(out)
assert len(descended)==256 and any(descended)
for j in range(256):assert not(descended[RIGHT[j]]+F(B(s.I))*descended[j]),j
print('EXACT_CUBIC_EXTENSION_REMOVED_BY_DIAGONAL_GL_PASS','SECONDS',time.monotonic()-startdesc,flush=True)
# Every tower radicand and SS norm is a unit at t=0, so the finite cover is etale there.
for value in [B(Delta),S.norm(),f.norm().norm(),normP]:assert mapB(value)
report={'status':'PASS','scope':'Exactgenericoriginalcyclicfamily,diagonaldescenttoQQ(i)(t,eta,r),andASspecializationatt0. GenericKoszulargumentisdocumentary; noallfibernecessity/uniformASclaim.','all12_seed_coordinates_matched':True,'fresh_original_parameter_kernel_dimension':12,'original_constraint_rank':54,'no_parameter_inverted_in_kernel':True,'cubic_descent':'Wtilde=Z*G(1/Z)^tensor4*Wscaled;all256coefficientsinF4,originalscalarcyclicidentitiesrechecked','finite_cover_etale_at_zero':True,'generic_Koszul_argument':'All12towerpointsat0areoriginalrank6cycliccandidatesontheCOMPLETEASfixedQbb+ccfiber. Finiteetale12coverthrough0=>eachgenericcomponenthasASspecialization. E finite14641/Frobeniusonfiniteopen,thenfinitebarcomplexperinternaldegree=>genericoffdiagonalTor0. GenericpointONLY,notuniformKoszulopenforallparameters.'};Path('work/2343_binary_family_specialization_descent.json').write_text(json.dumps(report,indent=2)+'\n')
