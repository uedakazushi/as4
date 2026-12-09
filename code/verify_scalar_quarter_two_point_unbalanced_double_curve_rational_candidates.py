"""An exact rational rank-six cyclic family; no AS regularity or exhaustiveness claim."""
import json,itertools
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y
from scalar_quarter_native_pfaffians import native_pfaffians
ROOT=Path(__file__).resolve().parents[1];a,b,c,d=Y;t,z=s.symbols('t z',real=True)
data=reconstruct_unit_kernel([b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+t*a*b+a*c],(t,),());assert data['kernel'].cols==12
free=[0,1,3,4,5,7,9,11,12,13,15,22];K=s.QQ.frac_field(t);minor=DM.from_Matrix(data['kernel'][free,:]).convert_to(K);assert minor.det().as_expr()==32768
N=(data['kernel']*minor.inv().to_Matrix()).applyfunc(s.cancel);assert N[free,:]==s.eye(12) and all(s.fraction(co)[1].is_number for co in N)
p=1-2*z*z;q=s.Integer(1);r=z*(z*z+1)/2;A=s.Integer(2);B=-1-4*z*z;C=z*(5-3*z*z)/2;D=1/(3*z)-3*z+5*z**3-2*z**5;tz=z-z**3
v=s.Matrix([6*tz*A-8*C,p,3*A/4-B/2,q,r,A/8+B/4,3*C-9*tz*A/4,(6*tz*tz+1)*A/8+B/4-tz*C,B,0,C,D]);v=v.applyfunc(s.cancel)
column=(3*z*N.subs(t,tz)*v).applyfunc(s.cancel).applyfunc(s.expand);assert all(s.fraction(co)[1].is_number for co in column)
pf=native_pfaffians(column,(z,),());assert len(pf['sources'])==495 and all(not pp for ix,pp in pf['sources'])
P=sum(s.Rational(str(co))*z**int(mon[1])for mon,co in pf['SS'].to_dict().items());P=s.factor(P);assert s.expand(P-18*z*z*(3*z*z-1)**4)==0
print('ALL_495_ORIGINAL_PF_ZERO_RATIONAL_FAMILY_PASS',flush=True)
report={'status':'PASS','scope':'Explicit rational rank6cycliccandidates forU0+<c²+d²+t*ab+ac>; ASregularity,exhaustivenessandfullisomorphismsNOTclaimed.',
 'parameter':'z!=0 and 3z²!=1. For nonzero-t subproblem also z²!=1.','projection_parameter':str(tz),'original_uniform_kernel_dimension':12,'compact_free_rows':free,'compact_minor':'32768',
 'seven_coordinates':list(map(str,[p,q,r,A,B,C,D])),'original_twelve_coordinates':list(map(str,v)),'polynomial_kernel_column_3z_scaled':list(map(str,column)),
 'original_pfaffian_count':495,'all_original_Pf8_identically_zero':True,'SS_pfaffian_scaled':str(P),'rank6_argument':'Invertible6x6SSblock plus allPf8zero givesexactrank6.Originalcyclicfullkernelforallt impliescyclicity at every specialization.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['NoKoszul/ASproofyet.','Allrank6candidatecoverage/fullisomorphismconditionsremainopen.','GlobalAS4classificationandauditsremainopen.']}
(ROOT/'certificates/scalar_quarter_two_point_unbalanced_double_curve_rational_candidates_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS RATIONAL_RANK_SIX_CURVE_CANDIDATES_NO_REGULARITY_CLAIM',flush=True)
