"""Complete D0 classification when the intrinsic sign involution lifts.

This does not assert that every D0 AS algebra has that involution.
"""
import json,hashlib
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_diagonal_involution_complete';u=s.Symbol('u',real=True);a,b,c,d=Y;tau=u+1
quadrics=[a*a,b*b,a*c-a*d,a*c-b*c,tau*a*c-b*d,c*d];data=reconstruct_unit_kernel(quadrics,(u,),(u,));free=[1,2,3,4,10,11,13,14,20,30,31,38];field=s.QQ.frac_field(u);minor=DomainMatrix.from_Matrix(data['kernel'][free,:]).convert_to(field);assert s.factor(minor.det().as_expr())==-16384*u;N=(data['kernel']*minor.inv().to_Matrix()).applyfunc(s.cancel);assert N[free,:]==s.eye(12);assert (N*data['kernel'][free,:]-data['kernel']).applyfunc(s.cancel)==s.zeros(66,12)
# Exact eigenspaces of F0=diag(1,1,-1,-1), in the full cyclic kernel.
frame_sign=[1,1,-1,-1,-1,1,1,-1,-1,-1,-1,1];characters=[frame_sign[PAIRS[j][0]]*frame_sign[PAIRS[j][1]] for j in free];assert characters==[-1,-1,-1,1,1,-1,-1,1,1,1,-1,-1]
for row,(j,k) in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert frame_sign[j]*frame_sign[k]==characters[col]
odd=N.copy();even=N.copy()
for j in range(12):
 if characters[j]==1:odd[:,j]=s.zeros(66,1)
 else:even[:,j]=s.zeros(66,1)
assert not native_pfaffians(even,(u,),(u,))['SS']
native=native_pfaffians(odd,(u,),(u,));assert native['unit_denominator_exponents']==[0];R,*_=ring(list(s.symbols('v:12'))+[u],s.QQ)
def convert(pp):return R.from_dict({tuple(int(e) for e in mon):s.QQ.convert(co) for mon,co in pp.to_dict().items()})
g=R.gens;raw=[convert(pp) for ix,pp in native['sources'] if pp];P=convert(native['SS']);Ylin=g[2]-(g[12]+1)*g[5];sources=[pp*g[12]**degree for degree in range(2) for pp in raw];target=P*Ylin
witness_path=ROOT/'research_inputs/scalar_quarter_rankone_diagonal_odd_linear_span_witness.json';witness=json.loads(witness_path.read_text());verify_polynomial_span(sources,[target],witness);print('DIAGONAL_ODD_SIXTH_LINEAR_ORIGINAL_QQ_PASS',flush=True)
restricted=odd.copy();restricted[:,5]=odd[:,5]+(u+1)*odd[:,2];restricted[:,2]=s.zeros(66,1);np=native_pfaffians(restricted,(u,),(u,));assert np['unit_denominator_exponents']==[0]
A,B,C,D,E,F=[g[j] for j in [0,1,5,6,10,11]];t=g[12]+1;P=convert(np['SS']);J=t*C*C-A*D;Q=B*F-E*C;K=P+2*E*J;targets=[E*K,F*K,Q*J];raw=[convert(pp) for ix,pp in np['sources'] if pp];lookup={tuple(pp.monic().terms()):(j,pp) for j,pp in enumerate(raw)};identities=[]
for target in targets:
 key=tuple(target.monic().terms());assert key in lookup;j,pp=lookup[key];ratio=target.terms()[0][1]/pp.terms()[0][1];assert target==ratio*pp;identities.append({'target':str(target),'source_nonzero_Pf_index':j,'rational_multiplier':str(ratio)})
assert not P.compose(E,R.zero).compose(F,R.zero)
assert all(mon[10]+mon[11]==1 for mon in P.monoms())
assert K.compose(B,R.zero).compose(C,R.zero)==A*D*(t*F-E)
assert K.compose(F,R.zero).compose(C,R.zero)==-A*E*D
Kn=K.compose(C,R.one).compose(F,R.one).compose(E,B);Delta=t**3+t*(A+B)-A*B;C0=A*(B+1)+B*(t*t+t+1)+t*t;H=A*B+A+B+t*t
assert Kn==Delta*D+C0
assert (B+1)*Delta-(t-B)*C0==(t+1)**2*B**2
assert t*Delta+A*C0==(A+t*t)*H
print('DIAGONAL_ODD_ALL_ORIGINAL_RANK_REDUCTION_IDENTITIES_PASS',flush=True)
# The sufficiency/full-isomorphism theorems are independently replayable verifiers.
main_path=ROOT/'certificates/scalar_quarter_rankone_diagonal_main_regular_certificate.json';boundary_path=ROOT/'certificates/scalar_quarter_rankone_diagonal_boundary_family_certificate.json'
main=json.loads(main_path.read_text());boundary=json.loads(boundary_path.read_text());assert main['status']==boundary['status']=='PASS';assert 'full_isomorphisms_and_Aut' in main
report={'status':'PASS','scope':'ENTIRE scalar +/-i,c0,D0 stratum whose intrinsic F0=diag(1,1,-1,-1) lifts to a graded algebra automorphism; tau!=0,+/-1. No assertion that all D0 objects have F0.',
 'full_eigencharacters':characters,'even_eigenclass_excluded':'Symmetric6block splits into two3x3alternatingblocks;originalSSPfaffianidenticallyzero,independentlychecked. Thus every F0-lift AS algebra has F0-odd quartic.',
 'full_original_kernel':'Alltau!=1 unit-pivot reconstruction andindependentleftcycle;compactminor-16384u;freecoordinatesidentity.',
 'sixth_linear_original_QQ_witness':str(witness_path.relative_to(ROOT)),'sixth_linear_witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),
 'sixth_linear_conclusion':'OnfiveF0-oddzerosv3,v4,v7,v8,v9, originalQQidentityP*(v2-tau*v5) forcesv2=tau*v5;noextraunitfactor.',
 'remaining_original_QQ_Pf_identities':identities,
 'rank_reduction':'A=v0,B=v1,C=v5,D=v6,E=v10,F=v11;J=tau*C²-A*D,Q=B*F-E*C,K=P+2EJ. OriginalEK,FK,QJ=0 andPlinearE/F giveK0,E/Junits,Q0,Funit.',
 'full_cover':{'C=0':'Q0=>B0;J=-ADunit=>A/Dunits;K=AD(tauF-E)=>E=tauF. Cycle/tworuscalesnormalizeA=F1,D=r!=0:exactentireknownboundaryfamily.',
               'C!=0':'E/Funits,Q0=>Bunit. NormalizeC=F1,E=B;K=Delta D+C0=0. IdentityDelta*((B+1)+(tau-B)D)=(tau+1)²B² forcesDeltaunit;Delta*(tau-AD)=(A+tau²)H forcesAplus/Hunits. Exactentireknownmainopen.'},
 'sufficiency':'AllpointsinbothfamiliesareAS4/Koszulbythetwoindependentlyverifiedpermanenttheorems.',
 'full_isomorphisms':'Mainfour-orbitsandAutfrommaincertificate;boundaryindependenttau/rhoinversionsandAutfromboundarycertificate;NOcross-familyisomorphismbecauseC0versusCunitpreservedbyallfullprojectionnormalizersandparameterinversion.',
 'main_certificate_sha256':hashlib.sha256(main_path.read_bytes()).hexdigest(),'boundary_certificate_sha256':hashlib.sha256(boundary_path.read_bytes()).hexdigest(),
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['F0liftinghypothesisnotremoved:non-F0-symmetricD0andentireD1remainopen.','Otherpencils/rankdrops/onepoint/fatdouble/empty/globalclassification/auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS COMPLETE_F0_LIFT_DIAGONAL_D0_SUBCLASS_ALL_VALUES_FULL_ISO_AUT',flush=True)
