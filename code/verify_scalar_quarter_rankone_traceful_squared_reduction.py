"""Two global necessary coordinates and one complete diagonal fixed-projection exclusion."""
import json,hashlib
from pathlib import Path
from itertools import product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_cas import necessary_chart
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_traceful_squared_reduction';t=s.Symbol('t',real=True);a,b,c,d=Y
source=reconstruct_unit_kernel([a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+t*d*d+a*a],(t,),(t,));assert source['kernel'].cols==12
free=[0,1,2,3,4,5,6,7,10,11,13,15];F=s.QQ.frac_field(t);minor=source['kernel'][free,:];assert s.factor(DomainMatrix.from_Matrix(minor).convert_to(F).det().as_expr())==16384/t**3
inverse=DomainMatrix.from_Matrix(minor).convert_to(F).inv().to_Matrix();N=(source['kernel']*inverse).applyfunc(s.cancel);assert N[free,:]==s.eye(12);assert (N*minor-source['kernel']).applyfunc(s.cancel)==s.zeros(66,12)
assert all(s.Poly(s.fraction(co)[1],t).degree()==0 for co in N)
witness_path=ROOT/'research_inputs/scalar_quarter_rankone_traceful_squared_span_witness.json';witness=json.loads(witness_path.read_text());native=native_pfaffians(N,(t,),());assert native['unit_denominator_exponents']==[0];gens=native['context'].gens();R,*_=ring(list(s.symbols('v:12'))+[t],s.QQ)
def convert(pp):return R.from_dict({mon:s.QQ.convert(co) for mon,co in pp.to_dict().items()})
# Every native coefficient is independently compared with the original full kernel over QQ[t].
for row,(j,k) in enumerate(PAIRS):
 expected=sum((R.from_expr(N[row,n])*R.gens[n] for n in range(12)),R.zero);assert convert(native['C'][j][k])==expected
weights=[(1,0),(1,1),(0,0),(1,1),(0,1),(0,0),(1,0),(0,1),(1,1),(1,1),(0,1),(1,0)];vw=[tuple(weights[PAIRS[j][0]][c]^weights[PAIRS[j][1]][c] for c in range(2)) for j in free];Pw=tuple(sum(weights[j][c] for j in range(6))%2 for c in range(2));raw=[]
for ix,pp in native['sources']:
 if not pp:continue
 weight=tuple(sum(weights[j][c] for j in ix)%2 for c in range(2))
 for j in range(12):
  if tuple(weight[c]^vw[j][c] for c in range(2))==Pw:raw.append(pp*gens[j])
assert len(raw)==1475
global_sources=[convert(pp*gens[12]**degree) for degree in range(2) for pp in raw];global_targets=[convert((gens[12]+1)*native['SS']*gens[5]**2),convert(native['SS']*gens[8]**2)]
verify_polynomial_span(global_sources,global_targets,witness['global_D1']);print('TRACEFUL_SQUARED_TWO_GLOBAL_QQ_IDENTITIES_PASS',flush=True)
# Exact specialization; no finite-field rank inference appears in the proof.
fixed=reconstruct([a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+2*d*d+a*a]);assert N.subs(t,2)==fixed['kernel'];fp=native_pfaffians(N.subs(t,2),(t,),());fg=fp['context'].gens();raw_fixed=[pp for ix,pp in fp['sources'] if pp];fixed_sources=[convert(co*pp) for co in fg[:12] for pp in raw_fixed];indices=[1,4,5,8,10];fixed_targets=[convert(fp['SS']*fg[j]**2) for j in indices];verify_polynomial_span(fixed_sources,fixed_targets,witness['fixed_t2_D2']);print('TRACEFUL_SQUARED_T2_FIVE_ORIGINAL_QQ_IDENTITIES_PASS',flush=True)
unit=necessary_chart(fixed,{j:0 for j in indices},[],'t2_remaining_seven_unit',SLUG,'TRACEFUL_SQUARED_T2_SEVEN_QQ_UNIT_PASS',unit=True,timeout=60)
report={'status':'PASS','scope':'Scalar +/-i,c0,U=<ab,ad,b²-a²,bc,bd-ac,c²+t d²+a²>. Globalnecessaryreductionforallt!=0,-1;completefixedprojectionexclusionONLYatt=2.',
 'uniform_kernel_dimension':12,'uniform_parameter_unit':'t','compact_free_rows':free,'compact_basis_minor':'16384/t³','compact_kernel_polynomial':True,'all66nativecoefficients_original_globalQQt_verified':True,
 'global_two_identities':'(t+1)*P*v5² andP*v8² belong to originalPf8ideal overQQ[t,v],withsource multipliersdegree1inv and<=1int;all original coefficients verified.',
 'global_conclusion':'Everyrank6candidateatt!=0,-1musthavev5=v8=0. Nootherglobalvanishing/exclusionisclaimed.',
 'fixed_t2_identities':'AllfiveP*vi² fori=1,4,5,8,10 are originalQQpolynomialcombinationsofvi*Pf8;alloriginalcoefficientsverified.',
 'fixed_t2_remaining_unit':unit,'fixed_t2_conclusion':'NoAS4objectsintheentireGL4orbitofUwitht=2,byfive necessarycoordinatesandstrictQQunitinremainingsevenvariables.',
 'QQ_witness':str(witness_path.relative_to(ROOT)),'QQ_witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['Generaltracefulcurveclassification,otherbalancedembeddings/rankdroppencils/onepoint/fatdouble/empty/globalclassificationremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS GLOBAL_TWO_COORDINATE_REDUCTION_AND_COMPLETE_T2_EXCLUSION',flush=True)
