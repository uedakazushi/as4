"""Exclude the entire J1 projection orbit by original rational identities."""
import json,hashlib
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_cas import necessary_chart
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_jordan_one_excluded';a,b,c,d=Y;t=s.Symbol('t',real=True)
D=reconstruct([a*a,b*b,a*c-a*d,a*c-b*c,-b*d,c*d+a*b]);assert D['kernel'].cols==12
native=native_pfaffians(D['kernel'],(t,),());assert native['unit_denominator_exponents']==[0];gens=native['context'].gens();R,*_=ring(list(s.symbols('v:12'))+[t],s.QQ)
def convert(pp):return R.from_dict({mon:s.QQ.convert(co) for mon,co in pp.to_dict().items()})
for row,(j,k) in enumerate(PAIRS):
 expected=sum((R.from_expr(D['kernel'][row,n])*R.gens[n] for n in range(12)),R.zero);assert convert(native['C'][j][k])==expected
raw=[pp for ix,pp in native['sources'] if pp];sources=[convert(g*pp) for g in gens[:12] for pp in raw];indices=[0,4,6,9,11];targets=[convert(native['SS']*gens[j]**2) for j in indices]
witness_path=ROOT/'research_inputs/scalar_quarter_rankone_jordan_one_span_witness.json';witness=json.loads(witness_path.read_text());verify_polynomial_span(sources,targets,witness);print('JORDAN_ONE_FIVE_ORIGINAL_QQ_IDENTITIES_PASS',flush=True)
unit=necessary_chart(D,{j:0 for j in indices},[],'restricted_seven_QQ_unit',SLUG,'JORDAN_ONE_RESTRICTED_QQ_UNIT_PASS',unit=True,timeout=60)
report={'status':'PASS','scope':'ENTIRE J1 projection orbit U=<a²,b²,ac-ad,ac-bc,bd,cd+ab>,scalar Nakayama +/-i,c0.',
 'conclusion':'No rank-six cyclic candidates, hence no AS4 objects anywhere in this GL4 projection orbit.',
 'full_kernel_dimension':12,'kernel_free_rows':D['free_rows'],'all66nativecoefficients_independently_verified':True,
 'original_QQ_identities':'P*vi² belongs to original Pf8 ideal for i=0,4,6,9,11;full exact source coefficients verified. Since P is a unit these five coordinates vanish.',
 'original_source_count':len(sources),'remaining_seven_QQ_unit':unit,
 'QQ_witness':str(witness_path.relative_to(ROOT)),'QQ_witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched',
 'limitations':['D0,D1 and other projection pencils/rank drops/onepoint/fatdouble/empty/globalclassification/audits remain open.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_J1_PROJECTION_EXCLUDED_ORIGINAL_QQ_IDENTITIES',flush=True)
