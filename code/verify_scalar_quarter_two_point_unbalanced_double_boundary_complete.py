"""Exclude every boundary extra quadric over the uniform unbalanced double-root configuration."""
import json,hashlib,itertools
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_unbalanced_double_boundary_complete';a,b,c,d=Y;U0=[b*c,b*d,a*a,a*c-b*b,a*d];records=[];dimensions=[];witness_path=ROOT/'research_inputs/scalar_quarter_two_point_unbalanced_double_boundary_span_witness.json'
for epsilon,eta in itertools.product([0,1],repeat=2):
 quad=c*d+epsilon*a*b+eta*a*c;data=reconstruct(U0+[quad]);dimensions.append(data['kernel'].cols);sub={}
 for axis in Y:
  variables=[z for z in Y if z!=axis];actual=s.groebner([Q.subs(axis,1)for Q in U0+[quad]],*variables);expected=[1]if axis in [a,b]else[a,b,d]if axis==c else[a,b,c];assert list(actual)==list(s.groebner(expected,*variables))
 if epsilon==eta==1:
  assert data['kernel'].cols==12;dummy=s.Symbol('dummy');native=native_pfaffians(data['kernel'],(dummy,),());R,*_=ring(s.symbols('v:12'),s.QQ)
  def conv(pp):
   dd={}
   for mon,co in pp.to_dict().items():assert not mon[-1];dd[tuple(int(e)for e in mon[:12])]=s.QQ.convert(co)
   return R.from_dict(dd)
  sources={}
  for ix,pp in native['sources']:
   if pp:
    q=conv(pp);q=q/next(iter(q.values()));sources[str(q)]=q
  P=conv(native['SS']);verify_polynomial_span(list(sources.values()),[P*R.gens[3]],json.loads(witness_path.read_text()));print('BOUNDARY11_ORIGINAL_P_v3_QQ_IDENTITY_PASS',flush=True);sub={3:0}
 name='boundary_'+str(epsilon)+str(eta);records.append(necessary_chart(data,sub,[],name,SLUG,'DOUBLE_ROOT_ALL_BOUNDARY_QQ_UNIT_PASS',unit=True,timeout=60))
report={'status':'PASS','scope':'Entire binary-boundary locus u=0 in q=xab+yac+u*c²+v*cd+w*d², v²-4uw!=0, overU0=<bc,bd,a²,ac-b²,ad>,S=<b,a>, scalar +/-i,c0.',
 'conclusion':'No AS4 objects exist on ANY boundary extra quadric. Full geometric q-atlas reduces all to cd+epsilon*ab+eta*ac,epsilon/eta in{0,1};allfour rank6candidate ideals excluded.',
 'all_four_original_QQ_units':records,'full_kernel_dimensions':dimensions,
 'last_case_necessary_identity':'P*v3 is an ORIGINAL degree4 Pfaffian QQ-linear combination, so Punitforcesv3=0. Then remaining full primitivePf/hP ideal is strict QQunit. No finite-field result is used as proof.',
 'last_case_source_count':len(sources),'QQ_witness':str(witness_path.relative_to(ROOT)),'QQ_witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),
 'all_base_schemes':'Four affine charts verified exactly;each representative has exactlytwo reducedpoints.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Nonzerotmaincurve andotheruniformconfigurations/rankdroppencils/generalbase/globalclassification/independentauditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS WHOLE_UNBALANCED_DOUBLE_ROOT_BOUNDARY_LOCUS_EMPTY',flush=True)
