"""Full AS4 class and automorphisms at the unbalanced double-root curve-zero projection."""
import json,hashlib,itertools
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_fixed_projection_cas import necessary_chart
from exact_multivariate_hilbert import hilbert
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_unbalanced_double_curve_zero_complete';a,b,c,d=Y;data=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+a*c]);v=data['symbols'];assert data['kernel'].cols==12
zero_chart=necessary_chart(data,{11:0},[],'z_zero_unit',SLUG,'DOUBLE_CURVE_ZERO_Z_ZERO_QQ_UNIT_PASS',unit=True,timeout=60)
targets=[v[9],v[0]+24,v[6]-9,v[10]-3,v[1]+v[3],v[3]**2-9,v[4]**2-9,3*v[8]+5*v[3]*v[4],3*v[7]+v[3]*v[4],3*v[5]+v[3]*v[4],3*v[2]-4*v[3]*v[4]]
necessary=necessary_chart(data,{11:1},targets,'z_one_four_points',SLUG,'DOUBLE_CURVE_ZERO_FOUR_POINTS_QQ_PASS',timeout=60)
values={0:-24,1:-3,2:12,3:3,4:3,5:-3,6:9,7:-3,8:-15,10:3,11:1};C=s.zeros(12)
for co,(j,k) in zip(data['kernel']*s.Matrix([values.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
K=s.QQ_I;CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6)).matmul(CSS.inv());assert CC.sub(T.matmul(CSS).matmul(T.transpose())).is_zero_matrix
integer_graph=s.Matrix([[2,0,-6,4,0,2],[1,1,0,1,3,1],[-3,1,6,-7,1,-1],[-3,-1,0,-3,-3,-3],[3,-3,-6,7,-3,1],[-2,0,0,-2,0,2]]);assert T.extract(range(6,12),range(6)).mul(K(4)).sub(DM.from_Matrix(integer_graph).convert_to(K)).is_zero_matrix
frame=DM.from_Matrix(data['frame']).convert_to(K);R=frame.matmul(T);orth=R.transpose().nullspace().to_list();dual=[[(i,j,rr[4*i+j]) for i,j in itertools.product(range(4),repeat=2) if rr[4*i+j]] for rr in orth];H,_=hilbert(dual,K,5);assert H==[1,4,6,4,1,0]
WW=frame.matmul(CC).matmul(frame.transpose());w=[co for row in WW.to_list() for co in row];flat=DM([[w[64*j+k] for k in range(64)] for j in range(4)],(4,64),K);assert flat.rank()==4 and WW.rank()==6
# Independent native exact nine-ideal Koszul filtration, with every pivot norm a nonzero constant.
witness_path=ROOT/'research_inputs/scalar_quarter_two_point_unbalanced_double_curve_zero_filtration.json';witness=json.loads(witness_path.read_text());dummy=s.Symbol('dummy',real=True);K0=GaussianMultivariateFunctionField(dummy);F=NativeQuadraticFunctionField(K0,K0.zero)
filtration={int(j):tuple(edge) for j,edge in witness['filtration'].items()};points=[[F(s.sympify(co)) for co in row] for row in witness['points']];spaces={int(j):[[F(s.sympify(co)) for co in row] for row in rows] for j,rows in witness['subspaces'].items()}
def unit(co):
 assert co and co.den.total_degree()==0 and(not co.real or co.real.total_degree()==0) and(not co.imag or co.imag.total_degree()==0)
prime=73;ii=27
def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime) for mon,co in pp.to_dict().items())%prime
def sample(co):
 assert not co.b;x=co.a;return (modpoly(x.real)+ii*modpoly(x.imag))*pow(modpoly(x.den),-1,prime)%prime
fil=certify(list(WW.to_Matrix()),F,sample,prime,spaces,points,filtration,witness['full'],unit_callback=unit,unit_pivot_search=True);norms=fil.pop('pivot_norms');fil['verified_constant_norm_count']=len(norms)
# Full projection normalizer: B/A=r, r²=1, d sign epsilon. Exact characters on the full kernel.
r=s.Symbol('r');modulus=r**2-1
for epsilon in [1,-1]:
 fw=[r,epsilon*r,1,1,epsilon,1,r,1,epsilon,r,epsilon*r,epsilon];weights=[s.rem(s.expand(fw[PAIRS[ix][0]]*fw[PAIRS[ix][1]]),modulus,r) for ix in data['free_rows']]
 for row,(i,j) in enumerate(PAIRS):
  for col in range(12):
   if data['kernel'][row,col]:assert s.rem(s.expand(fw[i]*fw[j]-weights[col]),modulus,r)==0
 assert s.rem(s.expand(weights[3]-epsilon*r*weights[11]),modulus,r)==0
 assert s.rem(s.expand(weights[4]-epsilon*weights[11]),modulus,r)==0
report={'status':'PASS','scope':'ENTIRE GL4 orbit U=<bc,bd,a²,ac-b²,ad,c²+d²+ac>, scalar +/-i,c0. Exactly the t=0 fiber of the geometric maincurve, NOT the wholecurve.',
 'classification':'Exactly one AS4 isomorphism class per Nakayama sign. Full graded Aut=Gm, onlyscalar maps.',
 'full_necessary_QQ':[zero_chart,necessary],'candidate_four_branches':'v11unitnormalize1;p=v3,q=v4,p²=q²=9,v0=-24,v1=-p,v2=4pq/3,v5=v7=-pq/3,v6=9,v8=-5pq/3,v9=0,v10=3.',
 'representative_top_values':{str(j):str(co)for j,co in values.items()},'representative_relation_graph_integer_matrix':integer_graph.tolist(),'relation_graph_scale':4,
 'presentation_convention':'Symmetric polarizations ofq=[bc,bd,a²,ac-b²,ad,c²+d²+ac] plus(i/4)*sum_k M_kj*(wedgeab,ac,ad,bc,bd,cd)_k.',
 'full_normalizer_orbit':'A*diag(1,r,1,epsilon),r²=epsilon²=1. Roots(p,q) changeby(epsilon*r*p,epsilon*q),faithfullytransitiveonallfourpoints;stabilizeronlyr=epsilon=1,soAut=Gm.',
 'dual_H':H,'outer_rank':4,'middle_rank':6,'Koszul_filtration':fil,'filtration_witness':str(witness_path.relative_to(ROOT)),'filtration_witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),
 'regularity_argument':'OriginalE=A! exactfinite14641/zero5 andoriginalWperfectpairings identifyEwithfiniteapolarFrobeniusalgebra. Allnineideals/colonsdegree0..4replayedbyindependentnativearithmeticwithallpivotnormsnonzeroconstants. Koszulfiltrationlemma=>E/A Koszul,HS4,AS4. No inferencefromfiniteprimalgrowthalone.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Nonzerotmaincurve/boundaries/otherconfigurations/rankdrops/generalbase/globalclassification/independentauditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2,default=str)+'\n');print('PASS DOUBLE_ROOT_CURVE_ZERO_ONE_AS4_CLASS_FULL_AUT_Gm',flush=True)
