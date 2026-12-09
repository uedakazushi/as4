"""Full AS4 class and automorphisms at the unbalanced double-root main-ab projection."""
import json,hashlib,itertools
from pathlib import Path
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import reconstruct,Y,PAIRS
from scalar_quarter_fixed_projection_cas import necessary_chart
from exact_multivariate_hilbert import hilbert
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_unbalanced_double_main_ab_complete';a,b,c,d=Y;data=reconstruct([b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+a*b]);v=data['symbols'];assert data['kernel'].cols==12
zero_chart=necessary_chart(data,{11:0},[],'z_zero_unit',SLUG,'DOUBLE_MAIN_AB_Z_ZERO_QQ_UNIT_PASS',unit=True,timeout=60)
targets=[v[9],v[8]+2,v[2]-1,v[6]-2*v[4]**2,v[5]+24*v[4]**4,v[0]-64*v[4]**4,v[1]+8*v[4]**3,v[7]-8*v[4]**4,v[10]-3*v[4]**2,v[3]-16*v[4]**5,64*v[4]**6-1]
necessary=necessary_chart(data,{11:1},targets,'z_one_six_points',SLUG,'DOUBLE_MAIN_AB_SIX_POINTS_QQ_PASS',timeout=60)
values={0:4,1:1,2:1,3:s.Rational(-1,2),4:s.Rational(-1,2),5:s.Rational(-3,2),6:s.Rational(1,2),7:s.Rational(1,2),8:-2,10:s.Rational(3,4),11:1};C=s.zeros(12)
for co,(j,k) in zip(data['kernel']*s.Matrix([values.get(j,0) for j in range(12)]),PAIRS):C[j,k]=co;C[k,j]=-co
K=s.QQ_I;CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6)).matmul(CSS.inv());assert CC.sub(T.matmul(CSS).matmul(T.transpose())).is_zero_matrix
integer_graph=s.Matrix([[-3,0,6,6,-3,3],[0,0,0,0,-3,0],[2,0,-4,-1,0,4],[-3,0,0,3,-3,6],[0,-3,-4,1,3,2],[-2,0,0,2,0,-2]]);assert T.extract(range(6,12),range(6)).mul(K(6)).sub(DM.from_Matrix(integer_graph).convert_to(K)).is_zero_matrix
frame=DM.from_Matrix(data['frame']).convert_to(K);R=frame.matmul(T);orth=R.transpose().nullspace().to_list();dual=[[(i,j,rr[4*i+j]) for i,j in itertools.product(range(4),repeat=2) if rr[4*i+j]] for rr in orth];H,_=hilbert(dual,K,5);assert H==[1,4,6,4,1,0]
WW=frame.matmul(CC).matmul(frame.transpose());w=[co for row in WW.to_list() for co in row];flat=DM([[w[64*j+k] for k in range(64)] for j in range(4)],(4,64),K);assert flat.rank()==4 and WW.rank()==6
# Independent native exact nine-ideal Koszul filtration, with every pivot norm a nonzero constant.
witness_path=ROOT/'research_inputs/scalar_quarter_two_point_unbalanced_double_main_ab_filtration.json';witness=json.loads(witness_path.read_text());dummy=s.Symbol('dummy',real=True);K0=GaussianMultivariateFunctionField(dummy);F=NativeQuadraticFunctionField(K0,K0.zero)
filtration={int(j):tuple(edge) for j,edge in witness['filtration'].items()};points=[[F(s.sympify(co)) for co in row] for row in witness['points']];spaces={int(j):[[F(s.sympify(co)) for co in row] for row in rows] for j,rows in witness['subspaces'].items()}
def unit(co):
 assert co and co.den.total_degree()==0 and(not co.real or co.real.total_degree()==0) and(not co.imag or co.imag.total_degree()==0)
prime=73;ii=27
def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime) for mon,co in pp.to_dict().items())%prime
def sample(co):
 assert not co.b;x=co.a;return (modpoly(x.real)+ii*modpoly(x.imag))*pow(modpoly(x.den),-1,prime)%prime
fil=certify(list(WW.to_Matrix()),F,sample,prime,spaces,points,filtration,witness['full'],unit_callback=unit,unit_pivot_search=True);norms=fil.pop('pivot_norms');fil['verified_constant_norm_count']=len(norms)
# Full projection normalizer: B/A=r, r³=1, d sign epsilon. Exact characters on the full kernel.
r=s.Symbol('r');modulus=r**3-1
for epsilon in [1,-1]:
 fw=[1,epsilon,1,r*r,epsilon*r*r,r,r,r*r,epsilon*r*r,1,epsilon,epsilon*r];weights=[s.rem(s.expand(fw[PAIRS[ix][0]]*fw[PAIRS[ix][1]]),modulus,r) for ix in data['free_rows']]
 for row,(i,j) in enumerate(PAIRS):
  for col in range(12):
   if data['kernel'][row,col]:assert s.rem(s.expand(fw[i]*fw[j]-weights[col]),modulus,r)==0
 assert s.rem(s.expand(weights[4]-epsilon*r*weights[11]),modulus,r)==0
report={'status':'PASS','scope':'ENTIRE GL4 projection orbit U=<bc,bd,a²,ac-b²,ad,c²+d²+ab>, scalar +/-i,c0.',
 'classification':'Exactly one AS4 isomorphism class for each Nakayama sign;full graded Aut=Gm,connected,onlyscalar maps.',
 'full_necessary_QQ':[zero_chart,necessary],'candidate_six_branches':'v11unitnormalize1;x=v4,64x^6=1;v0=64x^4,v1=-8x³,v2=1,v3=16x^5,v5=-24x^4,v6=2x²,v7=8x^4,v8=-2,v9=0,v10=3x².',
 'representative_top_values':{str(j):str(co) for j,co in values.items()},'representative_relation_graph_integer_matrix':integer_graph.tolist(),'relation_graph_scale':6,
 'presentation_convention':'Symmetric polarizations ofq=[bc,bd,a²,ac-b²,ad,c²+d²+ab] plus(i/6)*sum_k M_kj*(wedgeab,ac,ad,bc,bd,cd)_k.',
 'full_normalizer_orbit':'g=A*diag(1,r,r²,epsilon*r²),r³=1,epsilon²=1;rootx=v4/v11 changesbyepsilon*r,faithfullytransitiveonallsixroots. Stabilizerrequiresr=epsilon=1,soAut=Gm.',
 'dual_H':H,'outer_rank':4,'middle_rank':6,'Koszul_filtration':fil,'filtration_witness':str(witness_path.relative_to(ROOT)),'filtration_witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),
 'regularity_argument':'OriginalE=A! finite14641/zero5 andoriginalWperfectpairings identifyitwiththeapolarFrobeniusalgebra. Allnineidealcolonsverifiedindegrees0..4=>E Koszul byexistingKoszulfiltrationlemma;henceA Koszul,HA=(1-t)^-4 andAS4. No inferencefromfiniteprimalHalone.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['OtherU21boundaryprojections/maincurve,otheruniformconfigurations/rankdrops/generalbase/globalclassification/independentauditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2,default=str)+'\n');print('PASS WHOLE_DOUBLE_ROOT_MAIN_AB_ONE_AS4_CLASS_AUT_Gm',flush=True)
