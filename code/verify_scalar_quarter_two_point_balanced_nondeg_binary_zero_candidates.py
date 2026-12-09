"""Exactly one rank-six cyclic candidate class on Q=b²+c²; AS regularity is not asserted."""
import json,gzip,hashlib,itertools,math
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
import verify_scalar_quarter_two_point_balanced_nondeg_uniform_kernels as uniform
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
from exact_polynomial_span import verify_polynomial_span
from exact_multivariate_hilbert import hilbert
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_binary_zero_candidates';x,y=s.symbols('x y',real=True);rec=next(r for r in uniform.report['charts']if r['chart']=='v_zero');N=s.Matrix([[s.sympify(co,locals={'x':x,'y':y}).subs({x:0,y:0})for co in row]for row in rec['polynomial_kernel']]);dummy=s.Symbol('dummy',real=True);native=native_pfaffians(N,(dummy,),());fw=[5,1,0,3,2,4,5,2,1,1,0,3];free=rec['compact_free_rows'];vc=[(fw[PAIRS[ix][0]]+fw[PAIRS[ix][1]])%6 for ix in free]
for row,(i,j)in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert(fw[i]+fw[j]-vc[col])%6==0
PR,*_=ring(s.symbols('v:12'),s.QQ)
def conv(pp):return PR.from_dict({tuple(int(e)for e in mon[:12]):s.QQ.convert(co)for mon,co in pp.to_dict().items()})
P=conv(native['SS']);witness_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_zero_span_witness.json.gz';compressed=witness_path.read_bytes();witness=json.loads(gzip.decompress(compressed));assert len(witness['records'])==6;quadrics=[]
for record in witness['records']:
 char=record['character'];raw={}
 for ix,pp in native['sources']:
  if not pp:continue
  q=conv(pp);weight=sum(fw[j]for j in ix)%6
  for j,vv in enumerate(PR.gens):
   if(weight+vc[j])%6!=char:continue
   qq=q*vv;qq=qq/next(iter(qq.values()));raw[str(qq)]=qq
 sources=list(raw.values());qq=[PR.from_expr(s.sympify(co,locals={str(v):v for v in s.symbols('v:12')}))for co in record['quadratic_relations']];verify_polynomial_span(sources,[P*q for q in qq],record['QQ_witness']);quadrics.extend(qq);print('BINARY_ZERO_ORIGINAL_QQ_QUADRATIC_BLOCK_PASS',char,flush=True)
assert len(quadrics)==66
vv=s.symbols('v:12');h=s.Symbol('h');variables=list(vv)+[h]
def fmt(pp):
 expr=pp.as_expr()if hasattr(pp,'as_expr')else pp;return str(s.Poly(expr,*variables,domain=s.QQ).clear_denoms()[1].as_expr()).replace('**','^')
borders=[conv(native['pfaffian'](tuple(range(6))+(j,k)))for j,k in itertools.combinations(range(6,12),2)];P_denominator=math.lcm(*[int(co.denominator)for co in P.values()]);P_integer=P_denominator*P;original=[q.as_expr()for q in borders if q]+[q.as_expr()for q in quadrics]+[h*P_integer.as_expr()-1]
def exact_chart(value,targets,name,marker):
 sub={}if value is None else{vv[11]:value};vs=variables if value is None else list(vv[:11])+[h];script='ring binaryZeroCandidateRing=0,('+','.join(map(str,vs))+'),dp;\nideal I='+','.join(fmt(s.expand(pp.subs(sub)))for pp in original)+';\nideal G=slimgb(I);if(reduce(poly(1),G)!=1){ERROR("Propercontrol");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Originalsource");}}ideal TARGETS='+','.join(fmt(pp)for pp in targets)+';ideal RT=reduce(TARGETS,G);for(int k=1;k<=ncols(RT);k++){if(RT[k]!=0){ERROR("Candidatetarget");}}print("'+marker+'");quit;\n';return replay(script,name,SLUG,marker,timeout=60)
whole=exact_chart(None,[vv[0]+6*vv[7],vv[2]-6*vv[9],3*vv[5]-vv[10],7921+h*vv[11]**2*(33264*vv[4]+5760*vv[11])],'v11_unit_and_linears_QQ','BINARY_ZERO_V11_UNIT_AND_LINEARS_QQ_PASS')
targets=[103680*h*h-305280*h+704969,20559*vv[4]-720*h+5680,89*vv[9]*vv[10]-168*vv[4]-21,12*vv[7]**2-vv[9]*vv[10],3*vv[9]**2+2*vv[7]*vv[10],6*vv[8]*vv[9]-(7*vv[4]+1)*vv[10],6*vv[7]*vv[8]-vv[6]*vv[10],2880*vv[8]*h+6237*vv[1]-2854*vv[8],1440*vv[6]*h-6237*vv[3]+17284*vv[6]]
normalized=exact_chart(1,targets,'v11_one_twelve_candidates_QQ','BINARY_ZERO_TWELVE_CANDIDATE_TARGETS_QQ_PASS')
k=s.I*s.sqrt(5);f=s.sqrt(7)*(3+4*k)/178;g=3*(-17+7*k)/178;v=s.Matrix([-6*f,(29+9*k)/89,-12*f,(91-27*k)/89,(-20+3*k)/89,-2*f,-g,f,g,-2*f,-6*f,1]);C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=co;C[j,i]=-co
K=s.QQ.algebraic_field(s.I,s.sqrt(5),s.sqrt(7));CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6))*CSS.inv();assert CC.sub(T*CSS*T.transpose()).is_zero_matrix
a,b,c,d=Y;frame0=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c]],*[s.I*co for co in WEDGES]);frame=DM.from_Matrix(frame0).convert_to(K);relations=frame*T;orth=relations.transpose().nullspace().to_list();dual=[[(i,j,rr[4*i+j])for i,j in itertools.product(range(4),repeat=2)if rr[4*i+j]]for rr in orth];HD,_=hilbert(dual,K,5);assert HD==[1,4,6,4,1,0];WW=frame*CC*frame.transpose();wd=[co for row in WW.to_list()for co in row];assert DM([wd[64*j:64*(j+1)]for j in range(4)],(4,64),K).rank()==4
J=s.zeros(4);J[3,0]=J[0,3]=J[2,1]=J[1,2]=1;H=s.zeros(12)
for col,row,sg in [(0,3,1),(1,1,1),(2,4,-1),(3,0,1),(4,2,-1),(5,5,1),(6,11,-1),(7,10,-1),(8,8,-1),(9,9,-1),(10,7,-1),(11,6,-1)]:H[row,col]=sg
assert s.kronecker_product(J,J)*frame0==frame0*H;HH=DM.from_Matrix(H).convert_to(K);JJ=HH*CC*HH.transpose();jr=JJ.to_list();jv=[jr[PAIRS[ix][0]][PAIRS[ix][1]]for ix in free];assert jv[11];jv=[co/jv[11]for co in jv];assert(89*jv[4]+20)/3==-K.from_sympy(k);assert DM.from_Matrix(N).convert_to(K)*DM([[co]for co in jv],(12,1),K)==DM([[jr[i][j]/jr[PAIRS[free[11]][0]][PAIRS[free[11]][1]]]for i,j in PAIRS],(66,1),K)
assert(vc[4]-vc[11])%6==0 and(vc[7]-vc[11])%6==3 and(vc[9]-vc[7])%6==2
report={'status':'PASS','scope':'ENTIREfixedprojection U=<ab,ad,bd-a²,cd,d²-ac,b²+c²>. Allrank6cycliccandidates formONEgradedquadratic-algebraclass; Thiscandidate-onlyverifierdoesnotassertAS;seethecompanioncompleteverifier.',
 'classification':'Exactly12normalizedrank6cyclictopcandidates,onefullprojectionnormalizerorbit; fullgradedAutofrepresentativequadratic algebra=Gm. NoASexistenceclaim.',
 'witness':str(witness_path.relative_to(ROOT)),'witness_sha256':hashlib.sha256(compressed).hexdigest(),'original_QQ_quadratic_identity_count':66,'CAS_SS_integer_multiplier':P_denominator,'necessary_strict_QQ':[whole,normalized],
 'twelve_candidates':'k²=-5,omega³=1,f=+-sqrt7*(3+4k)/178,g=3*(-17+7k)/178;v=(-6f,omega*(29+9k)/89,-12omega*f,omega²*(91-27k)/89,(-20+3k)/89,-2omega²*f,-omega²*g,f,omega*g,-2omega*f,-6omega²*f,1).',
 'representative_values':list(map(str,v)),'original_dual_H':HD,'outer_rank':4,'middle_rank':6,'full_orbit_argument':'Theeffectivefullprojectionnormalizerhas12elementsmodscalars:diag(1,r^-1,r²,r),r6=1,andJ. racts(f,omega,k)->(r³f,r²omega,k),transitivelyon6sign/rootchoices;Jflipsthekbranch. All12existbytheexactseedandframecovariance. Stabilizeronlyscalars. E4isone-dimensionalsooriginaltopisrecoverablefromquadraticrelations,evenwithoutKoszul.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Regularityisprovedbythecompanionbinary_zero_completeverifier,notbycandidateclassification.','GeneraladditionalQofB2n,otheruniformtypes/rankdrops/generalbase/globalclassificationandauditsOPEN.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS FIXED_BINARY_ZERO_ONE_CYCLIC_CANDIDATE_CLASS_FULL_AUT_NO_AS_CLAIM',flush=True)
