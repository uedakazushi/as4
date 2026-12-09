"""All nonzero curve parameters: original full kernel -> a six-coordinate candidate problem."""
import json,hashlib,itertools
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_parametric_schur_cas import prepare_schur
from scalar_quarter_nonreduced_211_cas import replay
from exact_polynomial_span import verify_polynomial_span
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_unbalanced_double_curve_linear_reduction';a,b,c,d=Y;t=s.Symbol('t',real=True)
original=reconstruct_unit_kernel([b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+t*a*b+a*c],(t,),());assert original['kernel'].cols==12
free=[0,1,3,4,5,7,9,11,12,13,15,22];K=s.QQ.frac_field(t);minor=DM.from_Matrix(original['kernel'][free,:]).convert_to(K);det=s.factor(minor.det().as_expr());assert det.is_number and det
N=(original['kernel']*minor.inv().to_Matrix()).applyfunc(s.cancel);assert N[free,:]==s.eye(12);assert DM.from_Matrix(N*original['kernel'][free,:]-original['kernel']).convert_to(K).is_zero_matrix;assert all(s.fraction(co)[1].is_number for co in N)
witness_path=ROOT/'research_inputs/scalar_quarter_two_point_unbalanced_double_curve_linear_witness.json';witness=json.loads(witness_path.read_text());sgn=[1,-1,1,1,-1,1,1,1,-1,1,-1,-1]
def span_data(N,character,degree):
 data=native_pfaffians(N,(t,),());R,*_=ring(list(s.symbols('v:'+str(N.cols)))+[t],s.QQ);q=R.gens[-1]
 def conv(pp):return R.from_dict({tuple(int(e)for e in mon):R.domain.convert(co)for mon,co in pp.to_dict().items()})
 raw={};ratios=[]
 for ix,pp in data['sources']:
  if not pp or s.prod(sgn[j]for j in ix)!=character:continue
  old=conv(pp);m=min(mon[-1]for mon in old);normalized=R.from_dict({mon[:-1]+(mon[-1]-m,):co for mon,co in old.items()});co=next(iter(normalized.values()));normalized=normalized/co;assert old==co*q**m*normalized
  if str(normalized)not in raw:raw[str(normalized)]=normalized;ratios.append({'t_exponent':m,'QQ_constant':str(co)})
 return R,conv(data['SS']),[pp*q**e for e in range(degree+1)for pp in raw.values()],ratios
R,P,sources,ratios1=span_data(N,-1,2);v=R.gens;tt=v[-1];L1=v[0]+s.Rational(3,2)*tt*v[2]+3*tt*v[5]+s.Rational(10,3)*v[6]-2*v[10];L2=(6*tt*tt+1)*v[2]+(12*tt*tt-2)*v[5]+s.Rational(4,3)*tt*v[6]-4*v[7]+2*v[8]-8*tt*v[10];verify_polynomial_span(sources,[P*L1,P*L2],witness['stage1']);print('CURVE_TWO_GLOBAL_ORIGINAL_QQ_LINEAR_IDENTITIES_PASS',flush=True)
# A globally injective polynomial parametrization after the two laws; no parameter pivots divided.
freeold=[1,2,3,4,5,6,8,9,10,11];B=s.zeros(12,10)
for j,k in enumerate(freeold):B[k,j]=1
B[2,4]=-2;B[0,1]=-s.Rational(3,2)*t;B[0,5]=-s.Rational(10,3);B[0,8]=2;B[7,1]=(6*t*t+1)/4;B[7,4]=-1;B[7,5]=t/3;B[7,6]=s.Rational(1,2);B[7,8]=-2*t
A=s.zeros(2,12);A[0,0]=1;A[0,2]=s.Rational(3,2)*t;A[0,5]=3*t;A[0,6]=s.Rational(10,3);A[0,10]=-2;A[1,2]=6*t*t+1;A[1,5]=12*t*t-2;A[1,6]=s.Rational(4,3)*t;A[1,7]=-4;A[1,8]=2;A[1,10]=-8*t
assert (A*B).applyfunc(s.expand)==s.zeros(2,10) and B[freeold,:].det()==1;N10=(N*B).applyfunc(s.expand);vc=[1,-1,1,1,-1,-1,-1,1,-1,-1]
for row,(i,j)in enumerate(PAIRS):
 for col in range(10):
  if N10[row,col]:assert sgn[i]*sgn[j]==vc[col]
R,P,sources,ratios2even=span_data(N10,1,1);v=R.gens;verify_polynomial_span(sources,[P*v[7]],witness['stage2even'])
R,P,sources,ratios2odd=span_data(N10,-1,1);v=R.gens;tt=v[-1];verify_polynomial_span(sources,[P*(v[1]-8*v[4]+2*v[6]),P*(tt*v[1]+s.Rational(4,9)*v[5]-s.Rational(4,3)*v[8])],witness['stage2odd']);print('CURVE_THREE_FURTHER_GLOBAL_QQ_IDENTITIES_PASS',flush=True)
B2=s.zeros(10,7);B2[0,0]=1;B2[1,3]=1;B2[2,1]=1;B2[3,2]=1;B2[4,3]=s.Rational(1,8);B2[4,4]=s.Rational(1,4);B2[5,3]=-s.Rational(9,4)*t;B2[5,5]=3;B2[6,4]=1;B2[8,5]=1;B2[9,6]=1
A2=s.zeros(3,10);A2[0,7]=1;A2[1,1]=1;A2[1,4]=-8;A2[1,6]=2;A2[2,1]=t;A2[2,5]=s.Rational(4,9);A2[2,8]=-s.Rational(4,3);assert (A2*B2).applyfunc(s.expand)==s.zeros(3,7) and B2[[0,1,2,3,6,8,9],:].det()==1
B7=(B*B2).applyfunc(s.expand);assert B7[[1,3,4,5,8,10,11],:].det()==s.Rational(1,8);N7=(N*B7).applyfunc(s.expand);assert all(s.Poly(co,t).degree()<=2 for co in N7 if co)
# Final law replay is in QQ[v0,...,v6,t,h], NOT a rational-function coefficient field.
pre=prepare_schur({'kernel':N7,'parameters':(t,),'inverted_parameters':()});vv=pre['symbols'];h=s.Symbol('h');variables=list(vv)+[t,h]
def fmt(pp):return s.sstr(s.Poly(pp.as_expr()if hasattr(pp,'as_expr')else pp,*variables,domain=s.QQ).clear_denoms()[1].as_expr()).replace('**','^')
last=(42*t*t-5)*vv[3]+(12*t*t-2)*vv[4]+24*t*vv[6]
script='ring curveGlobalReductionRing=0,('+','.join(map(str,variables))+'),dp;\nideal I='+','.join(fmt(pp)for pp in pre['borders']if pp)+','+fmt(h*t*pre['SS'].as_expr()-1)+';\nideal G=slimgb(I);if(reduce(poly(1),G)!=1){ERROR("Propercontrol");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Originalsource");}}poly T='+fmt(last)+';if(reduce(T,G)!=0){ERROR("Lastlineartarget");}print("CURVE_LAST_GLOBAL_QQ_LINEAR_REPLAY_PASS");quit;\n'
record=replay(script,'last_linear_all_nonzero_t_QQ',SLUG,'CURVE_LAST_GLOBAL_QQ_LINEAR_REPLAY_PASS',timeout=90)
E=s.eye(7)[:,:6];E[6,3]=-(42*t*t-5)/(24*t);E[6,4]=-(12*t*t-2)/(24*t);assert s.cancel(s.Matrix([[0,0,0,42*t*t-5,12*t*t-2,0,24*t]])*E)==s.zeros(1,6)
B6=(B7*E).applyfunc(s.cancel);assert B6[[1,3,4,5,8,10],:].det()==s.Rational(1,8);N6=(N*B6).applyfunc(s.cancel)
for co in N6:
 denominator=s.Poly(s.fraction(co)[1],t,domain=s.QQ);assert denominator.is_monomial
report={'status':'PASS','scope':'ENTIRE maincurve U0+<c²+d²+t*ab+ac>,ALLt!=0,scalar+/-i,c0. Complete necessary candidate cover,NOTASclassification.',
 'conclusion':'All rank6cycliccandidates have six-coordinatepresentation(p,q,r,A,B,C),withD=-[(42t²-5)A+(12t²-2)B]/(24t)andold12coordinatevector(6tA-8C,p,3A/4-B/2,q,r,A/8+B/4,3C-9tA/4,(6t²+1)A/8+B/4-tC,B,0,C,D). No parameter besides t=0 excluded. RemainingoriginalPfaffians/Punit andASregularity stillrequired.',
 'full_original_uniform_kernel_dimension':12,'compact_free_rows':free,'compact_minor':str(det),'successive_dimensions':[12,10,7,6],'unit_basis_minors':['1','1','1/8','1/8'],'source_t_unit_ratios':[ratios1,ratios2even,ratios2odd],
 'QQ_witness':str(witness_path.relative_to(ROOT)),'QQ_witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),'last_linear_strict_global_QQ':record,'six_coordinate_kernel':[[str(co)for co in row]for row in N6.tolist()],
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['The sixcoordinatePfaffianvariety/nonzero-tASregularity/fullorbitsandallspecialvaluesremainopen.','Otheruniformconfigurations/rankdroppencils/generalbase/globalclassification/auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS WHOLE_NONZERO_CURVE_SIX_COORDINATE_REDUCTION_NO_EXTRA_PARAMETER_EXCEPTIONS',flush=True)
