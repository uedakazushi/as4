"""All AS4 algebras on Q=b²+bc+c²: one class and an exact Koszul filtration."""
import gzip,hashlib,itertools,json,re
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
from exact_polynomial_span import verify_polynomial_span
from exact_multivariate_hilbert import hilbert
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_binary_one_complete';a,b,c,d=Y;dummy=s.Symbol('dummy',real=True)
quadrics=[a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+b*c+c*c]
kernel_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_one_kernel.json';kr=json.loads(kernel_path.read_text());N=s.Matrix([[s.Rational(co)for co in row]for row in kr['kernel']]);free=kr['original_free_rows'];assert N.shape==(66,12) and N[free,:].det()
fresh=reconstruct_unit_kernel(quadrics,(dummy,),());assert fresh['kernel'].cols==12 and fresh['uniform_constraint_rank']==54;assert fresh['kernel']*N[fresh['free_rows'],:]==N
weights=[2,1,0,0,2,1,2,2,1,1,0,0];vc=[]
for col in range(12):
 ww={(weights[i]+weights[j])%3 for row,(i,j)in enumerate(PAIRS)if N[row,col]};assert len(ww)==1;vc.append(ww.pop())
assert vc[7]==vc[11]==0 and vc[10]==1
native=native_pfaffians(N,(dummy,),());PR,*_=ring(s.symbols('v:12'),s.QQ)
def conv(poly):
 data=poly.to_dict();assert all(not any(mon[12:])for mon in data)
 return PR.from_dict({tuple(int(e)for e in mon[:12]):s.QQ.convert(co)for mon,co in data.items()})
P=conv(native['SS']);span_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_one_span_witness.json.gz';compressed=span_path.read_bytes();span=json.loads(gzip.decompress(compressed));assert len(span['records'])==1;record=span['records'][0];assert record['character']==0
raw={}
for ix,poly in native['sources']:
 if not poly:continue
 q=conv(poly);weight=sum(weights[j]for j in ix)%3
 for j,vv in enumerate(PR.gens):
  if(weight+vc[j])%3:continue
  qq=q*vv;qq=qq/next(iter(qq.values()));raw[str(qq)]=qq
sources=list(raw.values());quad=[PR.from_expr(s.sympify(co))for co in record['quadratic_relations']];assert len(quad)==24;verify_polynomial_span(sources,[P*q for q in quad],record['QQ_witness']);print('BINARY_ONE_ALL_24_ORIGINAL_QQ_IDENTITIES_PASS',flush=True)
vv=s.symbols('v:12');h=s.Symbol('h');variables=list(vv)+[h];borders=[conv(native['pfaffian'](tuple(range(6))+(j,k)))for j,k in itertools.combinations(range(6,12),2)];original=[q.as_expr()for q in borders+quad]+[h*4*P.as_expr()-1]
def fmt(expr):
 expr=expr.as_expr()if hasattr(expr,'as_expr')else expr;text=str(s.Poly(expr,*variables,domain=s.QQ).clear_denoms()[1].as_expr()).replace('**','^');return re.sub(r'(\w+)\^(\d+)',r'(\1^\2)',text)
def chart(normalized,targets,name,marker):
 equations=original+([vv[11]-1]if normalized else[]);script='ring r=0,('+','.join(map(str,variables))+'),dp;\nideal I='+','.join(fmt(q)for q in equations)+';\nideal G=std(I);if(reduce(poly(1),G)!=1){ERROR("Propercontrol");}ideal RED=reduce(I,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Originalsource");}}\n'
 if normalized:script+='if(dim(G)!=0 || vdim(G)!=6){ERROR("Normalizedlengthsix");}\n'
 script+='ideal TARGETS='+','.join(fmt(q)for q in targets)+';ideal RT=reduce(TARGETS,G);for(int j=1;j<=ncols(RT);j++){if(RT[j]!=0){ERROR("Necessarytarget");}}print("'+marker+'");quit;\n';return replay(script,name,SLUG,marker,timeout=30)
whole=chart(False,[9*h*vv[11]**3-4],'whole_v11_unit','BINARY_ONE_WHOLE_V11_UNIT_QQ_PASS');mm=24*vv[7]-6
normalized=chart(True,[vv[9],4*vv[4]+1,vv[0]+10*vv[7]-2,mm**2+6,124*vv[6]-(-2+19*mm)*vv[10],96*vv[8]*vv[10]+38-11*mm,12*vv[2]*vv[10]+25+5*mm,15*vv[1]-4*vv[2]+10*vv[8],19*vv[3]-50*vv[6]-10*vv[10],19*vv[5]+8*vv[6]-6*vv[10],288*vv[10]**3+414-35*mm],'normalized_six_candidates','BINARY_ONE_NORMALIZED_SIX_CANDIDATES_QQ_PASS')
m=s.I*s.sqrt(6);z=(6-5*m)/12;v7=s.Rational(1,4)+m/24;v6=(-2+19*m)*z/124;v8=(-38+11*m)/(96*z);v2=(-25-5*m)/(12*z);v=s.Matrix([2-10*v7,(4*v2-10*v8)/15,v2,(50*v6+10*z)/19,-s.Rational(1,4),(6*z-8*v6)/19,v6,v7,v8,0,z,1]);K=s.QQ.algebraic_field(s.I,s.sqrt(6));C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=co;C[j,i]=-co
CC=DM.from_Matrix(C).convert_to(K);CSS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6))*CSS.inv();assert CC==T*CSS*T.transpose();assert K.from_sympy(z)**3==K.from_sympy((-414+35*m)/288)
frame0=s.Matrix.hstack(*[tensor_quad(q)for q in quadrics],*[s.I*q for q in WEDGES]);frame=DM.from_Matrix(frame0).convert_to(K);relations=frame*T;orth=relations.transpose().nullspace().to_list();dual=[[(i,j,row[4*i+j])for i,j in itertools.product(range(4),repeat=2)if row[4*i+j]]for row in orth];HD,_=hilbert(dual,K,5);assert HD==[1,4,6,4,1,0];WW=frame*CC*frame.transpose();wd=[co for row in WW.to_list()for co in row];assert DM([wd[64*j:64*(j+1)]for j in range(4)],(4,64),K).rank()==4
J=s.zeros(4);J[3,0]=J[0,3]=J[2,1]=J[1,2]=1;H=s.zeros(12)
for col,row,sign in [(0,3,1),(1,1,1),(2,4,-1),(3,0,1),(4,2,-1),(5,5,1),(6,11,-1),(7,10,-1),(8,8,-1),(9,9,-1),(10,7,-1),(11,6,-1)]:H[row,col]=sign
assert s.kronecker_product(J,J)*frame0==frame0*H;HH=DM.from_Matrix(H).convert_to(K);CJ=HH*CC*HH.transpose();jraw=CJ.to_list();upper=DM([[jraw[i][j]]for i,j in PAIRS],(66,1),K);NK=DM.from_Matrix(N).convert_to(K);jv=NK.extract(free,range(12)).inv()*upper.extract(free,[0]);assert NK*jv==upper;scale=jv.to_list()[11][0];assert scale;jv=jv.scalarmul(K.one/scale);assert jv.to_dense().sub(DM.from_Matrix(v.subs(s.sqrt(6),-s.sqrt(6))).convert_to(K).to_dense()).is_zero_matrix
print('BINARY_ONE_SIX_DISTINCT_CANDIDATES_ONE_FREE_S3_ORBIT_PASS',flush=True)
# An auxiliary quadratic etale algebra supplies four additional degree-one forms.
L=s.QQ.algebraic_field(s.I,s.sqrt(6),s.sqrt(2));tk=L.from_sympy(L.ext.as_expr());filtration_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_one_filtration.json';witness=json.loads(filtration_path.read_text());assert list(map(str,L.mod.to_list()))==list(map(str,witness['base_minpoly']))
def base_decode(coeff):
 out=L.zero
 for co in coeff:out=out*tk+L.convert(s.Rational(co))
 return out
D=base_decode(witness['field_D']);assert D==L.from_sympy(-24*s.I*s.sqrt(2)-12*s.I*s.sqrt(6)) and D
class BaseAdapter:
 zero=L.zero;one=L.one
 def __call__(self,value):
  if isinstance(value,type(L.one)):return value
  try:return L.convert(value)
  except Exception:return L.from_sympy(s.sympify(value))
F=NativeQuadraticFunctionField(BaseAdapter(),D)
def decode(co):return F(base_decode(co['a']))+F(base_decode(co['b']))*F.generator
points=[[decode(co)for co in row]for row in witness['points']];spaces={int(j):[[decode(co)for co in row]for row in rows]for j,rows in witness['subspaces'].items()};table={int(j):tuple(edge)for j,edge in witness['filtration'].items()};prime,theta_mod,sqrtD_mod=witness['pivot_embedding']
def modbase(co):
 out=0
 for cq in co.to_list():out=(out*theta_mod+int(cq.numerator)*pow(int(cq.denominator)%prime,-1,prime))%prime
 return out
assert sqrtD_mod**2%prime==modbase(D)
def sample(co):return(modbase(co.a)+sqrtD_mod*modbase(co.b))%prime
def unit(norm):assert norm
bb=L.from_sympy(2-3*s.I*s.sqrt(2)-s.I*s.sqrt(6));cc=L.from_sympy(-5-3*s.sqrt(3)+3*s.I*s.sqrt(2)+2*s.I*s.sqrt(6));assert bb*bb-4*cc==D
q=(-F(bb)+F.generator)/2;assert q*q+F(bb)*q+F(cc)==F.zero
rho=L.from_sympy(s.I*(s.sqrt(2)+s.sqrt(6))/2);ell0=L.from_sympy(-s.I*s.sqrt(2));ell1=L.from_sympy(s.I*(s.sqrt(6)-s.sqrt(2))/2)
assert points[2]==[F.one,F(ell0)+F(ell1)*q,q,F(rho)]
for j,sg in enumerate([1,-1]):assert points[j]==[F.zero,F.one,F(L.from_sympy((-1+sg*s.I*s.sqrt(3))/2)),F.zero]
def pivots(rows,ncols):
 data=[row[:]for row in rows];rank=0;out=[]
 for col in range(ncols):
  choice=next((j for j in range(rank,len(data))if data[j][col]),None)
  if choice is None:continue
  data[rank],data[choice]=data[choice],data[rank];iv=pow(data[rank][col],-1,prime);data[rank]=[co*iv%prime for co in data[rank]]
  for j in range(len(data)):
   if j!=rank:
    co=data[j][col]
    if co:data[j]=[(a-co*b)%prime for a,b in zip(data[j],data[rank])]
  out.append(col);rank+=1
  if rank==len(data):break
 return out
raw=relations.convert_to(L).to_list();point_minors=[]
for j in range(4):
 pp=points[2+j];target=points[2+(j+1)%4];MM=[[sum((F(raw[4*i+ell][col])*pp[ell]for ell in range(4)),F.zero)for col in range(6)]for i in range(4)]
 assert all(not sum((target[i]*MM[i][col]for i in range(4)),F.zero)for col in range(6));assert any(co.norm()for co in target)
 sampled=[[sample(co)for co in row]for row in MM];rr=pivots([list(row)for row in zip(*sampled)],4);assert len(rr)==3;cc=pivots([sampled[i]for i in rr],6);assert len(cc)==3;det=F.zero
 for perm in itertools.permutations(range(3)):
  term=F((-1)**sum(perm[a]>perm[b]for a in range(3)for b in range(a+1,3)))
  for a,b in enumerate(perm):term*=MM[rr[a]][cc[b]]
  det+=term
 assert det.norm();point_minors.append({'point':j,'rows':rr,'columns':cc});print('ORIGINAL_FOUR_POINT_KERNEL_PASS',j,flush=True)

# Every ideal, multiplication and colon is reconstructed from the ORIGINAL W.
wdL=[co for row in WW.convert_to(L).to_list()for co in row];fil=certify(wdL,F,sample,prime,spaces,points,table,witness['full'],unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197;fil['verified_nonzero_base_field_norm_count']=len(norms)
report={'status':'PASS','scope':'ENTIRE fixed projection U=<ab,ad,bd-a²,cd,d²-ac,b²+bc+c²>, scalarcyclic +/-i. ExactlyONE AS4classper sign; fullgradedAutGm.',
 'classification':'Exactlysixnormalizedrank6cyclictopsinonefreefullS3normalizerorbit. Originalquadraticdualhasexact11idealKoszulfiltration; E/A Koszul,finiteFrobeniusdualitygivesAS4andHS(1-t)^-4.',
 'original_QQ_quadratic_identity_count':24,'span_witness':str(span_path.relative_to(ROOT)),'span_witness_sha256':hashlib.sha256(compressed).hexdigest(),'kernel_witness':str(kernel_path.relative_to(ROOT)),'kernel_witness_sha256':hashlib.sha256(kernel_path.read_bytes()).hexdigest(),'strict_QQ_cases':[whole,normalized],'saturation_convention':'h*(4*SS)-1; normalizedidentity9*v11³*h-4, so v11 isunit.','normalized_candidate_scheme_length':6,'representative_values':list(map(str,v)),'original_dual_H':HD,'outer_rank':4,'middle_rank':6,
 'full_orbit_argument':'QBN8 restrictsr6=1totfixed1,thus r³=1,togetherwithJ; effectiveS3order6. rmultiplieszbyrandleavesm;Jmapsmtominusmandztoconjugate. SixdistinctpointsfilltheQQlength6upperbound,stabilizertrivialmodscalars. E4one-dimensionalrecoversWfromquadraticR. OrdinaryisomorphismexistenceviaBell-Zhang,notallungradedautomorphismsgraded.',
 'original_four_point_kernel_minors':point_minors,'auxiliary_base_field':str(L.ext.as_expr()),'auxiliary_square':'D=-24*i*sqrt2-12*i*sqrt6','filtration':fil,'filtration_witness':str(filtration_path.relative_to(ROOT)),'filtration_witness_sha256':hashlib.sha256(filtration_path.read_bytes()).hexdigest(),'regularity_argument':'Everyoriginalmultiplication/colonmatrixcheckedexactlyinL[xi]/(xi²-D);all197pivotnormsarenonzeroinL,soeverypivotisunitunderbothrootembeddings. Eleven-idealKoszulfiltrationplusoriginalE14641/zero5andperfectWpairingsgiveKoszulAS4. FiniteprimalHilbertchecksarenotusedasasubstitute.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['GeneraladditionalQofthisconfiguration,otheruniformtypes/rankdrops/generalbase/globalAS4classificationandindependentauditsremainopen.','Onlygradedautomorphismgroupisclaimed.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_FIXED_BINARY_ONE_ONE_AS4_CLASS_FULL_GRADED_AUT_Gm',flush=True)
