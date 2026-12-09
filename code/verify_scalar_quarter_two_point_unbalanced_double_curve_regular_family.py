"""All-parameter AS regularity and its genuine exceptional fiber for the rational curve."""
import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import hashlib
import verify_scalar_quarter_two_point_unbalanced_double_curve_rational_candidates as rat
ROOT=Path(__file__).resolve().parents[1]
import sympy as s
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from apolar_native_quadratic_filtration import certify,NonUnitPivotError
from scalar_quarter_fixed_projection_kernel import Y,PAIRS
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
z=s.Symbol('z',real=True);t=z-z**3;a,b,c,d=Y;rec=json.load(open('certificates/scalar_quarter_two_point_unbalanced_double_curve_rational_candidates_certificate.json'));column=[s.sympify(co,locals={'z':z})for co in rec['polynomial_kernel_column_3z_scaled']];C=s.zeros(12)
for co,(j,k)in zip(column,PAIRS):C[j,k]=co;C[k,j]=-co
frame=s.Matrix.hstack(*[tensor_quad(q)for q in [b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+t*a*b+a*c]],*[s.I*co for co in WEDGES]);WW=(frame*C*frame.T).applyfunc(s.expand)
uplus=[0,0,1,s.I];uminus=[0,0,1,-s.I];gamma=[0,0,1,0];delta=[0,0,0,1];h=[1,z,0,0];h0=[1,1/(3*z),0,0];h1=[1,z,0,s.I*(z*z-1)];g=[1,1/(3*z),0,s.I*(z*z/2-s.Rational(5,6))];h2=[1,z,0,-s.I*(z*z-1)];beta=[0,1,0,0]
spaces={0:[],1:[uplus],2:[uminus],3:[gamma,delta],4:[h1,uminus],5:[g,uminus],6:[h2,uplus],7:[h,gamma,delta],8:[h0,gamma,delta],9:s.eye(4).tolist()};points=[uplus,uminus,gamma,h1,g,h2,h,delta,beta];filtration={1:(0,0,1),2:(0,1,2),3:(1,2,4),4:(2,3,5),5:(2,4,6),6:(1,5,3),7:(3,6,8),8:(5,7,7),9:(8,8,9)}
K0=GaussianMultivariateFunctionField(z);F=NativeQuadraticFunctionField(K0,K0.zero);gpoly=K0(z*(z*z-1)*(3*z*z-1)).real;checked=[];extra=[]
def allowed(pp):
 if not pp:return False
 pp=pp/pp.leading_coefficient()
 while pp.total_degree()>0:
  gg=pp.gcd(gpoly)
  if gg.total_degree()==0:return False
  pp=pp//gg
 return True

def unit(co):
 pp=co.real*co.real+co.imag*co.imag
 if not allowed(pp)or not allowed(co.den):
  reason=str(K0.to_sympy(co));extra.append(reason);raise NonUnitPivotError(reason)
 checked.append(co)
prime=73;ii=27;zz=2
def modpoly(pp):return sum(int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)*pow(zz,int(mon[0]),prime)for mon,co in pp.to_dict().items())%prime
def sample(co):
 assert not co.b;xx=co.a;return(modpoly(xx.real)+ii*modpoly(xx.imag))*pow(modpoly(xx.den),-1,prime)%prime
from apolar_native_quadratic_filtration import Matrix

def mat(rows,ncols):return Matrix([[F(co)for co in row]for row in rows],ncols,F)
def eye(n):return mat([[int(i==j)for j in range(n)]for i in range(n)],n)
def inv(M):
 assert M.rows==M.cols;n=M.rows;left=[row[:]for row in M.data];right=eye(n).data;det=F.one
 for col in range(n):
  choice=next(j for j in range(col,n)if left[j][col]);det*=left[choice][col]
  if choice!=col:det=-det
  left[col],left[choice]=left[choice],left[col];right[col],right[choice]=right[choice],right[col];iv=F.one/left[col][col];left[col]=[co*iv for co in left[col]];right[col]=[co*iv for co in right[col]]
  for row in range(n):
   if row==col:continue
   co=left[row][col]
   if co:left[row]=[a-co*b for a,b in zip(left[row],left[col])];right[row]=[a-co*b for a,b in zip(right[row],right[col])]
 result=Matrix(right,n,F);assert(M*result).equals(eye(n));unit(det.norm());return result
w=[F(co)for co in WW];M1=mat([w[64*i:64*(i+1)]for i in range(4)],64);inv(M1.extract(range(4),[42,11,10,40]));reps={1:[{j:F.one}for j in range(4)],2:[{6:F.one,9:F.one},{7:F.one,13:F.one},{0:F.one},{5:-F.one},{3:F.one,12:F.one},{10:F.one}],3:[{j:F.one}for j in [42,11,10,40]]};coords={1:eye(4)}
L2=mat([[rr.get(j,F.zero)for j in range(16)]for rr in reps[2]],16);M2=mat([w[16*i:16*(i+1)]for i in range(16)],16);coords[2]=M2*L2.transpose()*inv(L2*M2*L2.transpose());assert(coords[2]*(L2*M2)).equals(M2)
M3=mat([w[4*i:4*(i+1)]for i in range(64)],4);coords[3]=M3*inv(M3.extract([42,11,10,40],range(4)))
for j,co in enumerate(w):
 if co and allowed(co.a.real*co.a.real+co.a.imag*co.a.imag)and allowed(co.a.den):
  word4=j;break
else:raise AssertionError('No unit top coefficient')
unit(w[word4].norm());reps[4]=[{word4:F.one}];coords[4]=mat([[co/w[word4]]for co in w],1);print('PRESCRIBED_GLOBAL_APOLAR_BASES_PASS',word4,flush=True)
coordinate_data={'representatives':reps,'coordinates':{j:M.data for j,M in coords.items()}}
import itertools
# Complement to the six prescribed quadratic representatives; the ten projections form a relation basis.
free=[j for j in range(16)if j not in [6,7,0,5,3,10]];RR=eye(16);relations=[]
for j in free:
 rr=[(F.one if j==k else F.zero)-sum((coords[2].data[j][a]*L2.data[a][k]for a in range(6)),F.zero)for k in range(16)];relations.append(rr)
R2=mat(relations,16);assert(R2*coords[2]).is_zero()
def pivots(data,ncols):
 A=[row[:]for row in data];rank=0;out=[]
 for j in range(ncols):
  choice=next((i for i in range(rank,len(A))if A[i][j]),None)
  if choice is None:continue
  A[rank],A[choice]=A[choice],A[rank];iv=pow(A[rank][j],-1,prime);A[rank]=[co*iv%prime for co in A[rank]]
  for i in range(len(A)):
   if i==rank:continue
   co=A[i][j]
   if co:A[i]=[(a-co*b)%prime for a,b in zip(A[i],A[rank])]
  out.append(j);rank+=1
  if rank==len(A):break
 return out
def det_square(M):
 A=[row[:]for row in M.data];det=F.one
 for j in range(M.cols):
  choice=next((i for i in range(j,M.rows)if A[i][j]),None)
  if choice is None:return F.zero
  if choice!=j:A[j],A[choice]=A[choice],A[j];det=-det
  pp=A[j][j];det*=pp
  for i in range(j+1,M.rows):
   if not A[i][j]:continue
   cc=A[i][j]/pp
   A[i]=[a-cc*b for a,b in zip(A[i],A[j])]
 return det


witness_path=ROOT/'research_inputs/scalar_quarter_two_point_unbalanced_double_curve_regular_family_witness.json';quad_records=[]
for record in json.loads(witness_path.read_text())['quadratic_generation_minors']:
 n=record['degree'];rank=record['rank'];width=[1,4,6,4,1][n-1]*4;rows=[]
 for rep in reps[n-2]:
  for relation in R2.data:
   rr=[F.zero]*width
   for word,pc in rep.items():
    for i,j in itertools.product(range(4),repeat=2):
     co=pc*relation[4*i+j]
     if co:
      for k,x in enumerate(coords[n-1].data[4*word+i]):rr[4*k+j]+=co*x
   rows.append(rr)
 M=Matrix(rows,width,F);assert [M.rows,M.cols]==record['shape']
 if n<5:
  Q=mat([[sum((pc*coords[n].data[4*word+j][k]for word,pc in rep.items()),F.zero)for k in range([1,4,6,4,1][n])]for rep in reps[n-1]for j in range(4)], [1,4,6,4,1][n]);assert(M*Q).is_zero()
  prefix=mat([[coords[n-1].data[word//4][k]if j==word%4 else F.zero for k in range([1,4,6,4,1][n-1])for j in range(4)]for word in range(4**n)],width);assert(prefix*Q).equals(coords[n])
 overall=None
 for minor in record['minor_witnesses']:
  rr,cc=minor['rows'],minor['cols'];assert len(rr)==len(cc)==rank and len(set(rr))==len(set(cc))==rank
  dd=det_square(M.extract(rr,cc));assert dd and not dd.b;gg=dd.a;assert gg==K0(s.sympify(minor['minor'],locals={'z':z}));pp=gg.real*gg.real+gg.imag*gg.imag
  while pp.total_degree()>0:
   common=pp.gcd(gpoly)
   if common.total_degree()==0:break
   pp=pp//common
  pp=pp/pp.leading_coefficient();overall=pp if overall is None else overall.gcd(pp)
 assert overall and overall.total_degree()==0
 quad_records.append({'degree':n,'shape':[M.rows,M.cols],'rank':rank,'minor_count':len(record['minor_witnesses']),'stripped_minor_norm_gcd':'1'});print('UNIFORM_ORIGINAL_QUADRATIC_GENERATION_PASS',n,flush=True)
# The sole extra obstruction for this filtration is handled as a genuine nonregular fiber below.
gpoly*=K0(3*z*z-4).real
result=certify(list(WW),F,sample,prime,spaces,points,filtration,9,unit_callback=unit,unit_pivot_search=True,coordinate_data=coordinate_data);norms=result.pop('pivot_norms');result['verified_localized_norm_count']=len(norms)


from sympy.polys.matrices import DomainMatrix as DM
from exact_multivariate_hilbert import hilbert
zz=2*s.sqrt(3)/3;tt=zz-zz**3;KA=s.QQ.algebraic_field(s.I,s.sqrt(3));column=s.Matrix([co.subs(z,zz).expand()for co in rat.column]);CX=s.zeros(12)
for co,(j,k)in zip(column,PAIRS):CX[j,k]=co;CX[k,j]=-co
CC=DM.from_Matrix(CX).convert_to(KA);CSS=CC.extract(range(6),range(6));T=CC.extract(range(12),range(6))*CSS.inv();frameX=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(q)for q in [b*c,b*d,a*a,a*c-b*b,a*d,c*c+d*d+tt*a*b+a*c]],*[s.I*co for co in WEDGES])).convert_to(KA);RX=frameX*T;raw=RX.to_list();primal=[[(i,j,raw[4*i+j][k])for i,j in itertools.product(range(4),repeat=2)if raw[4*i+j][k]]for k in range(6)];HP,_=hilbert(primal,KA,4);assert HP==[1,4,10,20,37];print('EXCEPTION_Z_SQUARED_4_OVER_3_ORIGINAL_H4_37_PASS',flush=True)
# z=+-1 has t=0; the fixed-fiber theorem already proves every rank6candidate regular.
fixed_path=ROOT/'certificates/scalar_quarter_two_point_unbalanced_double_curve_zero_complete_certificate.json';fixed=json.loads(fixed_path.read_text());assert fixed['status']=='PASS' and fixed['dual_H']==[1,4,6,4,1,0]
report={'status':'PASS','scope':'ENTIRE explicit rationalfamily; regular exactly z!=0,3z²!=1,3z²!=4. At z²=1 use the alreadyproved full t0classification.',
 'quadratic_generation':quad_records,'quadratic_generation_witness':str(witness_path.relative_to(ROOT)),'quadratic_generation_witness_sha256':hashlib.sha256(witness_path.read_bytes()).hexdigest(),'uniform_apolar_Koszul_filtration':result,'filtration_localization':'z*(z²-1)*(3z²-1)*(3z²-4)','fixed_zero_curve_dependency':str(fixed_path.relative_to(ROOT)),'fixed_zero_curve_dependency_sha256':hashlib.sha256(fixed_path.read_bytes()).hexdigest(),'excluded_z_squared_4_over_3_original_H':HP,
 'regularity_argument':'Originalquadraticdual equalsfiniteapolarFrobeniusalgebra via exactoriginalgeneration ranks20/15/4,eachwithglobalminor-normgcd1.Prescribedglobalapolarbases plus allnineidealcolons withlocalizedunitnorms proveKoszul.Apolarperfectpairings andKoszuldualitygiveAS4/HS4.z²1fromcompletefixedfiber.z²4/3hasH4=37,not35,overallalgebraicembeddings.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Candidatecoverage/fullisomorphismsareseparatecertificates.','Otherglobalstrataandindependentauditsremainopen.']}
(ROOT/'certificates/scalar_quarter_two_point_unbalanced_double_curve_regular_family_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS WHOLE_RATIONAL_CURVE_AS4_EXACTLY_Z2_NOT_0_1OVER3_4OVER3',flush=True)
