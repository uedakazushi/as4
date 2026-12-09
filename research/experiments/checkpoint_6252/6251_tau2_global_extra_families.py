from pathlib import Path
import json,time,sys,itertools,functools,math
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from exact_gaussian_rational_function import GaussianRationalFunctionField,GaussianFraction
from exact_number_field_polynomial import NumberFieldPolynomial
st=time.monotonic();s=json.load(open('work/6250_tau2_generic_plane_line_split.json'));source=json.load(open('work/6207_tau2_univariate_source.json'));K=GaussianRationalFunctionField(None);P0=fmpq_poly([]);P1=fmpq_poly([1]);nf=NumberFieldPolynomial(fmpq_poly([1,0,1]));gpzero=(P0,P0);gpone=(P1,P0)
def dec(v):return GaussianFraction(K,fmpq_poly(list(map(fmpq,v['n']))),P0,fmpq_poly(list(map(fmpq,v['d']))))
def encp(v):return[list(map(str,v[0].coeffs())),list(map(str,v[1].coeffs()))]
def coefflist(v):
 assert v.den.degree()==0;scale=v.den[0];a,b=v.real/scale,v.imag/scale;return nf.trim([fmpq_poly([a[j],b[j]])for j in range(max(a.degree(),b.degree())+1)])
def fromlist(v):
 return GaussianFraction(K,fmpq_poly([p[0]for p in v]),fmpq_poly([p[1]for p in v]),P1,False)
def pair(v):assert v.den.degree()==0;return(v.real/v.den[0],v.imag/v.den[0])
def add(a,b):return(a[0]+b[0],a[1]+b[1])
def mul(a,b):return(a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def scale(a,c):return(a[0]*c,a[1]*c)
def power(a,n):
 out=gpone
 for _ in range(n):out=mul(out,a)
 return out
def zero(a):return not a[0]and not a[1]
a,b,c=[fmpq_poly(list(map(fmpq,v)))for v in s['primitive_extra_line_quadric_ABC']];sq=fmpq_poly(list(map(fmpq,s['minus_discriminant_exact_square'])));assert sq*sq==-(b*b-4*a*c);embedding=[[dec(v)for v in row]for row in s['extra_line_original12_embedding']];Bfamilies=[]
for sign in [1,-1]:
 x=GaussianFraction(K,-b,sign*sq,P1,False);y=GaussianFraction(K,2*a,P0,P1,False);g=nf.gcd(coefflist(x),coefflist(y));xx,rx=nf.dm(coefflist(x),g);yy,ry=nf.dm(coefflist(y),g);assert not rx and not ry
 assert len(nf.gcd(xx,yy))==1;X,Y=fromlist(xx),fromlist(yy)
 xp,yp=pair(X),pair(Y);ev=add(add(scale(mul(xp,xp),a),scale(mul(xp,yp),b)),scale(mul(yp,yp),c));assert zero(ev),'GLOBAL_BINARY_FAMILY_NOT_ON_QUADRIC'
 Bfamilies.append((X,Y))
# Primitive homogeneous factors give every root in every closed fibre.
left,right=Bfamilies;LX,LY=map(pair,left);RX,RY=map(pair,right)
product=[mul(LY,RY),scale(add(mul(LY,RX),mul(LX,RY)),-1),mul(LX,RX)]
ratio=GaussianFraction(K,a,P0,P1)/GaussianFraction(K,product[0][0],product[0][1],P1);assert ratio.real.degree()<=0 and ratio.imag.degree()<=0 and ratio.den.degree()==0,'BINARY_FACTOR_SCALAR_NOT_CONSTANT'
for expected,value in zip([a,b,c],product):assert GaussianFraction(K,expected,P0,P1)==ratio*GaussianFraction(K,value[0],value[1],P1),'GLOBAL_HOMOGENEOUS_FACTORIZATION_FAILED'
ctx=fmpq_mpoly_ctx.get(tuple('z'+str(i)for i in range(12))+('k',));Cup=[fmpq_mpoly(t,ctx)for t in source['congruence_C_upper']];Q=[fmpq_mpoly(t,ctx)for t in source['quadrics']];reports=[]
def evpoly(p,Z):
 out=gpzero
 for ex,co in p.to_dict().items():
  term=(fmpq_poly([0]*int(ex[12])+[co]),P0)
  for z,e in zip(Z,ex[:12]):
   if e:term=mul(term,power(z,int(e)))
  out=add(out,term)
 return out
for sign,(X,Y)in zip([1,-1],Bfamilies):
 raw=[row[0]*X+row[1]*Y for row in embedding];D=P1
 for v in raw:D=D//D.gcd(v.den)*v.den
 lifted=[GaussianFraction(K,v.real*(D//v.den),v.imag*(D//v.den),P1,False)for v in raw];g=[]
 for v in lifted:
  cv=coefflist(v)
  if cv:g=nf.gcd(g,cv)
  if len(g)==1:break
 assert g;Znf=[]
 for v in lifted:
  q,r=nf.dm(coefflist(v),g);assert not r;Znf.append(q)
 assert len(functools.reduce(nf.gcd,Znf,[]))==1,'PROJECTIVE_FAMILY_HAS_BASE_POINT'
 Z=[pair(fromlist(v))for v in Znf];clear=math.lcm(*(int(co.denominator)for z in Z for p in z for co in p.coeffs()));Z=[scale(z,fmpq(clear))for z in Z];cont=math.gcd(*(abs(int(co))for z in Z for p in z for co in p.coeffs()));Z=[scale(z,fmpq(1,cont))for z in Z]
 assert all(zero(evpoly(q,Z))for q in Q),'ORIGINAL_Q_NOT_ZERO_ON_GLOBAL_EXTRA_FAMILY'
 C=[[gpzero]*12 for _ in range(12)]
 for p,(i,j)in zip(Cup,itertools.combinations(range(12),2)):C[i][j]=evpoly(p,Z);C[j][i]=scale(C[i][j],-1)
 @functools.cache
 def pf(ix):
  if not ix:return gpone
  out=gpzero
  for j in range(1,len(ix)):out=add(out,scale(mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:])),(-1 if j%2==0 else 1)))
  return out
 assert all(zero(pf(ix))for ix in itertools.combinations(range(12),8)),'ORIGINAL_PF_NOT_ZERO_ON_GLOBAL_EXTRA_FAMILY'
 PP=pf(tuple(range(6)));assert not zero(PP)
 reports.append({'branch_sign':sign,'binary_line_coordinates':[encp(pair(X)),encp(pair(Y))],'all_original12_top_coordinates_gaussian_polynomials':list(map(encp,Z)),'original_selected_P_polynomial':encp(PP),'max_original_top_k_degree':max(p.degree()for z in Z for p in z),'all_original15Q_and_all495Pf_identically_zero':True,'top12_gaussian_polynomial_gcd_one_no_projective_base_points':True,'raw_embedding_common_denominator':list(map(str,D.coeffs())),'removed_top_common_gaussian_factor':nf.enc(g)})
 print('PASS_GLOBAL_GAUSSIAN_EXTRA_CANDIDATE_FAMILY',sign,'maxZdegree',reports[-1]['max_original_top_k_degree'],'Pdegree',max(p.degree()for p in PP),'seconds',time.monotonic()-st,flush=True)
out={'status':'PASS_TWO_GLOBAL_TAU2_EXTRA_PROJECTIVE_FAMILIES_ORIGINAL_Q15_AND_ALL495PF_ZERO_ALL_K_UNIT','coefficient_field':'QQ(i)[k],i²=-1','global_binary_homogeneous_factorization_constant':[list(map(str,ratio.real.coeffs())),list(map(str,ratio.imag.coeffs())),list(map(str,ratio.den.coeffs()))],'primitive_binary_pairs_cover_all_quadric_fibres':True,'families':reports,'scope':'Two globalprojectivepolynomialtopfamilies haveNOcommonbasepoint inanyκfibre; alloriginalQ/Pfzeroidentically, originalPnonzeropolynomialso rank6wherePunit. BinaryfactoridentitycoversALLlineroots inclinfinity/doublepoints. On6250explicitunitbase, everyoriginalcandidate outsideparentplane belongsonefamily. Growth/ASabsenceofentirefamiliesstillpending; otheroriginalcandidatesatsourceD/Kexceptionsunclassified.','seconds':time.monotonic()-st}
Path('work/6251_tau2_global_extra_families.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],flush=True)
