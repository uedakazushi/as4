"""An explicit generic AS4 binary family, with full isomorphisms inside this family."""
import sys,json,itertools,time,hashlib
from pathlib import Path
from functools import lru_cache
sys.path.insert(0,'code')
import sympy as s
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from scalar_quarter_fixed_projection_kernel import PAIRS
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_two_point_balanced_nondeg_binary_generic_family';input_path=ROOT/'research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_family.json';data=json.loads(input_path.read_text())
start=time.monotonic();t=s.Symbol('t',real=True);T=s.Symbol('T');TT=t*t;AA=TT*TT-25*TT+36;BB=TT*TT-23*TT+40;Delta=(TT-4)*(4*TT-7)
B=GaussianMultivariateFunctionField(t);H=NativeQuadraticFunctionField(B,B(Delta));muH=(-H(B(t*BB))+6*H.generator)/(4*H(B(AA)));S=H(B((TT-4)*(TT*TT-8*TT+10)/(2*AA)))+H(B(2*t*(TT-4)*(TT-8)/AA))*muH;F=NativeQuadraticFunctionField(H,S);mu=NativeQuadraticFraction(F,muH,H.zero);r=F.generator;basis=[F.one,mu,r,mu*r];odd={'v0','v7','v5Z','v10Z'}
old=data['old_coefficients'];new=data['natural_coefficients']
def function(label,coeff):
 assert all(co is not None for co in coeff),label
 parity=[1,0,1,0]if label in odd else[0,1,0,1];out=F.zero
 for co,power,bb in zip(coeff,parity,basis):out+=F(B(s.sympify(co,locals={'T':T}).subs(T,TT)*t**power))*bb
 return out
f=function('Z3',new['Z3scaled']);assert f and f.norm().norm();print('TOWER_FIELD_DEFINED','SECONDS',time.monotonic()-start,flush=True)
class CubicAlgebra:
 def __init__(self,base,cube):
  self.base=base;self.cube=cube;self.zero=Cubic(self,(base.zero,)*3);self.one=Cubic(self,(base.one,base.zero,base.zero));self.generator=Cubic(self,(base.zero,base.one,base.zero))
 def __call__(self,value):
  if isinstance(value,Cubic):assert value.K is self;return value
  return Cubic(self,(self.base(value),self.base.zero,self.base.zero))
class Cubic:
 __slots__=('K','co')
 def __init__(self,K,co):self.K,self.co=K,tuple(co)
 def __bool__(self):return any(self.co)
 def __eq__(self,other):other=self.K(other);return self.co==other.co
 def __neg__(self):return Cubic(self.K,[-a for a in self.co])
 def __add__(self,other):other=self.K(other);return Cubic(self.K,[a+b for a,b in zip(self.co,other.co)])
 __radd__=__add__
 def __sub__(self,other):return self+-self.K(other)
 def __rsub__(self,other):return self.K(other)+-self
 def __mul__(self,other):
  other=self.K(other);out=[self.K.base.zero]*5
  for i,a in enumerate(self.co):
   if not a:continue
   for j,b in enumerate(other.co):
    if b:out[i+j]+=a*b
  for j in [4,3]:
   if out[j]:out[j-3]+=self.K.cube*out[j]
  return Cubic(self.K,out[:3])
 __rmul__=__mul__
 def __pow__(self,n):
  assert n>=0;out=self.K.one;base=self
  while n:
   if n%2:out=out*base
   n//=2
   if n:base=base*base
  return out
K=CubicAlgebra(F,f);Z=K.generator;assert Z**3==K(f);lambdaF=-F(B(TT-6))*(mu+F(B(t/4)))
u=[K.zero]*12
for j in [0,4,7]:u[j]=(Z**2)*K(function('v'+str(j),old['v'+str(j)]))
for j in [3,5,6,10]:u[j]=K(function('v'+str(j)+'Z',new['v'+str(j)+'Z']))
u[1]=Z*K((F.one-r)/4);u[2]=Z*K(lambdaF);u[8]=Z*K((3*r+F.one)/8);u[9]=Z*K(mu);u[11]=Z**2
rec=data['kernel_record'];N=[[s.sympify(co,locals={'t':t})for co in row]for row in rec['kernel']];C=[[K.zero]*12 for j in range(12)]
for row,(i,j)in zip(N,PAIRS):
 co=sum((u[col]*K(B(q))for col,q in enumerate(row)if q),K.zero);C[i][j]=co;C[j][i]=-co
print('ORIGINAL_PARAMETER_C_BUILT','SECONDS',time.monotonic()-start,flush=True)
@lru_cache(None)
def pf(ix):
 if not ix:return K.one
 if len(ix)==2:return C[ix[0]][ix[1]]
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),K.zero)
P=pf(tuple(range(6)));assert not P.co[1]and not P.co[2]and P.co[0];normP=P.co[0].norm().norm();assert normP;print('SS_PFAFFIAN_GENERIC_UNIT','SECONDS',time.monotonic()-start,flush=True)
verified=0
for j,k in itertools.combinations(range(6,12),2):
 value=pf(tuple(range(6))+(j,k));assert not value,('Nonzero original Pfaffian',j,k);verified+=1;print('ORIGINAL_GENERIC_BORDER_PFAFFIAN_PASS',j,k,'SECONDS',time.monotonic()-start,flush=True)

from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
from sympy.polys.matrices import DomainMatrix as DM
KK=s.QQ.algebraic_field(s.I,s.sqrt(5),s.sqrt(7));k0=s.I*s.sqrt(5);f0=s.sqrt(7)*(3+4*k0)/178;g0=3*(-17+7*k0)/178;v0=s.Matrix([-6*f0,(29+9*k0)/89,-12*f0,(91-27*k0)/89,(-20+3*k0)/89,-2*f0,-g0,f0,g0,-2*f0,-6*f0,1]);v0K=DM.from_Matrix(v0).convert_to(KK).to_list();d0=3*v0K[1][0]+2*v0K[8][0];z0=KK.one/d0;eta0=KK.from_sympy(-2*s.sqrt(7));r0=KK.from_sympy(s.I*s.sqrt(5)/3)
def mapB(co):
 def val(poly):return sum((KK.convert(s.Rational(int(c.numerator),int(c.denominator)))for mon,c in poly.to_dict().items()if not mon[0]),KK.zero)
 return(val(co.real)+KK.from_sympy(s.I)*val(co.imag))/val(co.den)
def mapH(co):return mapB(co.a)+eta0*mapB(co.b)
def mapF(co):return mapH(co.a)+r0*mapH(co.b)
def mapK(co):return sum((mapF(c)*z0**j for j,c in enumerate(co.co)),KK.zero)
assert z0**3==mapF(f);assert r0*r0==mapH(S);assert eta0*eta0==KK.convert(28)
for j in range(12):assert mapK(u[j])==v0K[j][0]*z0*z0,j
assert mapK(P);print('EXACT_SPECIALIZATION_ALL_12_COORDINATES_TO_PROVED_QZERO_AS_SEED_PASS',flush=True)
# Fresh original parameter cyclic constraints; no parameter is inverted in the kernel.
a,b,c,d=Y;quadrics=[a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c+t*b*c];kernel=reconstruct_unit_kernel(quadrics,(t,),());target=s.Matrix(N);assert kernel['uniform_constraint_rank']==54 and kernel['kernel'].cols==12;assert(kernel['kernel']*target[kernel['free_rows'],:]-target).applyfunc(s.expand)==s.zeros(66,12);print('FRESH_ALL_PARAMETER_ORIGINAL_CYCLIC_KERNEL_PASS',flush=True)
frame=s.Matrix.hstack(*[tensor_quad(q)for q in quadrics],*[s.I*q for q in WEDGES]);sparse=[[(j,K(B(co)))for j,co in enumerate(row)if co]for row in frame.tolist()];wordweights=[0,-1,2,1];descended=[];startdesc=time.monotonic()
for row in range(16):
 for col in range(16):
  ww=sum((aa*C[i][j]*bb for i,aa in sparse[row]for j,bb in sparse[col]),K.zero);ii,jj=divmod(row,4);kk,ll=divmod(col,4);weight=sum(wordweights[q]for q in [ii,jj,kk,ll]);out=F.zero
  for e,co in enumerate(ww.co):
   if not co:continue
   power=e+1-weight;assert power%3==0,(row,col,e,weight);out+=co*f**(power//3)
  descended.append(out)
assert len(descended)==256 and any(descended)
for j in range(256):assert not(descended[RIGHT[j]]+F(B(s.I))*descended[j]),j
print('EXACT_CUBIC_EXTENSION_REMOVED_BY_DIAGONAL_GL_PASS','SECONDS',time.monotonic()-startdesc,flush=True)
# Every tower radicand and SS norm is a unit at t=0, so the finite cover is etale there.
for value in [B(Delta),S.norm(),f.norm().norm(),normP]:assert mapB(value)

Hmatrix=s.zeros(12)
for col,row,sign in [(0,3,1),(1,1,1),(2,4,-1),(3,0,1),(4,2,-1),(5,5,1),(6,11,-1),(7,10,-1),(8,8,-1),(9,9,-1),(10,7,-1),(11,6,-1)]:Hmatrix[row,col]=sign
assert s.kronecker_product(s.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]]),s.Matrix([[0,0,0,1],[0,0,1,0],[0,1,0,0],[1,0,0,0]]))*frame==frame*Hmatrix
indices={pair:j for j,pair in enumerate(PAIRS)};rowmap=[next((j,Hmatrix[i,j])for j in range(12)if Hmatrix[i,j])for i in range(12)];rows=[]
for i,j in PAIRS:
 ii,sg1=rowmap[i];jj,sg2=rowmap[j];sg=sg1*sg2
 if ii>jj:ii,jj=jj,ii;sg=-sg
 rows.append(sg*target[indices[(ii,jj)],:])
JN=s.Matrix.vstack(*rows);free=rec['free'];assert all(not co.free_symbols for co in target[free,:]);MM=(target[free,:].inv()*JN[free,:]).applyfunc(s.expand);assert(target*MM-JN).applyfunc(s.expand)==s.zeros(66,12);assert(MM*MM-s.eye(12)).applyfunc(s.expand)==s.zeros(12);M=MM.tolist();Zinv=(Z**2)*K(F.one/f);assert Z*Zinv==K.one;v=[co*Zinv for co in u];assert 3*v[1]+2*v[8]==K.one
jv=[-sum((v[j]*K(B(co))for j,co in enumerate(row)if co),K.zero)for row in M];assert 3*jv[1]+2*jv[8]==K.one;assert jv[9]==K(mu);assert -jv[1]+2*jv[8]==K(-r)
gc=-sum((u[j]*K(B(co))for j,co in enumerate(M[11])if co),K.zero);assert not gc.co[1]and not gc.co[2];g=gc.co[0];assert g**3==f*f.conjugate();Zp=K(g)*Zinv;assert Zp**3==K(f.conjugate());Zpinv=Z*K(F.one/g);assert Zp*Zpinv==K.one
vv=[K.zero]*12
for j in [0,4,7]:vv[j]=Zp*K(function('v'+str(j),old['v'+str(j)]).conjugate())
for j in [3,5,6,10]:vv[j]=Zpinv*K(function('v'+str(j)+'Z',new['v'+str(j)+'Z']).conjugate())
vv[1]=K((F.one+r)/4);vv[2]=K(lambdaF);vv[8]=K((F.one-3*r)/8);vv[9]=K(mu);vv[11]=Zp
for j in range(12):assert vv[j]==jv[j],j
print('ORIGINAL_FULL_J_COVARIANCE_OF_CONSTRUCTED_GENERIC_FAMILY_PASS',flush=True)
fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[0,5,2,1,3,4,1,0,5,2,4,3]
for row,(i,j)in enumerate(PAIRS):
 for col,expr in enumerate(N[row]):
  for (e,),co in s.Poly(expr,t,domain=s.QQ).terms():
   if co:assert(vc[col]+3*e-fw[i]-fw[j])%6==0,(row,col,e)
print('ALL_PARAMETER_FULL_MU6_FRAME_COVARIANCE_AND_T_FLIP_PASS',flush=True)

# Norm identities give an explicit finite etale rank-six open containing t=0.
Q=t*t;A=Q*Q-25*Q+36;Lpoly=Q*Q-8*Q+25;Kpoly=625*Q*Q-3074*Q+7921
expectedP=3**8*(Q-4)**10*(Q-1)**8*Lpoly*Kpoly**3/(s.Integer(2)**36*A**12);expectedf=(Q-4)**6*Kpoly**3/(s.Integer(2)**24*A**6);expectedS=(Q-4)**2*Lpoly/A**2
assert normP==B(expectedP)and f.norm().norm()==B(expectedf)and S.norm()==B(expectedS)
assert s.discriminant((s.Symbol('eta'))**2-(Q-4)*(4*Q-7),s.Symbol('eta'))!=0
fixed_path=ROOT/'certificates/scalar_quarter_two_point_balanced_nondeg_binary_zero_complete_certificate.json';fixed=json.loads(fixed_path.read_text());assert fixed['status']=='PASS'and fixed['filtration']['verified_nonzero_base_field_norm_count']==197 and fixed['original_dual_H']==[1,4,6,4,1,0]
report={'status':'PASS','scope':'CONSTRUCTED GENERIC AS4 FAMILY ONLY. At leasttwoAS4isomorphismclassespergenericfixedbinaryprojection;ambientcandidatecompletenessandspecialfiberregularityOPEN.',
'original_cyclic_constraint_rank':54,'original_kernel_dimension':12,'original_border_pfaffians':verified,'input':str(input_path.relative_to(ROOT)),'input_sha256':hashlib.sha256(input_path.read_bytes()).hexdigest(),
'base':'QQ(i)(t);T=t²,A=T²-25T+36,Delta=(T-4)(4T-7)','tower':'eta²=Delta,mu=(-t*(T²-23T+40)+6eta)/(4A),r²=(T-4)*(T²-8T+10+4t*(T-8)mu)/(2A),Z³=f; finiteetalealgebra,irreducibilityofcubicNOTassumed.',
'coordinate_scale':'u=Z*v;D(u)=3u1+2u8=Z;originalC=N(t)u;noZdivisioninPfaffiancheck','normP':str(s.factor(B.to_sympy(normP))),'normf':str(s.factor(B.to_sympy(f.norm().norm()))),'normS':str(s.factor(B.to_sympy(S.norm()))),
'finite_etale_base_open':'Invert A*(T-4)*(4T-7)*(T-1)*(T²-8T+25)*(625T²-3074T+7921); contains t=0. Explicitrank6familyonthisopen,ASassertionGENERICPOINTONLY.',
'original_specialization_all12_seed_coordinates':True,'all12_zero_fiber_AS_dependency':str(fixed_path.relative_to(ROOT)),'fixed_AS_dependency_sha256':hashlib.sha256(fixed_path.read_bytes()).hexdigest(),
'generic_Koszul_proof':'Finiteetale12coveroverconnectedbaseopencontaining0,soeverygenericcomponentmeetst0. All12t0pointsareoriginalrank6candidatesofthecompletelyprovedASQbb+ccfiber. FiniteMacaulayminorsandoriginalWgivethefiniteflatFrobeniusE14641/zero5onneighborhoodsofthezerofiber. Eachfiniteinternal-degreebarcomplexhasoffdiagonalhomology0atspecialASpoint;semicontinuitygivesgenericToroffdiagonal0forALLdegrees. HencegenericE/A Koszul,andfiniteFrobeniusdualitygivesAS4HS4. DoesNOTassertasingleopenofKoszulnessfrominfinitelymanyopens.',
'cubic_descent':'All256coefficientsofWtilde=Z*G(1/Z)^tensor4*WscaledlieinQQ(i)(t,eta,r);originalscalarcyclicidentitiesfreshlyrechecked.',
'constructed_family_full_isomorphisms':'Withinconstructedgenericfamily,allr/ZchoicesareonefreeS3orbitforeachmu;twoindependentmuvaluesaretwodistinctfullgradedisomorphismclassesatfixedgenerict. Acrossbinaryprojections,only(t,eta)->(-t,-eta),sofullgenericinvariants(T,Y=t*eta),Y²=T*(T-4)*(4T-7). AllgradedAutGm. NongradedisomorphismexistenceviaBell-Zhang;notallungradedautomorphismsgraded.',
'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['NoexhaustivenessofallgenericAScandidatesontheseprojections.','NoASclaimforallclosedparametersoftheexplicitrank6open;finiteexceptions/Koszuluniformityremainopen.','Generalx/yQ,otherglobalstrataandindependentauditsremainopen.']}
if globals().get('AS4_WRITE_CERTIFICATE',True):
 (ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n')
print('PASS CONSTRUCTED_GENERIC_BINARY_AS4_FAMILY_ELLIPTIC_ISOMORPHISMS_FULL_GRADED_AUT',flush=True)
