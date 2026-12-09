"""Original rational formIII family: exact PBW-order search, no ambient-necessity claim."""
import sys,json,itertools,time
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from sympy.polys.matrices import DomainMatrix as DM
from scalar_quarter_fixed_projection_kernel import PAIRS,Y,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
start=time.monotonic();q=s.Symbol('q',real=True);x,y,u,w=s.symbols('x y u w',real=True);params=[x,y,u,w];d=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in d['charts']if r['chart']=='v_one');N=s.Matrix([[s.sympify(c,locals={str(p):p for p in params}).subs({x:1,y:q,u:0,w:0})for c in row]for row in rec['polynomial_kernel']]);v=s.Matrix([(3*q*q+1)/(2*q*q),(-q*q-2*q+1)/(2*q),-1,1/q,(-3*q*q+2*q-1)/(4*q),2-q,(q*q+1)**2/(4*q),(-q*q+2*q+1)/2,(-3*q*q+2*q-1)/(2*q),(q*q+1)/2,1,0]);C=s.zeros(12)
for co,(i,j)in zip(N*v,PAIRS):C[i,j]=s.cancel(co);C[j,i]=-C[i,j]
K=s.QQ_I.frac_field(q);CC=DM.from_Matrix(C).convert_to(K);A=CC.extract(range(6),range(6));TG=CC.extract(range(12),range(6))*A.inv();assert(CC-TG*A*TG.transpose()).is_zero_matrix
a,b,c,dd=Y;frame=DM.from_Matrix(s.Matrix.hstack(*[tensor_quad(z)for z in [a*b,a*dd,b*dd-a*a,c*dd,dd*dd-a*c,b*c+a*a+q*a*c]],*[s.I*z for z in WEDGES])).convert_to(K);relations=frame*TG;WW=frame*CC*frame.transpose();W=[co for row in WW.to_list()for co in row];ii=K.convert(s.I);assert all(W[RIGHT[j]]+ii*W[j]==K.zero for j in range(256));cases=[]

# Primitive original relation columns; this is only a generic point construction.
raw=relations.to_list();scales=[]
for j in range(6):
 denominators=[s.Poly(s.fraction(s.cancel(raw[i][j].as_expr()))[1],q,domain=s.QQ_I)for i in range(16)]
 den=s.lcm_list([p.as_expr()for p in denominators]);nums=[s.cancel(raw[i][j].as_expr()*den)for i in range(16)];common=s.gcd_list(nums);scale=s.cancel(den/common);scales.append(scale)
 for i in range(16):raw[i][j]*=K.from_sympy(scale)
R=DM(raw,(16,6),K)
u=[K.zero,K.one,K.zero,K.zero];vnil=[K.zero,K.zero,K.one,K.zero]
AA=DM([[sum((raw[4*i+j][k]*u[j]for j in range(4)),K.zero)for k in range(6)]for i in range(4)],(4,6),K);BB=DM([[sum((raw[4*i+j][k]*vnil[i]for i in range(4)),K.zero)for k in range(6)]for j in range(4)],(4,6),K);assert AA.rank()==3;null=AA.nullspace();residual=BB*null.transpose();assert residual.rank()==1;res=residual.to_list();assert all(not c for row in res[1:3]for c in row);j=next(j for j,c in enumerate(res[3])if c);rho=-res[0][j]/res[3][j];assert all(not(a+rho*b)for a,b in zip(res[0],res[3]));print('GENERIC_FORM_III_NIL_COLON_PLANE_RHO',s.factor(rho.as_expr()),'SECONDS',time.monotonic()-start,flush=True)
from sympy.polys.rings import ring
PP,X,Yp=ring('X,Y',K);point=[PP.one,X,Yp,PP.ground_new(rho)];MM=[[sum((point[k]*raw[4*i+k][j]for k in range(4)),PP.zero)for j in range(6)]for i in range(4)];wedge={():PP.one}
for i in range(4):
 out={}
 for cc in itertools.combinations(range(6),i+1):
  ans=PP.zero
  for k,j in enumerate(cc):ans+=(-1 if(i+k)%2 else 1)*wedge.get(cc[:k]+cc[k+1:],PP.zero)*MM[i][j]
  if ans:out[cc]=ans
 wedge=out;print('FORM_III_ORIGINAL_PLANE_EXTERIOR_READY',i+1,len(wedge),'SECONDS',time.monotonic()-start,flush=True)
polys=list(wedge.values());mons=sorted({m for pp in polys for m in pp},key=lambda m:(-sum(m),-m[0],-m[1]));rows=DM([[pp.get(m,K.zero)for m in mons]for pp in polys],(len(polys),len(mons)),K);EE,piv=rows.rref();rank=len(piv);print('FORM_III_EXACT_PLANE_MINOR_ROWSPACE_RANK',rank,'SECONDS',time.monotonic()-start,flush=True);es=[{m:c for m,c in zip(mons,row)if c}for row in EE.to_list()[:rank]]

line=next(p for p in es if p.get((1,0))and all(sum(m)<=1 for m in p));ell0=-line.get((0,0),K.zero)/line[(1,0)];ell1=-line.get((0,1),K.zero)/line[(1,0)];print("FORM_III_POINT_LINE",s.factor(ell0.as_expr()),s.factor(ell1.as_expr()),flush=True)
# Choose the free coordinate Y=0 on the exact point line.
psi0=[K.one,ell0+ell1,K.one,rho]
for pp in polys:assert not sum((co*(ell0+ell1)**m[0]for m,co in pp.items()),K.zero)
def nextpoint(point):
 matrix=DM([[sum((raw[4*i+j][k]*point[j]for j in range(4)),K.zero)for k in range(6)]for i in range(4)],(4,6),K);assert matrix.rank()==3;nn=matrix.transpose().nullspace().to_list();assert len(nn)==1;row=nn[0];pivot=next(c for c in row if c);return[c/pivot for c in row]
cycle=[psi0]
for j in range(4):
 cycle.append(nextpoint(cycle[-1]));print("ORIGINAL_FORM_III_NEXT_POINT",j,list(map(str,cycle[-1])),flush=True)
assert cycle[4]==psi0;cycle=cycle[:4];print('FORM_III_ACTUAL_RATIONAL_FOUR_CYCLE',[[str(s.factor(c.as_expr()))for c in row]for row in cycle],flush=True)
import gzip
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField,NativeQuadraticFraction
from apolar_native_quadratic_filtration import certify
base=GaussianMultivariateFunctionField(q);F=NativeQuadraticFunctionField(base,base.one)
def lift(c):return NativeQuadraticFraction(F,base.from_fraction_field(K,c),base.zero)
points=[[F.zero,F.one,F.zero,F.zero],[F.zero,F.zero,F.one,F.zero]]+[[lift(c)for c in row]for row in cycle];wd=[lift(c)for c in W];pd=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_binary_generic_koszul_open.json.gz').read_bytes()));subsets={int(j):ids for j,ids in pd['ideal_point_subsets'].items()};spaces={j:[points[k]for k in ids]for j,ids in subsets.items()};table={int(j):tuple(row)for j,row in pd['filtration'].items()};prime=1000000009;im=int(s.sqrt_mod(-1,prime,all_roots=True)[0])
def sampleB(c):
 def eval(poly):return sum(int(co.numerator)*pow(int(co.denominator),-1,prime)*pow(2,int(m[0]),prime)for m,co in poly.to_dict().items())%prime
 den=eval(c.den);assert den;return(eval(c.real)+im*eval(c.imag))*pow(den,-1,prime)%prime
def sample(c):assert not c.b;return sampleB(c.a)
def unit(nn):assert nn
fil=certify(wd,F,sample,prime,spaces,points,table,int(pd['full']),unit_callback=unit);norms=fil.pop('pivot_norms');assert len(norms)==197
report={'status':'PASS_GENERIC_FORM_III_RATIONAL_FAMILY_FINITE_KOSZUL_FLAG','scope':'Constructed actual rational formIII AS4 family at generic lambda, with finite11idealKoszulflag. Ambient fullcandidatecover and allclosedlambdaASclassification remain open.','parameter':'lambda=q','rho':str(s.factor(rho.as_expr())),'ell0':str(s.factor(ell0.as_expr())),'ell1':str(s.factor(ell1.as_expr())),'points':[[str(s.factor(c.as_expr()))for c in row]for row in cycle],'filtration':fil,'original_norms':[str(s.factor(base.to_sympy(c)))for c in norms],'primitive_column_scales':list(map(str,scales)),'seconds':time.monotonic()-start};Path('work/2524_form_III_generic_finite_flag.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS_GENERIC_FORM_III_ACTUAL_FINITE_KOSZUL_FLAG',time.monotonic()-start,flush=True)
