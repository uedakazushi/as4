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
line=next(p for p in es if p.get((1,0))and all(sum(m)<=1 for m in p));ell0=-line.get((0,0),K.zero)/line[(1,0)];ell1=-line.get((0,1),K.zero)/line[(1,0)];quad=next(p for p in es if p.get((0,2))and all(sum(m)<=2 for m in p)and not p.get((2,0))and not p.get((1,1)));lead=quad[(0,2)];bq=(quad.get((0,1),K.zero)+quad.get((1,0),K.zero)*ell1)/lead;cq=(quad.get((0,0),K.zero)+quad.get((1,0),K.zero)*ell0)/lead
report={'status':'PASS_GENERIC_ORIGINAL_NIL_PLANE_AND_POINT_QUADRATIC','scope':'Actual generic plane/point construction only; fourcycle/finiteKoszulflag/closedAS/candidatecover notyetproved','rho':str(s.factor(rho.as_expr())),'ell0':str(s.factor(ell0.as_expr())),'ell1':str(s.factor(ell1.as_expr())),'b':str(s.factor(bq.as_expr())),'c':str(s.factor(cq.as_expr())),'discriminant':str(s.factor((bq*bq-4*cq).as_expr())),'original_plane_minor_rank':rank,'primitive_column_scales':list(map(str,scales)),'seconds':time.monotonic()-start};Path('work/2523_form_III_generic_point_quadratic.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS_FORM_III_GENERIC_ORIGINAL_POINT_QUADRATIC',report,flush=True)
