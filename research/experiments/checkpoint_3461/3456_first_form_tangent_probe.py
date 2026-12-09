from pathlib import Path
import json,time,sys,itertools,functools,math,sympy as s
from flint import nmod_mat
sys.path.insert(0,'code')
from scalar_quarter_fixed_projection_kernel import Y,PAIRS,RIGHT
from verify_cy_three_commutators_reduction import tensor_quad
from verify_scalar_large_commutators import K as WEDGES
st=time.monotonic();p=1009;im=int(s.sqrt_mod(-1,p));r5=int(s.sqrt_mod(5,p));r7=int(s.sqrt_mod(7,p));iv=lambda n:pow(n,-1,p);k=im*r5%p;f=r7*(3+4*k)*iv(178)%p;gg=3*(-17+7*k)*iv(178)%p;v=[-6*f,(29+9*k)*iv(89),-12*f,(91-27*k)*iv(89),(-20+3*k)*iv(89),-2*f,-gg,f,gg,-2*f,-6*f,1];v=[x%p for x in v];x,y=s.symbols('x y',real=True);data=json.loads(Path('certificates/scalar_quarter_two_point_balanced_nondeg_uniform_kernels_certificate.json').read_text());rec=next(r for r in data['charts']if r['chart']=='v_zero');N=s.Matrix([[s.sympify(c,locals={'x':x,'y':y}).subs({x:0,y:0})for c in row]for row in rec['polynomial_kernel']])
def ev(z):
 re,ii=s.expand_complex(z).as_real_imag();re=s.Rational(re);ii=s.Rational(ii);return(int(re.p)*iv(int(re.q))+im*int(ii.p)*iv(int(ii.q)))%p
C=nmod_mat(12,12,p)
for row,(i,j)in enumerate(PAIRS):co=sum(ev(N[row,l])*v[l]for l in range(12))%p;C[i,j]=co;C[j,i]=-co
a,b,c,d=Y;frame=s.Matrix.hstack(*[tensor_quad(q)for q in [a*b,a*d,b*d-a*a,c*d,d*d-a*c,b*b+c*c]],*[s.I*q for q in WEDGES]);F=nmod_mat([[ev(c)for c in row]for row in frame.tolist()],p);W=F*C*F.transpose();wd=[int(W[i,j])for i in range(16)for j in range(16)];assert all((wd[RIGHT[i]]+im*wd[i])%p==0 for i in range(256));L=nmod_mat(256,66,p)
for col,(i,j)in enumerate(PAIRS):
 vals=[(int(F[r,i])*int(F[t,j])-int(F[r,j])*int(F[t,i]))%p for r in range(16)for t in range(16)]
 for row in range(256):L[row,col]=(vals[RIGHT[row]]+im*vals[row])%p
assert L.rank()==54
J=nmod_mat(272,69,p)
for i in range(256):
 for j in range(66):J[i,j]=L[i,j]
for col,quad in enumerate([a*a,a*c,b*c],66):
 FP=nmod_mat(16,12,p);dq=tensor_quad(quad)
 for i in range(16):FP[i,5]=ev(dq[i])
 WP=FP*C*F.transpose()+F*C*FP.transpose();values=[int(WP[i,j])for i in range(16)for j in range(16)]
 for i in range(256):J[i,col]=(values[RIGHT[i]]+im*values[i])%p
@functools.lru_cache(None)
def pf(indices):
 if not indices:return 1
 return sum(((-1 if j%2==0 else 1)*int(C[indices[0],indices[j]])*pf(indices[1:j]+indices[j+1:])for j in range(1,len(indices))))%p
assert pf(tuple(range(6)))
for row,tail in enumerate(itertools.combinations(range(6,12),2),256):
 ix=tuple(range(6))+tail;assert pf(ix)==0
 for col,(i,j)in enumerate(PAIRS):
  if i not in ix or j not in ix:continue
  u,w=ix.index(i),ix.index(j);J[row,col]=(-1 if(u+w+1)%2 else 1)*pf(tuple(n for n in ix if n not in [i,j]))
J[271,rec['compact_free_rows'][11]]=1;A=nmod_mat([[J[i,j]for j in range(66)]for i in range(272)],p);assert A.rank()==66;R,rank=J.rref();obstructions=[]
for i in range(rank):
 if all(not R[i,j]for j in range(66)):obstructions.append([int(R[i,j])for j in range(66,69)])
out={'status':'GF_FIRST_ORDER_DEFORMATION_PROBE_NOT_FLATNESS_OR_AS_PROOF','base_projection':'b²+c²','binary_AS_representative_mod_p':v,'prime':p,'single_Gaussian_embedding_full_cyclic_rank':L.rank(),'rank6_and_v11_normalized_C_derivative_rank':A.rank(),'full_three_parameter_derivative_rank':rank,'tangent_dimension_in_parameters':3-(rank-66),'linear_parameter_obstructions_in_x_y_t':obstructions,'limitations':['Finite-field tangent computation only.','First-order unobstructedness does not prove actual higher-order deformation or candidate-family existence.'],'seconds':time.monotonic()-st};Path('work/3456_first_form_tangent_probe.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2),flush=True)
