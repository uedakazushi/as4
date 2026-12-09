"""Fresh actual-M replay and comparison to inherited full seven source.

The inverse of the seven coordinate change is a candidate until its poles
are audited. All original y-even and y-odd coefficients are retained.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/first_I_diagonal_quadratic_parent_r_s_source.json'));K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;ii=K('I');P0=(z,z);P1=(o,z)
 def dec(c):
  p=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,p(c['real']),p(c['imag']),p(c['den'])))
 def elem(p):return K(GaussianMultivariateFraction(K.native,p,K.native.polynomial_zero,K.native.polynomial_one))
 def add(p,q):return(p[0]+q[0],p[1]+q[1])
 def mul(p,q):return(p[0]*q[0]+s*p[1]*q[1],p[0]*q[1]+p[1]*q[0])
 def scale(p,c):return(p[0]*c,p[1]*c)
 def inv(p):
  d=p[0]*p[0]-s*p[1]*p[1];assert d;return(p[0]/d,-p[1]/d)
 def div(p,q):return mul(p,inv(q))
 fixed=archive('research_inputs/first_I_diagonal_general_quadratic_parent_rs_polynomial_seven_basis.json.gz');B=[[dec(c)for c in row]for row in fixed['actual_polynomial_basis_B']];M=[[dec(c)for c in row]for row in src['actual_parent_matrix_M']]
 assert all(not sum((M[i][j]*B[j][h]for j in range(12)),z)for i,h in itertools.product(range(12),range(7)))
 oldB=[[[dec(c)for c in pair]for pair in row]for row in src['actual_inherited_full_seven_B_even_y_odd']];oldR=[[[dec(c)for c in pair]for pair in row]for row in src['actual_inherited_full_seven_leftinverse_even_y_odd']]
 U=[[P0 for _ in range(7)]for _ in range(7)]
 for i,h in itertools.product(range(7),repeat=2):
  for j in range(12):
   if B[j][h]and any(oldR[i][j]):U[i][h]=add(U[i][h],scale(oldR[i][j],B[j][h]))
 for i,h in itertools.product(range(12),range(7)):
  value=P0
  for j in range(7):
   if any(oldB[i][j])and any(U[j][h]):value=add(value,mul(oldB[i][j],U[j][h]))
  assert value==(B[i][h],z)
 print('RS_POLYNOMIAL_KERNEL_ALL84_ACTUAL_ZERO_AND84_INHERITED_COMPARISON',time.monotonic()-st,K.multiplications,flush=True)
 aa=[row+[(K(int(i==j)),z)for j in range(7)]for i,row in enumerate(U)];order=list(range(7));det=P1
 score=lambda p:(sum(len(c.real.to_dict())+len(c.den.to_dict())for c in p),max(d for c in p for d in c.real.degrees()+c.den.degrees()))
 for k in range(7):
  _,i,j=min((score(aa[i][j]),i,j)for i in range(k,7)for j in range(k,7)if any(aa[i][j]))
  if i!=k:aa[k],aa[i]=aa[i],aa[k];det=scale(det,-o)
  if j!=k:
   for row in aa:row[k],row[j]=row[j],row[k]
   order[k],order[j]=order[j],order[k];det=scale(det,-o)
  c=aa[k][k];det=mul(det,c);aa[k]=[div(v,c)for v in aa[k]]
  for i in range(7):
   if i!=k and any(aa[i][k]):c=aa[i][k];aa[i]=[add(v,scale(mul(c,w),-o))for v,w in zip(aa[i],aa[k])]
  print('RS_POLYNOMIAL_KERNEL_COORDINATE_INVERSE',k,time.monotonic()-st,K.multiplications,flush=True)
 Ui=[[P0 for _ in range(7)]for _ in range(7)]
 for i,j in enumerate(order):Ui[j]=aa[i][7:]
 R=[[P0 for _ in range(12)]for _ in range(7)]
 for i,j in itertools.product(range(7),range(12)):
  for h in range(7):
   if any(Ui[i][h])and any(oldR[h][j]):R[i][j]=add(R[i][j],mul(Ui[i][h],oldR[h][j]))
 # Average gives a real-base leftinverse with no change on the real kernel.
 RR=[[c[0]for c in row]for row in R]
 assert all(sum((RR[i][j]*B[j][h]for j in range(12)),z)==int(i==h)for i,h in itertools.product(range(7),repeat=2))
 factor=lambda p:[(str(f/f.leading_coefficient()),int(e))for f,e in p.factor()[1]]
 norm=mul(det,(det[0],-det[1]));assert not norm[1];norm2=norm[0]*norm[0].conjugate();assert not norm2.imag;detf=[factor(norm2.real),factor(norm2.den)]
 D=K.context.constant(1)
 for row in B+RR:
  for c in row:D=D*(c.den//D.gcd(c.den))
 poles=factor(D);units={'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 1','r^2*s + 3'};allunit={f for f,e in poles+detf[0]+detf[1]}<=units
 out={'status':'EXACT_RS_POLYNOMIAL_SEVEN_SOURCE_AND_INHERITED_UNIT_COMPARISON'if allunit else'EXACT_RS_SEVEN_SOURCE_WITH_EXPLICIT_REMAINING_POLES','parameters':['r','s'],'actual_basis_B':[[encode(c)for c in row]for row in B],'actual_leftinverse_R':[[encode(c)for c in row]for row in RR],'all84_actual_M_kernel_coefficients_exact_zero':True,'all84_inherited_source_comparison_even_odd_exact':True,'all49_actual_leftinverse_coefficients_exact_identity':True,'actual_coordinate_change_det_even_y_odd':list(map(encode,det)),'actual_coordinate_change_det_double_norm_factors':detf,'actual_source_denominator_factors':poles,'all_closed_inherited_kernel_covered_without_extra_gates':allunit,'native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st}
 (ROOT/'work/first_I_diagonal_quadratic_parent_r_s_polynomial_seven_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'detnorm',detf,'poles',poles,'products',K.multiplications,'degrees',K.max_degrees,'seconds',time.monotonic()-st,flush=True);signal.alarm(0);return out

if __name__=='__main__':run()
