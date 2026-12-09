"""Global Laurent marker/nil-root coordinates and regular actual GL4 frame.

Parent marker h=1 or h2-(n-1)h+1=0; t=u+1/u. The actual original
parent is e=(hu,0,-h2u-1/(hu),1), and dualbasis(v+,v-,e,a) hasdetxi.
No n+t-1,hu+1 chart pole. Native100/40000bit/100000terms/1mproducts;
120s/600s/2GiB. No AS sufficiency or P exclusion here.
"""
import itertools,json,resource,signal,time,sys
import sympy as sp
from flint import fmpq
from first_I_diagonal_bounded_gaussian import Field
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run(branch='quadratic'):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));assert branch in['linear','quadratic','universal'];K=Field(*sp.symbols('n u'if branch=='linear'else'h u'if branch=='quadratic'else'n h u'));z,o=K.zero,K.one;ii=K('I')
 if branch=='linear':n,u=[K(a)for a in K.parameters];h=o
 elif branch=='quadratic':h,u=[K(a)for a in K.parameters];n=1+h+1/h
 else:n,h,u=[K(a)for a in K.parameters]
 t=u+1/u;xi=u-1/u;T=t*t-4;vp=[z,o,-1/u,z];vm=[z,o,-u,z];e=[h*u,z,-h*h*u-1/(h*u),o];H=[vp,vm,e,[o,z,z,z]];G=[[o,z,1/xi,z],[z,o,z,1/xi],[z,o,z,-1/xi],[o,z,-1/xi,z]]
 def det(A):
  out=z
  for pp in itertools.permutations(range(4)):
   q=K((-1)**sum(pp[i]>pp[j]for i in range(4)for j in range(i+1,4)))
   for i,j in enumerate(pp):q*=A[i][j]
   out+=q
  return out
 assert det(H)==xi and det(G)==-4/(xi*xi);HN=[[sum((H[i][j]*G[j][k]for j in range(4)),z)for k in range(4)]for i in range(4)];assert det(HN)==-4/xi;vnew=[z,t-2,z,o];vminus=[z,t-2,z,-o];assert[(u-1)*q for q in HN[0]]==vnew;assert[(1/u-1)*q for q in HN[1]]==vminus;Enew=[HN[2][j]-HN[2][3]*vnew[j]for j in range(4)];A=h*u+1;B=-2*(h**3*u*u+1)/(h*(u+1));C=(h*u-1)/xi;assert Enew==[A,B,C,z]and A-xi*C==2 and(A+xi*C)/(u*(A-xi*C))==h;beta=[(n*t-2*n-t*t+t)/2,(t-2)*(-n+t*t+t),-t*T*(n+t-1)/2];gamma=[-(t-2)*(n*t+2*n+t*t+t)/2,-n+t*t-t,-t*(-n+t+1)/(2*(t+2))];f=((t+2)*C-A)*(T*(n+t-1)*C*C-2*T*A*C+(-n+t+1)*A*A);mark=(h-1)*(h*h-(n-1)*h+1);assert f==8*u*(u+1)/xi*mark
 if branch!='universal':
  assert not mark and not f;assert A*B==beta[0]*A*A+beta[1]*A*C+beta[2]*C*C;assert B*C==gamma[0]*C*C+gamma[1]*A*C+gamma[2]*A*A
 out={'status':'EXACT_REGULAR_MARKER_AND_NIL_ROOT_ACTUAL_DUAL_GL4_COORDINATES','branch':branch,'parameters':[str(a)for a in K.parameters],'n':encode(n),'h':encode(h),'u':encode(u),'t':encode(t),'xi':encode(xi),'original_nil_plus':[encode(q)for q in vp],'original_nil_minus':[encode(q)for q in vm],'actual_original_parent':[encode(q)for q in e],'actual_original_dual_GL4':[[encode(q)for q in row]for row in H],'actual_original_dual_GL4_det':encode(xi),'actual_descended_dual_GL4':[[encode(q)for q in row]for row in HN],'actual_descended_dual_GL4_det':encode(-4/xi),'actual_homogeneous_descended_parent':[encode(q)for q in Enew],'inverse_parent_marker':'h=(A+xi*C)/(u*(A-xi*C));actualA-xi*C=2','support_marker_polynomial_identity_exact':True,'support_factor_times_marker':encode(8*u*(u+1)/xi),'both_projective_chart_b_identities_exact':branch!='universal'}
 if branch!='universal':
  d=json.load(open(ROOT/'work/first_I_diagonal_full_original_J_descended_source.json'));fr=json.load(open(ROOT/'work/first_I_diagonal_full_original_C_coefficient_frame.json'))
  def par(q):
   p=lambda a:sum((K(v)*n**int(m[0])*t**int(m[1])for m,v in a),z)
   return(p(q['real'])+ii*p(q['imag']))/p(q['den'])
  F=[[par(q)for q in row]for row in d['actual_descended_frame']];Cb=[[[par(q)for q in row]for row in C0]for C0 in fr['new_C_basis']];oldT=[[par(q)for q in row]for row in fr['new_phase_to_old_descended_phase']];phase=[[par(q[0])+xi*par(q[1])for q in row]for row in d['original_phase_to_descended_phase']];raw=[[sum((phase[i][j]*oldT[j][k]for j in range(12)if phase[i][j]and oldT[j][k]),z)for k in range(12)]for i in range(12)];g=[sum((((1+ii)*vnew[a]*Enew[b]-(1-ii)*Enew[a]*vnew[b])*F[4*a+b][j]for a,b in itertools.product(range(4),repeat=2)),z)/ii for j in range(12)];assert all(not q.imag for q in g);M=[[sum((Cb[j][a][b]*g[b]for b in range(12)if Cb[j][a][b]and g[b]),z)for j in range(12)]for a in range(12)];assert all(not q.imag for row in M for q in row);out.update(actual_descended_frame=[[encode(q)for q in row]for row in F],actual_C_coefficient_basis=[[[encode(q)for q in row]for row in C0]for C0 in Cb],original_global_phase_from_actual_C_phase=[[encode(q)for q in row]for row in raw],parent_matrix=[[encode(q)for q in row]for row in M])
 out.update(native_max_degree=K.max_degrees,native_products=K.multiplications,seconds=time.monotonic()-st);signal.alarm(0);assert time.monotonic()-st<120;(ROOT/f'work/first_I_diagonal_minus_i_parent_{branch}_marker_regular_source.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],branch,'seconds',time.monotonic()-st,'native',K.max_degrees,'products',K.multiplications,flush=True);return out


if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else'quadratic')
