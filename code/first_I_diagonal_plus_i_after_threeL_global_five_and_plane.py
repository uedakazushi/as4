"""Actual all-closed five-source after ThreeL and constructed three-plane incidence.

QQ(r,s)[y]/(y2-s);both coefficients,only structural base-unit denominators.
Native100degree/40000bit/100kterms/1mproducts,120s stages/600s/2GiB.
This is source/plane recognition infrastructure, not a Pf->plane proof.
"""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
SOURCE='certificates/first_I_diagonal_general_quadratic_parent_J_quotient_global_polynomial_seven_and_full495_source.json.gz'

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));gold=archive(SOURCE);src=gold['fresh_actual_J_quotient_original_source'];base=gold['fresh_original_threeL_even_odd_reduction_to_two_targets'];K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;P0=(z,z);P1=(o,z)
 def dec(c):
  pol=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
 def add(A,B):return(A[0]+B[0],A[1]+B[1])
 def scale(A,c):return(A[0]*c,A[1]*c)
 def mul(A,B):
  a,b=A;c,d=B;return(a*c+s*b*d,a*d+b*c)
 def inv(A):
  a,b=A;norm=a*a-s*b*b;assert norm;return(a/norm,-b/norm)
 def div(A,B):return mul(A,inv(B))
 def matmul(A,B):
  out=[]
  for row in A:
   rr=[]
   for j in range(len(B[0])):
    val=P0
    for k,a in enumerate(row):
     if any(a)and any(B[k][j]):val=add(val,mul(a,B[k][j]))
    rr.append(val)
   out.append(rr)
  return out
 def same(A,B):return all(a==b for ra,rb in zip(A,B)for a,b in zip(ra,rb))
 E=[dec(c)for c in base['actual_polynomial_original_L_components'][0]];M=[dec(c)for c in base['actual_polynomial_original_L_components'][2]];D=r*r*s-1;assert E[0]==-8*D and M[1]==-64*D and not E[1]and not M[0]
 Z=[[E[j+2]/8 for j in range(5)],[M[j+2]/64 for j in range(5)]]+[[D*K(int(i==j))for j in range(5)]for i in range(5)]
 assert all(not sum((E[i]*Z[i][j]for i in range(7)),z)and not sum((M[i]*Z[i][j]for i in range(7)),z)for j in range(5));assert all(Z[i+2][j]/D==int(i==j)for i,j in itertools.product(range(5),repeat=2))
 CP=[[[dec(c)for c in co]for co in row]for row in base['actual_polynomial_C']];C5=[[[sum((co[k]*Z[k][j]for k in range(7)if co[k]and Z[k][j]),z)for j in range(5)]for co in row]for row in CP];assert all(not c.imag and c.den==K.native.polynomial_one for row in C5 for co in row for c in co)
 print('ALL_CLOSED_FIVE_SOURCE',K.multiplications,'seconds',time.monotonic()-st,flush=True)
 T=[[tuple(map(dec,pair))for pair in row]for row in src['actual_global_phase_T_even_y_odd']];B=[[(dec(c),z)for c in row]for row in base['actual_scaled_basis_B']];R=[[(dec(c),z)for c in row]for row in base['actual_scaled_leftinverse_R']];TB=matmul(T,B);TB5=matmul(TB,[[(c,z)for c in row]for row in Z]);print('ACTUAL_TOP_FIVE_SOURCE',K.multiplications,'seconds',time.monotonic()-st,flush=True)
 signal.alarm(120);A=[list(row)+[P1 if i==j else P0 for j in range(12)]for i,row in enumerate(T)]
 for col in range(12):
  options=[i for i in range(col,12)if any(A[i][col])];assert options
  complexity=lambda i:sum(len(q.real.to_dict())+len(q.den.to_dict())for q in A[i][col]);pivot=min(options,key=complexity);A[col],A[pivot]=A[pivot],A[col];iv=inv(A[col][col]);A[col]=[mul(v,iv)if any(v)else P0 for v in A[col]]
  for i in range(12):
   if i==col or not any(A[i][col]):continue
   factor=A[i][col];A[i]=[add(a,scale(mul(factor,b),-o))if any(b)else a for a,b in zip(A[i],A[col])]
  print('TOP_PHASE_INVERSE_PIVOT',col,'products',K.multiplications,'seconds',time.monotonic()-st,flush=True)
 Ti=[row[12:]for row in A];identity=[[P1 if i==j else P0 for j in range(12)]for i in range(12)];assert same(matmul(T,Ti),identity)
 frame=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz')['pole_free_original_marker_plane'];h=tuple(map(dec,src['actual_h_even_y_odd']));t=dec(src['actual_t']);hp=[P1];tp=[o]
 for j in range(1,31):hp.append(mul(hp[-1],h));tp.append(tp[-1]*t)
 V=[]
 for row in frame['top_coordinate_numerators']:
  vals=[P0,P0,P0]
  for mon,c in row:
   assert sum(mon[2:])==1;j=next(j for j in range(3)if mon[2+j]);vals[j]=add(vals[j],scale(hp[mon[0]],K(c)*tp[mon[1]]))
  V.append(vals)
 d=scale(hp[8],K(60));assert V[4]==[d,P0,P0]and V[5]==[P0,d,P0]and[add(scale(V[5][j],t),scale(V[6][j],-o))for j in range(3)]==[P0,P0,d]
 print('POLE_FREE_CONSTRUCTED_PLANE',K.multiplications,'seconds',time.monotonic()-st,flush=True);signal.alarm(120);Cplane=matmul(Ti,V);W7=matmul(R,Cplane);assert same(matmul(B,W7),Cplane),'constructed plane must satisfy this actual parent'
 assert all(not any(sum_pair)for sum_pair in matmul([[(c,z)for c in E],[(c,z)for c in M]],W7)[0]+matmul([[(c,z)for c in E],[(c,z)for c in M]],W7)[1]);W5=[[scale(c,1/D)for c in row]for row in W7[2:]];assert same(matmul(TB5,W5),V)
 # Q projects arbitrary top tensors to the identity S/F/U coordinates of V.
 Q=[TB5[4],TB5[5],[add(scale(TB5[5][j],t),scale(TB5[6][j],-o))for j in range(5)]];Q=[[div(c,d)for c in row]for row in Q];id3=[[P1 if i==j else P0 for j in range(3)]for i in range(3)];assert same(matmul(Q,W5),id3);projector=matmul(W5,Q);J=[[add(P1 if i==j else P0,scale(projector[i][j],-o))for j in range(5)]for i in range(5)];assert same(matmul(J,W5),[[P0]*3 for i in range(5)]);assert same(matmul(projector,projector),projector)
 # The split exact sequence gives rank(J)=2 at EVERY regular closed point.
 poles=K.context.constant(1)
 for mat in[TB5,Ti,V,W5,Q,J]:
  for row in mat:
   for pair in row:
    for c in pair:poles*=c.den//poles.gcd(c.den)
 factors=[(str(f/f.leading_coefficient()),int(e))for f,e in poles.factor()[1]];units={'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 3'};assert{f for f,e in factors}<=units,factors
 ep=lambda pair:list(map(encode,pair));em=lambda mat:[[ep(c)for c in row]for row in mat];out={'status':'EXACT_ALL_CLOSED_ORIGINAL_THREEL_FIVE_SOURCE_AND_SPLIT_CONSTRUCTED_THREE_PLANE_INCIDENCE','parameters':['r','s'],'actual_EM_to_five_phase_map_Z':[[encode(c)for c in row]for row in Z],'all10_EM_kernel_and25_unit_projection_coefficients_exact':True,'actual_polynomial_C_five_source':[[[encode(c)for c in co]for co in row]for row in C5],'actual_original_top_five_source':em(TB5),'actual_global_top_phase_inverse':em(Ti),'actual_constructed_plane_original_top':em(V),'actual_constructed_plane_in_five_source':em(W5),'actual_split_three_plane_projection_Q':em(Q),'actual_extra_linear_recognition_matrix_I_minus_WQ':em(J),'all_constructed_parent_inclusion_and_original_top_equalities_exact':True,'all9_QW_identity_and15_JW_zero_and25_projector_idempotence_exact':True,'actual_all_denominator_factors':factors,'every_regular_closed_point_extra_linear_recognition_rank':2,'scope':'AfterprovenThreeL,ALLoriginalquadraticparentsevenkernelsreduceexactlytofivewithbaseunitpivots. Polefreeconstructedplaneisaglobalrank3splitdirectsummand,definedbyrank2extra-linearJ. ActualPf+P/betaunit=>J=0 IS NOT YET PROVED.','native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};assert time.monotonic()-st<600;signal.alarm(0);(ROOT/'work/plus_i_after_threeL_global_five_and_constructed_plane.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_GLOBAL_FIVE_AND_SPLIT_CONSTRUCTED_PLANE','products',K.multiplications,'degrees',K.max_degrees,'poles',factors,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':run()
