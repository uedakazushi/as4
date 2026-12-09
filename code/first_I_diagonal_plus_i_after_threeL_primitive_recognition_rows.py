"""Primitive real rank2 recognition rows, global split certificate."""
import itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));src=json.load(open(ROOT/'work/plus_i_after_threeL_global_five_and_constructed_plane.json'));K=Field(*sp.symbols('r s'));r,s=map(K,K.parameters);z,o=K.zero,K.one;D=r*r*s-1
 def dec(c):
  pol=lambda row:K.context.from_dict({tuple(m):fmpq(v)for m,v in row});return K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
 def add(a,b):return(a[0]+b[0],a[1]+b[1])
 def scale(a,c):return(a[0]*c,a[1]*c)
 J=[[tuple(map(dec,pair))for pair in row]for row in src['actual_extra_linear_recognition_matrix_I_minus_WQ']];A=[4*s*D*pair[1]for pair in J[4]];assert all(not a.imag and a.den==K.native.polynomial_one for a in A);assert all(pair[0]==-(s+1)/2*pair[1]for pair in J[4]);assert A[4]-3*A[3]==12*(s+1);q=[z,z,z,-1/(4*(s+1)),1/(12*(s+1))];assert sum((a*b for a,b in zip(A,q)),z)==1
 Jq=[sum_pairs([scale(v,q[j])for j,v in enumerate(row)],K)for row in J];Jp=[[add(pair,scale(Jq[i],-A[j]))for j,pair in enumerate(row)]for i,row in enumerate(J)]
 assert all(sum_pairs([scale(J[i][j],A[i])for i in range(5)],K)==(A[j],z)for j in range(5))
 chosen=None
 for i,part in itertools.product(range(5),range(2)):
  row=[pair[part]for pair in Jp[i]]
  if any(row):chosen=(i,part,row);break
 assert chosen;_,_,row=chosen;den=K.context.constant(1)
 for a in row:assert not a.imag;den*=a.den//den.gcd(a.den)
 nums=[a.real*(den//a.den)for a in row];g=K.context.constant(0)
 for a in nums:g=g.gcd(a)
 assert g;B=[K(GaussianMultivariateFraction(K.native,a//g,K.native.polynomial_zero,K.native.polynomial_one))for a in nums];B=[192*a for a in B];assert B[2]==-4 and B[4]==3*B[3];pivot=next(i for i,b in enumerate(B)if b);c=[scale(row[pivot],1/B[pivot])for row in Jp];assert all(Jp[i][j]==scale(c[i],B[j])for i,j in itertools.product(range(5),repeat=2));assert sum_pairs([scale(c[i],B[i])for i in range(5)],K)==(o,z);assert sum_pairs([scale(c[i],A[i])for i in range(5)],K)==(z,z)
 ce=[v[0]for v in c];bq=sum((b*v for b,v in zip(B,q)),z);qp=[a-v*bq for a,v in zip(q,ce)];vb=[-K(int(i==2))/4-(s+5)/4*q[i]for i in range(5)];right=[[q[i],vb[i]]for i in range(5)];S=[A,B];assert all(sum((S[i][k]*right[k][j]for k in range(5)),z)==int(i==j)for i,j in itertools.product(range(2),repeat=2));assert all(J[i][j]==add(scale(Jq[i],A[j]),scale(c[i],B[j]))for i,j in itertools.product(range(5),repeat=2));assert all(sum_pairs([scale(J[i][j],B[i])for i in range(5)],K)==(B[j],z)for j in range(5))
 poles=K.context.constant(1)
 for a in A+B+q+ce+[x for row in right for x in row]+[x for pair in c+Jq for x in pair]:poles*=a.den//poles.gcd(a.den)
 factors=[(str(f/f.leading_coefficient()),int(e))for f,e in poles.factor()[1]];assert{f for f,e in factors}<= {'r','s','s - 1','s + 1','r^2*s - 1','r^2*s + 3'}
 out={'status':'EXACT_GLOBAL_REAL_PRIMITIVE_TWO_LINEAR_CONSTRUCTED_RECOGNITION_ROWS_AND_UNIT_RIGHT_INVERSE','parameters':['r','s'],'actual_polynomial_rows_A_B':[[encode(a)for a in row]for row in S],'actual_two_by_five_matrix_right_inverse':[[encode(a)for a in row]for row in right],'all4_right_inverse_coefficients_exact_identity':True,'adapted_five_coordinates':['w0','w1','w3+3*w4','A','B'],'adapted_coordinate_matrix_determinant':'-48*(s+1)','actual_J_equals_column_Jq_times_A_plus_column_c_times_B':{'Jq':[list(map(encode,v))for v in Jq],'c':[list(map(encode,v))for v in c]},'all25_J_factorization_and10_AJ_BJ_equal_rows_exact':True,'actual_source_J_row_for_primitive_B':list(chosen[:2]),'actual_all_denominator_factors':factors,'global_closed_equivalence':'Originalfivephasepointisinconstructedrank3planeiffA=B=0;rank2forallregularclosedrsbyexplicitunitrightinverse.RealKrowsdonotrequiresplittingarbitrarilychosenycomponentsasindependentconditions.','remaining':'ActualPf,P/betaunit impliesA=B=0 stillOPEN. FiniteP2positiveweightsareguideonly.','native_products':K.multiplications,'native_max_degree':K.max_degrees,'seconds':time.monotonic()-st};assert time.monotonic()-st<600;signal.alarm(0);(ROOT/'work/plus_i_after_threeL_primitive_recognition_rows.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_PRIMITIVE_TWO_REAL_ROWS_GLOBAL_SPLIT','A',list(map(lambda a:str(a.real),A)),'B',list(map(lambda a:str(a.real),B)),'poles',factors,'products',K.multiplications,'degrees',K.max_degrees,'seconds',time.monotonic()-st,flush=True);return out

def sum_pairs(vals,K):
 a,b=K.zero,K.zero
 for c,d in vals:a+=c;b+=d
 return(a,b)
if __name__=='__main__':run()
