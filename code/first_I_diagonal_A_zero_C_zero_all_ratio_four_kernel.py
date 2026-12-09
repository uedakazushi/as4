import sys,json,itertools,time,resource,signal
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_zero_all_ratio_two_parent_pivots.json'));R=[[a.decode(v)for v in row]for row in x['actual_reduced_parent_rows']];W=[[a.decode(v)for v in row]for row in x['actual_positive_parent_weights']];L=[[a.decode(v)for v in row]for row in x['actual_original_three_parent_rows']];pivot=3;a.unit(R[2][pivot][0]);a.unit(R[2][pivot][1]);iv=a.inv(R[2][pivot]);R[2]=[a.mul(v,iv)for v in R[2]];W[2]=[a.mul(v,iv)for v in W[2]]
 for i in(0,1,3):
  factor=R[i][pivot];R[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(R[i],R[2])];W[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(W[i],W[2])]
 assert not any(v[0]for v in R[3]);piv=[0,6,3];free=[1,2,4,5];N=[[o if i==j else z for j in free]for i in range(7)]
 for i,p in enumerate(piv):N[p]=[a.neg(R[i][j])for j in free]
 for i,j in itertools.product(range(3),range(4)):assert a.total(a.mul(L[i][h],N[h][j])for h in range(7))==z
 for i,j in itertools.product(range(3),range(7)):assert a.total(a.mul(W[i][h],L[h][j])for h in range(3))==R[i][j]
 for i,j in itertools.product(range(7),repeat=2):assert a.sub(o if i==j else z,N[i][free.index(j)]if j in free else z)==(R[piv.index(i)][j]if i in piv else z)
 assert N[2]==[z,o,z,z];out={'status':'ALL_CLOSED_C_ZERO_OTHER_RATIO_FOUR_KERNEL_ACTUAL_BETA_FREE','actual_pivot_columns':piv,'actual_seven_from_four_kernel':[[a.encode(v)for v in row]for row in N],'actual_positive_original_parent_rows':[[a.encode(v)for v in row]for row in W[:3]],'actual_three_unit_parent_rows':[[a.encode(v)for v in row]for row in R[:3]],'all12_parent_zero_21_positive_and49_coverage_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};(ROOT/'work/A_zero_C_zero_all_ratio_four_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_ALL_K_FOUR_KERNEL',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True)
 return out

if __name__=="__main__":run()
