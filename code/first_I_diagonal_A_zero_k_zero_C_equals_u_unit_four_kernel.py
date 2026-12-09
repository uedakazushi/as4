"""Full ALLclosed four-kernel on C=u,k=0 by a unit column Bezout."""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_k_zero_C_equals_u_remaining_parent.json'));assert x['rank']==2 and x['actual_pivot_columns']==[6,0];R=[[a.decode(c)for c in row]for row in x['actual_reduced_parent_rows']];L=[[a.decode(c)for c in row]for row in x['actual_original_three_rows']];free=[1,2,3,4,5];N=[[o if i==j else z for j in free]for i in range(7)]
 for i,p in enumerate((6,0)):N[p]=[a.neg(R[i][j])for j in free]
 g=u*u+1;r=[a.mul(v,a.inv(a.poly(2*g*g)))for v in R[2]];A=n+2*u*u-1;B=n*g+2*u**4;assert r[1]==a.poly(2*u*A)and r[3]==a.poly(-B);assert B-g*A==1-u*u;v1=a.norm(-g,2*u*(1-u*u));v3=a.norm(-a.o,1-u*u);assert a.add(a.mul(v1,r[1]),a.mul(v3,r[3]))==o
 H=[[z for j in range(4)]for i in range(5)];H[3][0]=o;H[1][1]=o;H[4][3]=o;H[0]=[a.neg(a.mul(r[4],v1)),a.neg(a.mul(r[2],v1)),a.neg(r[3]),z];H[2]=[a.neg(a.mul(r[4],v3)),a.neg(a.mul(r[2],v3)),r[1],z];NN=[[a.total(a.mul(N[i][h],H[h][j])for h in range(5))for j in range(4)]for i in range(7)]
 for i,j in itertools.product(range(3),range(4)):assert a.total(a.mul(L[i][h],NN[h][j])for h in range(7))==z
 assert NN[2]==[z,o,z,z];E=[[o if j==4 else z for j in range(7)],[o if j==2 else z for j in range(7)],[a.neg(v3)if j==1 else v1 if j==3 else z for j in range(7)],[o if j==5 else z for j in range(7)]]
 for i,j in itertools.product(range(4),repeat=2):assert a.total(a.mul(E[i][h],NN[h][j])for h in range(7))==(o if i==j else z)
 RR=R[:2]+[r];coverage=[]
 for i in range(7):
  row=[a.sub(o if i==j else z,a.total(a.mul(NN[i][h],E[h][j])for h in range(4)))for j in range(7)];c0=row[6];c1=row[0];tail=[a.sub(v,a.add(a.mul(c0,w),a.mul(c1,t)))for v,w,t in zip(row,RR[0],RR[1])];c2=a.add(a.mul(tail[1],v1),a.mul(tail[3],v3));ww=[c0,c1,c2];assert all(a.total(a.mul(ww[h],RR[h][j])for h in range(3))==row[j]for j in range(7));coverage.append(ww)
 for row in NN+E+coverage:
  for c in row:a.unit(c[1])
 out={'status':'ALL_CLOSED_C_EQUALS_U_KAPPA_ZERO_FOUR_KERNEL_WITH_ACTUAL_BETA_FREE','actual_seven_from_four_kernel':[[a.encode(c)for c in row]for row in NN],'actual_four_coordinate_extractor':[[a.encode(c)for c in row]for row in E],'actual_normalized_remaining_row':list(map(a.encode,r)),'actual_unimodular_pair_Bezout':[a.encode(v1),a.encode(v3)],'actual_all49_positive_coverage_rows':[[a.encode(c)for c in row]for row in coverage],'all12_parent_zero_16_extractor_49_coverage_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_k_zero_C_equals_u_unit_four_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_ALL_CLOSED_C_EQUALS_U_K0_FOUR_KERNEL',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
