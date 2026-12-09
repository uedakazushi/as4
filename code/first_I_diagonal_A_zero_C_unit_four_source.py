"""ALLclosed four-kernel on C*(u-C)!=0 by a unimodular column pair.
No mixed parent minor, k, or k^2+1 is inverted. Actual beta stays a free phase.
"""
import json,resource,signal,time,itertools
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.extend([C,u-C]);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_unit_remaining_parent_open_u_minus_C.json'));q=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'));assert x['rank']==2 and x['actual_pivot_columns']==[1,6];R=[[a.decode(c)for c in row]for row in x['actual_reduced_rows']];W=[[a.decode(c)for c in row]for row in x['actual_positive_original_three_parent_weights']];N=[[a.decode(c)for c in row]for row in x['actual_seven_from_remaining_free_source']];free=[0,2,3,4,5];assert len(N[0])==5
 # Select the actual residual of original L0, avoiding its nonunit multiples.
 r=R[-1];A,B=r[3],r[4];X=(u*u-1)*(u*u-k);Y=u*(u*u-2*k-1);t=a.mul(A,a.inv(a.poly(-C*X-Y)));a.unit(t[0]);a.unit(t[1]);r=[a.mul(v,a.inv(t))for v in r];assert r[3]==a.poly(-C*X-Y)and r[4]==a.poly(C*X-Y);A,B=r[3],r[4];vA=a.norm(C*(u*u-1)-2*u,u*C*(u*u-1));vB=a.norm(C*(u*u-1)+2*u,u*C*(u*u-1));U=a.total([a.mul(vA,A),a.mul(vB,B)]);a.unit(U[0]);a.unit(U[1]);assert U==a.poly(2*(u*u+1));vA=a.mul(vA,a.inv(U));vB=a.mul(vB,a.inv(U));assert a.add(a.mul(vA,A),a.mul(vB,B))==o
 # Five free coordinates are(phi0,b,phi3,phi4,ghost). The column change
 # has determinant1 and row coefficient1, so no scalar-zero case is lost.
 H=[[z for j in range(4)]for i in range(5)];H[0][0]=o;H[1][1]=o;H[4][3]=o;H[2]=[a.neg(a.mul(r[0],vA)),a.neg(a.mul(r[2],vA)),a.neg(B),z];H[3]=[a.neg(a.mul(r[0],vB)),a.neg(a.mul(r[2],vB)),A,z];NN=[[a.total(a.mul(N[i][h],H[h][j])for h in range(5))for j in range(4)]for i in range(7)];L=[[a.decode(c)for c in row]for row in q['actual_necessary_linear_parent_rows']]
 for i,j in itertools.product(range(3),range(4)):assert a.total(a.mul(L[i][h],NN[h][j])for h in range(7))==z
 assert NN[2]==[z,o,z,z]
 # Explicit free-coordinate extractor; q3=vA*phi4-vB*phi3.
 E=[[o if j==0 else z for j in range(7)],[o if j==2 else z for j in range(7)],[a.neg(vB)if j==3 else vA if j==4 else z for j in range(7)],[o if j==5 else z for j in range(7)]]
 for i,j in itertools.product(range(4),repeat=2):assert a.total(a.mul(E[i][h],NN[h][j])for h in range(7))==(o if i==j else z)
 # Coverage modulo two unit-pivot rows and the normalized unimodular row.
 RR=R[:2]+[r]
 def coeff(j):return [a.sub(o if i==j else z,a.total(a.mul(NN[i][h],E[h][j])for h in range(4)))for i in range(7)]
 discrepancy=[[a.sub(o if i==j else z,a.total(a.mul(NN[i][h],E[h][j])for h in range(4)))for j in range(7)]for i in range(7)]
 # Determine positive row coefficients using the unit 3x3 subspace columns
 # 1,6 and the unimodular pair vector(vA,vB) on columns3,4.
 coverage=[]
 for row in discrepancy:
  c0=row[1];c1=row[6];tail=[a.sub(c,a.add(a.mul(c0,d),a.mul(c1,e)))for c,d,e in zip(row,RR[0],RR[1])];c2=a.add(a.mul(tail[3],vA),a.mul(tail[4],vB));weights=[c0,c1,c2]
  assert all(a.total(a.mul(weights[h],RR[h][j])for h in range(3))==row[j]for j in range(7));coverage.append(weights)
 for row in NN+E+coverage:
  for c in row:a.unit(c[1])
 out={'status':'ALL_CLOSED_FOUR_KERNEL_ON_A_ZERO_C_TIMES_U_MINUS_C_UNIT_WITH_ACTUAL_BETA_FREE','declared_workingunits':list(map(str,a.units)),'actual_residual_row_unit_scale':a.encode(t),'actual_normalized_remaining_row':list(map(a.encode,r)),'actual_unimodular_pair_coefficients':[a.encode(A),a.encode(B)],'actual_unimodular_pair_Bezout':[a.encode(vA),a.encode(vB)],'actual_seven_from_four_kernel':[[a.encode(c)for c in row]for row in NN],'actual_four_coordinate_extractor':[[a.encode(c)for c in row]for row in E],'actual_all49_positive_coverage_rows':[[a.encode(c)for c in row]for row in coverage],'all12_parent_zero_16_extractor_and49_coverage_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_unit_four_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_A0_C_UNIT_U_MINUS_C_UNIT_FOUR_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
