"""C=u all other nonzero ratios: full four-kernel, no new parameter poles.
Three residual column coefficients H3,H4,r*H6 form a unimodular triple;
an explicit unit-column transformation completes the parent kernel.
"""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.append(k);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_equals_u_all_ratio_remaining_parent.json'));assert x['rank']==2 and x['actual_pivot_columns']==[0,1];R=[[a.decode(v)for v in row]for row in x['actual_reduced_parent_rows']];L=[[a.decode(v)for v in row]for row in x['actual_original_three_rows']];r=u*u;h=(k+1)*n+(k+2)*r-2*k-1;J=r-2*k-1;H3=n*n*r*(k+1)+n*r*r*(k+2)-n*r*(3*k+2)-r*r*(k+1)+r*(k+1)-k-1;H4=n*n*r*(k+1)+n*r*r*(k+2)-n*r*k+r*r*(k+3)-3*r*(k+1)+3*k+1;U=(k+1)*(r-1);V=r*((k+1)*n+r-3*k-2);assert H4-H3-2*r*h==-2*J;assert a.poly(U)==a.add(a.poly(H3),a.sub(a.mul(a.add(a.poly(r*r),a.norm(V,k+1)),a.poly(J)),a.mul(a.norm(V,k+1),a.poly(h))))
 common=a.norm(2*(k-1)*(r+1),k+1);row=[a.mul(v,a.inv(common))for v in R[2]];assert [row[j]for j in(3,4,6)]==[a.poly(-H3),a.poly(H4),a.poly(r*h)];free=[2,3,4,5,6];N=[[o if i==j else z for j in free]for i in range(7)]
 for i,p in enumerate((0,1)):N[p]=[a.neg(R[i][j])for j in free]
 cJ=[a.poly(-a.o/2),a.poly(-a.o/2),o];ch=[z,z,a.norm(a.o,r)];p=a.add(a.poly(r*r),a.norm(V,k+1));q=a.norm(-V,k+1);c0=[a.add(v,a.add(a.mul(p,w),a.mul(q,t)))for v,w,t in zip([a.neg(o),z,z],cJ,ch)];Z=[[c0[i],cJ[i],ch[i]]for i in range(3)]
 for j,target in enumerate((U,J,h)):assert a.total(a.mul(row[idx],Z[i][j])for i,idx in enumerate((3,4,6)))==a.poly(target)
 # Z=B*C; both inverses are explicit elementary working-unit matrices.
 BI=[[a.neg(o),o,z],[z,a.poly(-2*a.o),z],[z,a.poly(2*r),a.poly(r)]];ZI=[BI[0],[a.sub(v,a.mul(p,w))for v,w in zip(BI[1],BI[0])],[a.sub(v,a.mul(q,w))for v,w in zip(BI[2],BI[0])]]
 for i,j in itertools.product(range(3),repeat=2):assert a.total(a.mul(Z[i][h],ZI[h][j])for h in range(3))==(o if i==j else z)
 # four free phases (ghost old5,y,z,beta old2)
 H=[[z for j in range(4)]for i in range(5)];H[3][0]=o;H[0][3]=o;xp=[z,a.norm(-J,U),a.norm(-h,U),a.mul(a.neg(row[2]),a.inv(a.poly(U)))]
 for j,idx in enumerate((1,2,4)):H[idx]=[a.add(a.mul(Z[j][0],xp[h]),Z[j][1]if h==1 else Z[j][2]if h==2 else z)for h in range(4)]
 NN=[[a.total(a.mul(N[i][h],H[h][j])for h in range(5))for j in range(4)]for i in range(7)];E=[[o if j==5 else z for j in range(7)]]+[[ZI[i][(3,4,6).index(j)]if j in(3,4,6)else z for j in range(7)]for i in(1,2)]+[[o if j==2 else z for j in range(7)]];assert NN[2]==[z,z,z,o]
 for i,j in itertools.product(range(3),range(4)):assert a.total(a.mul(L[i][h],NN[h][j])for h in range(7))==z
 for i,j in itertools.product(range(4),repeat=2):assert a.total(a.mul(E[i][h],NN[h][j])for h in range(7))==(o if i==j else z)
 RR=R[:2]+[row];coverage=[]
 for i in range(7):
  v=[a.sub(o if i==j else z,a.total(a.mul(NN[i][h],E[h][j])for h in range(4)))for j in range(7)];w=[v[0],v[1]];tail=[a.sub(vv,a.total(a.mul(w[h],RR[h][j])for h in range(2)))for j,vv in enumerate(v)];c=a.mul(a.total(a.mul(tail[idx],c0[h])for h,idx in enumerate((3,4,6))),a.inv(a.poly(U)));w.append(c)
  assert all(a.total(a.mul(w[h],RR[h][j])for h in range(3))==v[j]for j in range(7));coverage.append(w)
 for v in NN+E+coverage+Z+ZI:
  for c in v:a.unit(c[1])
 out={'status':'ALL_CLOSED_C_EQUALS_U_ALL_OTHER_NONZERO_RATIOS_FULL_FOUR_KERNEL','actual_seven_from_four_kernel':[[a.encode(v)for v in row]for row in NN],'actual_four_coordinate_extractor':[[a.encode(v)for v in row]for row in E],'actual_normalized_remaining_row':list(map(a.encode,row)),'actual_unimodular_triple_column_matrix':[[a.encode(v)for v in row]for row in Z],'actual_triple_column_inverse':[[a.encode(v)for v in row]for row in ZI],'actual_all49_positive_coverage_rows':[[a.encode(v)for v in row]for row in coverage],'all12_parent_zero_16_extractor_49_coverage_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_all_ratio_unit_four_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C_EQUALS_U_ALL_OTHER_K_FOUR_KERNEL',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
