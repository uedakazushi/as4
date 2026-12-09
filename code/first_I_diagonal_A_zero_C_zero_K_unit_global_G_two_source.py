"""C0 kK unit: full closed-u positive G Bezout and actual AS two-source.
Uses rows5/6, no octic gate: q=k²+2k−1 and
r=(2u²+7)q+2(u²−1)(3k−1), (3k+7)(3k−1)=9q+2.
All denominators are prior working units, including K only on this open.
"""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();K=u*u*k-k*k-k-1;a.units.extend([k,K]);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_zero_nonzero_k_AS_linear.json'));src=json.load(open(ROOT/'work/A_zero_C_zero_all_ratio_original_Q_four.json'));L=[[a.decode(v)for v in row]for row in x['actual_linear_rows']];W=[[a.decode(v)for v in row]for row in x['actual_positive_original15Q_blinear_weights']];q=k*k+2*k-1;r=(2*u*u+7)*q+2*(u*u-1)*(3*k-1)
 assert L[5][2]==a.poly(-4*q) and L[6][2]==a.poly(-4*r);assert a.pmul(3*k+7,3*k-1)==9*q+2
 w5=a.norm((3*k+7)*(2*u*u+7)+18*(u*u-1),16*(u*u-1));w6=a.norm(-(3*k+7),16*(u*u-1));ww=[w5,w6];G=[a.total(a.mul(w,L[i][j])for w,i in zip(ww,(5,6)))for j in range(4)];GW=[a.total(a.mul(w,W[i][j])for w,i in zip(ww,(5,6)))for j in range(15)];assert G[2]==o
 original=[[a.decode(v)for v in row]for row in src['actual_original15Q']];columns=[3,6,8,9]
 for j in range(10):assert a.total(a.mul(w,original[i][j])for i,w in enumerate(GW))==(G[columns.index(j)]if j in columns else z)
 assert L[1][:3]==[a.poly(4*K),a.poly(4*K),z];d=a.mul(L[1][3],a.inv(a.poly(4*K)));T=[[a.neg(o),a.neg(d)],[o,z],[a.sub(G[0],G[1]),a.sub(a.mul(G[0],d),G[3])],[z,o]]
 for row in(G,L[1]):
  for j in range(2):assert a.total(a.mul(row[h],T[h][j])for h in range(4))==z
 LL=[[a.total(a.mul(row[h],T[h][j])for h in range(4))for j in range(2)]for row in L];Qframe=json.load(open(ROOT/'work/A_zero_C_zero_nonzero_k_quadric_unit_frame.json'));Q=[[a.decode(v)for v in row]for row in Qframe['actual_quadric_rows'][:5]];mons=list(itertools.combinations_with_replacement(range(4),2));quadprod=[]
 for i,j in mons:
  row=[z,z,z]
  for h,g in itertools.product(range(2),repeat=2):at=0 if h==g==0 else 2 if h==g==1 else 1;row[at]=a.add(row[at],a.mul(T[i][h],T[j][g]))
  quadprod.append(row)
 QQ=[[a.total(a.mul(v,quadprod[h][j])for h,v in enumerate(row))for j in range(3)]for row in Q];assert QQ[0][0]==o
 for row in QQ[1:]:LL.append([a.sub(row[1],a.mul(row[0],QQ[0][1])),a.sub(row[2],a.mul(row[0],QQ[0][2]))])
 pp=json.load(open(ROOT/'work/A_zero_C_zero_actual_principal_P_four.json'));P={tuple(m):a.decode(c)for m,c in pp['actual_normalized_principal_P']};LP=[P.get(tuple((2 if j==3 else 0)+int(i==j)for j in range(4)),z)for i in range(4)];target=[a.total(a.mul(LP[h],T[h][j])for h in range(4))for j in range(2)]
 out={'status':'ALL_CLOSED_U_C0_K_UNIT_AS_TWO_SOURCE_WITH_NO_ARTIFICIAL_POLES','actual_G_coefficient_Bezout_weights':list(map(a.encode,ww)),'actual_positive_original15Q_b_times_Glinear_weights':list(map(a.encode,GW)),'actual_Glinear_row':list(map(a.encode,G)),'actual_four_from_F_beta_two_source':[[a.encode(v)for v in row]for row in T],'actual_raw_fourteen_linear_consequences':[[a.encode(v)for v in row]for row in LL],'actual_raw_five_positive_monic_quadrics_after_two_source':[[a.encode(v)for v in row]for row in QQ],'actual_principal_P_equals_beta_square_times_linear_target_on_two_source':list(map(a.encode,target)),'all_positive_Glinear_and_two_linear_zero_coefficients_exact':True,'no_new_u_poles':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_zero_K_unit_global_G_two_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_GLOBAL_G_TWO_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
