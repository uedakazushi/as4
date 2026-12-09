"""Remaining C=u KJHL-unit AS: one linear relation in F,G,b has a unit pair.
Positive originalQ row, polynomial pair Bezout, exact two-coordinate kernel
and extractor. No P10 or n+u² inverse; beta remains the last free phase.
"""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();r=u*u;J=r-2*k-1;H=r-3*k-2;K=r*k-k*k-k-1;L=n*r+r*r-r+1;a.units.extend([k,J,H,K,L]);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_equals_u_KJHL_unit_quadric_frame.json'));R=[[a.decode(v)for v in row]for row in x['actual_quadric_rows']];W=[[a.decode(v)for v in row]for row in x['actual_positive_original15Q_weights']];assert x['rank']==5 and x['actual_pivot_columns']==[1,2,3,4,5];assert all(R[10][j]==z for j in range(10)if j not in(6,8,9));common=a.poly(2*(k-1)*(r+1)*K*(k+1)**2*(r-1)**3);a.unit(common[0]);row=[a.mul(R[10][j],a.inv(common))for j in(6,8,9)];weights=[a.mul(v,a.inv(common))for v in W[10]];N=n+r;U=(r-1)*(k+1);P=r*J*N-U;assert row[0]==a.poly(P) and row[1]==a.poly(u*(P+(k+1)*r*N*N));vG=a.norm(r*J*J,u*U*U*(k+1));vF=a.add(a.norm(-r*J*J,U*U*(k+1)),a.norm(-(r*J*N+U),U*U));assert a.add(a.mul(vF,row[0]),a.mul(vG,row[1]))==o
 T=[[row[1],a.neg(a.mul(vF,row[2]))],[a.neg(row[0]),a.neg(a.mul(vG,row[2]))],[z,o]];E=[[vG,a.neg(vF),z],[z,z,o]]
 for j in range(2):assert a.total(a.mul(row[i],T[i][j])for i in range(3))==z
 for i,j in itertools.product(range(2),repeat=2):assert a.total(a.mul(E[i][h],T[h][j])for h in range(3))==(o if i==j else z)
 for i,j in itertools.product(range(3),repeat=2):assert a.sub(o if i==j else z,a.total(a.mul(T[i][h],E[h][j])for h in range(2)))==a.mul((vF,vG,z)[i],row[j])
 src=json.load(open(ROOT/'work/A_zero_C_equals_u_all_ratio_original_Q_four.json'));Q=[[a.decode(v)for v in rr]for rr in src['actual_original15Q']]
 for j in range(10):assert a.total(a.mul(weights[h],Q[h][j])for h in range(15))==(row[(6,8,9).index(j)]if j in(6,8,9)else z)
 for rr in T+E+[row,weights,[vF,vG]]:
  for p,d in rr:a.unit(d)
 out={'status':'ACTUAL_KJHL_UNIT_AS_BETA_LINEAR_ROW_HAS_UNIMODULAR_F_G_PAIR_AND_FULL_TWO_KERNEL','scope':'C=u,currentn/u,othernonzerok,KJHLunit;ASbeta!=0','actual_positive_original15Q_beta_linear_weights':list(map(a.encode,weights)),'actual_F_G_beta_linear_row':list(map(a.encode,row)),'actual_F_G_pair_Bezout':[a.encode(vF),a.encode(vG)],'actual_F_G_beta_from_free_t_beta_kernel':[[a.encode(v)for v in rr]for rr in T],'actual_free_t_beta_extractor':[[a.encode(v)for v in rr]for rr in E],'all_two_zero_four_extractor_nine_coverage_and10_original_Q_coefficients_exact':True,'no_P10_or_n_plus_u2_inverse':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_equals_u_KJHL_unit_beta_pair_kernel.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_CU_KJHL_UNIT_BETA_PAIR_FULL_TWO_KERNEL',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
