"""C0 kK!=0 actual AS equations have one beta phase, all regular u.
Two elementary positive row combinations and the closed-u Bezout produce
three working-unit pivots, then all original15Q and actual principalP.
"""
import itertools,json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();K=u*u*k-k*k-k-1;a.units.extend([k,K]);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_zero_nonzero_k_AS_linear.json'));q=json.load(open(ROOT/'work/A_zero_C_zero_all_ratio_original_Q_four.json'));pp=json.load(open(ROOT/'work/A_zero_C_zero_actual_principal_P_four.json'));L=[[a.decode(v)for v in row]for row in x['actual_linear_rows']];W=[[a.decode(v)for v in row]for row in x['actual_positive_original15Q_blinear_weights']];c=a.poly(3*(u*u+1)/4);M=[a.sub(v,a.mul(c,w))for v,w in zip(L[9],L[5])];MW=[a.sub(v,a.mul(c,w))for v,w in zip(W[9],W[5])];assert M[2]==z;alpha=a.mul(M[0],a.inv(L[1][0]));FR=[a.sub(v,a.mul(alpha,w))for v,w in zip(M,L[1])];FW=[a.sub(v,a.mul(alpha,w))for v,w in zip(MW,W[1])];assert FR[0]==FR[2]==z and FR[1]==a.poly(4*n*k*(u*u-1)**3);iv=a.inv(FR[1]);FR=[a.mul(v,iv)for v in FR];FW=[a.mul(v,iv)for v in FW];f=FR[3];d=a.mul(L[1][3],a.inv(L[1][0]));globalG=json.load(open(ROOT/'work/A_zero_C_zero_K_unit_global_G_two_source.json'));G=list(map(a.decode,globalG['actual_Glinear_row']));GW=list(map(a.decode,globalG['actual_positive_original15Q_b_times_Glinear_weights']));T=[a.sub(f,d),a.neg(f),z,o];T[2]=a.neg(a.total(a.mul(G[h],T[h])for h in(0,1,3)))
 for row in(FR,G,L[1]):assert a.total(a.mul(v,w)for v,w in zip(row,T))==z
 original=[[a.decode(v)for v in row]for row in q['actual_original15Q']];columns=[3,6,8,9]
 for j in range(10):assert a.total(a.mul(FW[i],original[i][j])for i in range(15))==(FR[columns.index(j)]if j in columns else z)
 scalarL=[a.total(a.mul(v,w)for v,w in zip(row,T))for row in L];mon2=list(itertools.combinations_with_replacement(range(4),2));tt=[a.mul(T[i],T[j])for i,j in mon2];scalarQ=[a.total(a.mul(v,w)for v,w in zip(row,tt))for row in original];P={tuple(m):a.decode(c)for m,c in pp['actual_normalized_principal_P']};LP=[P.get(tuple((2 if j==3 else 0)+int(i==j)for j in range(4)),z)for i in range(4)];scalarP=a.total(a.mul(v,w)for v,w in zip(LP,T))
 out={'status':'C_ZERO_K_UNIT_ORIGINAL_AS_NECESSARY_ONE_BETA_SOURCE_ALL_CLOSED_U','actual_positive_original15Q_b_times_Flinear_weights':list(map(a.encode,FW)),'actual_unit_Flinear_row':list(map(a.encode,FR)),'actual_four_phases_from_beta_source':list(map(a.encode,T)),'actual_ten_beta_linear_scalar_necessary_equations':list(map(a.encode,scalarL)),'actual_original15Q_scalar_necessary_equations':list(map(a.encode,scalarQ)),'actual_normalized_principal_P_equals_scalar_times_beta_cube':a.encode(scalarP),'all_three_workingunit_pivot_and_ten_positive_Flinear_coefficients_exact':True,'no_extra_parameter_or_u_poles':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_C_zero_K_unit_AS_one_source.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_C0_K_UNIT_AS_ONE_SOURCE',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True)
 for label,rows in(('L',scalarL),('Q',scalarQ),('P',[scalarP])):
  for i,(p,d)in enumerate(rows):print('SCALAR',label,i,'numerator_factors',p.factor(),'denominator_factors',d.factor(),flush=True)
 return out
if __name__=='__main__':run()
