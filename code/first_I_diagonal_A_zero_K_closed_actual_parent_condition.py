"""Actual positive Q consequence on K=u^2*k-k^2-k-1=0.
No global inversion of k or k^2+1; the relevant units are derived ON K=0.
"""
import json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.extend([C,u-C]);z,o=a.Z,a.O;x=json.load(open(ROOT/'work/A_zero_C_unit_quadric_unit_frame.json'));q=json.load(open(ROOT/'work/A_zero_C_unit_original_Q_four.json'));R=[[a.decode(v)for v in row]for row in x['actual_quadric_rows']];W=[[a.decode(v)for v in row]for row in x['actual_positive_original15Q_weights']];factor=a.poly((u*u+2)/2);E=[a.sub(v,a.mul(factor,w))for v,w in zip(R[4],R[3])];EW=[a.sub(v,a.mul(factor,w))for v,w in zip(W[4],W[3])];K=u*u*k-k*k-k-1;S=n*u*k+C*(3*k*k+3*k+1);U=C*u*(u*u+1)*(u*u-1)**2*(u-C)**2;scale=a.poly(U*(k-1));a.unit(scale[0]);a.unit(scale[1]);A=a.mul(E[3],a.inv(a.poly(K)));B=a.mul(E[6],a.inv(a.poly(K)));H=a.mul(a.sub(E[9],a.mul(scale,a.poly(S))),a.inv(a.poly(K)))
 for c in (A,B,H):a.unit(c[1])
 assert all(not c[0]for j,c in enumerate(E)if j not in (3,6,9));assert a.mul(a.poly(K),A)==E[3]and a.mul(a.poly(K),B)==E[6];assert a.add(a.mul(scale,a.poly(S)),a.mul(a.poly(K),H))==E[9]
 original=[[a.decode(c)for c in row]for row in q['actual_original15Q']]
 for j in range(10):assert a.total(a.mul(w,original[i][j])for i,w in enumerate(EW))==E[j]
 units={'k_inverse_relation':k*(u*u-k-1)-1,'u2_minus3_relation':k*(u*u-3)-(k-1)**2,'k2_plus1_relation':k*(u*u-1)-(k*k+1),'k2_plus_k_plus1_relation':k*u*u-(k*k+k+1),'u2_plus1_relation':k*(u*u+1)-(k+1)**2};assert all(v==K for v in units.values())
 out={'status':'ON_K_ZERO_ORIGINAL_AS_NECESSARY_N_U_K_PLUS_C_TIMES_3K2_3K_1_ZERO','actual_K':a.encode(a.poly(K)),'actual_AS_necessary_parent_scalar':a.encode(a.poly(S)),'actual_positive_original15Q_weights':list(map(a.encode,EW)),'actual_quadric_consequence_coefficients':list(map(a.encode,E)),'actual_K_divided_S_b_and_F_b_coefficients':[a.encode(A),a.encode(B)],'actual_b2_K_quotient':a.encode(H),'actual_unit_b2_parent_scalar_multiplier':a.encode(scale),'actual_all_five_derived_unit_relations_equal_K':{name:a.encode(a.poly(v))for name,v in units.items()},'all10_original_positive_Q_and_all_parameter_congruence_coefficients_exact':True,'scope':'C*(u-C)unit,n!=-1,0,1,3,regularu,k2!=1,K0. ASbeta!=0forcesS0. Thenkunitandk2+1,u2-3,k2+k+1unitderivefromKandstructuralunits;R=3k2+3k+1unitfollowsS0andn,u,k,Cnonzero. TheseunitsareNOTclaimedgloballyoffK.','native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/A_zero_K_closed_actual_parent_condition.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_K_ZERO_ACTUAL_AS_PARENT_CONDITION',a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out
if __name__=='__main__':run()
