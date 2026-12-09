"""Global proper Delta-unit: the actual kappa graph and a free rank-three base hypersurface."""
import json,time,signal,resource,hashlib
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient

def global_free3(previous215):
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic()
    def timed(s,f):raise TimeoutError('meaningful stage120')
    signal.signal(signal.SIGALRM,timed);signal.alarm(120);a=arithmetic(('n','r','c','t','v','k'));n,r,c,t,v,k=a.C.gens();x=previous215;ob=a.bound;maxweight=0
    def bound(P):
     nonlocal maxweight
     ob(P)
     for m in P.to_dict():
      w=2*int(m[3])+6*int(m[4])+int(m[5]);maxweight=max(maxweight,w);assert w<=100,'original kappa weighted degree exceeds100';assert int(m[1])+int(m[4])<=100,'original r weighted degree exceeds100'
     return P
    a.bound=bound;D=a.bound((r-1)*(t*t-4)-2*t);U=a.bound(t*((t-2)*r+(t-1)*(t+2)));N=a.bound(U+v);F=a.bound(a.pmul(D,k)-N);Q2=a.bound(k*k-t+1);G=a.bound(a.pmul(N,N)-a.pmul(t-1,a.pmul(D,D)));assert F==fmpq_mpoly(x['actual_reduced_V_graph_relation_text'],a.C);a.units=[r,t,t-1,v,D]
    assert a.bound(a.pmul(a.pmul(D,D),Q2)-a.pmul(F,a.bound(a.pmul(D,k)+N)))==G;K=a.norm(N,D);assert a.sub(a.mul(K,K),a.poly(t-1))==a.norm(G,a.pmul(D,D))
    def actual_sub(Fold):
     P,Q=Fold;assert not P or P.degrees()[5]<=1;assert all(not m[0]and not m[5]for m in Q.to_dict());a.unit(Q);P0,P1=coefficient(a,P,5,0),coefficient(a,P,5,1);raw=a.bound(a.pmul(P0,D)+a.pmul(P1,N));identity_left=a.bound(a.pmul(D,P)-raw);assert identity_left==a.pmul(P1,F);image=a.norm(raw,a.pmul(D,Q));a.unit(image[1]);assert all(not m[0]and not m[5]for m in image[1].to_dict());assert not image[0]or not image[0].degrees()[5]
     return image,{'all_actual_linear_k_graph_coefficients_exact':True,'actual_graph_weight_text':str(P1),'actual_unreduced_graph_identity_sha256':hashlib.sha256(str(identity_left).encode()).hexdigest()}
    rows=[];necessities=[];status='RUNNING';error=None
    try:
     H,Hgraph=actual_sub(a.decode(x['actual_monic_n3_fraction']));assert coefficient(a,H[0],0,3)==H[1]
     for rec in x['actual_all15_P_unit_phase_free6_quadric_rows']:
      Q=a.bound(fmpq_mpoly(rec['actual_common_AS_unit_denominator_text'],a.C));coeffs=[];proofs=[]
      for text in rec['actual_six_free6_phase_coefficients']:
       Fnew,proof=actual_sub(a.norm(a.bound(fmpq_mpoly(text,a.C)),Q));assert not Fnew[0]or Fnew[0].degrees()[0]<=2;coeffs.append(a.encode(Fnew));proofs.append(proof)
      rows.append({'source_index':rec['source_index'],'actual_six_rank3_phase_coefficients':coeffs,'actual_linear_k_graph_proofs':proofs});print('GLOBAL_DELTA_K_GRAPH_FREE3_QUADRIC',rec['source_index'],a.products,a.maxdegrees,maxweight,round(time.monotonic()-st,3),flush=True)
     for rec in x['actual_all16_free6_parameter_necessities']:
      Fnew,proof=actual_sub(a.decode(rec['actual_free6_parameter_necessity']));assert not Fnew[0]or Fnew[0].degrees()[0]<=2;necessities.append({'source_index':rec['source_index'],'actual_rank3_parameter_necessity':a.encode(Fnew),'actual_linear_k_graph_proof':proof});print('GLOBAL_DELTA_K_GRAPH_FREE3_NEC',rec['source_index'],a.products,a.maxdegrees,maxweight,round(time.monotonic()-st,3),flush=True)
     T,Tgraph=actual_sub(a.decode(x['actual_free6_parameter_P_unit_target']));assert T[0]and T[0].degrees()[0]<=2
     actions=[]
     for j in range(3):
      before=a.poly(n**(j+1));A=before;steps=[]
      while A[0]and A[0].degrees()[0]>=3:
       degree=int(A[0].degrees()[0]);W=a.mul(a.norm(coefficient(a,A[0],0,degree),A[1]),a.poly(n**(degree-3)));old=A;A=a.sub(A,a.mul(W,H));assert a.add(A,a.mul(W,H))==old;steps.append({'actual_monic_n3_weight':a.encode(W)})
      a.unit(A[1]);actions.append({'basis_n_power':j,'actual_true_n_action':a.encode(A),'actual_positive_n3_steps':steps})
     status='ACTUAL_DELTA_NONZERO_KAPPA_GRAPH_HYPERSURFACE_FREE3_ALL90_Q_16_NEC_P_TRUE_N_ACTION_NATIVE_PASS'
    except Exception as e:status='STOP_RESOURCE_OR_ALGORITHM_GATE';error={'type':type(e).__name__,'message':str(e)}
    finally:
     signal.alarm(0);out={'status':status,'error':error,'scope':'Algebraic actual Delta-nonzero graph; all properAS scope only after adopted219 global Deltaunit. Retain actual kappa with full original linear graph and Q2-equivalent base hypersurface; no unknown norm inverted or auxiliary kappa renaming. Additional original parameter necessities/Punit/workingunits remain necessary. Not AS sufficiency/globalproperASempty.','actual_Delta_text':str(D),'actual_U_text':str(U),'actual_kappa_fraction':a.encode(K),'actual_linear_kappa_graph_text':str(F),'actual_k2_relation_text':str(Q2),'actual_base_hypersurface_text':str(G),'actual_monic_n3_rank3_fraction':a.encode(H)if'H'in locals()else None,'actual_monic_n3_graph_proof':Hgraph if'Hgraph'in locals()else None,'actual_all15_rank3_quadrics':rows,'actual_all16_rank3_parameter_necessities':necessities,'actual_rank3_parameter_P_unit_target':a.encode(T)if'T'in locals()else None,'actual_P_graph_proof':Tgraph if'Tgraph'in locals()else None,'actual_true_n_rank3_actions':actions if'actions'in locals()else None,'actual_base_localization_unit_texts':list(map(str,a.units)),'free_base_hypersurface_rank':3,'all_closed_proper_normalized_AS_fiber_bound_both_u_per_sign_over_fixed_r_c_t_V':6,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'native_max_original_kappa_weighted_degree_budget':maxweight,'seconds':time.monotonic()-st};print('GLOBAL_DELTA_K_GRAPH_FREE3_FINISH',status,error,a.products,a.maxdegrees,a.maxbits,maxweight,time.monotonic()-st,flush=True)

    assert out['error'] is None,out['error']
    return out
