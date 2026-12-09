"""Global proper A0: a rank-six coefficient algebra from actual units t and V.

Full original source identities and weighted degrees in the original kappa
are replayed.  Intermediate division traces are hashed after exact checking;
all final equations and the two genuine physical graph relations are retained.
"""
import hashlib,json,resource,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient

def global_free6(phase,p194):
    resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);st=time.monotonic();a=arithmetic(('n','r','c','t','v','k'));n,r,c,t,v,k=a.C.gens();old=arithmetic(('n','r','c','k'));original_bound=a.bound;max_original_k_budget=0

    def bound(P):
     nonlocal max_original_k_budget
     original_bound(P)
     for mo in P.to_dict():
      budget=2*int(mo[3])+6*int(mo[4])+int(mo[5]);max_original_k_budget=max(max_original_k_budget,budget);assert budget<=100 and int(mo[1])+int(mo[4])<=100
     return P
    a.bound=bound;Q2=a.bound(k*k-t+1)
    def embed(P):return a.bound(a.C.from_dict({(int(mo[0]),int(mo[1]),int(mo[2]),0,0,int(mo[3])):q for mo,q in P.to_dict().items()}))
    def epoly(text):return embed(fmpq_mpoly(text,old.C))
    def kred(P):
     before=P;W=a.z
     while P and P.degrees()[5]>=2:
      d=int(P.degrees()[5]);weight=a.pmul(coefficient(a,P,5,d),k**(d-2));W=a.bound(W+weight);P=a.bound(P-a.pmul(weight,Q2))
     assert a.bound(P+a.pmul(W,Q2))==before
     return P,W
    A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;V= a.bound(A*r-B);assert V==epoly(p194['fresh_actual_cubic_leading_and_monic_source']['actual_V_text']);V2,VQ=kred(V);D=a.bound((r-1)*(t*t-4)-2*t);U=a.bound(t*((t-2)*r+(t-1)*(t+2)));F=a.bound(V2-v);assert F==a.bound(k*D-U-v)
    a.units=[kred(epoly(s))[0]for s in phase['working_unit_texts']]+[t,t-1,v]
    oldH3=epoly(p194['fresh_actual_cubic_leading_and_monic_source']['actual_H3_text']);H32,H3Q=kred(oldH3);correction=a.bound(2*r*r*t*t*n**3);Npoly=a.bound(H32+a.pmul(correction,F));LC=coefficient(a,Npoly,0,3);assert LC==-2*r*r*t*t*v;a.unit(LC);N=a.norm(Npoly,LC);assert a.norm(coefficient(a,N[0],0,3),N[1])==a.O

    def reduce6(R):
     a.unit(R[1]);P,W=kred(R[0]);result=a.norm(P,R[1]);initial_weight=a.norm(W,R[1]);assert a.add(result,a.mul(initial_weight,a.poly(Q2)))==R;steps=[]
     while result[0]and result[0].degrees()[0]>=3:
      d=int(result[0].degrees()[0]);weight=a.mul(a.norm(coefficient(a,result[0],0,d),result[1]),a.poly(n**(d-3)));before=result;sub=a.sub(result,a.mul(weight,N));assert a.add(sub,a.mul(weight,N))==before
      P,W=kred(sub[0]);result=a.norm(P,sub[1]);kw=a.norm(W,sub[1]);assert a.add(result,a.mul(kw,a.poly(Q2)))==sub;a.unit(result[1]);steps.append({'actual_monic_n3_weight':a.encode(weight),'actual_k2_weight':a.encode(kw)})
     assert not result[0]or(result[0].degrees()[0]<=2 and result[0].degrees()[5]<=1)
     assert all(not mo[0]and not mo[5]for mo in result[1].to_dict());return result,{'actual_initial_k2_weight':a.encode(initial_weight),'positive_n3_k2_steps':steps}

    def compact_reduction(trace):
     return {'full_exact_positive_division_trace_sha256':hashlib.sha256(json.dumps(trace,sort_keys=True,separators=(',',':')).encode()).hexdigest(),'number_of_positive_n3_steps':len(trace['positive_n3_k2_steps']),'all_full_coefficient_identities_recomputed':True}
    rows=[]
    for rec in phase['records']:
     vals=[];ops=[]
     for co in rec['actual_new_quadratic_coefficients']:
      P,den=old.decode(co);assert den==old.o;R,op=reduce6(a.poly(embed(P)));vals.append(R);ops.append(compact_reduction(op))
     common=a.o
     for num,den in vals:common=a.pmul(common,den//common.gcd(den))
     a.unit(common);polys=[a.pmul(num,common//den)for num,den in vals];assert not polys[3]
     rows.append({'source_index':rec['source_index'],'actual_common_AS_unit_denominator_text':str(common),'actual_six_free6_phase_coefficients':list(map(str,polys)),'coefficient_positive_reductions':ops});print('GLOBAL_T_V_FREE6_Q_ROW',rec['source_index'],a.products,a.maxdegrees,a.maxbits,max_original_k_budget,time.monotonic()-st,flush=True)
    scalar=[]
    for idx,text in enumerate(p194['fresh_M_unit_unique_phase_and_parameter_necessities']['necessary_scalar_texts']):
     R,op=reduce6(a.poly(epoly(text)));scalar.append({'source_index':idx,'actual_free6_parameter_necessity':a.encode(R),'positive_reduction':compact_reduction(op)})
    T,Tops=reduce6(a.poly(epoly(p194['fresh_actual_proper_parameter_P_unit_bridge']['actual_parameter_P_unit_target_text'])));a.unit(T[1]);basis=[a.poly(n**i*k**j)for i in range(3)for j in range(2)];actions=[]
    for idx,b in enumerate(basis):
     Kr,Kops=reduce6(a.mul(a.poly(k),b));Nr,Nops=reduce6(a.mul(a.poly(n),b));KN,_=reduce6(a.mul(a.poly(k),Nr));NK,_=reduce6(a.mul(a.poly(n),Kr));assert KN==NK
     K2,_=reduce6(a.mul(a.poly(k*k),b));assert K2==a.mul(a.poly(t-1),b)
     actions.append({'basis_index':idx,'actual_true_k_action':a.encode(Kr),'actual_true_n_action':a.encode(Nr),'k_positive_reduction':Kops,'n_positive_reduction':Nops,'NK_equals_KN_and_K2_t_minus_one_exact':True})
    out={'status':'PROPER_ENTIRE_A0_GLOBAL_T_V_UNIT_FREE6_ALGEBRA_ALL90_Q_ALL16_NEC_ACTUAL_P_AND_TRUE_N_K_ACTIONS_NATIVE_PASS','scope':'Actualphysicalt=k²+1/globalunit194,v=V/globalunit212;actualkretained,Q2andVgraphfullyreplayed;H3correctedbyVgraphmakesn3LCbaseunit-2r²t²v. OverR=QQ[r,c,t,v,(r*t*(t-1)*v)^-1],Q2andmonicn3definefreeRrank6,basisn^i*k^j i<=2,j<=1,kunit. AdditionalactualVgraph/oldASunitgates/originalQ/actualPunitstillimposed,notASsufficiency. Everyclosedfixedr,c,t,vproperASfiber<=2k*3n*2u=12/sign/phaseunique. Noadditionalnormunitassumed. Weightedoriginalkbudget2dt+6dv+dk<=100andoriginalrdr+dv<=100guardedforALLnativepolys;noκrename/capbypass.',
    'actual_k2_relation_text':str(Q2),'actual_physical_V_text':str(V),'actual_V_k2_quotient_text':str(VQ),'actual_reduced_V_graph_relation_text':str(F),'actual_V_graph_linear_k_coefficient_text':str(D),'actual_V_graph_constant_part_text':str(U),'actual_original_H3_text':str(oldH3),'actual_original_H3_k2_weight_text':str(H3Q),'actual_H3_V_graph_correction_weight_text':str(correction),'actual_corrected_H3_text':str(Npoly),'actual_global_n3_base_leading_unit_text':str(LC),'actual_monic_n3_fraction':a.encode(N),'actual_all15_P_unit_phase_free6_quadric_rows':rows,'actual_all16_free6_parameter_necessities':scalar,'actual_free6_parameter_P_unit_target':a.encode(T),'actual_P_positive_reduction':compact_reduction(Tops),'actual_free6_basis':list(map(a.encode,basis)),'actual_true_k_n_actions':actions,'actual_working_unit_texts':list(map(str,a.units)),'all_closed_proper_normalized_AS_fiber_bound_both_u_per_sign_over_fixed_r_c_t_v':12,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'native_max_original_kappa_weighted_degree_budget':max_original_k_budget,'seconds':time.monotonic()-st};assert time.monotonic()-st<120;signal.alarm(0);print('PASS_GLOBAL_T_V_FREE6_ALL_ORIGINAL_Q_P_TRUE_ACTIONS',a.products,a.maxdegrees,a.maxbits,max_original_k_budget,time.monotonic()-st,flush=True);return out
