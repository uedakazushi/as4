"""Literal positive scalar identity excluding actual r^2-r+1 on global H0.
The original parents and every root of both quadratic relations are retained.
"""
import signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,finish
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_r_cyclotomic_six_five_original_parent_scalar_n_minus_two_cubed_QQ_weights.json.gz'

def five_original_parent_n_minus_two_cubed_unit(previous,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('n','s','r','l','k'));n,s,r,l,k=a.C.gens();old=a.bound
    def bound(P):
        P=old(P)
        assert all(2*int(m[1])+int(m[2])+int(m[3])<=100 and int(m[2])+int(m[3])<=100 for m in P.to_dict()),'original physical degree cap'
        return P
    a.bound=bound
    source=previous['fresh_five_parent_scalar_and_known_unit_primitive_n_leading_source'];P=[bound(fmpq_mpoly(z,a.C))for z in source['actual_five_original_parent_scalar_sources']];W=[bound(fmpq_mpoly(z,a.C))for z in fixed['actual_literal_five_QQ_weights']];T=bound(fmpq_mpoly(fixed['actual_known_AS_unit_target'],a.C));assert len(P)==len(W)==5 and T==(n-2)**3
    inp=sum(len(Q.to_dict())for Q in P+W+[T]);refs=0;full=a.z;products=[]
    for V,Q in zip(P,W):
        H=a.pmul(V,Q);refs+=len(H.to_dict());assert refs+inp<=100000;products.append(str(H));full=bound(full+H)
    f=bound(k*k+2*k-1);g=bound(r*r-r+1);Qf,R=divmod(full-T,f);Qg,rem=divmod(R,g);bound(Qf);bound(Qg);bound(rem);assert not rem,'literal whole original parent positive unit identity failed';Uf=a.pmul(f,Qf);Ug=a.pmul(g,Qg);assert bound(T+Uf+Ug)==full
    known=bound(n*r-r*r-r-1);bridge=bound(r*(n-2)-g);assert known==bridge;phase=refs+inp+sum(len(Q.to_dict())for Q in[full,Qf,Qg,Uf,Ug,known,bridge]);assert phase<=100000
    return finish(a,st,{'actual_five_original_scalar_sources':list(map(str,P)),'actual_literal_five_QQ_weights':list(map(str,W)),'actual_full_unreduced_source_products':products,'actual_known_AS_unit_target':str(T),'actual_full_unreduced_weighted_sum':str(full),'actual_full_original_k_relation':str(f),'actual_full_original_r_relation':str(g),'actual_full_original_k_relation_correction':str(Qf),'actual_full_original_r_relation_correction':str(Qg),'actual_all_unreduced_reference_terms':refs,'actual_all_source_weight_target_input_terms':inp,'actual_full_phase_reference_input_output_terms':phase,'actual_prior248_known_AS_unit':str(known),'actual_closed_unit_graph_r_times_n_minus_two_minus_g':str(bridge),'all_closed_H_zero_r_squared_minus_r_plus_one_original_AS_empty':True,'r_squared_minus_r_plus_one_AS_unit_on_entire_original_closed_H_zero_AS_domain':True})
