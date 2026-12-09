"""Entire proper Z=0: a physical Delta-unit quartic coordinate and four-coefficient scalar frame."""
import hashlib,json,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive,finish

def digest(value):
    return hashlib.sha256(json.dumps(value,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def graphs_and_scalar_frames(previous):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('p','q','k'));p,q,k=a.C.gens();plain=a.bound;maximum_k=[0];maximum_p=[0]
    def bounded(P):
        P=plain(P)
        for mo in P.to_dict():
            kw=4*int(mo[1])+int(mo[2]);pw=int(mo[0])+2*int(mo[1]);maximum_k[0]=max(maximum_k[0],kw);maximum_p[0]=max(maximum_p[0],pw);assert kw<=100 and pw<=100
        return P
    a.bound=bounded;a.units=[p,p+1,2*p-1,q];d=a.bound((2*p-1)*(p+1));Q4=a.bound(d*(k**4+4*k*k-1)-4*p*p);graph=a.bound(Q4-q);H=a.norm(graph,d);assert coefficient(a,H[0],2,4)==H[1]
    g=arithmetic(('p','c','k'));gp,gc,gk=g.C.gens();gt=gk*gk+1;C=g.bound(gt*gt-4);R=g.bound(gt*gt+2*gt-4);Z=g.bound(2*gp*gp*gk*gk+2*gp*gc+(gp-1)*gt);Delta_c=g.bound(g.pmul(C,gp)-g.pmul(R,gc));Q=g.bound((2*gp-1)*(gp+1)*(gk**4+4*gk*gk-1)-4*gp*gp)
    assert g.bound(g.pmul(gt,Q)-2*g.pmul(gp,Delta_c))==g.pmul(R,Z)
    old=arithmetic(('ell','p','k'));scalar=previous['fresh_exact_quadratic_AS_unit_identity_and_local_intersection_weighted_fiber_bound'];texts=[('F',scalar['actual_F_text']),('G',scalar['actual_G_text'])]+[(r['actual_original_source_pair'],r['actual_original_parameter_minor_text'])for r in previous['fresh_scalar_k30_monic_unit_end_one_parameter_free_envelope_and_five_actual_minor_frames']['actual_five_parameter_minor_sources_and_k29_frames']]
    def project(text):
        P=fmpq_mpoly(text,old.C);assert all(not mo[0]for mo in P.to_dict());return a.bound(a.C.from_dict({(int(mo[1]),0,int(mo[2])):v for mo,v in P.to_dict().items()}))
    def normal(F):
        before=F;U=a.o
        for u in a.units:
            while F[0]and not F[0].is_constant()and not F[0]%u:F=a.norm(F[0]//u,F[1]);U=a.pmul(U,u)
        assert a.mul(F,a.poly(U))==before;a.unit(U);a.unit(F[1]);return F,U
    def reduce(F):
        steps=[]
        while F[0]and F[0].degrees()[2]>=4:
            before=F;degree=int(F[0].degrees()[2]);w=a.mul(a.norm(coefficient(a,F[0],2,degree),F[1]),a.poly(k**(degree-4)));F=a.sub(F,a.mul(w,H));assert a.add(F,a.mul(w,H))==before;F,U=normal(F)
            steps.append({'actual_monic_Q4_graph_weight':a.encode(w),'actual_base_AS_unit_content_removed_text':str(U),'actual_new_fraction_sha256':digest(a.encode(F))})
        F,U=normal(F);return F,U,steps
    records=[]
    for owner,text in texts:
        raw=project(text);F,U,steps=reduce(a.poly(raw));initial=F
        for power in range(4):
            S,V,ops=reduce(a.mul(initial,a.poly(k**power)));P=primitive(a,S[0])if S[0]else S[0]
            records.append({'owner':owner,'actual_original_scalar_text':str(raw),'actual_initial_positive_Q4_steps':steps if power==0 else None,'actual_true_kappa_power':power,'actual_true_kappa_positive_Q4_steps':ops,'actual_base_unit_removed_text':str(V),'actual_final_fraction':a.encode(S),'actual_primitive_scalar_necessity_text':str(P)})
    assert len(records)==28 and all(not a.decode(r['actual_final_fraction'])[0]or a.decode(r['actual_final_fraction'])[0].degrees()[2]<=3 for r in records)
    coefficients=[a.norm(coefficient(a,H[0],2,j),H[1])for j in range(5)];assert coefficients[4]==a.O
    for F in coefficients:
        a.unit(F[1]);assert all(not mo[2]for P in F for mo in P.to_dict())
    assert a.total(a.mul(v,a.poly(k**j))for j,v in enumerate(coefficients))==H
    actions=[]
    for power in range(4):
        col=[a.Z for j in range(4)]
        if power<3:col[power+1]=a.O
        else:col=[a.neg(v)for v in coefficients[:4]]
        actual=a.sub(a.poly(a.pmul(k,k**power)),a.total(a.mul(v,a.poly(k**j))for j,v in enumerate(col)));w=a.Z if power<3 else a.O;assert actual==a.mul(w,H)
        actions.append({'basis_kappa_power':power,'actual_true_kappa_column':list(map(a.encode,col)),'actual_monic_Q4_reconstruction_weight':a.encode(w)})
    out={'all_physical_Z_Delta_Q4_graph_coefficients_exact':True,'actual_physical_identity':{'actual_Z_text':str(Z),'actual_Delta_times_c_text':str(Delta_c),'actual_Q4_text':str(Q),'identity':'t*Q4-2p*(C*p-R*c)=R*Z','on_Z_zero_physical_q_unit_formula':'q=Q4=(2*p*c/t)*Delta'},'actual_Q4_text':str(Q4),'actual_physical_q_graph_text':str(graph),'actual_monic_kappa4_fraction':a.encode(H),'actual_all5_pure_base_monic_coefficients':list(map(a.encode,coefficients)),'actual_base_AS_unit_texts':list(map(str,a.units)),'actual_all7_scalar_and28_true_kappa_necessary_frames':records,'actual_true_kappa_all4_columns':actions,'all_full_positive_original_scalar_and_true_kappa_reconstructions_exact':True,'global_free_kappa_rank_over_p_q_unit_base_before_extra_AS_filters':4,'fixed_p_physical_Q4_normalized_AS_fiber_bound_both_u_per_sign':16,'native_max_original_kappa_weight_4dq_plus_dk':maximum_k[0],'native_max_original_p_weight_dp_plus_2dq':maximum_p[0],'no_kappa_constant_or_unknown_parameter_norm_assumed_unit':True,'graph_native_products':g.products,'graph_native_max_degrees':g.maxdegrees,'graph_native_max_coefficient_bits':g.maxbits}
    return finish(a,st,out)
