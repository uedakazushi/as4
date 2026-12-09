"""Proper Delta zero: primitive scalar wedges and finite phase fibers."""
import signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive

def coprime_scalar_frames(previous):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('h','p','k'));h,p,k=a.C.gens()
    physical=previous['fresh_original_kappa_hps_sources'];rank=previous['fresh_entire_Delta_zero_Z_unit_patch_free_rank2_all_h_linear_sources_and_true_action']
    a.units=[fmpq_mpoly(s,a.C)for s in physical['working_unit_texts']];a.units.append(fmpq_mpoly(rank['actual_J_AS_unit_text'],a.C))
    rows={};source_records=[]
    def normal(P):
        before=P;U=a.o
        for z in a.units:
            while P and not P.is_constant()and not P%z:P=P//z;U=a.pmul(U,z)
        assert a.pmul(P,U)==before;a.unit(U)
        F=primitive(a,P);scale=P.leading_coefficient()/F.leading_coefficient();assert a.bound(F*scale)==P
        return F,U,scale
    for idx in [11,2,5,6]:
        r=next(r for r in rank['actual_all_H3_and_twelve_Nec_P_h_linear_frames']if r['source_index']==idx)
        F=a.decode(r['actual_final_h_linear_fraction']);a.unit(F[1]);P,U,scale=normal(F[0]);rows[idx]=P
        source_records.append({'source_index':idx,'actual_original_h_linear_fraction':a.encode(F),'actual_primitive_h_linear_text':str(P),'actual_removed_AS_unit_text':str(U),'actual_numeric_scale':str(scale)})
    L=a.bound(-(rows[2]+rows[6])/6)
    assert a.pmul(-3*k-7,L)==rows[2]and a.pmul(3*k+1,L)==rows[6]
    rows['common2and6']=L;scalar_records=[]
    for i,j in [(11,5),('common2and6',5)]:
        A,B=rows[i],rows[j];LA,LB=coefficient(a,A,0,1),coefficient(a,B,0,1);g=LA.gcd(LB);a.unit(g);wa,wb=LA//g,LB//g
        S=a.bound(a.pmul(wa,B)-a.pmul(wb,A));assert not S.degrees()[0]
        raw=a.bound(a.pmul(LA,coefficient(a,B,0,0))-a.pmul(coefficient(a,A,0,0),LB));assert a.pmul(S,g)==raw
        F,U,scale=normal(S);gamma=a.bound(a.pmul(g,U)*scale);a.unit(gamma);assert all(not m[0]for m in gamma.to_dict());assert a.pmul(gamma,F)==raw
        scalar_records.append({'source_indices':[i,j],'actual_h_linear_A_text':str(A),'actual_h_linear_B_text':str(B),'actual_A_h_coefficient_text':str(LA),'actual_A_constant_text':str(coefficient(a,A,0,0)),'actual_B_h_coefficient_text':str(LB),'actual_B_constant_text':str(coefficient(a,B,0,0)),'actual_LC_gcd_AS_unit_text':str(g),'actual_B_weight_text':str(wa),'actual_A_weight_text':str(-wb),'actual_primitive_scalar_text':str(F),'actual_raw_wedge_AS_unit_multiplier_text':str(gamma),'actual_raw_wedge_text':str(raw),'bidegrees_p_kappa':list(map(int,F.degrees()[1:]))})
    F,G=[fmpq_mpoly(r['actual_primitive_scalar_text'],a.C)for r in scalar_records]
    assert F.gcd(G)==a.o;assert [r['bidegrees_p_kappa']for r in scalar_records]==[[7,53],[6,56]]
    intersection=7*56+6*53;assert intersection==710
    Q=a.decode(rank['actual_reference_monic_h2_fraction']);assert coefficient(a,Q[0],0,2)==Q[1];a.unit(Q[1]);assert all(not m[0]for m in Q[1].to_dict())
    assert previous['all_closed_fixed_p_kappa_normalized_AS_fiber_bound_both_u_per_sign']==4
    assert previous['retained_entire_Z_zero_normalized_AS_bound']==1980 and previous['retained_entire_A_zero_finite_exception_envelope_bound']==34290
    assert 2*710==1420 and 1420+1980==3400 and 34290+1420==35710
    signal.alarm(0);assert time.monotonic()-st<120
    return {'actual_primitive_h_linear_necessity_records':source_records,'actual_common_necessary_L_text':str(L),'actual_coprime_factor_identity_text':'Nec2=-(3*kappa+7)*L,Nec6=(3*kappa+1)*L;L=-(Nec2+Nec6)/6,no unknown factor inverted',
        'actual_two_primitive_parameter_scalars_and_unit_raw_wedges':scalar_records,'full_QQ_parameter_gcd_is_one':True,'all_raw_wedge_multipliers_are_base_AS_units':True,'actual_global_patch_monic_h2_fraction':a.encode(Q),'projective_P1xP1_intersection_length_upper_bound':710,
        'local_phase_fiber_bridge':'At a finite AS base point, if any of three actual h-linear leading coefficients is nonzero, h is unique. Otherwise all six linear coefficients vanish; both raw wedges lie in m². Their explicitly checked multipliers are AS base units, so both primitive scalars lie in m². In the regular two-dimensional local ring their finite intersection quotient has length at least three, hence at least two. The actual monic h2 gives at most two h roots, so each h fiber is at most its local intersection length. Sum<=710,then2u=>1420/sign. This is a written local-ring argument from full native polynomial identities,not point sampling.',
        'all_closed_proper_Delta_zero_Z_unit_normalized_AS_bound_both_u_per_sign':1420,'all_closed_entire_proper_Delta_zero_normalized_AS_bound_both_u_per_sign':3400,'expanded_entire_A_zero_finite_exception_union_bound_both_u_per_sign':35710,
        'scope':'ONLY proper Delta0Zunit new1420;properDelta0Z0 covered by old entire Z0 bound1980. Enlarged exception is OLD34290 UNION new Delta0Zunit envelope;35710 is the enlarged union bound,not an improvement of the old34290 subset. NoASexistence/isoclass/entireDelta0ASempty claim.',
        'working_unit_texts':list(map(str,a.units)),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
