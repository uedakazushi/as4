"""Two full QQ identities exclude every proper Delta=0,Z-unit AS candidate."""
import signal,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive

def original_scalar_sources_and_unit_bridges(previous216):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('h','p','k'));h,p,k=a.C.gens();physical=previous216['fresh_original_kappa_hps_sources'];rank=previous216['fresh_entire_Delta_zero_Z_unit_patch_free_rank2_all_h_linear_sources_and_true_action'];a.units=[fmpq_mpoly(s,a.C)for s in physical['working_unit_texts']];a.units.append(fmpq_mpoly(rank['actual_J_AS_unit_text'],a.C));rows={};source_records=[]
    def remove_units(P):
        before=P;U=a.o
        for z in a.units:
            while P and not P.is_constant()and not P%z:P=P//z;U=a.pmul(U,z)
        assert a.pmul(P,U)==before;a.unit(U);return P,U
    def normal(P):
        P,U=remove_units(P);F=primitive(a,P);sc=P.leading_coefficient()/F.leading_coefficient();assert a.bound(F*sc)==P;return F,U,sc
    for idx in [-1,11,2,5,6,15]:
        r=next(r for r in rank['actual_all_H3_and_twelve_Nec_P_h_linear_frames']if r['source_index']==idx);F=a.decode(r['actual_final_h_linear_fraction']);a.unit(F[1]);P,U,sc=normal(F[0]);rows[idx]=P;source_records.append({'source_index':idx,'actual_original_h_linear_fraction':a.encode(F),'actual_primitive_h_linear_text':str(P),'actual_removed_AS_unit_text':str(U),'actual_numeric_scale':str(sc)})
    Lexact=a.bound(-(rows[2]+rows[6])/6);assert a.pmul(-3*k-7,Lexact)==rows[2]and a.pmul(3*k+1,Lexact)==rows[6];L,LU,Lscale=normal(Lexact)
    T39,TU=remove_units(a.bound(rows[15]-rows[5]));Traw=a.bound(T39+2*rows[11]);T=primitive(a,Traw);Tscale=Traw.leading_coefficient()/T.leading_coefficient();assert T.degrees()==(1,6,37);Tgamma=a.bound(TU*Tscale);a.unit(Tgamma)
    assert a.pmul(Tgamma,T)==a.bound(rows[15]-rows[5]+2*a.pmul(TU,rows[11]))
    def wedge(A,B):
        LA,LB=coefficient(a,A,0,1),coefficient(a,B,0,1);g=LA.gcd(LB);wa,wb=LA//g,LB//g;S=a.bound(a.pmul(wa,B)-a.pmul(wb,A));assert S and not S.degrees()[0];F,U,sc=normal(S);gamma=a.bound(a.pmul(g,U)*sc)
        raw=a.bound(a.pmul(LA,B)-a.pmul(LB,A));assert a.pmul(gamma,F)==raw
        return F,{'actual_A_text':str(A),'actual_B_text':str(B),'actual_B_positive_weight_text':str(wa),'actual_A_positive_weight_text':str(-wb),'actual_removed_AS_unit_text':str(U),'actual_numeric_scale':str(sc),'actual_primitive_scalar_text':str(F),'actual_raw_wedge_multiplier_text':str(gamma),'actual_raw_wedge_text':str(raw)}
    pairs=[(rows[11],rows[5]),(L,rows[5]),(rows[-1],rows[11]),(rows[-1],L),(rows[-1],rows[5]),(rows[11],L)];scalars=[];records=[]
    for A,B in pairs:
        F,r=wedge(A,B);scalars.append(F);records.append(r)
    U,Ubridge=wedge(rows[11],T);assert U.degrees()==(0,7,44)
    a1,a0=coefficient(a,rows[11],0,1),coefficient(a,rows[11],0,0);closed_sources=[a1,a0,scalars[1],scalars[3]]
    signal.alarm(0);assert time.monotonic()-st<120
    return {'actual_original_primitive_h_linear_sources':source_records,'actual_common_necessary_L_exact_text':str(Lexact),'actual_common_necessary_L_primitive_text':str(L),'actual_common_L_removed_AS_unit_text':str(LU),'actual_common_L_numeric_scale':str(Lscale),'actual_low_P37_unit_text':str(T),'actual_low_P37_bridge_AS_unit_multiplier_text':str(Tgamma),'actual_low_P37_bridge_Nec11_multiplier_text':str(2*TU),'actual_six_scalar_necessary_texts':list(map(str,scalars)),'actual_six_scalar_positive_derivations':records,'actual_U_parameter_scalar_text':str(U),'actual_U_raw_bridge':Ubridge,'actual_linear11_leading_text':str(a1),'actual_linear11_constant_text':str(a0),'actual_closed_linear11_LC_zero_four_scalar_source_texts':list(map(str,closed_sources)),'working_unit_texts':list(map(str,a.units)),
        'logical_unit_bridge':'Tgamma*Tlow=Pprimitive-Nec5+2*TU*Nec11 with Tgamma/TU known AS units. Thus Tlow is a physical actual-P unit at every AS. U raw bridge is Gamma*U=a1*Tlow-Tlow_hcoef*Nec11. No assumption that U or a1 is a unit. If U=0 at AS, Tlow unit forces a1=0 and Nec11 then forces a0=0.',
        'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}

def fixed_two_scalar_identities(sources,Uweights,Dweights):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('h','p','k'));h,p,k=a.C.gens();plane=fmpq_mpoly_ctx.get(('p','k'));a.units=[fmpq_mpoly(s,a.C)for s in sources['working_unit_texts']]
    def lift(text):
        P=fmpq_mpoly(text,plane);return a.bound(a.C.from_dict({(0,int(m[0]),int(m[1])):q for m,q in P.to_dict().items()}))
    S=[a.bound(fmpq_mpoly(s,a.C))for s in sources['actual_six_scalar_necessary_texts']];WU=[lift(s)for s in Uweights['actual_positive_weights']];assert len(WU)==len(S)==6
    U=a.bound(fmpq_mpoly(sources['actual_U_parameter_scalar_text'],a.C));assert U==lift(Uweights['actual_target_text']);total=a.z
    for P,W in zip(S,WU):total=a.bound(total+a.pmul(P,W))
    assert total==U
    D=a.o;factor_records=[]
    for text in Dweights['actual_target_base_AS_unit_factors']:
        P=a.bound(fmpq_mpoly(text,a.C));assert all(not m[0]for m in P.to_dict());audit=a.unit(P);D=a.pmul(D,P);factor_records.append({'actual_factor_text':str(P),'actual_proved_workingunit_audit':audit})
    assert D==lift(Dweights['actual_target_text']);a.unit(D)
    C=[a.bound(fmpq_mpoly(s,a.C))for s in sources['actual_closed_linear11_LC_zero_four_scalar_source_texts']];WD=[lift(s)for s in Dweights['actual_positive_weights']];assert len(C)==len(WD)==4;closed_total=a.z
    for P,W in zip(C,WD):closed_total=a.bound(closed_total+a.pmul(P,W))
    assert closed_total==D;signal.alarm(0);assert time.monotonic()-st<120
    return {'actual_six_original_scalar_source_texts':list(map(str,S)),'actual_U_text':str(U),'actual_fixed_positive_U_weights':list(map(str,WU)),'actual_four_closed_LC_zero_scalar_source_texts':list(map(str,C)),'actual_base_AS_unit_product_text':str(D),'actual_base_AS_unit_factor_audits':factor_records,'actual_fixed_positive_base_unit_weights':list(map(str,WD)),'all_two_full_QQ_positive_identities_exact':True,
        'all_closed_entire_proper_Delta_zero_Z_unit_original_AS_empty':True,'proper_Z_unit_Delta_is_AS_unit':True,
        'logical_AS_exclusion':'At any original properDelta0Zunit AS point all six scalar sources vanish, so the first full QQ identity gives U=0. The checked raw bridge and physical Tlow unit force linear11 a1=0, then its necessity gives a0=0. The remaining two closed scalar sources also vanish, so the second full QQ identity gives D=0. D is a checked product of17 adopted base AS units, contradiction. No unknown h leading coefficient or parameter norm inverted.',
        'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st}
