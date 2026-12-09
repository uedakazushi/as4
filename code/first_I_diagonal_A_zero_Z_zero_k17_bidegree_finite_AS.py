"""A global k17 unit-end frame and bidegree/fiber bound for all closed Z=0 AS."""
import hashlib,json,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive,finish

def digest(a,v):
    return hashlib.sha256(json.dumps(a.encode(v),sort_keys=True,separators=(',',':')).encode()).hexdigest()

def k17_unit_end_frame(fresh):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('ell','p','k'));ell,p,k=a.C.gens()
    a.units=[fmpq_mpoly(t,a.C)for t in fresh['working_unit_texts']];rows={r['source_index']:r for r in fresh['records']}
    original=a.decode(rows[1]['actual_ell_linear_fraction']);a.unit(original[1]);base=original[0]
    lc=coefficient(a,base,2,17);bar=coefficient(a,base,2,0);a.unit(lc);a.unit(bar)
    assert lc.degrees()==(0,9,0)and bar.degrees()==(1,5,0)
    assert lc==(2*p-1)**4*(p+1)**5/6
    assert bar==-ell*p**4*(p+1)/24
    H=a.norm(base,lc);coeffs=[a.norm(coefficient(a,base,2,j),lc)for j in range(18)]
    assert coeffs[17]==a.O;a.unit(coeffs[0][0]);a.unit(coeffs[0][1]);invc=a.Z
    for j in range(1,18):invc=a.sub(invc,a.mul(a.mul(coeffs[j],a.inv(coeffs[0])),a.poly(k**(j-1))))
    assert a.sub(a.mul(a.poly(k),invc),a.O)==a.neg(a.mul(a.inv(coeffs[0]),H))
    records=[]
    for idx in [11,15,2,5,6,7,8,9,12,13,14]:
        v=a.decode(rows[idx]['actual_ell_linear_fraction']);steps=[]
        while v[0]and v[0].degrees()[2]>=17:
            d=int(v[0].degrees()[2]);w=a.mul(a.norm(coefficient(a,v[0],2,d),v[1]),a.poly(k**(d-17)));before=v
            v=a.sub(v,a.mul(w,H));assert a.add(v,a.mul(w,H))==before;removed=a.o;pre=v
            for f in a.units:
                while v[0]and not v[0].is_constant()and not v[0]%f:
                    v=a.norm(v[0]//f,v[1]);removed=a.pmul(removed,f)
            assert a.mul(v,a.poly(removed))==pre;a.unit(removed);a.unit(v[1])
            steps.append({'actual_positive_weight':a.encode(w),'actual_AS_unit_removed_text':str(removed),'full_new_fraction_sha256':digest(a,v),'new_numerator_degrees':list(map(int,v[0].degrees()))})
        assert v[0].degrees()[2]<=16
        records.append({'source_index':idx,'positive_steps':steps,'actual_final_k_degree_at_most_16_fraction':a.encode(v),'original_P_unit_implication_preserved':idx==15})
    return finish(a,st,{'actual_original_linear_necessity_text':str(base),'actual_k17_leading_AS_unit_text':str(lc),'actual_k_zero_AS_unit_text':str(bar),
        'actual_monic_k17_necessity':a.encode(H),'actual_all_18_monic_coefficients':list(map(a.encode,coeffs)),'actual_inverse_k_action_polynomial_fraction':a.encode(invc),
        'records':records,'logical_bridge':'OnproperZ0oldell,p,p+1,2p-1ASunits;LC(2p-1)^4(p+1)^5/6andbar-ellp4(p+1)/24units. OverR=QQ[ell,p,(ell*p*(p+1)*(2p-1))^-1],monicHdefinesfreeRmodulebasis1,k,...,k16andkisinvertiblebyfullidentityk*inverse-1=-H/h0. ThisisNECESSARYhypersurfaceonly;additionalworkingunitlocalizationsnotclaimedfreeoverR. Fullpositivekdivision/unitcontentreplayofall11othernonzeroNec/PpreservesASimplications;allactualnumeratorkdegrees<=16,noforeignLCinverse.'})

def refined_bidegree_and_phase_fibers(fresh,minor_fresh):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('ell','p','k'));ell,p,k=a.C.gens();a.units=[fmpq_mpoly(t,a.C)for t in fresh['working_unit_texts']]
    row=next(r for r in fresh['records']if r['source_index']==1);P,den=a.decode(row['actual_ell_linear_fraction']);a.unit(den)
    r0,r1=coefficient(a,P,0,0),coefficient(a,P,0,1);Q=a.bound(fmpq_mpoly(fresh['actual_reference_Q0_text'],a.C));q0,q1,q2=[coefficient(a,Q,0,j)for j in range(3)]
    qw=a.pmul(r1,r1);pw=-a.bound(a.pmul(r1,q2)*ell+a.pmul(r1,q1)-a.pmul(q2,r0))
    raw=a.bound(a.pmul(q2,a.pmul(r0,r0))-a.pmul(q1,a.pmul(r0,r1))+a.pmul(q0,qw));assert a.bound(a.pmul(qw,Q)+a.pmul(pw,P))==raw
    F=raw;removed=a.o
    for f in a.units:
        while F and not F.is_constant()and not F%f:F=F//f;removed=a.pmul(removed,f)
    assert a.pmul(F,removed)==raw;a.unit(removed);F=primitive(a,F)
    G=a.bound(fmpq_mpoly(minor_fresh['records'][0]['actual_primitive_parameter_necessity_text'],a.C))
    assert F.degrees()==(0,15,30)and G.degrees()==(0,17,32);assert F.gcd(G)==a.o
    assert r0.degrees()==(0,9,17)and r1.degrees()==(0,7,15);assert r0.gcd(r1)==a.o
    pairs=15*32+30*17;bad=9*15+17*7;assert pairs==990 and bad==254
    bound=2*(pairs+bad);envelope=15480+16830+bound;assert bound==2488 and envelope==34798
    return finish(a,st,{'actual_reference_Q0_text':str(Q),'actual_linear_source_text':str(P),'actual_positive_Q0_weight_text':str(qw),'actual_positive_linear_weight_text':str(pw),
        'actual_AS_unit_removed_text':str(removed),'actual_new_parameter_necessity_F_text':str(F),'actual_old_parameter_necessity_G_text':str(G),
        'actual_parameter_pair_gcd_text':'1','actual_bad_fiber_r0_text':str(r0),'actual_bad_fiber_r1_text':str(r1),'actual_bad_fiber_gcd_text':'1',
        'P1_times_P1_all_closed_parameter_pair_bound':pairs,'P1_times_P1_bad_phase_fiber_pair_bound':bad,
        'all_closed_Z_zero_normalized_AS_candidate_bound_both_u_per_Nak_sign':bound,'entire_A_zero_finite_exception_envelope_bound_both_u_per_Nak_sign':envelope,
        'logical_bridge':'r1^2Q0+pw*actualR=knownASunit*F,soallASpairsF=G=0. Nativegcd1/bidegrees(15,30),(17,32)=>bihomogenizedP1xP1nocurvecommoncomponent,intersection990=>ALLaffineclosedpairs<=990. ActualR=r1ell+r0;outsidebadpairr1=0ellunique;onASbadpairr0=r1=0. Nativegcd1/bidegreesr0(9,17),r1(7,15)=>badpairs<=254. Retained205referenceell2leadingASunitonVunitpatch;212Vglobalunit=>atmost2elloneverypair. Thusnumber(p,k,ell)<=990+254;uniquephysicalr,c,n/normalizedphaseand2uroots=>2488/sign. NoASexistence/isoclasscount. CuZ0empty202/C0empty179andV0empty212=>wholeclosedVZsame2488. Retain203Cu15480/206badleading16830=>34798finiteEXCEPTIONenvelope;outsidepropercurve/globalAS4OPEN.'})
