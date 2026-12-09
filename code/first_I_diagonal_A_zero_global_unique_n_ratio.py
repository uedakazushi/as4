"""Global proper parameter-unit gate and the unique intrinsic n/c ratio."""
import signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive,finish

INPUT='research_inputs/first_I_diagonal_A_zero_global_parameter_A_unit_two_QQ_weights_original_H3_inverse_phase_linear_all_scalar_frames.json.gz'

def physical_sources(previous,old206,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('h','p','s','k'));h,p,s,k=a.C.gens();old=arithmetic(('n','r','c','k'));plain=a.bound;maximum=[0]
    def bounded(P):
        P=plain(P)
        for mo in P.to_dict():maximum[0]=max(maximum[0],2*int(mo[0])+int(mo[3]));assert 2*int(mo[0])+int(mo[3])<=100 and int(mo[1])+int(mo[2])<=100
        return P
    a.bound=bounded;Hps=old206['fresh_physical_h_M_over_p_and_s_c_over_p_unit_scaling'];a.units=[fmpq_mpoly(t,a.C)for t in Hps['working_unit_texts']];t=k*k+1;Ds=a.bound((1-s)*(t*t-4)-2*s*t)
    for U in [k*k+2*k-1,k**3-k*k+3*k-1,Ds,k**4-6*k*k+1]:
        sc,ff=U.factor();back=a.C.constant(sc)
        for f,e in ff:
            for j in range(int(e)):back=a.pmul(back,f)
            f=f/f.leading_coefficient()
            if f not in a.units:a.units.append(f)
        assert back==U
    Q=a.bound(fmpq_mpoly(Hps['actual_scaled_reference_H3_text'],a.C));assert str(Q)==fixed['expected_reference_H3_text'];bar=coefficient(a,Q,0,0);lc=coefficient(a,Q,0,3);a.unit(bar);a.unit(lc);HQ=a.norm(Q,lc);Nlinear=a.bound(h+2-2*s-3*t);nim=a.norm(a.pmul(p,Nlinear),t)
    def normal(F):
        before=F;U=a.o
        for unit in a.units:
            while F[0]and not F[0].is_constant()and not F[0]%unit:F=a.norm(F[0]//unit,F[1]);U=a.pmul(U,unit)
        assert a.mul(F,a.poly(U))==before;a.unit(U);a.unit(F[1]);return F,U
    def prim(P):
        N=primitive(a,P)if P else P;sc=P.leading_coefficient()/N.leading_coefficient()if P else 1;assert a.bound(N*sc)==P;return N,str(sc)
    def pullback(text):
        P=fmpq_mpoly(text,old.C)
        if not P:return a.Z,{'zero_original':True}
        nd=int(P.degrees()[0]);shift=max([0]+[int(mo[1])-int(mo[2])for mo in P.to_dict()]);groups=[]
        for j in range(nd+1):groups.append(a.bound(a.C.from_dict({(0,int(mo[2]),int(mo[2])-int(mo[1])+shift,int(mo[3])):v for mo,v in P.to_dict().items()if mo[0]==j})))
        hor=a.Z
        for C in reversed(groups):hor=a.add(a.mul(hor,nim),a.poly(C))
        hor=a.mul(hor,a.norm(a.o,s**shift));raw=a.z
        for j,C in enumerate(groups):raw=a.bound(raw+a.pmul(C,a.pmul(a.pmul(p**j,a.bound(Nlinear**j)),a.bound(t**(nd-j)))))
        den=a.pmul(s**shift,t**nd);assert hor==a.norm(raw,den);a.unit(hor[1]);return hor,{'old_n_degree':nd,'known_s_clear_power':shift,'full_cleared_image':str(raw),'known_clear_denominator':str(den)}
    mu=previous['fresh_M_unit_unique_phase_and_parameter_necessities'];texts=mu['necessary_scalar_texts']+[previous['fresh_actual_proper_parameter_P_unit_bridge']['actual_parameter_P_unit_target_text']];assert len(texts)==17;records=[];leading={};ref_ratio=None
    for idx,text in enumerate(texts):
        F,mapping=pullback(text);F,U=normal(F);initial=F;initial_unit=U
        if idx==4:
            ratio=a.norm(coefficient(a,F[0],0,3),a.pmul(F[1],lc));assert a.mul(a.poly(Q),ratio)==F;a.unit(ratio[0]);a.unit(ratio[1]);ref_ratio=a.encode(ratio)
        if idx in [13,14]:
            V=initial;ops=[]
            while V[0]and V[0].degrees()[0]>=3:
                degree=int(V[0].degrees()[0]);before=V;wgt=a.mul(a.norm(coefficient(a,V[0],0,degree),V[1]),a.poly(h**(degree-3)));V=a.sub(V,a.mul(wgt,HQ));assert a.add(V,a.mul(wgt,HQ))==before;V,removed=normal(V);ops.append({'weight':a.encode(wgt),'known_unit_removed':str(removed),'new_fraction':a.encode(V)})
            V,removed=normal(V);N,sc=prim(V[0]);assert str(N)==fixed['expected_13_14_leading_h3_rows'][str(idx)];leading[idx]={'polynomial':N,'steps':ops,'fraction':a.encode(V),'numeric_scale':sc}
        ops=[]
        while F[0]and F[0].degrees()[0]>=3:
            before=F;rho=a.norm(coefficient(a,F[0],0,0),a.pmul(F[1],bar));a.unit(rho[1]);R=a.sub(F,a.mul(rho,a.poly(Q)));quot,rem=divmod(R[0],h);assert not rem;assert a.pmul(quot,h)==R[0];F=a.norm(quot,R[1]);assert a.add(a.mul(a.poly(h),F),a.mul(rho,a.poly(Q)))==before;F,removed=normal(F);ops.append({'positive_reference_H3_weight':a.encode(rho),'known_unit_removed':str(removed),'new_fraction':a.encode(F)})
        F,U=normal(F);N,sc=prim(F[0]);records.append({'source_index':idx,'role':'ACTUAL_P_AS_UNIT'if idx==16 else'NECESSARY','original_n_r_c_k_text':text,'full_two_way_physical_map':mapping,'initial_known_unit_removed':str(initial_unit),'positive_h0_adic_steps':ops,'final_known_unit_removed':str(U),'final_fraction':a.encode(F),'numeric_scale':sc,'primitive_h2_necessity_or_P':str(N)})
    P,Q14=leading[14]['polynomial'],leading[13]['polynomial'];ratio=P.leading_coefficient()/Q14.leading_coefficient();raw=a.bound(P-ratio*Q14);F,U=normal(a.poly(raw));assert F[1]==a.o;N2,sc=prim(F[0]);assert str(N2)==fixed['expected_Q2_h_text']and N2.degrees()==(2,3,4,15);assert ref_ratio is not None
    return finish(a,st,{'actual_original_reference_H3':str(Q),'actual_original_reference_LC_AS_unit':str(lc),'actual_original_reference_h0_AS_unit':str(bar),'actual_fresh_source4_unit_ratio_to_reference_H3':ref_ratio,'actual_n_physical_image':a.encode(nim),'actual_working_unit_texts':list(map(str,a.units)),'all17_actual_original_Nec_P_physical_h2_frames':records,'actual_two_leading_h3_source_records':[{**{q:v for q,v in leading[j].items()if q!='polynomial'},'source_index':j,'primitive_h2':str(leading[j]['polynomial'])}for j in[13,14]],'actual_low_Q2_positive_bridge':{'owners':[14,13],'numeric_weights':['1',str(-ratio)],'raw_difference':str(raw),'known_AS_unit_removed':str(U),'numeric_scale':sc},'actual_necessary_Q2_h_text':str(N2),'native_max_original_kappa_weight_2dh_plus_dk':maximum[0],'logical_bridge':'Fresh194actual193Nec/P allmappedbyn=p(h+2-2s-3t)/t,r=1/s,c=ps withindependentHornerandfullclearing. ReferenceH3necessityfromfreshsource4byknownunitratio. Global212Vand224Zunitjustifybothleadingh3andh0adicunitdenominators; old206workingunitsretainedwith208qplus/C3and221Delta. Onlyactual13/14leadingh3differenceproducesnewQ2. All16NecandactualPkept, extraoriginalsource0included.'})

def global_parameter_unit(fresh,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('h','p','s','k'));h,p,s,k=a.C.gens();N=a.bound(fmpq_mpoly(fresh['actual_necessary_Q2_h_text'],a.C));S=a.bound(2*s*k*(k**3+2*k+1)-(k-1)*(k*k+3));assert str(S)==fixed['expected_new_S_text'];weights=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_two_positive_Q2_S_QQ_weights']];assert len(weights)==2;target=a.bound(fmpq_mpoly(fixed['actual_closed_known_AS_unit_target'],a.C));Vs=s*(k**6+k**5+4*k**4+4*k**3+3*k*k-k)-(k*k-1)*(k**3-k*k+3*k-1);assert target==p**3*s*(s-1)*Vs*h*h
    assert a.bound(a.pmul(weights[0],N)+a.pmul(weights[1],S))==target,'full QQ[h,p,s,k] S-zero closed AS exclusion';a.units=[fmpq_mpoly(t,a.C)for t in fresh['actual_working_unit_texts']];a.unit(target);q0=coefficient(a,N,0,0);a.units.append(S);audit=a.unit(q0)
    return finish(a,st,{'actual_new_S_AS_unit_text':str(S),'actual_two_positive_QQ_Q2_S_weights':list(map(str,weights)),'actual_known_AS_unit_target':str(target),'full_QQ_closed_S_identity_exact':True,'all_closed_proper_S_zero_original_AS_empty':True,'S_is_AS_unit_on_entire_proper':True,'actual_Q2_h0_AS_unit_text':str(q0),'actual_Q2_h0_AS_unit_audit_after_S_gate':audit,'logical_bridge':'SnotdeclaredunitbeforetwoQQweights. S0withQ2necessaryforcesknownunitp³s(s-1)V_s*h²zero. HenceSunitALLproper. OnlyTHENq0knownunitfromexplicitfactorization. NoCuL/factorunittransfer/nofinitepointargument.'})

def unique_phase(fresh,gate,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('w','p','s','k'));w,p,s,k=a.C.gens();old=arithmetic(('h','p','s','k'));plain=a.bound;maximum=[0]
    def bounded(P):
        P=plain(P)
        for mo in P.to_dict():maximum[0]=max(maximum[0],2*int(mo[0])+int(mo[3]));assert 2*int(mo[0])+int(mo[3])<=100 and int(mo[1])+int(mo[2])<=100
        return P
    a.bound=bounded
    def reverse(text,d=None):
        P=fmpq_mpoly(text,old.C)
        if not P:return a.z
        if d is None:d=int(P.degrees()[0])
        R=a.bound(a.C.from_dict({(d-int(mo[0]),int(mo[1]),int(mo[2]),int(mo[3])):v for mo,v in P.to_dict().items()}));back=old.C.from_dict({(d-int(mo[0]),int(mo[1]),int(mo[2]),int(mo[3])):v for mo,v in R.to_dict().items()});assert back==P;return R
    S=a.bound(fmpq_mpoly(gate['actual_new_S_AS_unit_text'],a.C));a.units=[w,S];unitmaps=[]
    for text in fresh['actual_working_unit_texts']:
        P=reverse(text)
        if P.is_constant():continue
        sc,ff=P.factor();back=a.C.constant(sc)
        for f,e in ff:
            for j in range(int(e)):back=a.pmul(back,f)
            f=f/f.leading_coefficient()
            if f not in a.units:a.units.append(f)
        assert back==P;unitmaps.append({'original_h_unit':text,'known_physical_inverse_w_unit':str(P)})
    Q=reverse(fresh['actual_necessary_Q2_h_text'],2);lc=coefficient(a,Q,0,2);a.unit(lc);H=a.norm(Q,lc);F=a.poly(reverse(fresh['actual_original_reference_H3'],3));initial=F;ops=[]
    def normal(F):
        before=F;U=a.o
        for unit in a.units:
            while F[0]and not F[0].is_constant()and not F[0]%unit:F=a.norm(F[0]//unit,F[1]);U=a.pmul(U,unit)
        assert a.mul(F,a.poly(U))==before;a.unit(U);a.unit(F[1]);return F,U
    while F[0]and F[0].degrees()[0]>=2:
        degree=int(F[0].degrees()[0]);before=F;weight=a.mul(a.norm(coefficient(a,F[0],0,degree),F[1]),a.poly(w**(degree-2)));F=a.sub(F,a.mul(weight,H));assert a.add(F,a.mul(weight,H))==before;F,U=normal(F);ops.append({'positive_monic_w2_weight':a.encode(weight),'known_AS_unit_removed':str(U),'new_fraction':a.encode(F)})
    F,U=normal(F);Lw=primitive(a,F[0]);scale=F[0].leading_coefficient()/Lw.leading_coefficient();assert a.bound(Lw*scale)==F[0];assert str(Lw)==fixed['expected_reference_H3_inverse_w_linear'];Ks=s*(k*k+k+1)-k;aw=a.bound(2*k*(k-1)*(k*k+3)*(s-1)*Ks);assert Lw==a.bound(aw*w+S);assert str(aw)==fixed['expected_aw_text']
    # Lw is necessary; w and S are proved physical units. Thus aw is a unit,
    # and its factor k²+3 is derived here, never assumed in the reduction.
    g=arithmetic(('n','r','c','k'));n,r,c,gk=g.C.gens();gt=gk*gk+1;A=g.bound(r*(gk-1)*(gk*gk+3)-2*gk*(gk**3+2*gk+1));B=g.bound(r*r*(gk-1)*(gk*gk+3)+r*(-4*gk**4+2*gk**3-6*gk*gk-2*gk-6)-2*gk**4-8*gk*gk+2*gk);M=g.bound(gt*(n+3*r*c)-2*c*(r-1));awclear=g.bound(2*gk*(gk-1)*(gk*gk+3)*(1-r)*(gk*gk+gk+1-gk*r));assert g.bound(-g.pmul(A,M)+g.pmul(c,awclear))==-g.pmul(gt,g.bound(g.pmul(A,n)+g.pmul(c,B)))
    out={'actual_physical_w_coordinate':'w=1/h=p/M','actual_monic_inverse_w2':a.encode(H),'actual_reference_H3_inverse_initial_fraction':a.encode(initial),'actual_positive_reference_H3_w2_reductions':ops,'actual_reference_H3_inverse_final_fraction':a.encode(F),'actual_reference_H3_numeric_primitive_scale':str(scale),'actual_necessary_Lw_text':str(Lw),'actual_new_S_AS_unit_text':str(S),'actual_aw_AS_unit_text':str(aw),'actual_all_physical_w_unit_images':unitmaps,'actual_universal_original_A_r_text':str(A),'actual_universal_original_B_r_text':str(B),'actual_original_M_text':str(M),'actual_original_inverse_phase_graph_cleared_identity':'r²c*(S*h+aw)=-t*(A_r*n+c*B_r), h=M/(rc),s=1/r','actual_global_n_over_c_formula':'n/c=-B_r/A_r','all_closed_proper_h_and_n_unique_per_r_c_kappa':True,'new_A_r_B_r_and_kappa2plus3_are_AS_units_on_entire_proper':True,'native_max_original_kappa_weight_2dw_plus_dk':maximum[0],'original_graph_native_products':g.products,'original_graph_native_max_degrees':g.maxdegrees,'original_graph_native_max_bits':g.maxbits,'logical_bridge':'ESSENTIALoldreferenceH3w³imageisreducedbynewQ2inversemonic,notomitted. FullQQpositiveunitdenominatorsyieldLw=aw*w+S. w/Sunit=>awunit=>k²+3unit. Thenh=-aw/S, andfulloriginalgraphgivesA_r*n+cB_r=0. A_r=-rSknownunit, n/cunit=>B_runit. Actualn/cformulaindependentoftheCuL; allproperderivedfromownoriginalQ/P. ExtraASfiltersnotclaimedtopreserveearlierfree2; finalmoniclinearphasegivesfree1overparameterbase.'}
    return finish(a,st,out)

def all_parameter_scalar_frames(fresh,phase,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('h','p','s','k'));h,p,s,k=a.C.gens();S=a.bound(fmpq_mpoly(phase['actual_new_S_AS_unit_text'],a.C));aw=a.bound(fmpq_mpoly(phase['actual_aw_AS_unit_text'],a.C));Lh=a.bound(S*h+aw);assert str(Lh)==fixed['expected_Lh']
    def homogeneous(P):
        d=int(P.degrees()[0]);ans=a.z;terms=[]
        for j in range(d+1):
            V=coefficient(a,P,0,j)
            for z in range(j):V=a.pmul(V,-aw)
            for z in range(d-j):V=a.pmul(V,S)
            ans=a.bound(ans+V);terms.append(str(V))
        Sd=a.o
        for j in range(d):Sd=a.pmul(Sd,S)
        diff=a.bound(a.pmul(Sd,P)-ans);q,rem=divmod(diff,Lh);assert not rem;assert a.bound(a.pmul(q,Lh)+ans)==a.pmul(Sd,P);return ans,{'original_h_degree':d,'full_homogeneous_terms':terms,'actual_original_source_weight':str(Sd),'actual_Lh_correction':str(-q)}
    a.units=[S];unitmaps=[]
    for text in fresh['actual_working_unit_texts']:
        P=fmpq_mpoly(text,a.C);U,im=homogeneous(P);assert U;sc,ff=U.factor();back=a.C.constant(sc)
        for f,e in ff:
            for j in range(int(e)):back=a.pmul(back,f)
            f=f/f.leading_coefficient()
            if not f.is_constant()and f not in a.units:a.units.append(f)
        assert back==U;unitmaps.append({'old_h_physical_unit':text,'actual_parameter_AS_unit_image':str(U),'full_positive_homogeneous_map':im,'actual_factorization':[[str(f),int(e)]for f,e in ff]})
    a.unit(k*k+3);records=[];refscalar=None
    rows=fresh['all17_actual_original_Nec_P_physical_h2_frames']+[{'source_index':17,'primitive_h2_necessity_or_P':fresh['actual_original_reference_H3']}]
    for rec in rows:
        idx=rec['source_index'];P=fmpq_mpoly(rec['primitive_h2_necessity_or_P'],a.C)
        if not P:records.append({'source_index':idx,'actual_primitive_parameter_scalar':'0'});continue
        raw,im=homogeneous(P);N=raw;U=a.o
        for unit in a.units:
            while N and not N.is_constant()and not N%unit:N=a.bound(N//unit);U=a.pmul(U,unit)
        assert a.pmul(N,U)==raw;a.unit(U);primitiveN=primitive(a,N)if N else N;sc=N.leading_coefficient()/primitiveN.leading_coefficient()if N else 1;assert a.bound(primitiveN*sc)==N;assert str(primitiveN)==fixed['expected_scalar_rows'][str(idx)]
        records.append({'source_index':idx,'role':'ACTUAL_P_AS_UNIT'if idx==16 else'NECESSARY','actual_original_h_source':str(P),'full_positive_homogeneous_elimination':im,'actual_raw_scalar':str(raw),'actual_known_AS_unit_removed':str(U),'numeric_primitive_scale':str(sc),'actual_primitive_parameter_scalar':str(primitiveN)})
        if idx==16:assert str(primitiveN)==fixed['expected_scalar_P_unit']
        if idx==17:refscalar=primitiveN
    assert refscalar is not None and refscalar.degrees()==(0,3,4,16);bar=coefficient(a,refscalar,1,0);assert bar==(k*k-2*k-1)**2*S**3;a.unit(bar)
    # Full monic linear phase over the known parameter-unit ring.
    monic=a.norm(Lh,S);constant=a.norm(aw,S);a.unit(constant[0]);a.unit(constant[1]);assert a.sub(a.poly(h),a.neg(constant))==monic
    return finish(a,st,{'actual_Lh_text':str(Lh),'actual_monic_h_linear_fraction':a.encode(monic),'actual_unique_h_fraction':a.encode(a.neg(constant)),'actual_all_parameter_AS_unit_image_bridges':unitmaps,'actual_all18_parameter_scalar_frames_including_P_and_old_reference_H3':records,'actual_p_cubic_reference_scalar_text':str(refscalar),'actual_p_zero_section_AS_unit_text':str(bar),'actual_working_parameter_AS_unit_texts':list(map(str,a.units)),'fixed_r_kappa_normalized_original_AS_candidate_bound_both_u_per_sign':6,'fixed_r_c_kappa_normalized_original_AS_candidate_bound_both_u_per_sign':2,'fixed_r_c_t_V_normalized_original_AS_candidate_bound_both_u_per_sign':2,'fixed_r_c_V_normalized_original_AS_candidate_bound_both_u_per_sign':12,'logical_bridge':'All16actualNec/PPLUSessentialoldreferenceH3 mappedunderuniquehbyFULLS^dF-LhQ=scalar withonlyknownparameterunitcontent/numerics. ActualPimageunit. Monich+aw/S givesfree1overknownparameterunitbase,notASsufficiency. Refscalarp³hasp0=qminus²S³unitALLclosedsoatmost3pforfixeds,k; eachpuniquec/r/n/phase,2u=>6/sign. Fixedr,c,k uniqueh/n/phase=>2u. Retained220Deltaunitgraphfixedr,c,t,Vuniquek=>2; actualVpolynomialdegree6monicupnumericgivesfixedr,c,V<=6k*2u=12. Noexpandedeliminant/finitepoints.'})
