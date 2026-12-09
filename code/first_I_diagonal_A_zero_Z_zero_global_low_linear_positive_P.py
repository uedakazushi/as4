"""Entire proper Z=0 exclusion by a physical phase and literal QQ identities."""
import signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive,finish

INPUT='research_inputs/first_I_diagonal_A_zero_Z_zero_physical_y_low_L_k2plus3_closed_two_QQ_weights_and_three_scalar_positive_P_unit_weights.json.gz'

def physical_y_sources(previous,old205,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('y','p','k'));y,p,k=a.C.gens();old=arithmetic(('ell','p','k'))
    original=previous['fresh_actual_ell_unit_coordinate_15_necessities_and_P_source']
    E=old205['fresh_global_VW_unit_ell_adic_11_necessities_and_actual_P_unit'];M=old205['fresh_two_actual_coprime_parameter_minors_and_global_monic_ell2']
    K=a.bound(2*p*p*k*k+2*p*p*k+p*k*k+p*k+p-k*k-k-1);scale=a.pmul(k,K)
    assert str(scale)==fixed['physical_ell_scale'];a.units=[]
    for text in E['working_unit_texts']+[M['actual_reference_ell2_leading_AS_unit_text']]:
        P=fmpq_mpoly(text,old.C)
        if all(not mo[0]for mo in P.to_dict()):a.units.append(a.bound(a.C.from_dict({tuple(map(int,mo)):v for mo,v in P.to_dict().items()})))
    # These are retained GLOBAL qplus/C3 units, never Delta-zero-only units.
    a.units.extend([y,K,k*k+2*k-1,k**3-k*k+3*k-1]);factorizations=[]
    for proved in list(a.units):
        scalar,ff=proved.factor();back=a.C.constant(scalar)
        for f,e in ff:
            for j in range(int(e)):back=a.pmul(back,f)
            if f not in a.units:a.units.append(f)
        assert back==proved;factorizations.append({'proved_unit':str(proved),'numeric':str(scalar),'factors':[[str(f),int(e)]for f,e in ff]})
    a.unit(scale)
    def normal(F):
        before=F;U=a.o
        for u in a.units:
            while F[0]and not F[0].is_constant()and not F[0]%u:F=a.norm(F[0]//u,F[1]);U=a.pmul(U,u)
        assert a.mul(F,a.poly(U))==before;a.unit(U);a.unit(F[1]);return F,U
    def prim(P):
        N=primitive(a,P)if P else P;v=P.leading_coefficient()/N.leading_coefficient()if P else 1;assert a.bound(N*v)==P;return N,str(v)
    def image(text):
        P=fmpq_mpoly(text,old.C);ans=a.z;terms=[]
        for j in range(max(0,int(P.degrees()[0]))+1):
            C=a.bound(a.C.from_dict({(0,int(mo[1]),int(mo[2])):v for mo,v in P.to_dict().items()if mo[0]==j}));V=C
            for h in range(j):V=a.pmul(V,scale)
            V=a.pmul(V,y**j);ans=a.bound(ans+V);terms.append(str(V))
        F,U=normal(a.poly(ans));assert F[1]==a.o;N,numeric=prim(F[0])
        return N,{'original_ell_text':text,'full_substitution_terms':terms,'raw_image':str(ans),'removed_known_AS_unit':str(U),'numeric_primitive_scale':numeric,'primitive_image':str(N)}
    Q,qrec=image(original['source_texts'][0]);assert str(Q)==fixed['expected_Q0_y_text']and Q.degrees()==(2,3,6)
    lc=coefficient(a,Q,0,2);a.unit(lc);H=a.norm(Q,lc)
    # The factor of LC is the retained physical V unit, with no unknown norm inverted.
    assert str(lc)==str(coefficient(a,fmpq_mpoly(fixed['expected_Q0_y_text'],a.C),0,2))
    def reduce(F):
        ops=[]
        while F[0]and F[0].degrees()[0]>=2:
            degree=int(F[0].degrees()[0]);before=F;w=a.mul(a.norm(coefficient(a,F[0],0,degree),F[1]),a.poly(y**(degree-2)));F=a.sub(F,a.mul(w,H));assert a.add(F,a.mul(w,H))==before;F,U=normal(F)
            ops.append({'positive_monic_y2_weight':a.encode(w),'known_AS_unit_removed':str(U),'new_fraction':a.encode(F)})
        F,U=normal(F);return F,ops,str(U)
    rows={};records=[]
    for idx in [1,11,12,13,15]:
        text=original['actual_P_unit_target_text']if idx==15 else original['source_texts'][idx];P,im=image(text);F,ops,U=reduce(a.poly(P));N,numeric=prim(F[0]);assert str(N)==fixed['expected_necessary_and_P_y_texts'][str(idx)]
        rows[idx]=N;records.append({'source_index':idx,'role':'ACTUAL_P_AS_UNIT'if idx==15 else'NECESSARY','physical_image':im,'positive_monic_y2_steps':ops,'last_AS_unit_removed':U,'final_fraction':a.encode(F),'numeric_primitive_scale':numeric,'primitive_y_linear':str(N)})
    ratio=rows[13].leading_coefficient()/rows[12].leading_coefficient();raw=a.bound(rows[13]-ratio*rows[12]);F,U=normal(a.poly(raw));assert F[1]==a.o;L,numeric=prim(F[0]);assert str(L)==fixed['low_linear_text']and L.degrees()==(1,2,4)
    out={'actual_physical_ell_scale':str(scale),'actual_K_text':str(K),'actual_base_unit_factorizations':factorizations,'actual_working_unit_texts':list(map(str,a.units)),'actual_Q0_image':qrec,'actual_monic_y2_fraction':a.encode(H),'actual_Q0_LC_AS_unit':str(lc),'actual_source_records':records,'actual_low_linear_text':str(L),'actual_low_linear_positive_bridge':{'sources':[13,12],'numeric_weights':['1',str(-ratio)],'raw':str(raw),'known_AS_unit_removed':str(U),'numeric_primitive_scale':numeric},'logical_bridge':'ell=k*K*y, k/K/ell are known AS units, so y is actual physical AS unit. Full204Q/P substitution and positive monicQ0 subtraction with only knownunit denominators preserve necessities and actualPunit. The two source13/12 necessary rows yield L after only knownunit/numeric division.'}
    return finish(a,st,out)

def closed_k2plus3_and_global_linear_unit(fresh,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('y','p','k'));y,p,k=a.C.gens();L=a.bound(fmpq_mpoly(fresh['actual_low_linear_text'],a.C));aa=coefficient(a,L,0,1);bb=coefficient(a,L,0,0);f=k*k+3;g=3*p*p+p-1
    assert str(f)==fixed['closed_f']and str(g)==fixed['closed_g'];assert bb==-(2*p-1)*(p+1)*(k-1)*f
    w,rem=divmod(aa-2*(k+3)*g,f);assert not rem;assert a.bound(2*(k+3)*g+a.pmul(w,f))==aa;assert a.pmul(k+3,3-k)==12-f
    recs={r['source_index']:r for r in fresh['actual_source_records']};sources=[fmpq_mpoly(fresh['actual_Q0_image']['primitive_image'],a.C),fmpq_mpoly(recs[1]['primitive_y_linear'],a.C)]
    weights=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['closed_two_QQ_y_p_k_weights']];assert len(weights)==2;F=a.bound(fmpq_mpoly(fixed['closed_f_correction'],a.C));G=a.bound(fmpq_mpoly(fixed['closed_g_correction'],a.C));total=a.z
    for S,W in zip(sources,weights):total=a.bound(total+a.pmul(S,W))
    assert total==a.bound(a.o+a.pmul(F,f)+a.pmul(G,g)),'full characteristic-zero closed-branch identity'
    a.units=[fmpq_mpoly(t,a.C)for t in fresh['actual_working_unit_texts']]+[f];a.unit(bb)
    return finish(a,st,{'actual_f':str(f),'actual_g':str(g),'actual_a':str(aa),'actual_b':str(bb),'actual_a_mod_f_g_correction':str(w),'actual_closed_necessary_sources':list(map(str,sources)),'actual_positive_two_QQ_weights':list(map(str,weights)),'actual_f_correction':str(F),'actual_g_correction':str(G),'full_QQ_polynomial_identity_exact':True,'all_closed_proper_Z0_k2plus3_zero_original_AS_empty':True,'k2plus3_and_a_are_AS_units_on_entire_proper_Z0':True,'logical_bridge':'Onf0,L=ay+b=0 andyunit implya0; a=2(k+3)gmodf and(k+3)(3-k)=12-f implyg0. Two actualnecessarysources give1=0 viaFULLQQidentity. Thusf unitENTIREproperZ0. Thenb=-d(k-1)fASunit, ay=-b andyASunit implyaASunit. NoD0-onlyfunittransfer/noa=0branchdiscarded.'})

def scalar_necessities_and_positive_P(fresh,closed,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('y','p','k'));y,p,k=a.C.gens();L=fmpq_mpoly(fresh['actual_low_linear_text'],a.C);aa=fmpq_mpoly(closed['actual_a'],a.C);bb=fmpq_mpoly(closed['actual_b'],a.C);a.units=[fmpq_mpoly(t,a.C)for t in fresh['actual_working_unit_texts']]+[k*k+3,aa]
    for U in list(a.units):
        scalar,ff=U.factor();back=a.C.constant(scalar)
        for f,e in ff:
            for j in range(int(e)):back=a.pmul(back,f)
            if f not in a.units:a.units.append(f)
        assert back==U
    def normal(raw):
        P=raw;U=a.o
        for u in a.units:
            while P and not P.is_constant()and not P%u:P=a.bound(P//u);U=a.pmul(U,u)
        assert a.pmul(P,U)==raw;a.unit(U);N=primitive(a,P)if P else P;scale=P.leading_coefficient()/N.leading_coefficient()if P else 1;assert a.bound(N*scale)==P;return N,U,str(scale)
    Q=fmpq_mpoly(fresh['actual_Q0_image']['primitive_image'],a.C);q0,q1,q2=[coefficient(a,Q,0,j)for j in range(3)];raw=a.bound(a.pmul(q2,a.pmul(bb,bb))-a.pmul(q1,a.pmul(aa,bb))+a.pmul(q0,a.pmul(aa,aa)));quot=a.bound(a.pmul(aa,q2)*y+a.pmul(aa,q1)-a.pmul(bb,q2))
    assert a.bound(a.pmul(a.pmul(aa,aa),Q)-a.pmul(L,quot))==raw
    N,U,scale=normal(raw);sources=[N];records=[{'owner':'actual_Q0','raw_scalar':str(raw),'actual_L_correction':str(quot),'removed_AS_unit':str(U),'numeric_scale':scale,'primitive_scalar':str(N)}]
    recs={r['source_index']:r for r in fresh['actual_source_records']};target=None
    for idx in [1,11,15]:
        P=fmpq_mpoly(recs[idx]['primitive_y_linear'],a.C);p0,p1=[coefficient(a,P,0,j)for j in range(2)];raw=a.bound(a.pmul(aa,p0)-a.pmul(bb,p1));assert a.bound(a.pmul(aa,P)-a.pmul(p1,L))==raw;N,U,scale=normal(raw)
        records.append({'owner':idx,'role':'ACTUAL_P_AS_UNIT'if idx==15 else'NECESSARY','positive_N_weight':str(aa),'positive_L_weight':str(-p1),'raw_scalar':str(raw),'removed_AS_unit':str(U),'numeric_scale':scale,'primitive_scalar':str(N)})
        if idx==15:target=N
        else:sources.append(N)
    assert list(map(str,sources))==fixed['expected_three_scalar_necessity_texts'];assert str(target)==fixed['expected_scalar_P_unit_text'];assert [S.degrees()for S in sources]==[(0,6,14),(0,9,19),(0,13,27)]
    B=a.bound(p*(p+1)*(2*p-1)*k*(k-1)*(k+1)*(k*k+1)*(k*k-2*k-1)*(k*k+2*k-1)*(k**3-k*k+3*k-1)*(k*k+3));assert str(B)==fixed['actual_final_base_AS_unit_B_text'];a.unit(B)
    weights=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_scalar_positive_QQ_p_k_weights']];assert len(weights)==3;total=a.z
    for S,W in zip(sources,weights):total=a.bound(total+a.pmul(S,W))
    assert total==a.pmul(B,target),'full characteristic-zero original scalar positive P-unit identity'
    return finish(a,st,{'actual_three_necessary_scalar_texts':list(map(str,sources)),'actual_positive_scalar_elimination_bridges':records,'actual_scalar_P_AS_unit_text':str(target),'actual_known_base_AS_unit_B_text':str(B),'actual_three_fixed_QQ_p_k_positive_weights':list(map(str,weights)),'full_QQ_polynomial_P_unit_identity_exact':True,'all_closed_entire_proper_Z_zero_original_AS_empty':True,'logical_bridge':'NewaandbASunitsprovedAFTERclosedfexclusion. ScalarQ0=a²Q0-L*quotient andscalarNec=aN-N1L necessary onALLclosedAS. ScalarP=aP15-P15_1L equalsa*actualP15unit, andonlyknownunit/numericcontentremoved. Three literalQQ[p,k]weights giveB*scalarP exactly. B usesonlyGLOBALk/qplus/C3andproperZ0p-units plusnewfunit. Necessitieszero buttargetASunit:contradiction. NoGB/modularrank/finitepoints are usedbyfixedproof.'})
