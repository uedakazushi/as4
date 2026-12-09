"""Cu graph Delta=0: actual M sources, physical unit coordinate, four low rows and coprime minors."""
import signal,time
from flint import fmpq,fmpq_mpoly,nmod_mat
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive,finish

INPUT='research_inputs/first_I_diagonal_C_equals_u_graph_Delta_zero_actual_M_scaled_y_low4_positive_weights.json.gz'

def actual_sources(previous):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('y','k'));y,k=a.C.gens();old=arithmetic(('m','r','k'));x=previous['fresh_actual_M_coordinate_17_necessities_and_P_unit_source'];t=k*k+1;C=a.bound(t*t-4);R=a.bound(t*t+2*t-4);Knum=a.bound(C-2*k);ri=a.norm(R,C);mi=a.poly(y);a.units=[];unit_records=[]
    g=arithmetic(('r','k'));gr,gk=g.C.gens();gt=gk*gk+1;gC=gt*gt-4;gR=gt*gt+2*gt-4;D=gr*gC-gR
    assert g.bound(g.pmul(gt*gr-gt-2,gC)-g.pmul(gt,D))==8
    # C^{-1}=(tr-t-2)/8 modulo the actual closed graph; R=rC is a unit.
    def addunit(P,owner):
        assert P;scalar,ff=P.factor();back=a.C.constant(scalar)
        for f,e in ff:
            for j in range(int(e)):back=a.pmul(back,f)
            f=f/f.leading_coefficient()
            if f not in a.units:a.units.append(f)
        assert back==P;unit_records.append({'owner':owner,'actual_AS_unit_image_text':str(P),'actual_scalar':str(scalar),'actual_factorization':[[str(f),int(e)]for f,e in ff]})
    addunit(C,'constant8 graph identity');addunit(R,'r*C')
    def pullback(text):
        P=fmpq_mpoly(text,old.C)
        if not P:return a.Z
        md,rd,kd=P.degrees();cs=[]
        for j in range(md+1):
            F=a.Z
            for q in range(rd,-1,-1):
                B=a.bound(a.C.from_dict({(0,int(mo[2])):v for mo,v in P.to_dict().items()if mo[:2]==(j,q)}));F=a.add(a.mul(F,ri),a.poly(B))
            cs.append(F)
        F=a.Z
        for B in reversed(cs):F=a.add(a.mul(F,mi),B)
        G=a.Z;power=a.O
        for j,B in enumerate(cs):
            G=a.add(G,a.mul(B,power))
            if j+1<len(cs):power=a.mul(power,mi)
        assert F==G;a.unit(F[1]);return F
    pure=[r['actual_unit_text']for r in x['working_units_factorizations']if not fmpq_mpoly(r['actual_unit_text'],old.C).degrees()[0]]
    for text in pure:
        F=pullback(text);addunit(F[0],text)
    F=pullback('2*r^2*k^2+r*k^2+3*r-k^2-1');addunit(F[0],'allCu Z ASunit from fresh202')
    a.unit(t);a.unit(Knum);a.unit(C);a.unit(R);a.units.append(y)
    mi=a.norm(a.pmul(y,a.pmul(t,Knum)),a.pmul(C,R));a.unit(mi[0]);a.unit(mi[1])
    for rec in x['working_units_factorizations']:
        if fmpq_mpoly(rec['actual_unit_text'],old.C).degrees()[0]>0:
            F=pullback(rec['actual_unit_text']);addunit(F[0],rec['actual_unit_text'])
    def normal(F):
        before=F;U=a.o
        for u in a.units:
            while F[0]and not F[0].is_constant()and not F[0]%u:F=a.norm(F[0]//u,F[1]);U=a.pmul(U,u)
        assert a.mul(F,a.poly(U))==before;a.unit(U);a.unit(F[1]);return F,U
    F=pullback(x['source_texts'][0]);F,U=normal(F);Q=F[0];assert Q.degrees()[0]==3;lc=coefficient(a,Q,0,3);bar=coefficient(a,Q,0,0);a.unit(lc);a.unit(bar);H=a.norm(Q,lc)
    records=[];selected={}
    for idx in[13,12,8,11,3]:
        F=pullback(x['source_texts'][idx]);F,U=normal(F);initial=F;steps=[];method='zero_adic'if idx in[13,12]else'monic'
        while F[0]and F[0].degrees()[0]>=3:
            before=F
            if method=='zero_adic':
                w=a.norm(coefficient(a,F[0],0,0),a.pmul(F[1],bar));T=a.sub(F,a.mul(w,a.poly(Q)));quo,rem=divmod(T[0],y);assert not rem and a.pmul(quo,y)==T[0];F=a.norm(quo,T[1]);assert a.add(a.mul(a.poly(y),F),a.mul(w,a.poly(Q)))==before
            else:
                d=int(F[0].degrees()[0]);w=a.mul(a.norm(coefficient(a,F[0],0,d),F[1]),a.poly(y**(d-3)));F=a.sub(F,a.mul(w,H));assert a.add(F,a.mul(w,H))==before
            F,U=normal(F);steps.append({'method':method,'actual_reference_weight':a.encode(w),'actual_AS_unit_removed_text':str(U),'actual_new_fraction':a.encode(F)})
        P=primitive(a,F[0]);selected[idx]=P;records.append({'original_source_index':idx,'actual_old_M_r_k_source_text':x['source_texts'][idx],'actual_initial_image':a.encode(initial),'actual_positive_steps':steps,'actual_final_fraction':a.encode(F),'actual_primitive_necessity_text':str(P)})
    actions=[]
    for idx,j in[(13,0),(13,1),(12,0),(12,1),(8,0),(8,1),(11,0),(3,0)]:
        F=a.poly(a.pmul(selected[idx],y**j));steps=[]
        while F[0]and F[0].degrees()[0]>=3:
            before=F;d=int(F[0].degrees()[0]);w=a.mul(a.norm(coefficient(a,F[0],0,d),F[1]),a.poly(y**(d-3)));F=a.sub(F,a.mul(w,H));assert a.add(F,a.mul(w,H))==before;F,U=normal(F);steps.append({'actual_monic_y3_weight':a.encode(w),'actual_AS_unit_removed_text':str(U),'actual_new_fraction':a.encode(F)})
        F,U=normal(F);P=primitive(a,F[0]);actions.append({'original_source_index':idx,'actual_true_y_power':j,'actual_positive_steps':steps,'actual_final_fraction':a.encode(F),'actual_primitive_necessity_text':str(P)})
    return finish(a,st,{'actual_constant8_closed_graph_identity_exact':True,'actual_r_fraction':a.encode(ri),'actual_m_fraction':a.encode(mi),'physical_coordinate':'y=m*C*R/(t*(C-2k)), an actual ASunit, k is original kappa','actual_unit_map_factorizations':unit_records,'working_unit_texts':list(map(str,a.units)),'actual_reference_y3_text':str(Q),'actual_monic_y3':a.encode(H),'actual_y3_LC_AS_unit_audit':a.unit(lc),'actual_y3_constant_AS_unit_audit':a.unit(bar),'actual_selected_original_source_records':records,'actual_eight_true_y_necessities':actions,'all_actual_selected_original_Cu_sources_and_unit_denominators_exact':True})

def fixed_low_rows(fresh,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('y','k'));a.units=[fmpq_mpoly(t,a.C)for t in fresh['working_unit_texts']];source=[];scales=[]
    for rec,text in zip(fresh['actual_eight_true_y_necessities'],fixed['actual_source_texts']):
        P=fmpq_mpoly(rec['actual_primitive_necessity_text'],a.C);S=fmpq_mpoly(text,a.C);scale=P.leading_coefficient()/S.leading_coefficient();assert P==a.bound(S*scale);source.append(S);scales.append(str(scale))
    assert len(source)==8;records=[]
    for rec in fixed['actual_low_row_records']:
        weights=[a.bound(fmpq_mpoly(t,a.C))for t in rec['actual_positive_QQ_k_weights']];assert len(weights)==8;total=a.z
        for S,W in zip(source,weights):
            assert all(not mo[0]for mo in W.to_dict());total=a.bound(total+a.pmul(S,W))
        assert total==a.bound(fmpq_mpoly(rec['actual_native_result_text'],a.C));records.append({'actual_positive_QQ_k_weights':list(map(str,weights)),'actual_low_necessary_row_text':str(total)})
    assert len(records)==4
    return finish(a,st,{'all_four_full_positive_QQ_y_k_identities_exact':True,'actual_source_constant_scales':scales,'actual_eight_source_texts':list(map(str,source)),'actual_four_low_row_records':records})

def coprime_actual_minors(fresh,low,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('y','k'));a.units=[fmpq_mpoly(t,a.C)for t in fresh['working_unit_texts']];rows=[fmpq_mpoly(r['actual_low_necessary_row_text'],a.C)for r in low['actual_four_low_row_records']];M=[[coefficient(a,P,0,j)for j in range(3)]for P in rows];records=[];polys=[]
    for ids in fixed['actual_two_low_row_triples']:
        assert sum(int(rows[j].degrees()[1])for j in ids)<=100;B=[M[j]for j in ids];W=[]
        for j in range(3):
            ii=[i for i in range(3)if i!=j];W.append(a.bound(((-1)**j)*(a.pmul(B[ii[0]][1],B[ii[1]][2])-a.pmul(B[ii[0]][2],B[ii[1]][1]))))
        D=a.z;F=a.z
        for j in range(3):D=a.bound(D+a.pmul(W[j],B[j][0]));F=a.bound(F+a.pmul(W[j],rows[ids[j]]))
        assert F==D and D and not D.degrees()[0];U=a.o;P=D
        for u in a.units:
            if u.degrees()[0]:continue
            while not P.is_constant()and not P%u:P=P//u;U=a.pmul(U,u)
        a.unit(U);T=primitive(a,P);scale=P.leading_coefficient()/T.leading_coefficient();assert a.bound(a.pmul(T,U)*scale)==D;polys.append(T);records.append({'actual_low_row_indices':ids,'actual_positive_adjugate_weights':list(map(str,W)),'actual_determinant_text':str(D),'actual_removed_AS_unit_text':str(U),'actual_unit_audit':a.unit(U),'actual_numeric_scale':str(scale),'actual_primitive_scalar_necessity_text':str(T)})
    A,B=polys;da,db=int(A.degrees()[1]),int(B.degrees()[1]);assert da==db==72;p=fixed['actual_modulus'];assert p==1009;N=da+db;assert N*N<=2000000;S=nmod_mat(N,N,p)
    def residue(q):
        denominator=int(q.denominator)%p;assert denominator;return int(q.numerator)%p*pow(denominator,-1,p)%p
    for j in range(db):
        for mo,q in A.to_dict().items():S[int(mo[1])+j,j]=residue(q)
    for j in range(da):
        for mo,q in B.to_dict().items():S[int(mo[1])+j,db+j]=residue(q)
    assert residue(coefficient(a,A,1,da).leading_coefficient())and residue(coefficient(a,B,1,db).leading_coefficient());det=int(S.det());assert det==fixed['actual_expected_Sylvester_determinant_residue']==704
    return finish(a,st,{'all_full_QQ_adjugate_scalar_necessity_identities_exact':True,'actual_two_scalar_records':records,'actual_charzero_coprimality_certificate':{'prime':p,'degrees':[da,db],'matrix_size':N,'actual_Sylvester_determinant_residue':det,'all_rational_denominators_invertible_and_both_degrees_preserved':True},'all_closed_Cu_graph_Delta_zero_original_AS_empty':True})
