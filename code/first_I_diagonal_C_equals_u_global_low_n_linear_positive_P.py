"""Entire Cu: own low n-linear source, positive LC-unit and P-unit identities."""
import signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive,finish

INPUT='research_inputs/first_I_diagonal_C_equals_u_low_n_linear_LC_unit_two_parameter_weights_three_scalar_positive_P_unit_weights.json.gz'

def original_n_low_sources(previous,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('n','r','k'));n,r,k=a.C.gens();x=previous['fresh_actual_quadratic_module_norm_sixteen_minors_and_P_unit_target'];t=k*k+1;K=r*k-k*k-k-1;J=r-2*k-1;HH=r-3*k-2;L=n*r+r*r-r+1;M=t*(n+3*r)-2*(r-1);V=(k*k-1)*(k**3-k*k+3*k-1)*r-(k**6+k**5+4*k**4+4*k**3+3*k*k-k);Z=2*r*r*k*k+r*(k*k+3)-k*k-1;D=(r-1)*(t*t-4)-2*t
    rawunits=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,K,J,HH,L,M,t,k*k-2*k-1,k*k+2*k-1,k**3-k*k+3*k-1,V,Z,D,k**3+2*k*k+k+6,2*k**5+k**4-2*k**3-4*k*k-4*k+3];a.units=[];factorizations=[]
    for U in rawunits:
        scalar,ff=U.factor();back=a.C.constant(scalar)
        for f,e in ff:
            for j in range(int(e)):back=a.pmul(back,f)
            f=f/f.leading_coefficient()
            if f not in a.units:a.units.append(f)
        assert back==U;factorizations.append({'proved_unit':str(U),'numeric':str(scalar),'factors':[[str(f),int(e)]for f,e in ff]})
    Q=a.bound(fmpq_mpoly(x['actual_parameter_necessary_source_texts'][0],a.C));assert str(Q)==fixed['expected_original_n3'];lc=coefficient(a,Q,0,3);a.unit(lc);H=a.norm(Q,lc)
    def normal(F):
        before=F;U=a.o
        for u in a.units:
            while F[0]and not F[0].is_constant()and not F[0]%u:F=a.norm(F[0]//u,F[1]);U=a.pmul(U,u)
        assert a.mul(F,a.poly(U))==before;a.unit(U);a.unit(F[1]);return F,U
    def prim(P):
        N=primitive(a,P)if P else P;sc=P.leading_coefficient()/N.leading_coefficient()if P else 1;assert a.bound(N*sc)==P;return N,str(sc)
    rows={};records=[]
    for idx in [9,10,3,14]:
        original=a.bound(fmpq_mpoly(x['actual_parameter_necessary_source_texts'][idx],a.C));F=a.poly(original);steps=[]
        while F[0]and F[0].degrees()[0]>=3:
            before=F;degree=int(F[0].degrees()[0]);w=a.mul(a.norm(coefficient(a,F[0],0,degree),F[1]),a.poly(n**(degree-3)));F=a.sub(F,a.mul(w,H));assert a.add(F,a.mul(w,H))==before;F,U=normal(F)
            steps.append({'actual_positive_monic_n3_weight':a.encode(w),'known_AS_unit_removed':str(U),'actual_new_fraction':a.encode(F)})
        F,U=normal(F);N,sc=prim(F[0]);assert str(N)==fixed['expected_four_positive_monic_n3_necessity_rows'][str(idx)];rows[idx]=N;records.append({'owner':idx,'original_source':str(original),'positive_n3_steps':steps,'last_AS_unit_removed':str(U),'actual_final_fraction':a.encode(F),'numeric_primitive_scale':sc,'actual_primitive_n2_necessity':str(N)})
    differences=[];low=[]
    for i,j,expected in [(10,9,'expected_low_linear_L'),(14,3,'expected_low_quadratic_14_minus3')]:
        ratio=rows[i].leading_coefficient()/rows[j].leading_coefficient();raw=a.bound(rows[i]-ratio*rows[j]);F,U=normal(a.poly(raw));assert F[1]==a.o;N,sc=prim(F[0]);assert str(N)==fixed[expected];low.append(N)
        differences.append({'owners':[i,j],'numeric_weights':['1',str(-ratio)],'raw_difference':str(raw),'known_AS_unit_removed':str(U),'numeric_primitive_scale':sc,'actual_low_necessity':str(N)})
    assert low[0].degrees()==(1,2,4)and low[1].degrees()==(2,8,15)
    out={'actual_own_Cu_original_n3':str(Q),'actual_monic_n3_fraction':a.encode(H),'actual_n3_LC_AS_unit':str(lc),'actual_working_unit_texts':list(map(str,a.units)),'actual_raw_AS_unit_factorizations':factorizations,'actual_four_original_necessary_source_reductions':records,'actual_two_low_differences':differences,'actual_low_n_linear_L':str(low[0]),'actual_low_n_quadratic_N':str(low[1]),'actual_raw_Nec13':x['actual_parameter_necessary_source_texts'][13],'actual_raw_parameter_P_unit':x['actual_P_elimination_target_text'],'logical_bridge':'OwnCu202norm/minors/originalphaseQ/P, beforeanyM/Zspecialization. PositiveunitLCn3division ofonlyfouractualNec followedbynumericdifferences10-minus9and14-minus3, onlyknownASunitcontentremoved. NoforeignproperL/noassumedk²+3unit/no unknownnorminversion.'}
    return finish(a,st,out)

def low_linear_LC_unit(fresh,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('n','r','k'));n,r,k=a.C.gens();L=fmpq_mpoly(fresh['actual_low_n_linear_L'],a.C);A=coefficient(a,L,0,1);B=coefficient(a,L,0,0);weights=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['LC_unit_parameter_positive_weights']];assert len(weights)==2;D=a.bound(fmpq_mpoly(fixed['LC_unit_target_D'],a.C));K=r*k-k*k-k-1;assert D==2*k*(r-1)*K
    assert a.bound(a.pmul(weights[0],A)+a.pmul(weights[1],B))==D,'full QQ[r,k] closed leading-coefficient exclusion identity';a.units=[fmpq_mpoly(t,a.C)for t in fresh['actual_working_unit_texts']];a.unit(D)
    return finish(a,st,{'actual_a':str(A),'actual_b':str(B),'actual_two_QQ_parameter_weights':list(map(str,weights)),'actual_known_AS_unit_target_D':str(D),'full_QQ_parameter_identity_exact':True,'entire_Cu_a_zero_original_AS_empty':True,'a_is_AS_unit_on_entire_Cu':True,'logical_bridge':'L=a*n+bnecessaryALLCu. Ona0,Limpliesb0; fixedliteralWA*a+WB*b=2*k*(r-1)*KknownASunitcontradiction. HenceaASunitALLclosedCuandn=-b/aunique. Noextraκfactorassumedunit/no genericcoefficientassumption.'})

def scalar_necessities_and_positive_P(fresh,lcunit,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('n','r','k'));n,r,k=a.C.gens();L=fmpq_mpoly(fresh['actual_low_n_linear_L'],a.C);A=fmpq_mpoly(lcunit['actual_a'],a.C);B=fmpq_mpoly(lcunit['actual_b'],a.C);a.units=[fmpq_mpoly(t,a.C)for t in fresh['actual_working_unit_texts']]+[A]
    for U in list(a.units):
        scalar,ff=U.factor();back=a.C.constant(scalar)
        for f,e in ff:
            for j in range(int(e)):back=a.pmul(back,f)
            f=f/f.leading_coefficient()
            if f not in a.units:a.units.append(f)
        assert back==U
    sources=[];records=[];target=None
    for owner,text in [('Q0',fresh['actual_own_Cu_original_n3']),(13,fresh['actual_raw_Nec13']),('low14minus3',fresh['actual_low_n_quadratic_N']),('ACTUAL_P_UNIT',fresh['actual_raw_parameter_P_unit'])]:
        P=fmpq_mpoly(text,a.C);degree=int(P.degrees()[0]);result=a.z;terms=[]
        for j in range(degree+1):
            V=coefficient(a,P,0,j)
            for h in range(j):V=a.pmul(V,-B)
            for h in range(degree-j):V=a.pmul(V,A)
            result=a.bound(result+V);terms.append(str(V))
        assert not result.degrees()[0];Ad=a.o
        for j in range(degree):Ad=a.pmul(Ad,A)
        difference=a.bound(a.pmul(Ad,P)-result);quotient,rem=divmod(difference,L);assert not rem;assert a.bound(a.pmul(quotient,L)+result)==a.pmul(Ad,P),'full homogeneous original-n positive reconstruction'
        N=result;U=a.o
        for unit in a.units:
            while N and not N.is_constant()and not N%unit:N=a.bound(N//unit);U=a.pmul(U,unit)
        assert a.pmul(N,U)==result;a.unit(U);primitiveN=primitive(a,N)if N else N;scale=N.leading_coefficient()/primitiveN.leading_coefficient()if N else 1;assert a.bound(primitiveN*scale)==N
        records.append({'owner':owner,'actual_original_n_polynomial':text,'actual_full_homogeneous_terms':terms,'actual_original_n_weight':str(Ad),'actual_L_correction_weight':str(-quotient),'actual_raw_scalar':str(result),'actual_known_AS_unit_removed':str(U),'numeric_primitive_scale':str(scale),'actual_primitive_scalar':str(primitiveN)})
        if owner=='ACTUAL_P_UNIT':target=primitiveN
        else:sources.append(primitiveN)
    assert list(map(str,sources))==fixed['expected_three_scalar_necessity_texts'];assert str(target)==fixed['expected_scalar_P_unit'];assert [S.degrees()for S in sources]==[(0,5,16),(0,7,22),(0,7,18)]
    BU=a.bound(fmpq_mpoly(fixed['actual_known_base_B_unit'],a.C));expected=a.bound(r*(r-1)*(r+1)*k*(k-1)*(k+1)*(k*k+1)*(k*k-2*k-1)*(k*k+2*k-1)*(k**3-k*k+3*k-1)*(k**3+2*k*k+k+6)*(2*k**5+k**4-2*k**3-4*k*k-4*k+3));assert BU==expected;a.unit(BU)
    weights=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_three_positive_QQ_r_k_scalar_weights']];assert len(weights)==3;total=a.z
    for S,W in zip(sources,weights):total=a.bound(total+a.pmul(S,W))
    assert total==a.pmul(BU,target),'full original Cu scalar QQ[r,k] actual P-unit positive identity'
    return finish(a,st,{'actual_three_scalar_necessary_texts':list(map(str,sources)),'actual_four_positive_original_n_elimination_bridges':records,'actual_scalar_P_AS_unit_text':str(target),'actual_known_base_B_AS_unit':str(BU),'actual_three_fixed_QQ_r_k_weights':list(map(str,weights)),'full_QQ_scalar_actual_P_unit_identity_exact':True,'entire_all_closed_C_equals_u_original_AS_empty':True,'logical_bridge':'aASunitprovedbeforehomogeneouselimination. FULLA^dP-Lquotient=scalarverifiedforactualreferenceQ0,ownrawNec13,low14minus3andactualPtarget. Onlyknownunit/numericcontentremoved. ThreeliteralQQ[r,k]weights giveB*T, BpureglobalCuunitsincluding222f3/f5;TactualPunitbecauseaunit. Necessitieszero=>unitzero contradictionALLCu/bothu/negativeNak.'})
