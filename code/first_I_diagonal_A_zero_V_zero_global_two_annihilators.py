"""All-closed V=0 exclusion from two positive actual-P annihilators.

All sources are rebuilt from the full revision-201 replay.  No discovery
matrix or Groebner basis is used in this fixed native verifier.
"""
import math, signal, time
from flint import fmpq, fmpq_mpoly, fmpq_mpoly_ctx, nmod_mat
from first_I_reflected_regular_points import archive
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

FIELDS='research_inputs/first_I_diagonal_A_zero_V_zero_U6_F18_Q6_Q20_closed_positive_weights.json.gz'

def arithmetic(names):
    a=Arithmetic();a.C=fmpq_mpoly_ctx.get(names);a.z=a.C.constant(0);a.o=a.C.constant(1)
    a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*len(names)
    return a

def finish(a,st,out):
    assert time.monotonic()-st<120
    out.update(native_products=a.products,native_max_degrees=a.maxdegrees,native_max_coefficient_bits=a.maxbits,seconds=time.monotonic()-st)
    signal.alarm(0)
    return out

def coefficient(a,P,var,d):
    return a.bound(a.C.from_dict({tuple(0 if i==var else x for i,x in enumerate(mo)):q for mo,q in P.to_dict().items()if mo[var]==d}))

def primitive(a,P):
    den=1
    for q in P.to_dict().values():den=math.lcm(den,int(q.denominator))
    num=0
    for q in P.to_dict().values():num=math.gcd(num,abs(int(q.numerator))*(den//int(q.denominator)))
    scale=fmpq(num,den);assert scale
    answer=a.bound(P/scale);assert a.bound(answer*scale)==P
    return answer

def source11(previous):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('m','c','k'));m,c,k=a.C.gens()
    maps=previous['fresh_entire_revision200_finite_AS_replay']['fresh_rational_c_m_AS_maps_and_unexpanded_eta_nonzero_degree_bound']
    seed=previous['fresh_all_actual_M_coordinate_15_Q_and_actual_P_sources']
    reg=previous['fresh_global_M_zero_section_positive_Q_P_regularizations']
    N2=a.decode(previous['fresh_direct_positive_monic_M_quadratic_and_actual_P_linear_reduction']['actual_monic_N2_fraction'])
    H=a.bound(fmpq_mpoly(maps['actual_m_c_bilinear_necessary_text'],a.C));R=a.bound(fmpq_mpoly(maps['actual_c_linear_necessary_text'],a.C))
    a.units=[fmpq_mpoly(t,a.C)for t in seed['working_unit_texts']]
    A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;t=k*k+1;U=(A+B*k*k)//t
    assert a.pmul(U,t)==A+B*k*k
    a.units +=[k*k+2*k-1,k**8+2*k**5+6*k**4+16*k**3+8*k*k-10*k+1,B*c+A]
    fixed=archive(FIELDS)
    for name in ['U6','F18','Q6','Q20']:a.units.append(fmpq_mpoly(fixed['cases'][name]['minpoly_text'],a.C))
    for root in [0,1,-1,3]:a.units.append(a.bound(m-c*(2*U+B)-root*A))
    a.units.append(fmpq_mpoly(previous['fresh_actual_c_k_parameter_P_unit_positive_elimination']['actual_derived_AS_unit_J_text'],a.C))
    R1,R0=coefficient(a,R,1,1),coefficient(a,R,1,0);assert R1.gcd(R0)==a.o;a.units +=[R1,R0]
    def normal(v):
        before=v;removed=a.o
        for f in a.units:
            while v[0]and not v[0].is_constant()and not v[0]%f:
                v=a.norm(v[0]//f,v[1]);removed=a.pmul(removed,f)
        assert a.mul(v,a.poly(removed))==before;a.unit(removed);a.unit(v[1])
        return v,removed
    row=next(r for r in reg['records']if r['source_index']==11)
    v=a.poly(a.bound(fmpq_mpoly(row['actual_final_source_text'],a.C)));msteps=[]
    while v[0]and v[0].degrees()[0]>=2:
        d=int(v[0].degrees()[0]);w=a.mul(a.norm(coefficient(a,v[0],0,d),v[1]),a.poly(m**(d-2)));before=v
        v=a.sub(v,a.mul(w,N2));assert a.add(v,a.mul(w,N2))==before
        v,removed=normal(v);msteps.append({'weight':a.encode(w),'removed_AS_unit':str(removed),'new_fraction':a.encode(v)})
    assert v[0].degrees()==(1,5,78)
    Q=a.decode(previous['fresh_F18_unit_necessary_c_quartic_and_actual_P_lower_c']['actual_Q1_F18_division_fraction'])
    LC=a.norm(coefficient(a,Q[0],1,4),Q[1]);a.unit(LC[0]);a.unit(LC[1]);monic=a.mul(Q,a.inv(LC));csteps=[]
    while v[0]and v[0].degrees()[1]>=4:
        d=int(v[0].degrees()[1]);w=a.mul(a.norm(coefficient(a,v[0],1,d),v[1]),a.poly(c**(d-4)));before=v
        v=a.sub(v,a.mul(w,monic));assert a.add(v,a.mul(w,monic))==before
        v,removed=normal(v);csteps.append({'weight':a.encode(w),'removed_AS_unit':str(removed),'new_fraction':a.encode(v)})
    assert v[0].degrees()==(1,3,61);a.unit(v[1]);P=v[0]
    J=coefficient(a,H,0,1);LC=coefficient(a,P,0,1);g=J.gcd(LC);w0=J//g;w1=LC//g
    budget=max(int(w0.degrees()[2])+int(P.degrees()[2]),int(w1.degrees()[2])+int(H.degrees()[2]));assert budget==94
    raw=a.bound(a.pmul(w0,P)-a.pmul(w1,H));assert not raw.degrees()[0]
    normalized,removed=normal(a.poly(raw));assert normalized[1]==a.o;S=normalized[0];assert S.degrees()==(0,4,88)
    return finish(a,st,{'original_c_linear_necessity_text':str(R),'original_m_c_bilinear_necessity_text':str(H),'working_unit_texts':list(map(str,a.units)),
        'monic_M2_steps':msteps,'monic_c4_necessity':a.encode(monic),'monic_c4_steps':csteps,'M_linear_cubic_fraction':a.encode(v),
        'M_elimination_weights':list(map(str,[w0,-w1])),'M_elimination_removed_AS_unit':str(removed),'actual_c4_k88_necessary_text':str(S),
        'logical_bridge':'Original201source11necessary;positiveM2thenpositivec4divisionwithprovedunitdenominators;S_pairwithoriginalH;onlyASunitcontentremoved. R1/R0ASunitsfromunivariategcd1/R=0/physicalcunit. qplusglobalASunitgateisretained208withfixedpinnedcertificate;noL0-onlyunitisused.'})

def inverse_c_sources(previous,extra):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('v','k'));v,k=a.C.gens();oldC=fmpq_mpoly_ctx.get(('m','c','k'))
    maps=previous['fresh_entire_revision200_finite_AS_replay']['fresh_rational_c_m_AS_maps_and_unexpanded_eta_nonzero_degree_bound']
    Rold=fmpq_mpoly(maps['actual_c_linear_necessary_text'],oldC);Hold=fmpq_mpoly(maps['actual_m_c_bilinear_necessary_text'],oldC);base=fmpq_mpoly(maps['actual_remaining_base_necessity_text'],oldC)
    def co(P,mi,ci):return a.bound(a.C.from_dict({(0,mo[2]):q for mo,q in P.to_dict().items()if mo[:2]==(mi,ci)}))
    R1,R0=co(Rold,0,1),co(Rold,0,0);J1,J0,Q=co(Hold,1,1),co(Hold,1,0),co(Hold,0,1)
    assert J1==-R1 and R1.gcd(R0)==a.o;E=a.bound(R0+J0)
    a.units=[]
    for text in extra['working_unit_texts']:
        P=fmpq_mpoly(text,oldC)
        if all(not mo[0]and not mo[1]for mo in P.to_dict()):a.units.append(a.C.from_dict({(0,mo[2]):q for mo,q in P.to_dict().items()}))
    a.unit(Q)
    factorizations=[]
    for P in [R1,R0,E]:
        scalar,ff=P.factor();product=a.C.constant(scalar);record=[]
        for f,e in ff:
            a.bound(f)
            for j in range(int(e)):product=a.pmul(product,f)
            record.append([str(f),int(e)]);f=f/f.leading_coefficient()
            if f not in a.units:a.units.append(f)
        assert product==P;factorizations.append({'actual_AS_unit':str(P),'scalar':str(scalar),'factors':record})
    a.units +=[v,v-1];R=a.bound(-J1+R0*v)
    rLC=coefficient(a,R,1,33);assert rLC.is_constant()and rLC;R=R/rLC.leading_coefficient()
    raw=a.z;terms=[]
    for mi,ci in sorted(set(mo[:2]for mo in base.to_dict())):
        s=int(mi+ci);assert s<=3;C=co(base,mi,ci);P=C
        for j in range(int(mi)):P=a.pmul(P,-Q)
        for j in range(2-int(mi)):P=a.pmul(P,E)
        P=a.pmul(P,v**(3-s));raw=a.bound(raw+P)
        terms.append({'original_m_c_exponents':[int(mi),int(ci)],'original_coefficient_text':str(C),'cleared_image_term_text':str(P)})
    content=a.z
    for j in range(4):content=content.gcd(coefficient(a,raw,0,j))
    audit=a.unit(content);G=raw//content;assert a.pmul(G,content)==raw;G=primitive(a,G)
    pp=previous['fresh_actual_c_k_parameter_P_unit_positive_elimination']['actual_parameter_P_unit_fraction'];Pold=oldC.from_dict({tuple(mo):fmpq(q)for mo,q in pp['real']})
    assert all(not mo[0]and mo[1]<=4 for mo in Pold.to_dict())
    T=primitive(a,a.C.from_dict({(4-int(mo[1]),int(mo[2])):q for mo,q in Pold.to_dict().items()}))
    Sold=fmpq_mpoly(extra['actual_c4_k88_necessary_text'],oldC);assert all(not mo[0]and mo[1]<=4 for mo in Sold.to_dict())
    S=primitive(a,a.C.from_dict({(4-int(mo[1]),int(mo[2])):q for mo,q in Sold.to_dict().items()}))
    sources=[primitive(a,R),primitive(a,G),S];assert [p.degrees()for p in sources]==[(1,33),(3,63),(4,88)]
    assert T.degrees()==(4,68);target=a.pmul(T,v*(v-1))
    return finish(a,st,{'actual_necessary_source_texts':list(map(str,sources)),'actual_P_unit_target_text':str(T),'actual_AS_unit_base_target_text':str(target),
        'actual_E_unit_text':str(E),'actual_Q_physical_unit_text':str(Q),'derived_unit_factorizations':factorizations,
        'cleared_base_image_text':str(raw),'base_image_term_records':terms,'removed_k31_AS_unit_content':str(content),'content_unit_audit':audit,
        'logical_bridge':'v=1/cactualphysicalunit;v-1=(1-c)/cunit. R/c=-J1+R0v. H+mR=mE+cQ=0andm,c,Qunits=>Eunit. m=-Q/(vE);v^3E^2timesbasehasdisplayedfullnativeimage. Allcontentfactorsareprovedunits. S=v4*S11(1/v,k);T=v4*actual201parameterPnumerator(1/v,k)isASunit. NumericprimitivechangesonlyQQnonzeroconstants. EveryclosedASgivesR=G=S=0andT*v*(v-1)nonzero.'})

def two_annihilators(fresh,fixed):
    st=time.monotonic();signal.alarm(120);a=arithmetic(('v','k'));v,k=a.C.gens()
    for key in ['actual_necessary_source_texts','actual_P_unit_target_text','actual_AS_unit_base_target_text']:assert fresh[key]==fixed[key],key
    sources=[a.bound(fmpq_mpoly(t,a.C))for t in fresh['actual_necessary_source_texts']];target=a.bound(fmpq_mpoly(fresh['actual_AS_unit_base_target_text'],a.C));records=[];anns=[]
    for d,rec in zip([20,21],fixed['records']):
        assert rec['degree']==d;ann=a.bound(fmpq_mpoly(rec['actual_annihilator_text'],a.C));assert ann.degrees()==(0,d)and ann.leading_coefficient()==1
        weights=[a.bound(fmpq_mpoly(t,a.C))for t in rec['actual_polynomial_weights']];assert len(weights)==3
        total=a.z
        for P,w in zip(sources,weights):total=a.bound(total+a.pmul(P,w))
        assert total==a.pmul(ann,target),'full native positive QQ[v,k] identity'
        records.append({'degree':d,'actual_annihilator_text':str(ann),'actual_polynomial_weights':list(map(str,weights)),'full_QQ_v_k_polynomial_identity_exact':True});anns.append(ann)
    cert=fixed['exact_modular_Sylvester_charzero_coprimality_certificate'];p=cert['prime'];assert p==1009;N=41;SM=nmod_mat(N,N,p)
    def residue(q):
        denominator=int(q.denominator)%p;assert denominator
        return (int(q.numerator)%p)*pow(denominator,-1,p)%p
    gc=[residue(anns[0].to_dict().get((0,j),fmpq(0)))for j in range(20,-1,-1)]
    hc=[residue(anns[1].to_dict().get((0,j),fmpq(0)))for j in range(21,-1,-1)]
    for i in range(21):
        for j,z in enumerate(gc):SM[i,i+j]=z
    for i in range(20):
        for j,z in enumerate(hc):SM[21+i,i+j]=z
    matrix=[[int(SM[i,j])for j in range(N)]for i in range(N)];rank=SM.rank();det=int(SM.det())
    assert matrix==cert['full_modular_Sylvester_matrix']and rank==41==cert['rank']and det==837==cert['determinant_nonzero_residue']
    assert cert['all_rational_coefficient_denominators_invertible_mod_prime']and cert['size']==41
    return finish(a,st,{'records':records,'exact_full_modular_Sylvester_charzero_coprimality_certificate':cert,
        'logical_bridge':'Bothfullchar0identitiesimplyann20(k)=ann21(k)=0onoriginalASbecauseactualP*v*(v-1)isunit. Allanncoefficientdenominatorsinvertiblemod1009andmonicdegrees20/21unchanged. Full41x41Sylvesterdeterminant837mod1009=>rationalresultantnonzero=>gcdQQ[k]=1=>nocommonrootinANYchar0algclosedfield. Thisisaco-efficientresultantcertificate,NOTfinitekappapointASsampling. ThuswholeproperV0originalASempty;retainedCuV0empty191/C0empty179glueentireA0.'})
