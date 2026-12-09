#!/usr/bin/env python3
"""Fresh positive graph frames and exact univariate critical-pair replay.

The fifteen actual quadratic and117 cubic nonzero minors identify the
first37 span,without assuming old quartic membership on its pole.
The four native change rows are checked on all integer coefficients.
Univariate FLINT fractions replay all S pairs in a separate300s budget.
"""
import argparse,hashlib,itertools,json,signal,time
from flint import fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_graph_positive_quartic_basis import GRAPHS,specialized_generators,table,reduce
from first_I_degree4_rank_syzygies import sources,matrix_at,minor_record,MONS,MI
from first_I_tau24_A0_probe import ep,up,Z,ONE
from first_I_univariate_fraction import UF,UZERO,self_check
from exact_parameter_fraction import RF,PC,ZERO
from fixed_certificate_archive import write_new_archive


def compute(graph,factored=False,chain=False,accepted_cubic=False,signed=False):
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('600-second graph upper-bound replay')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    path='research_inputs/first_I_graph_positive_quartic_'+graph+'.json.gz';frozen=archive(path)
    for p,digest in frozen['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==digest
    scratch=ROOT/('work/first_I_graph_quartic_upper_bound_'+graph+'_verify');scratch.mkdir(exist_ok=True)
    A,B,text,G,priority,key,literal=specialized_generators(graph);assert A.gcd(B).degree()==0
    def encode(q):return [[list(m),c.encode()]for m,c in sorted(q.items(),key=lambda r:key(r[0]),reverse=True)]
    assert [encode(q)for q in G]==frozen['first37_basis']
    T=table(G,4,key);standard=[m for m,s in zip(T[0],T[2])if s is None];assert len(standard)==66
    H=[]
    for i,rec in enumerate(literal['completed_relations']):
        q={}
        for j,shift,c in rec['lower_generator_coefficients']:
            assert j<37;v=text(c['n'])/text(c['d'])if isinstance(c,dict)else text(c[0])/text(c[1])
            for m,b in G[j].items():
                at=tuple(a+b for a,b in zip(m,shift));new=q.get(at,ZERO)+v*b
                if new:q[at]=new
                else:q.pop(at,None)
        residual,trace,count=reduce(q,T,True);assert {'source_lower_index':i,'positive_reduction_trace':trace,'residual':encode(residual)}==frozen['positive_quartic_residuals'][i]
        H.append(residual)
    rows=[]
    for i,q in enumerate(H):
        D=ONE
        for c in q.values():d=up(c.den);D=D//D.gcd(d)*d
        row=[up(q[m].num)*(D//up(q[m].den))if m in q else Z for m in standard];g=Z
        for c in row:g=g.gcd(c)
        assert g and frozen['quartic_source_clears'][i]=={'denominator':list(map(int,D.coeffs())),'content':list(map(int,g.coeffs()))}
        rows.append([c//g for c in row])
    quartics=[{tuple(m):RF.decode(c)for m,c in q}for q in frozen['quartic_rref_basis']]
    D=fmpz_poly(frozen['quartic_rref_denominator']);assert D
    C=[[fmpz_poly(c)for c in row]for row in frozen['quartic_integer_transformation']];assert len(C)==len(quartics)==4
    for i,q in enumerate(quartics):
        assert len(C[i])==4
        for j,m in enumerate(standard):
            c=q.get(m,ZERO);den=up(c.den);assert not D%den
            assert up(c.num)*(D//den)==sum((C[i][h]*rows[h][j]for h in range(4)),Z),'all264 exact positive integer change identities'
        head=max(q,key=key);assert q[head]==RF(ep(ONE))
    # Actual original source lower bounds establish first37 membership.
    spec,data=sources(scratch/'raw');Q=[]
    for i in range(15):
        q={}
        for at,terms in data[45*i].items():
            m=list(MONS[4][at]);m[0]-=2;assert min(m)>=0
            v=text(str(PC.from_dict({(a,b):c for a,b,c in terms})))
            if v:q[tuple(m)]=v
        assert not reduce(q,table(G[:15],2,key))[0],'actual quadratic not in the displayed15 span'
        Q.append(q)
    accepted=archive('certificates/first_I_four_support_curves_generic_exclusion.json.gz')
    if graph=='D4':point=accepted['D4_generic']['nonzero_function_witness']['witness'];p=point['prime'];k,tau=point['reflected_point']
    else:point=next(r['witness']for r in accepted['records']if r['label']==graph);p,k,tau=point['prime'],point['k'],point['tau']
    assert int(B(k))%p and(int(A(k))-tau*int(B(k)))%p==0
    M=matrix_at(data,k,tau,p,675);c2=nmod_mat(45,15,p)
    for i in range(15):
        for at in data[45*i]:
            m=list(MONS[4][at]);m[0]-=2;c2[MI[2][tuple(m)],i]=M[at,45*i]
    q2=minor_record(c2,p);assert q2['rank']==15
    c3=nmod_mat(165,135,p)
    for j in range(15):
        for at,m in enumerate(MONS[2]):
            for h in range(9):
                e=list(m);e[h]+=1;c3[MI[3][tuple(e)],9*j+h]=c2[at,j]
    q3=minor_record(c3,p);assert q3['rank']==117
    print('PASS_GRAPH_ORIGINAL_Q2_Q3_SPAN_MINORS',graph,15,117,'seconds',time.monotonic()-start,flush=True)
    # New arithmetic representation,with direct cross-multiplied controls.
    arithmetic=self_check();UG=[{m:UF(up(c.num),up(c.den))for m,c in q.items()}for q in G+quartics];zero=UZERO;pool_factors=None
    if factored:
        if signed:
            assert chain
            from first_I_univariate_signed_pool import SignedPool as Pool,self_check as pool_check
        else:from first_I_univariate_factor_pool import Pool,self_check as pool_check
        arithmetic+=pool_check();pool=Pool([c for q in(UG[:37]if chain else UG)for c in q.values()]);pool_factors=[list(map(int,f.coeffs()))for f in pool.factors]
        UG=[{m:pool.convert(c)for m,c in q.items()}if(not chain or i<37)else q for i,q in enumerate(UG)];zero=pool.zero
    heads=[max(q,key=key)for q in UG];tables={d:table(UG,d,key)for d in[3,4]};std={str(d):sum(s is None for s in tables[d][2])for d in tables};assert std=={'3':48,'4':62}
    pairs=[]
    for i in range(len(UG)):
        for j in range(i):
            lcm=tuple(max(a,b)for a,b in zip(heads[i],heads[j]));degree=sum(lcm)
            if degree<=4 and any(min(a,b)for a,b in zip(heads[i],heads[j])):pairs.append((i,j,lcm,degree))
    criteria={};inherited={};cubic_dependency=None
    if accepted_cubic:
        assert graph=='D4'and chain
        cubic=archive('certificates/first_I_Q3_cubic_rank_reduction.json.gz')
        cubic_input=archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz')
        basis_path='research/experiments/checkpoint_6055/6051_compact_GB_candidate_degree4.json.gz'
        assert hashlib.sha256((ROOT/basis_path).read_bytes()).hexdigest()==cubic_input['basis_source_sha256']
        proved={tuple(r['pair'])for r in cubic['all50_positive_cubic_standard_representations']}
        assert proved=={(i,j)for i,j,lcm,d in pairs if d==3}and len(proved)==50
        regular=archive('certificates/first_I_Q3_reduced_open_rank.json.gz')
        for s in regular['four_extra_factors']:assert text(s),'cubic proof localization identically zero on graph'
        for i,j,lcm,d in pairs:
            if d==3:inherited[i,j]=(i,j,lcm,d)
        cubic_dependency={'accepted_original50_strict_cubic_standard_representations':True,'basis_sha256':cubic_input['basis_source_sha256'],'freshly_rerun_here':False}
    if chain:
        known=set()
        def edge(i,j):return (max(i,j),min(i,j))
        for i in range(len(UG)):
            for j in range(i):
                lcm=tuple(max(a,b)for a,b in zip(heads[i],heads[j]))
                if sum(lcm)<=4 and not any(min(a,b)for a,b in zip(heads[i],heads[j])):known.add((i,j))
        known.update(inherited);remaining={(i,j):(i,j,lcm,d)for i,j,lcm,d in pairs if(i,j)not in inherited};schedule=list(inherited.values())
        pair_cost=[sum(c.complexity()for c in q.values())for q in UG]
        while remaining:
            changed=False
            for pair,record in list(remaining.items()):
                i,j,lcm,d=record
                via=next((h for h in range(len(UG))if h not in[i,j]and all(a<=b for a,b in zip(heads[h],lcm))and edge(i,h)in known and edge(j,h)in known),None)
                if via is None:continue
                criteria[pair]=via;schedule.append(record);known.add(pair);del remaining[pair];changed=True
            if changed:continue
            chosen=min(remaining,key=lambda pair:(remaining[pair][3],len(UG[pair[0]])+len(UG[pair[1]]),sum(pair_cost[h]for h in pair),pair))
            schedule.append(remaining.pop(chosen));known.add(chosen)
        pairs=schedule
        print('CHAIN_CRITERION_SCHEDULE',graph,'exact',len(pairs)-len(criteria)-len(inherited),'chain',len(criteria),'accepted_cubic',len(inherited),'total',len(pairs),flush=True)
    blocked=chain
    if blocked:
        # Quartic RREF tails are standard for first37,and its other pivot
        # entries vanish. These updates commute with every first37 step.
        # Clear the residual once and check the four-row span using only
        # integer polynomial multiplication,avoiding huge rational gcds.
        first_tables={d:table(UG[:37],d,key)for d in[3,4]}
        quartic_heads=[max(q,key=key)for q in quartics]
        pivot_indices=[standard.index(h)for h in quartic_heads]
        QB=[]
        for q in quartics:
            row=[]
            for m in standard:
                c=q.get(m,ZERO);assert not D%up(c.den);row.append(up(c.num)*(D//up(c.den)))
            QB.append(row)
        for i in range(4):
            for j,piv in enumerate(pivot_indices):assert QB[i][piv]==(D if i==j else Z)
    Sstart=time.monotonic();records=[]
    for at,(i,j,lcm,d)in enumerate(pairs):
        if(i,j)in inherited:
            records.append({'pair':[i,j],'lcm':list(lcm),'degree':d,'exact_zero':True,'method':'accepted_original_exact_strict_cubic_standard_representation'})
            continue
        if (i,j)in criteria:
            records.append({'pair':[i,j],'lcm':list(lcm),'degree':d,'exact_zero':True,'method':'Buchberger_chain_standard_representation','via_generator':criteria[i,j]})
            continue
        mons,where,steps=(first_tables[d]if blocked else tables[d]);coeff=[zero]*len(mons)
        for h,sign in[(i,1),(j,-1)]:
            shift=tuple(a-b for a,b in zip(lcm,heads[h]))
            for m,c in UG[h].items():index=where[tuple(a+b for a,b in zip(m,shift))];coeff[index]=coeff[index]+sign*c
        count=0
        for row,step in enumerate(steps):
            c=coeff[row]
            if not c or step is None:continue
            _,_,tail=step;coeff[row]=zero
            for index,b in tail:
                value=coeff[index]-c*b;assert value.complexity()<=16384,'univariate graph S complexity16384';coeff[index]=value
            count+=1
        if blocked and d==4:
            r=[coeff[where[m]]for m in standard];common=ONE
            if factored:
                if signed:common,integers=pool.clear(r)
                else:
                    import math
                    constant=math.lcm(*(c.constant for c in r));common=fmpz_poly([constant])
                    for h in range(len(pool.factors)):
                        exponent=max(c.exponents[h]for c in r)
                        if exponent:common*=pool.power(h,exponent)
                    denominators=[c.denominator()for c in r]
            else:
                denominators=[c.den for c in r]
                for den in denominators:common=common//common.gcd(den)*den
            if not signed:integers=[c.num*(common//den)for c,den in zip(r,denominators)]
            assert len(common)<=16384
            for col,a in enumerate(integers):
                lhs=D*a;rhs=sum((integers[pivot_indices[h]]*QB[h][col]for h in range(4)),Z)
                assert max(len(lhs),len(rhs))<=16384 and lhs==rhs,('nonzero exact blocked graph S remainder',graph,i,j,col)
            count+=sum(bool(integers[p])for p in pivot_indices)
        else:assert not any(coeff),('exact nonzero univariate graph S remainder',graph,i,j)
        assert time.monotonic()-Sstart<300,'300-second univariate S cap'
        item={'pair':[i,j],'lcm':list(lcm),'degree':d,'exact_zero':True,'steps':count}
        if chain:item['method']='exact_univariate_reduction'
        records.append(item)
        if(at+1)%20==0:print('PASS_UF_GRAPH_S',graph,at+1,'of',len(pairs),'seconds',time.monotonic()-start,flush=True)
    if 'all_S_pairs'in frozen and not chain:assert records==frozen['all_S_pairs']
    standard_mon=next(m for m,s in zip(tables[4][0],tables[4][2])if s is None)
    assert all(not all(a<=b for a,b in zip(h,standard_mon))for h in heads),'negative standard monomial control'
    pins=[path,'code/first_I_univariate_fraction.py','code/first_I_graph_positive_quartic_basis.py','certificates/first_I_four_support_curves_generic_exclusion.json.gz']
    if factored:pins.append('code/first_I_univariate_factor_pool.py')
    if signed:pins.append('code/first_I_univariate_signed_pool.py')
    if accepted_cubic:pins += ['certificates/first_I_Q3_cubic_rank_reduction.json.gz','certificates/first_I_Q3_reduced_open_rank.json.gz','research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz']
    result={'status':'ALL_CLOSED_GRAPH_Q4_RANK_LE433_AND_ORIGINAL_PA0_AUGMENTED_RANK_LE466','graph':graph,
        'tau_numerator':list(map(int,A.coeffs())),'tau_denominator':list(map(int,B.coeffs())),
        'fresh_original_source_sha256':spec['fresh_source_sha256'],'original_source_point':{'prime':p,'k':k,'tau':tau},
        'actual_Q2_rank15_minor':q2,'actual_Q3_rank117_minor':q3,'actual_all15_quadratic_span_remainders_zero':True,
        'all264_integer_positive_quartic_change_entries_exact':True,'all_S_pairs':records,'standard_monomial_counts':std,
        'univariate_fraction_direct_arithmetic_controls':arithmetic,'negative_standard_monomial_control':list(standard_mon),
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'proof_logic':[
            'The actual fifteen raw quadratic restrictions reduce into the displayed15 independent quadratic forms. Their actual nonzero15-minor proves equality overQ(k).',
            'All nontrivial S pairs through degree4 of the new41 family are checked exactly. Standard cubic count48 gives candidate cubic rank117. The actual original cubic117-minor and inclusion from the quadratic span therefore identify the original cubic span with the displayed first37 span. This proves membership of all22 cubic forms without assuming old quartic membership on a pole.',
            'Each new quartic residual is a positive actual lower combination of first37 forms,followed by an explicitly replayed positive reduction. Every coefficient of its4x66 native change is checked as an integer polynomial identity. Hence all four new quartics belong to the original quadratic ideal. The new41 family generates precisely that ideal overQ(k).',
            'The truncated Buchberger criterion and62 standard quartics give originalQ4rank433 over the graph function field. Clearing only powers of the graph denominator gives polynomial434-minors identically zero,so rank<=433 at every closed graph point where that denominator is nonzero,including every basis and weight pole.',
            'The already proved generic originalPA0 membership on this graph,plus33 original Pf columns,gives augmented708+PA0 rank<=466 generically. All467-minors then vanish identically on the irreducible graph,so the same augmented upper bound holds at every closed graph point. An actual closed466-minor extends PA0 across any old weight pole.'],
        'limits':['Upper bounds only on the displayed rational graph. Its closed lower minors and postA0 boundary fields still need proof integration.','No sharp global two-variable quartic upper bound or fullAS4 completion is asserted.']}
    if factored:result.update(arithmetic_backend='exact_factored_univariate_denominator_pool',explicit_denominator_pool=pool_factors)
    if signed:result.update(arithmetic_backend='exact_signed_univariate_factor_cores_with_nonzero_modular_screens',signed_pool_operation_counts=pool.stats,all_modular_screen_factors_divide_actual_factors=True)
    if chain:result.update(critical_pair_method='exact_reductions_and_acyclic_Buchberger_chain_criterion',exact_reduction_pair_count=len(pairs)-len(criteria)-len(inherited),chain_pair_count=len(criteria))
    if accepted_cubic:
        result['accepted_cubic_dependency']=cubic_dependency
        result['proof_logic'][1]='The original50 exact strict cubic standard representations are reused with the identical basis hash and a localization regular in the graph function field. Remaining degree4 critical pairs use fresh exact first37-only factored-denominator division,an integer4-row RREF span check,and acyclic chain criteria. Standard cubic/quartic counts48/62 and the actual source minors identify the first37 span without assuming any old quartic membership at a pole.'
    signal.alarm(0);assert time.monotonic()-start<600
    (scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],graph,'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('graph',choices=list(GRAPHS));ap.add_argument('--generate',action='store_true');ap.add_argument('--factored',action='store_true');ap.add_argument('--chain',action='store_true');ap.add_argument('--accepted-cubic',action='store_true');ap.add_argument('--signed',action='store_true');a=ap.parse_args();r=compute(a.graph,a.factored,a.chain,a.accepted_cubic,a.signed);path=ROOT/('certificates/first_I_graph_quartic_upper_bound_'+a.graph+'.json.gz')
    if a.generate:write_new_archive(path,r)
    else:assert r==archive(str(path.relative_to(ROOT))),'graph upper-bound fresh replay mismatch'
