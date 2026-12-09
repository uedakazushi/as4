#!/usr/bin/env python3
"""STOPPED WIP, NOT AN ACCEPTED UPPER BOUND. Global Q4 attempt via first37 signed-factor division and four rows.

New bivariate protocol:whole600s,each positive identity60s,S stage300s;
core16384 terms,expanded parameter degrees16384,signed valuations128.
The old full rational-function222-pair division is not restarted.
"""
import argparse,hashlib,json,signal,time
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_double_cubic_generic_exclusion import Division
from first_I_graph_positive_quartic_basis import table
from first_I_degree4_rank_syzygies import sources,matrix_at,MONS,MI,minor_record
from exact_parameter_fraction import RF
import first_I_factored_parameter_fraction as base
from first_I_valuation_parameter_fraction import VF
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_global_Q4_factored_upper_bound.json.gz'
BASIS='research/experiments/checkpoint_6055/6051_compact_GB_candidate_degree4.json.gz'
LITERAL='research/experiments/checkpoint_6064/6063_four_quartic_membership_state.json.gz'


def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_global_Q4_factored_upper_bound_verify';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('600-second global factored Q4 stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    progress={'status':'GLOBAL_FACTORED_Q4_WIP','positive_quartic_identities':[],'critical_pairs':[]};maxcore=0
    def save():
        (scratch/'progress.json').write_text(json.dumps(dict(progress,seconds=time.monotonic()-start),indent=2)+'\n')
    try:
        candidate=archive(BASIS);literal=archive(LITERAL);engine=Division(candidate);inventory=archive('research_inputs/first_I_A0_scalar_factors.json')
        assert literal['source_sha256']==hashlib.sha256(json.dumps([candidate['variable_priority'],candidate['generators']]).encode()).hexdigest()
        cubic=archive('certificates/first_I_Q3_cubic_rank_reduction.json.gz');cubic_input=archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz')
        assert cubic_input['basis_source_sha256']==hashlib.sha256((ROOT/BASIS).read_bytes()).hexdigest()
        base.initialize(inventory['factors'],screen=True);G=[{m:VF.from_old(c)for m,c in q.items()}for q in engine.G];heads=engine.LM;zero=VF()
        factor_degrees=[tuple(map(int,f.degrees()))for f in base.FACTORS]
        def checked(c):
            nonlocal maxcore
            terms=len(c.num);maxcore=max(maxcore,terms);assert terms<=16384,'global factored coefficient core16384'
            if c:
                ds=tuple(map(int,c.num.degrees()))
                for j in range(2):
                    assert ds[j]+sum(max(e,0)*d[j]for e,d in zip(c.valuations,factor_degrees))<=16384,'expanded numerator parameter degree16384'
                    assert sum(max(-e,0)*d[j]for e,d in zip(c.valuations,factor_degrees))<=16384,'expanded denominator parameter degree16384'
            return c
        def decode(c):return VF.from_old(RF.decode([c['n'],c['d']]if isinstance(c,dict)else c))
        for i,q in enumerate(G):
            assert q[heads[i]].num==base.PC.constant(1)and not any(q[heads[i]].valuations)
            for c in q.values():checked(c)
        tables={d:table(G[:37]if d>2 else G[:15],d,engine.key)for d in[2,3,4]};standard=[m for m,s in zip(tables[4][0],tables[4][2])if s is None];assert len(standard)==66
        for q in G[37:]:assert all(m in standard for m in q),'quartic tail not standard for first37'
        quartic_heads=heads[37:];piv=[standard.index(m)for m in quartic_heads]
        for i,q in enumerate(G[37:]):
            for j,h in enumerate(quartic_heads):assert bool(q.get(h,zero))==(i==j)
        def remainder(poly,T):
            mons,where,steps=T;values=[poly.get(m,zero)for m in mons];count=0
            for row,step in enumerate(steps):
                c=values[row]
                if not c or step is None:continue
                _,_,tail=step;values[row]=zero
                for at,b in tail:values[at]=checked(values[at]-c*b)
                count+=1
            return values,count
        # Fresh actual original quadratic source and lower minors.
        spec,data=sources(scratch/'raw');model=json.loads((scratch/'raw/work/5889_double_surface_conditional_model.json').read_text())
        for i,text in enumerate(model['quadrics']):
            q={m:VF.from_old(c)for m,c in engine.parse(text).items()};r,_=remainder(q,tables[2]);assert not any(r),('actual global quadratic forward identity',i)
        point=Point(8,9,1009);raw=matrix_at(data,point.k,point.tau,point.p,675);C2=nmod_mat(45,15,point.p);C3=nmod_mat(165,135,point.p)
        for j in range(15):
            for at in data[45*j]:
                m=list(MONS[4][at]);m[0]-=2;value=raw[at,45*j];C2[MI[2][tuple(m)],j]=value
                for h in range(9):n=m[:];n[h]+=1;C3[MI[3][tuple(n)],9*j+h]=value
        q2=minor_record(C2,point.p);q3=minor_record(C3,point.p);assert q2['rank']==15 and q3['rank']==117
        print('PASS_GLOBAL_ACTUAL_Q2_Q3_FORWARD_AND_MINORS',15,117,'seconds',time.monotonic()-start,flush=True)
        # Fresh positive quartic identities C*G4=lower(first37),all495 rows.
        coefficient_matrix=[]
        for index,record in enumerate(literal['completed_relations']):
            begun=time.monotonic();out={};cs=[decode(c)for c in record['quartic_coefficients']]
            for c,q in zip(cs,G[37:]):
                for m,b in q.items():out[m]=checked(out.get(m,zero)+c*b)
            for j,shift,encoded in record['lower_generator_coefficients']:
                assert 0<=j<37 and len(shift)==9 and min(shift)>=0 and sum(shift)+sum(heads[j])==4;c=decode(encoded)
                for m,b in G[j].items():
                    mon=tuple(a+d for a,d in zip(m,shift));out[mon]=checked(out.get(mon,zero)-c*b)
                    assert time.monotonic()-begun<60,'60-second positive quartic identity cap'
            assert not any(out.values()),('actual global quartic positive identity',index)
            coefficient_matrix.append([point.fraction(c,'actual_C4_coefficient')for c in record['quartic_coefficients']]);assert coefficient_matrix[-1]==record['point_coefficient_row_mod1009']
            progress['positive_quartic_identities'].append({'index':index,'all495_coefficients_exact':True});save()
            print('PASS_GLOBAL_POSITIVE_QUARTIC_ALL495',index,'seconds',time.monotonic()-start,flush=True)
        assert int(nmod_mat(coefficient_matrix,point.p).det())==674
        # Reuse exactly the accepted50 strict cubic representations.
        known=set();pending={};inherited=[]
        def edge(i,j):return max(i,j),min(i,j)
        proved={tuple(q['pair'])for q in cubic['all50_positive_cubic_standard_representations']}
        for i in range(41):
            for j in range(i):
                lcm=tuple(max(a,b)for a,b in zip(heads[i],heads[j]));d=sum(lcm)
                if d>4:continue
                if not any(min(a,b)for a,b in zip(heads[i],heads[j])):known.add((i,j));continue
                assert i<37 and j<37
                if d==3:assert(i,j)in proved;known.add((i,j));inherited.append((i,j,lcm,d))
                else:pending[i,j]=(i,j,lcm,d)
        assert len(inherited)==50 and len(pending)==172
        schedule=[];criteria={};cost=[sum(len(c.num)for c in q.values())for q in G]
        while pending:
            changed=False
            for pair,item in list(pending.items()):
                i,j,lcm,d=item;via=next((h for h in range(41)if h not in[i,j]and all(a<=b for a,b in zip(heads[h],lcm))and edge(i,h)in known and edge(j,h)in known),None)
                if via is not None:criteria[pair]=via;schedule.append(item);known.add(pair);del pending[pair];changed=True
            if changed:continue
            pair=min(pending,key=lambda q:(len(G[q[0]])+len(G[q[1]]),cost[q[0]]+cost[q[1]],q));schedule.append(pending.pop(pair));known.add(pair)
        print('GLOBAL_FACTORED_S_SCHEDULE','fresh',len(schedule)-len(criteria),'chain',len(criteria),'accepted_cubic',50,'seconds',time.monotonic()-start,flush=True)
        Sstart=time.monotonic();mons,where,steps=tables[4]
        for index,(i,j,lcm,d)in enumerate(schedule):
            if(i,j)in criteria:progress['critical_pairs'].append({'pair':[i,j],'lcm':list(lcm),'method':'acyclic_chain','via':criteria[i,j]});continue
            poly={}
            for h,sign in[(i,1),(j,-1)]:
                shift=tuple(a-b for a,b in zip(lcm,heads[h]))
                for m,c in G[h].items():
                    mon=tuple(a+b for a,b in zip(m,shift));poly[mon]=checked(poly.get(mon,zero)+c if sign==1 else poly.get(mon,zero)-c)
            r,count=remainder(poly,tables[4]);normal=[r[where[m]]for m in standard]
            for col,m in enumerate(standard):
                value=normal[col]
                for h,q in enumerate(G[37:]):
                    b=q.get(m,zero)
                    if b:value=checked(value-normal[piv[h]]*b)
                assert not value,('actual nonzero GLOBAL degree4 S remainder',i,j,col)
                assert time.monotonic()-Sstart<300,'300-second global factored S stage'
            progress['critical_pairs'].append({'pair':[i,j],'lcm':list(lcm),'method':'exact_first37_and_four_RREF_rows','positive_reduction_steps':count})
            if(index+1)%10==0:save();print('PASS_GLOBAL_FACTORED_S',index+1,'of',len(schedule),'seconds',time.monotonic()-start,flush=True)
        assert len(progress['critical_pairs'])==172
        std={str(d):sum(s is None for s in table(G,d,engine.key)[2])for d in[3,4]};assert std=={'3':48,'4':62}
        pins=[BASIS,LITERAL,'research_inputs/first_I_A0_scalar_factors.json','certificates/first_I_Q3_cubic_rank_reduction.json.gz','code/first_I_valuation_parameter_fraction.py','code/first_I_factored_parameter_fraction.py',
            'research/proofs/SCALAR_QUARTER_TWO_POINT_BALANCED_NONDEG_FORM_I_DOUBLE_CUBIC_GENERIC_ORIGINAL_EXCLUSION.tex']
        result={'status':'GLOBAL_ALL_CLOSED_ORIGINAL_Q4_RANK_LE433_AND_PA0_AUGMENTED_RANK_LE466',
            'fresh_original_source_sha256':spec['fresh_source_sha256'],'actual_original_Q2_minor':q2,'actual_original_Q3_minor':q3,
            'fresh_all15_original_quadratic_forward_identities':True,'fresh_all4_positive_quartic_495_coefficient_identities':progress['positive_quartic_identities'],'actual_C4_determinant_mod1009':674,
            'accepted_original_exact_cubic_pair_count':50,'fresh_degree4_pairs':len(schedule)-len(criteria),'chain_degree4_pairs':len(criteria),'all_degree4_pairs':progress['critical_pairs'],'standard_monomial_counts':std,'maximum_factored_core_terms':maxcore,
            'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
            'proof_logic':['The actual quadratic forward identities and nonzero15-minor identify the quadratic spans overQ(k,tau). The accepted50 strict cubic standard representations and the actual117-minor identify the first37 source span.',
                'All four495-coefficient positive quartic identities are freshly multiplied. Their coefficient matrix has actual nonzero determinant674 at a good point. Thus each added quartic belongs to the original quadratic ideal overQ(k,tau).',
                'Every degree4 critical pair has a fresh exact signed-factor first37 remainder in the four-row RREF span,or an acyclic chain representation. The original50 exact cubic representations are reused,not re-audited. Truncated Buchberger gives62 standard quartics and generic originalQ4rank433.',
                'All434-minors of the raw original675-source polynomial matrix consequently vanish identically on the full two-parameter plane. Hence rank<=433 at every closed coefficient,including every basis pole.',
                'The accepted written original genericPA0 membership,plus33 original Pf columns,gives augmented original708+PA0 rank<=466 generically. Every467-minor is a polynomial identity,so the bound holds at every closed pair. This genericPA0 dependency is retained with its separate audit status.'],
            'limits':['Upper bounds only;closed lower minors and AS exclusion on finiteE and other charts remain separate.','No fullAS4 completion or fresh replay of the huge original genericPf residual is claimed.']}
        signal.alarm(0);assert time.monotonic()-start<600;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'seconds',time.monotonic()-start,flush=True);return result
    except BaseException as e:
        progress.update(status='BOUNDED_GLOBAL_FACTORED_Q4_STOP',error=str(e),seconds=time.monotonic()-start,maximum_factored_core_terms=maxcore);(scratch/('stopped_'+str(time.time_ns())+'.json')).write_text(json.dumps(progress,indent=2)+'\n');raise


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'global factored Q4 replay mismatch'
