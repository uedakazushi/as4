#!/usr/bin/env python3
"""All degree<=4 S pairs of the new tau24 positive family,with indexed division.

New one-variable42-element family,not the stopped bivariate222-pair run.
300s,RF complexity16384,all exact coefficients;no finite rank upper bound.
"""
import argparse,hashlib,json,signal,time,itertools
from first_I_reflected_regular_points import ROOT,archive
from exact_parameter_fraction import RF,ZERO
from first_I_tau24_A0_probe import ep,ONE
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_tau24_quartic_upper_bound.json.gz'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('300-second tau24 degree4 indexed S verification')
    signal.signal(signal.SIGALRM,expired);signal.alarm(300)
    inp=archive('research_inputs/first_I_tau24_graded_positive_discovery.json.gz')
    positive=archive('certificates/first_I_tau24_graded_generic_exclusion.json.gz')
    assert positive['status']=='ORIGINAL_TAU24_GENERIC_PA0_NECESSARY_AND_ALL_CANDIDATES_NON_AS'
    priority=[7,1,5,8,6,2,4,0,3];key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)))
    G=[{tuple(m):RF.decode(c)for m,c in q}for stage in inp['basis_stages']for q in stage['basis']]
    heads=[max(q,key=key)for q in G];assert len(G)==42
    def divides(a,b):return all(x<=y for x,y in zip(a,b))
    monomials={d:sorted({tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),d)},key=key,reverse=True)for d in[3,4]}
    tables={};standard={}
    for d,mons in monomials.items():
        where={m:i for i,m in enumerate(mons)};table=[]
        for i,m in enumerate(mons):
            candidates=[j for j,h in enumerate(heads)if divides(h,m)]
            if not candidates:table.append(None);continue
            j=candidates[0];shift=tuple(a-b for a,b in zip(m,heads[j]));terms=[]
            for mon,c in G[j].items():
                if mon==heads[j]:continue
                index=where[tuple(a+b for a,b in zip(mon,shift))];assert index>i
                terms.append((index,c))
            table.append(terms)
        tables[d]=where,table;standard[d]=sum(r is None for r in table)
    assert standard=={3:48,4:62}
    pairs=[]
    for i in range(len(G)):
        for j in range(i):
            lcm=tuple(max(a,b)for a,b in zip(heads[i],heads[j]));degree=sum(lcm)
            if degree<=4 and any(min(a,b)for a,b in zip(heads[i],heads[j])):pairs.append((i,j,lcm,degree))
    report_pairs=[];steps_total=0
    for index,(i,j,lcm,d)in enumerate(pairs):
        where,table=tables[d];coeff=[ZERO]*len(where)
        for h,sign in[(i,1),(j,-1)]:
            shift=tuple(a-b for a,b in zip(lcm,heads[h]))
            for m,c in G[h].items():at=where[tuple(a+b for a,b in zip(m,shift))];coeff[at]=coeff[at]+c if sign==1 else coeff[at]-c
        steps=0
        for row,terms in enumerate(table):
            c=coeff[row]
            if not c or terms is None:continue
            coeff[row]=ZERO
            for at,b in terms:
                value=coeff[at]-c*b;assert value.complexity()<=16384,'tau24 S coefficient complexity16384';coeff[at]=value
            steps+=1
        assert not any(coeff),('actual nonzero degree4 S remainder',i,j,d)
        report_pairs.append({'pair':[i,j],'lcm':list(lcm),'degree':d,'exact_zero_remainder':True,'positive_reduction_steps':steps})
        steps_total+=steps
        if(index+1)%10==0:print('PASS_TAU24_INDEXED_S',index+1,'of',len(pairs),'seconds',time.monotonic()-start,flush=True)
    pins=['research_inputs/first_I_tau24_graded_positive_discovery.json.gz',
          'certificates/first_I_tau24_graded_generic_exclusion.json.gz','code/exact_parameter_fraction.py']
    report={'status':'TAU24_UNIFORM_Q4_RANK_LE433_AND_ORIGINAL708_PA0_AUGMENTED_RANK_LE466',
            'positive_basis_degree_distribution':{'2':15,'3':23,'4':4},
            'all_degree3_and4_critical_pairs':report_pairs,'standard_monomial_counts':{str(d):n for d,n in standard.items()},
            'all_exact_positive_reduction_steps':steps_total,
            'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
            'proof_logic':[
              'The preceding fresh source proof puts every basis element in the original quadratic ideal and identifies the15 quadratic span exactly. Thus the displayed family generates the original ideal overQQ(k).',
              'Every nontrivial critical S pair through degree4 reduces exactly to zero. Relatively prime heads use the standard product criterion;higher-degree pairs cannot affect degrees<=4. Hence the truncated Buchberger criterion applies.',
              'There are62 standard quartics among495 monomials,so originalQ4 rank is433 overQQ(k). The raw675-source matrix has polynomial k entries,so all434-minors vanish identically and rank<=433 at every closed k value,including basis poles.',
              'Adding the original33 Pf columns gives rank<=466. The proved genericPA0 membership gives the same generic upper bound after adding its target column. Every467-minor is a polynomial identity,hence the augmented original708 matrix has rank<=466 at every closed k.',
              'Consequently at any irreducible closed coefficient field where a raw original708 minor of order466 is nonzero,originalPA0 membership extends automatically,without inverting the old generic weights.'],
            'limits':['Uniform upper bounds only on the tau24 line. Closed rank lower bounds and postA0 exceptions still need checks.','No global two-variableQ4rank433 or fullAS4 classification is asserted.']}
    signal.alarm(0);assert time.monotonic()-start<300
    folder=ROOT/'work/first_I_tau24_quartic_upper_bound_verify';folder.mkdir(exist_ok=True)
    (folder/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();r=compute()
    if a.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'tau24 quartic upper-bound replay mismatch'
