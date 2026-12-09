#!/usr/bin/env python3
"""Complete the positively certified small affine basis within finite gates.

At most128 polynomials/100000 stored terms,degree8,one million reductions,
120s/2GiB. New rows are exact spans of explicit full S-remainders.
"""
import itertools,json,resource,signal,time
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT


def complete(names,initial):
    ctx=fmpq_mpoly_ctx.get(tuple(names),ordering='degrevlex');zero=ctx.constant(0)
    G=[fmpq_mpoly(q,ctx)for q in initial];G=[g/g.leading_coefficient()for g in G];leads=[next(g.terms())[0]for g in G];steps=0;rounds=[]
    def reduce(p):
        nonlocal steps
        remainder=zero
        while p:
            steps+=1;assert steps<=1000000
            m,c=next(p.terms());assert sum(m)<=8 and len(p)<=100000
            j=next((j for j,l in enumerate(leads)if all(a>=b for a,b in zip(m,l))),None)
            term=ctx.from_dict({m:c})
            if j is None:remainder+=term;p-=term
            else:p-=ctx.from_dict({tuple(a-b for a,b in zip(m,leads[j])):c})*G[j]
        return remainder
    for stage in range(16):
        assert len(G)<=128 and sum(len(g)for g in G)<=100000
        residuals=[];pairkeys=[]
        for i,j in itertools.combinations(range(len(G)),2):
            a=leads[i];b=leads[j];l=tuple(max(x,y)for x,y in zip(a,b));assert sum(l)<=8
            S=ctx.from_dict({tuple(x-y for x,y in zip(l,a)):1})*G[i]-ctx.from_dict({tuple(x-y for x,y in zip(l,b)):1})*G[j]
            r=reduce(S)
            if r:residuals.append(r);pairkeys.append([i,j])
        if not residuals:
            assert all(not reduce(fmpq_mpoly(q,ctx))for q in initial)
            return {'status':'EXACT_AFFINE_BUCHBERGER_COMPLETION_DISCOVERY','names':names,'initial_basis':initial,'rounds':rounds,'complete_basis':list(map(str,G)),'all_final_S_pairs':len(G)*(len(G)-1)//2,'reduction_steps':steps}
        dictionaries=[q.to_dict()for q in residuals];mons=sorted(set(m for q in dictionaries for m in q),key=lambda m:(sum(m),tuple(-a for a in reversed(m))),reverse=True)
        M=fmpq_mat([[q.get(m,0)for m in mons]for q in dictionaries]);R,rank=M.rref()
        added=[ctx.from_dict({m:R[i,j]for j,m in enumerate(mons)if R[i,j]})for i in range(rank)]
        # The exact full row-space equality gives positive membership of every
        # new row in the previous basis ideal without exporting huge lifts.
        assert fmpq_mat([[q.to_dict().get(m,0)for m in mons]for q in added]).rank()==rank
        rounds.append({'round':stage,'previous_basis_count':len(G),'all_previous_S_pairs':len(G)*(len(G)-1)//2,'nonzero_pair_keys':pairkeys,'nonzero_remainders':list(map(str,residuals)),'exact_row_space_rank':rank,'new_basis_rows':list(map(str,added))})
        print('AFFINE_BUCHBERGER_ROUND',stage,'old',len(G),'residuals',len(residuals),'rank',rank,'steps',steps,flush=True)
        G.extend(added);leads.extend(next(g.terms())[0]for g in added)
    raise RuntimeError('finite sixteen-round gate reached;no completion claim')


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau2_affine_completion';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    parent=json.loads((ROOT/'work/first_I_simple_tau2_seven_affine/report.json').read_text());report=complete(parent['names'],parent['basis']);report['seconds']=time.monotonic()-begin;signal.alarm(0)
    (work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'basis',len(report['complete_basis']),'seconds',report['seconds'],flush=True);return report


if __name__=='__main__':run()
