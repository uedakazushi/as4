#!/usr/bin/env python3
"""Exact41-source residual module after only the Q2/S3 positive prefix.

600s/2GiB,UF16384,integer clearing24000/40000bits retained.
Old quartic normalforms are only discovery inputs;each reconstructed
residual is checked directly against the original source and prefix.
"""
import hashlib,itertools,json,resource,signal,time
from flint import fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_xy_one_threeL_nine_source import source
from first_I_xy_one_positive_row_replay import Replay
from first_I_univariate_fraction import UF,UZERO
from fixed_certificate_archive import write_new_archive


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));Q,Pf,P,spec=source();old=archive('research_inputs/first_I_xy_one_rank_atlas_A_positive_rows.json.gz');fixed=archive('research_inputs/first_I_xy_one_threeL_positive_prefix_and_bulk_selection_WIP.json.gz');replay=Replay(Q,Pf,spec);basis=replay.prefix({'positive_S_traces':old['positive_S_traces'][:1]},fixed);assert len(basis)==38;S=replay.D;normal=replay.normal(basis,4);assert len(normal)==65;decode=lambda q:{tuple(m):UF(fmpz_poly(c[0]),fmpz_poly(c[1]))for m,c in q};enc=lambda c:[list(map(int,c.num.coeffs())),list(map(int,c.den.coeffs()))];encode=lambda q:[[list(m),enc(c)]for m,c in sorted(q.items(),key=lambda a:replay.key(a[0]),reverse=True)];quartics=[decode(q)for q in fixed['records'][2]['basis']]+[decode(q)for q in old['records'][0]['basis']];cached=archive('research_inputs/first_I_xy_one_nine_cached_Pf_prefix_inputs.json.gz');known={r['original_source_label'][1]:r for r in cached['source_traces']};olditems={r['original_Pf_index']:r for r in old['selected_original_Pf_traces']};heads=[max(q,key=replay.key)for q in basis];rules={}
    for m in replay.mons[4]:
        j=next((j for j,h in enumerate(heads)if all(a<=b for a,b in zip(h,m))),None)
        if j is not None:
            shift=tuple(a-b for a,b in zip(m,heads[j]));rules[m]=(j,shift,[(tuple(a+b for a,b in zip(mon,shift)),c)for mon,c in basis[j].items()if mon!=heads[j]])
    rows=[]
    for k in range(41):
        if k in known:
            item=known[k];q=decode(item['positive_residual']);trace=item['prefix_exact_reduction_trace']
        elif k in olditems:
            item=olditems[k];q=decode(item['positive_residual']);trace=[]
            for j,shift,c in item['exact_reduction_trace']:
                if j<38:trace.append([j,shift,c]);continue
                assert not any(shift);a=UF(fmpz_poly(c[0]),fmpz_poly(c[1]));row=quartics[j-38];assert all(m in normal for m in row)
                for m,v in row.items():
                    z=q.get(m,UZERO)+a*v;assert z.complexity()<=16384
                    if z:q[m]=z
                    else:q.pop(m,None)
        else:
            q=Pf[k].copy();trace=[]
            for m in replay.mons[4]:
                if m not in q or m not in rules:continue
                j,shift,tail=rules[m];c=q.pop(m);trace.append([j,list(shift),enc(c)])
                for at,a in tail:
                    z=q.get(at,UZERO)-c*a;assert z.complexity()<=16384
                    if z:q[at]=z
                    else:q.pop(at,None)
        assert all(m in normal for m in q);terms=[]
        for j,shift,c in trace:
            lead=tuple(a+b for a,b in zip(heads[j],shift));first=next(i for i,h in enumerate(heads)if all(a<=b for a,b in zip(h,lead)));assert first==j;terms.append((basis[j],tuple(shift),replay.scalar(c)))
        for c in q.values():replay.support(c.den)
        replay.trace(Pf[k],q,terms,'prefixOnlyPf'+str(k));rows.append({'source_Pf_index':k,'prefix_exact_reduction_trace':trace,'positive_residual':encode(q)});print('EXACT_ORIGINAL_PF_PREFIX_MODULE_ROW',k,'seconds',time.monotonic()-start,flush=True)
    assert replay.D==S,'The reconstructed prefix residual unexpectedly acquired a new scalar pole';r={'status':'EXACT41_ORIGINAL_PF_RESIDUALS_AFTER_Q2_S3_PREFIX','fresh_source_sha256':spec['fresh_source_sha256'],'prefix_record_input':'research_inputs/first_I_xy_one_threeL_positive_prefix_and_bulk_selection_WIP.json.gz','prefix_positive_S_traces':old['positive_S_traces'][:1],'normal_degree4_monomials':normal,'prefix_degree4_rank':430,'affine_boundary_normal_monomials':[m for m in normal if not m[8]],'prefix_source_localization_polynomial':list(map(int,S.coeffs())),'prefix_source_localization_degree':S.degree(),'source_rows':rows,'integer_replay_counts':replay.counts,'limits':['No residualrank lowerbound or secondASopen is asserted by these source rows alone.']};signal.alarm(0);print(r['status'],'Sdegree',S.degree(),'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(r))


if __name__=='__main__':
    r=compute();write_new_archive(ROOT/'research_inputs/first_I_xy_one_nine_41_Pf_prefix_NF_inputs.json.gz',r)
