#!/usr/bin/env python3
"""Bounded discovery of one extra Pf's fixed433-frame quotient remainder.

The deterministic division projects to62 monomials modulo the selected
433-dimensional subspace. No degree4 Groebner confluence is assumed.
Nonzero remainder is NOT a nonmembership claim in the whole Q ideal.
"""
import argparse,hashlib,json,time
from first_I_reflected_regular_points import ROOT,archive,prepare
from first_I_double_cubic_generic_exclusion import Division
from first_I_other_curves_rank_bound import extra_pfaffians

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--extra',type=int,choices=[0,1],default=0);ap.add_argument('--factored',action='store_true');ap.add_argument('--modular-screen',action='store_true');ap.add_argument('--signed-valuations',action='store_true');args=ap.parse_args();assert not args.modular_screen or args.factored;assert not args.signed_valuations or args.modular_screen;start=time.monotonic();scratch=ROOT/(f'work/first_I_extra_pf_quotient_{args.extra}'+('_factored'if args.factored else '')+('_screen'if args.modular_screen else '')+('_valuations'if args.signed_valuations else ''));spec=prepare(scratch/'raw');engine=Division(archive(spec['archive_sources'][4]['archive']));texts=extra_pfaffians(scratch/'raw');text=texts[args.extra];f=engine.parse(text);print('EXTRA_PF_QUOTIENT_START',args.extra,'monomials',len(f),'source_bytes',len(text),'seconds',time.monotonic()-start,flush=True)
    if args.factored:
        from first_I_factored_parameter_fraction import FF,initialize,STATS
        if args.signed_valuations:
            from first_I_valuation_parameter_fraction import VF as FF,STATS
        initialize(archive('research_inputs/first_I_A0_scalar_factors.json')['factors'],screen=args.modular_screen);engine.G=[{m:FF.from_old(c)for m,c in q.items()}for q in engine.G];f={m:FF.from_old(c)for m,c in f.items()};zero=FF();steps=0
        while f:
            options=[m for m in f if m in engine.reducers]
            if not options:break
            m=max(options,key=engine.key);j,shift=engine.reducers[m];c=f.pop(m)
            for mm,co in engine.G[j].items():
                if mm==engine.LM[j]:continue
                at=engine.add(mm,shift);v=f.get(at,zero)-c*co
                if v:f[at]=v
                else:f.pop(at,None)
            steps+=1
            if steps%50==0:print('FACTORED_PARAMETER_DIVISION',steps,len(f),'seconds',time.monotonic()-start,flush=True)
        remainder=f
    else:remainder=engine.reduce(f,'extraPf'+str(args.extra))
    assert all(m not in engine.reducers for m in remainder)
    result={'status':'EXACT_FIXED_TRIANGULAR_SUBSPACE_REMAINDER_DISCOVERY_ONLY','extra':args.extra,'source_text_sha256':hashlib.sha256(text.encode()).hexdigest(),
            'remainder':[[m,c.encode()]for m,c in sorted(remainder.items())],'monomials':len(remainder),'source_binary_sha256':spec['fresh_source_sha256'],
            'limitations':['No whole-Q-ideal nonmembership inferred.','Need33 old Pf quotient columns and a positive exact identity before adopting extra-Pf membership.']}
    if args.factored:result['factored_parameter_arithmetic']=dict(stats=STATS,signed_valuations=args.signed_valuations,factor_inventory_sha256=hashlib.sha256((ROOT/'research_inputs/first_I_A0_scalar_factors.json').read_bytes()).hexdigest())
    (scratch/'quotient_remainder.json').write_text(json.dumps(result,indent=2)+'\n');print('EXTRA_PF_QUOTIENT_DONE',args.extra,len(remainder),'seconds',time.monotonic()-start,flush=True)
