#!/usr/bin/env python3
"""Fresh char0 replay of all three fixed single-A0 exception identities.

Uses the pinned polynomial kernel frames directly, checks their exact kernel
identities, rebuilds every used primitive quadric from adapted source data,
and multiplies the fixed positive weights on every degree-four row. No new
function-field Gaussian solve or degree-four Groebner assertion is needed.
"""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import time

from flint import fmpq_mpoly_ctx, fmpq_mpoly, nmod_mat
from first_I_reflected_regular_points import ROOT, archive, Point


def generic_structure(geom):
    """Fresh positive quadric relations and universal marker-row identity."""
    pc=fmpq_mpoly_ctx.get(('k','tau'));zero=pc.constant(0)
    ad=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i) for i in range(6))+('k','tau'))
    ec=fmpq_mpoly_ctx.get(('k','tau','u'));ez=ec.constant(0)
    def embed(q):return ad.from_dict({(0,)*8+e:c for e,c in q.to_dict().items()})
    def groups(f):
        out={}
        for e,c in f.to_dict().items():out.setdefault(e[:8],{})[e[8:]]=c
        return {m:pc.from_dict(d) for m,d in out.items()}
    Q=[fmpq_mpoly(s,ad) for s in geom['adapted_quadrics']]
    normalizers=[]
    for i,r in enumerate(geom['five_vanishing_quadric_relations']):
        ns=[fmpq_mpoly(c['n'],pc) for c in r['coefficients']]
        ds=[fmpq_mpoly(c['d'],pc) for c in r['coefficients']]
        D=pc.constant(1)
        for d in ds:D=D//D.gcd(d)*d
        L=embed(D)*Q[r['source_Q_index']]
        for j,a,d in zip(r['basis'],ns,ds):L-=embed(a*(D//d))*Q[j]
        F=fmpq_mpoly(geom['five_quadrics'][i],ad);aa,bb=groups(L),groups(F)
        m=next(iter(bb));mu,rem=divmod(aa.get(m,zero),bb[m]);assert not rem and mu
        assert L==embed(mu)*F,('nonzero exact positive quadric relation',i)
        normalizers.append(str(mu))
        row=[ez]*8
        for e,c in F.to_dict().items():
            ex=list(e[:8]);j=0 if ex[0] else 1;assert ex[j];ex[j]-=1
            col=next(h for h in range(8) if ex[h])
            row[col]+=ec.from_dict({(e[8],e[9],int(j==0)):c})
        assert row==[fmpq_mpoly(t,ec) for t in geom['matrix_E6x8'][i]]
    assert [fmpq_mpoly(t,ec) for t in geom['matrix_E6x8'][5]]==[ec.constant(1),-ec.gens()[2]]+[ez]*6
    generic=archive('research/experiments/checkpoint_5972/5967_eight_ratio_kernel_and_binary_gcd.json.gz')
    columns=[[fmpq_mpoly(s,ec) for s in col] for col in generic['kernel_polynomial_columns']]
    assert len(columns)==2 and all(not c[j] for c in columns for j in (0,1))
    EE=[[fmpq_mpoly(s,ec) for s in row] for row in geom['matrix_E6x8']]
    for col in columns:
        for row in EE:assert not sum((a*b for a,b in zip(row,col)),ez)
    def value(q):
        c=q(8,9,2);return int(c.numerator)*pow(int(c.denominator),-1,1009)%1009
    assert nmod_mat([[value(c) for c in row] for row in EE],1009).rank()==6
    assert nmod_mat([[value(columns[j][i]) for j in range(2)] for i in range(8)],1009).rank()==2
    return {'five_positive_quadric_identities_char0':5,'cleared_relation_normalizers':normalizers,
            'all40_ratio_pencil_entries_from_quadrics':'EXACT_CHAR0',
            'generic_kernel_components_char0':12,'generic_kernel_m0_m1_components_zero':True,
            'generic_E_rank_at_8_9_2_mod1009':6,'generic_kernel_rank_at_same_point':2,
            'consequence':'All7x7 minors of E augmented by either marker row vanish as polynomial identities.'}


def replay(scratch):
    start=time.monotonic();scratch.mkdir(parents=True,exist_ok=True)
    geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz')
    literal=archive('research/experiments/checkpoint_5972/5969_eight_exceptions_QQ.json.gz')
    structure=generic_structure(geom)
    print('PASS_FRESH_GENERIC_RATIO_STRUCTURE',time.monotonic()-start,flush=True)
    ad=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i) for i in range(6))+('k','tau'))
    pc=fmpq_mpoly_ctx.get(('k','tau'));zero=pc.constant(0)
    ec=fmpq_mpoly_ctx.get(('k','tau','u'))
    E=[]
    for row in geom['matrix_E6x8']:
        rr=[]
        for text in row:
            f=fmpq_mpoly(text,ec)
            rr.append([pc.from_dict({e[:2]:c for e,c in f.to_dict().items() if e[2]==d}) for d in (0,1)])
        E.append(rr)
    def groups(f,n):
        out={}
        for e,c in f.to_dict().items():out.setdefault(e[:n],{})[e[n:]]=c
        return {m:pc.from_dict(d) for m,d in out.items()}
    points=[Point(299,981),Point(741,473)]
    reports=[]
    for fi,r in enumerate(literal['records']):
        n=r['kernel_dimension'];wc=fmpq_mpoly_ctx.get(tuple('v'+str(i) for i in range(n))+('k','tau'))
        v=list(wc.gens()[:n]);k,tau=wc.gens()[-2:]
        def embed(q):return wc.from_dict({(0,)*n+e:c for e,c in q.to_dict().items()})
        images=[fmpq_mpoly(s,wc) for s in r['kernel_images']]
        x=[groups(f,n) for f in images]
        num,den=fmpq_mpoly(r['root_numerator'],pc),fmpq_mpoly(r['root_denominator'],pc)
        kk,tt=pc.gens()
        expected=[(kk+1,-pc.constant(1)),
                  (kk**3-kk*kk*tt+3*kk*kk-kk*tt-kk-3,-kk*kk+3*kk*tt+1),
                  (kk*((kk+1)*tt-8*kk-4),8*kk-2)]
        alpha,beta=expected[fi]
        assert den and not alpha*num+beta*den,('literal root differs from specified factor',fi)
        Er=[[a*den+b*num for a,b in row] for row in E]
        for i in range(6):
            for j in range(n):
                m=tuple(int(h==j) for h in range(n))
                assert not sum((Er[i][h]*x[h].get(m,zero) for h in range(8)),zero),('nonzero char0 kernel component',fi,i,j)
        assert Er[-1][0], 'kernel-negative-control direction must be nonzero'
        # Adding1 to the m0 component of the first kernel column makes this
        # actual last-row coefficient nonzero, with E and all sources fixed.
        kernel_negative='REJECTED_BY_NONZERO_LAST_ROW'
        def ratio(raw,normalized,label):
            aa,bb=groups(raw,n),groups(normalized,n);assert aa and bb
            m=next(iter(bb));q,rem=divmod(aa.get(m,zero),bb[m]);assert not rem and q
            assert raw==embed(q)*normalized,('raw normalization equality',fi,label)
            for point in points:point.nonzero(str(q),f'exception{fi}_{label}_content')
            return q
        Praw=fmpq_mpoly(geom['adapted_P'],ad).compose(*(images+[k,tau]))
        P=fmpq_mpoly(r['normalized_P'],wc);M=fmpq_mpoly(r['normalized_m1'],wc)
        pscale=ratio(Praw,P,'P');mscale=ratio(images[1],M,'m1')
        mons2=[tuple(ix.count(j) for j in range(n)) for ix in itertools.combinations_with_replacement(range(n),2)]
        ids=r['degree4_sources_selected'];used=sorted({j//len(mons2) for j in ids})
        Q={};contents=[]
        for j in used:
            raw=fmpq_mpoly(geom['adapted_quadrics'][j],ad).compose(*(images+[k,tau]));assert raw
            content=zero
            for c in groups(raw,n).values():content=content.gcd(c)
            assert content
            normalized=raw//embed(content)
            lcd=math.lcm(*(int(c.denominator) for c in normalized.coeffs()))
            normalized*=lcd
            integer_content=math.gcd(*(abs(int(c)) for c in normalized.coeffs()))
            normalized/=integer_content
            assert raw==embed(content*integer_content/lcd)*normalized
            for point in points:point.nonzero(str(content),f'exception{fi}_Q{j}_content')
            Q[j]=groups(normalized,n)
            contents.append({'Q_index':j,'parameter_content':str(content),'constant_clear':lcd,'integer_content':integer_content})
        print('EXCEPTION_PRIMITIVE_SOURCES_READY',fi,used,'seconds',time.monotonic()-start,flush=True)
        ys=r['degree4_coefficients']
        ds=[fmpq_mpoly(c['d'],pc) for c in ys];ns=[fmpq_mpoly(c['n'],pc) for c in ys]
        D=pc.constant(1)
        for d in ds:assert d;D=D//D.gcd(d)*d
        Ns=[a*(D//d) for a,d in zip(ns,ds)]
        result={}
        for source,weight in zip(ids,Ns):
            qj,mi=divmod(source,len(mons2));shift=mons2[mi]
            for m,c in Q[qj].items():
                at=tuple(a+b for a,b in zip(m,shift));result[at]=result.get(at,zero)+weight*c
        target=groups(P*M,n)
        mons4=[tuple(ix.count(j) for j in range(n)) for ix in itertools.combinations_with_replacement(range(n),4)]
        for m in mons4:assert result.get(m,zero)==D*target.get(m,zero),('nonzero full positive identity row',fi,m)
        m=mons4[0];assert result.get(m,zero)!=D*(target.get(m,zero)+1)
        reports.append({'root_factor':r['root_factor'],'kernel_dimension':n,
                        'char0_kernel_components':6*n,'sources':len(ids),'all_rows':len(mons4),
                        'used_quadric_contents':contents,'raw_P_normalizer':str(pscale),'raw_m1_normalizer':str(mscale),
                        'positive_identity_all_rows':'EXACT_CHAR0','target_plus_one_negative':'REJECTED',
                        'kernel_plus_one_negative':kernel_negative})
        print('PASS_FRESH_EXCEPTION_ALL_CHAR0_ROWS',fi,len(mons4),'seconds',time.monotonic()-start,flush=True)
    report={'status':'EXACT_FRESH_SINGLE_FLAG_THREE_EXCEPTION_IDENTITIES_ALL65_ROWS',
            'records':reports,'generic_structure':structure,'seconds':time.monotonic()-start,
            'scope':'Exact source/kernel/positive identities and normalization regularity; combine with the reflected-curve proof for AS exclusion.'}
    (scratch/'all65_report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS_FRESH_SINGLE_FLAG_ALL65',report['seconds'],flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_single_flag_exception_replay')
    args=ap.parse_args();replay(args.scratch.resolve())
