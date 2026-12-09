"""Exact QQ polynomial-span certificates split by disjoint monomial support.

Finite-field membership is discovery only. Each accepted certificate is checked
by verify_polynomial_span on the original unsplit QQ polynomials.
"""
import sympy as s
from flint import nmod_mat
from exact_polynomial_span import certify_polynomial_span,verify_polynomial_span,polynomial_hash

def support_blocks(sources,targets):
    parent={}
    def root(m):
        parent.setdefault(m,m)
        while parent[m]!=m:parent[m]=parent[parent[m]];m=parent[m]
        return m
    for p in sources:
        mm=list(p.monoms())
        if not mm:continue
        rr=root(mm[0])
        for m in mm[1:]:parent[root(m)]=rr
    groups={};source_groups={}
    for j,p in enumerate(sources):
        if p:source_groups.setdefault(root(next(iter(p))),[]).append(j)
    for j,p in enumerate(targets):
        for m,co in p.items():
            rr=root(m);groups.setdefault(rr,{}).setdefault(j,{})[m]=co
    result=[]
    for rr,td in groups.items():
        ii=source_groups.get(rr,[]);jj=sorted(td);R=sources[0].ring
        result.append((ii,jj,[R.from_dict(td[j]) for j in jj]))
    return sorted(result,key=lambda item:(len(item[0]),item[0][:1]))

def modular_members_by_blocks(sources,targets,prime=1009):
    members=set(range(len(targets)));reports=[]
    for ii,jj,pieces in support_blocks(sources,targets):
        if not ii:members.difference_update(jj);continue
        ss=[sources[j] for j in ii];mons=sorted({m for p in ss+pieces for m in p});mi={m:j for j,m in enumerate(mons)}
        def row(p):
            out=[0]*len(mons)
            for m,co in p.items():
                q=s.QQ.to_sympy(co);out[mi[m]]=int(q.p)*pow(int(q.q)%prime,-1,prime)%prime
            return out
        S=nmod_mat([row(p) for p in ss],prime);E,rank=S.rref();del S
        piv=[next(j for j in range(E.ncols()) if E[k,j]) for k in range(rank)]
        T=[row(p) for p in pieces];coeff=nmod_mat([[rr[j] for j in piv]+[0]*(E.nrows()-rank) for rr in T],prime);rem=nmod_mat(T,prime)-coeff*E
        for k,j in enumerate(jj):
            if any(rem[k,l] for l in range(rem.ncols())):members.discard(j)
        reports.append({'sources':len(ss),'monomials':len(mons),'modular_rank':rank})
        print('SUPPORT_BLOCK_GF',reports[-1],flush=True)
    return sorted(members),reports

def certify_polynomial_span_blocks(sources,targets,max_primes=24):
    identities=[[] for _ in targets];blocks=[]
    for ii,jj,pieces in support_blocks(sources,targets):
        assert ii,'Target monomial outside the support of all sources'
        print('EXACT_SUPPORT_BLOCK',len(ii),'sources',len(jj),'targets',flush=True)
        cert=certify_polynomial_span([sources[j] for j in ii],pieces,max_primes=max_primes,prefer_sparse=True)
        for local_j,terms in enumerate(cert['identities']):
            identities[jj[local_j]].extend({'source':ii[t['source']],'coefficient':t['coefficient']} for t in terms)
        blocks.append({'source_count':len(ii),'target_indices':jj,'discovery_primes':cert['discovery_primes']})
    used={str(t['source']) for terms in identities for t in terms}
    report={'status':'PASS','source_count':len(sources),'target_hashes':[polynomial_hash(p) for p in targets],
      'source_hashes':{j:polynomial_hash(sources[int(j)]) for j in used},'identities':identities,
      'support_block_decomposition':blocks,'modular_rank_not_an_assumption':True}
    verify_polynomial_span(sources,targets,report)
    return report
