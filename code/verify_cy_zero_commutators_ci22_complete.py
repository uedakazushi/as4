"""Finite support coverage and exact monomial isomorphism equations for CI(2,2).
Earlier theorem certificates are dependencies, not re-proved by this audit.
"""
from pathlib import Path
from itertools import permutations, combinations
from collections import Counter
import json, hashlib
import sympy as s
from sympy.matrices.normalforms import smith_normal_decomp
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_paper_series import read_series_sources

ROOT=Path(__file__).resolve().parents[1]
SLUG='cy_zero_commutators_ci22_complete'

def dependency_names(root=ROOT):
    """Preserve the CI(2,2) dependency interval in recursive source order."""
    sources=read_series_sources(root)
    names=[Path(path).stem for _,path in sources.visits
           if path.startswith('research/proofs/CY_ZERO_COMMUTATORS_')]
    start=names.index('CY_ZERO_COMMUTATORS_DOUBLE_COVER_COMPLETE')
    # Later chapters address different geometric strata. The original CI(2,2)
    # chapter has 31 preceding certificates, all retained in this interval.
    end=names.index(SLUG.upper(),start)
    assert end-start>=31
    return names[start:end]

def lattice_data(weights):
    """Rows of L below the Smith rank give the full integral relation lattice."""
    W=s.Matrix(weights) if weights else s.zeros(0,4)
    if not weights:return {'rank':0,'smith':[],'relations':[]}
    D,L,T=smith_normal_decomp(W,domain=s.ZZ)
    assert D==L*W*T and abs(L.det())==abs(T.det())==1
    rank=W.rank();assert all(D[i,j]==0 for i in range(rank,W.rows) for j in range(4))
    rel=L[rank:,:];assert rel*W==s.zeros(W.rows-rank,4)
    return {'rank':rank,'smith':[int(D[i,i]) for i in range(rank)],'relations':rel.tolist()}

def main():
    edges=[(i,j) for i in range(4) for j in range(4) if i!=j]
    pp=list(permutations(range(4)));counts=Counter();orbits={}
    for mask in range(1<<12):
        E={edges[k] for k in range(12) if mask>>k&1}
        degrees=[sum(i==a for a,b in E) for i in range(4)]
        if not E:branch='shared_zero'
        elif 1 in degrees:branch='outdegree_one'
        elif 2 in degrees:branch='outdegree_two'
        elif len(E)==12:branch='full_shared'
        else:branch='inactive_vertex_excluded'
        counts[branch]+=1
        orbit=[]
        for p in pp:
            moved={(p[a],p[b]) for a,b in E}
            orbit.append(sum(1<<edges.index(e) for e in moved))
        key=min(orbit);orbits.setdefault(key,branch);assert orbits[key]==branch
        if branch=='outdegree_one':
            assert any({b for a,b in {(p[i],p[j]) for i,j in E} if a==0}=={3} for p in pp)
        if branch=='outdegree_two':
            assert any({b for a,b in {(p[i],p[j]) for i,j in E} if a==0}=={1,3} for p in pp)
        if branch=='inactive_vertex_excluded':assert set(degrees)<={0,3} and 1<=sum(d==3 for d in degrees)<=3
    assert sum(counts.values())==4096 and len(orbits)==218
    # All monomial transformations on relation graphs; coefficients remain symbolic.
    _,_,_,U,K,_,_,_,_,_,_=setup();LU=(U.T*U).inv()*U.T;LK=(K.T*K).inv()*K.T
    F=s.Matrix(6,6,s.symbols('f:36'));pairs=list(combinations(range(4),2));weights=[]
    for row in range(6):
        for col in range(6):weights.append([int(j in pairs[row])-int(j in pairs[col]) for j in range(4)])
    perm_records=[]
    for p in pp:
        P=s.zeros(4)
        for j in range(4):P[p[j],j]=1
        Q=s.kronecker_product(P,P);S=LU*Q*U;T=LK*Q*K
        assert Q*U==U*S and Q*K==K*T
        Fp=T*F*S.inv()
        assert Q*(U+K*F)==(U+K*Fp)*S
        assert all(sum(v!=0 for v in S.row(i))==sum(v!=0 for v in T.row(i))==1 for i in range(6))
        perm_records.append({'permutation':p,'symmetric':S.tolist(),'alternating':T.tolist()})
    d=s.symbols('d:4',nonzero=True);DG=s.diag(*d);Q=s.kronecker_product(DG,DG)
    SD=s.diag(*[d[i]*d[j] for i,j in pairs]);assert Q*U==U*SD and Q*K==K*SD
    FD=SD*F*SD.inv()
    for j in range(36):assert s.cancel(FD[j]-F[j]*s.prod(d[k]**weights[j][k] for k in range(4)))==0
    full_lattice=lattice_data(weights)
    # Exact representative supports include empty, a nonprimitive character, and full support.
    lattice_cases=[lattice_data([]),lattice_data([[2,-2,0,0]]),full_lattice]
    deps=[]
    for name in dependency_names():
        path=ROOT/'certificates'/f'{name.lower()}_certificate.json'
        data=json.loads(path.read_text());assert data['status']=='PASS',path
        deps.append({'certificate':str(path.relative_to(ROOT)),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'status':'PASS'})
    report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
        'scope':'CI(2,2) zero-commutator CY stratum only; structural proof uses earlier theorems',
        'support_counts':dict(counts),'support_orbits':len(orbits),'orbit_branch_counts':dict(Counter(orbits.values())),
        'all_orbit_representatives':[{'mask':m,'branch':b} for m,b in sorted(orbits.items())],
        'all_24_permutation_matrices':perm_records,'torus_weights':weights,'smith_examples':lattice_cases,
        'dependency_certificates':deps,
        'limitations':['Dependency hashes are provenance, not independent proof audits.','CI(2,3), CI(2,4) and global AS4 classification remain open.']}
    out=ROOT/'certificates'/f'{SLUG}_certificate.json';out.write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n')
    print('PASS:',dict(counts),'orbits',len(orbits),'24 monomial identities; full integral Smith relations')
if __name__=='__main__':main()
