"""Exact certificates for Nakayama spectrum {1,-1,i,-i}.

The full rank case split and orbit count are in research/proofs/ORDER4.tex.
The extra eight examples are verified in Q(i)[d]/(d^4-i); no numerical
approximation of its roots is used. Separate-reader audit remains pending.
"""
from functools import lru_cache
from itertools import combinations, product
import json
from pathlib import Path
import sympy as sp
from verify_resonance22 import tensor, WORDS, INDEX


def main():
    la = (sp.Integer(1), sp.Integer(-1), sp.I, -sp.I)
    strings = ['1134','1143','1233','1244','1314','1323','1332','1424','1442','2234','2243','2324']
    reps = [tuple(int(i)-1 for i in word) for word in strings]
    u = sp.symbols('u0:12')
    D, E, P, H = sp.symbols('D E P H')
    extras = [(0,0,1,1),(2,2,3,3),(2,3,2,3),(1,1,1,1)]
    w = tensor(la, reps+extras, list(u)+[D,E,P,H])
    matrix = sp.Matrix(16,16,list(w))
    plus_ids, minus_ids = [0,5,11,14], [1,4,10,15]
    cp, cm = matrix[plus_ids,plus_ids], matrix[minus_ids,minus_ids]
    mixed = matrix[[3,6,9,12],[2,7,8,13]]
    assert cp == cp.T and cm == -cm.T
    assert matrix[[2,7,8,13],[3,6,9,12]] == sp.I*mixed.T
    pfaffian = sp.factor(cm[0,1]*cm[2,3]-cm[0,2]*cm[1,3]+cm[0,3]*cm[1,2])
    links = [((3,3),(0,1)),((2,3),(1,1)),((2,2),(1,0)),((3,2),(0,0))]
    exceptions = [set([0,10,3,6]),set([1,2,8,9])]
    large = [set([0,1,2,4,5,6]),set([0,1,3,4,7,8]),
             set([10,11,2,5,6,9]),set([10,11,3,7,8,9])]
    supports, easy = [], []
    for pp in product((0,1),repeat=4):
        for qq in product((0,1),repeat=4):
            if not any(pp) or not any(qq) or all(pp+qq):
                continue
            active_entry = lambda ij: pp[ij[0]]*qq[ij[1]]
            if any(active_entry(left)!=active_entry(right) for left,right in links):
                continue
            active = set()
            for i,j in product(range(4),repeat=2):
                if active_entry((i,j)):
                    active.update(k for k in range(12) if u[k] in mixed[i,j].free_symbols)
            rec = {'p_support':pp,'q_support':qq,'active_coefficients':sorted(active)}
            if active in large+exceptions:
                rec['type']='six exceptional supports; symbolic rank arguments below'
            else:
                forbidden={(i,j) for i,j in product(range(4),repeat=2) if i//2==j//2}
                face=matrix.subs({u[k]:0 for k in range(12) if k not in active})
                for col,word in enumerate(product(range(4),repeat=2)):
                    if any(face[row,col]!=0 for row in range(16)):
                        forbidden.add(word)
                free=None
                for degree in range(2,7):
                    by_ends={}
                    for word in product(range(4),repeat=degree):
                        if any(word[i:i+2] in forbidden for i in range(degree-1)) or (word[-1],word[0]) in forbidden:
                            continue
                        key=word[0],word[-1]
                        by_ends.setdefault(key,[]).append(word)
                        if len(by_ends[key])==2:
                            free=by_ends[key]
                            break
                    if free:
                        break
                assert free is not None
                for left,right in product(free,repeat=2):
                    word=left+right
                    assert all(word[i:i+2] not in forbidden for i in range(len(word)-1))
                rec.update(type='exponential monomial quotient',forbidden_pairs=sorted(forbidden),free_words=free)
                easy.append(rec)
            supports.append(rec)
    assert len(supports)==26 and len(easy)==20
    four=[]
    free_pairs=[(1,3),(1,2),(0,3),(0,2)]
    for active,pair in zip(large,free_pairs):
        face=matrix.subs({u[k]:0 for k in range(12) if k not in active})
        assert sp.factor(pfaffian.subs({u[k]:0 for k in range(12) if k not in active})) == -D*E
        # Losing either required square leaves a one-square two-generator quotient.
        cases=([{E:0},{D:0,H:0}] if pair[0]==1 else [{D:0},{E:0}])
        for sub in cases:
            reduced=face.subs(sub)
            surviving={word for col,word in enumerate(product(range(4),repeat=2))
                       if set(word)<=set(pair) and any(reduced[row,col]!=0 for row in range(16))}
            assert len(surviving)<=1 and all(word[0]==word[1] for word in surviving)
        if pair[0]==1:
            local=face[plus_ids,plus_ids].subs(D,0)
            minor=sp.factor(local[[1,0,2],[1,0,2]].det())
            assert sp.factor(minor+H*u[0]**2)==0
        else:
            minor=None
        four.append({'active':sorted(active),'free_pair_one_based':[i+1 for i in pair],
                     'Pfaffian':'-D*E','H_eliminating_minor':str(minor)})
    exceptional_report=[]
    for number,active in enumerate(exceptions):
        face=cp.subs({u[k]:0 for k in range(12) if k not in active})
        top=face[:2,:2]
        B=face[:2,2:]
        assert B.det()!=0
        schur=(face[2:,2:]-B.T*top.inv()*B).applyfunc(sp.factor)
        K=u[0]*u[10] if number==0 else u[1]*u[9]
        # Both diagonal Schur equations force P=H=0; off diagonal forces DE=-iK.
        assert (schur.subs({P:0,H:0,E:-sp.I*K/D})).applyfunc(sp.factor)==sp.zeros(2)
        product_sub={u[6]:K/u[3]} if number==0 else {u[8]:K/u[2]}
        pf=pfaffian.subs({u[k]:0 for k in range(12) if k not in active}).subs(product_sub)
        contradiction=sp.factor(pf.subs(E,-sp.I*K/D)/K)
        assert contradiction in (1+sp.I,-1+sp.I)
        exceptional_report.append({'active':sorted(active),'schur':str(schur),'Pfaffian_contradiction_factor':str(contradiction)})
    # Mixed rank two, Cminus=0. H vanishes in both P branches.
    reduced=cp.subs({D:0,E:0})
    assert sp.factor(reduced.subs(P,0).extract([0,1,2],[0,1,2]).det()) == -H*u[0]**2
    assert sp.factor(reduced.subs(P,0).extract([0,1,3],[0,1,3]).det()) == -H*u[1]**2
    B=reduced[:2,2:]
    schur=(reduced[:2,:2]-B*sp.diag(P,sp.I*P).inv()*B.T).applyfunc(sp.factor)
    # Pair exchange to the a=i chart, including the extra 1212 coefficient.
    c,r,x,y,z,t=sp.symbols('c r x y z t')
    old=w.subs({D:0,E:0,H:0,u[0]:1,u[1]:c,u[9]:r,u[10]:c*r,
               u[2]:0,u[3]:0,u[6]:0,u[8]:0,u[4]:-y,u[5]:sp.I*x,u[7]:-sp.I*t,u[11]:z})
    target=tensor((sp.I,-sp.I,1,-1),reps+[(0,1,0,1)],
                  [0,0,1,r,x,y,c/sp.I,z,r*c/sp.I,0,0,t,P])
    perm=(2,3,0,1)
    exchanged=sp.Matrix([old[INDEX[tuple(perm[i] for i in word)]] for word in WORDS])
    assert (exchanged-target).applyfunc(sp.factor)==sp.zeros(256,1)

    d=sp.symbols('d',nonzero=True)
    modulus=d**4-sp.I
    def red(value):
        numerator,denominator=sp.cancel(value).as_numer_denom()
        field=sp.QQ_I.frac_field(P)
        return sp.rem(numerator*sp.invert(denominator,modulus,d,domain=field),modulus,d,domain=field)
    extra_reports=[]
    change=sp.Matrix([[1,sp.I],[1,-sp.I]])
    inverse=change.inv()
    indices={1:([0,1,2,3],[6,7,10,26]),2:([1,2,3,6,7,10],[1,2,3,6,7,10]),3:([6,7,10,26],[0,1,2,3])}
    for eps in (1,-1):
        cc=sp.I*d*d
        old_rules={(1,0):{(0,1):-1/cc},(3,3):{(2,2):-sp.Integer(1),(0,1):-P},
                   (2,0):{(0,2):d},(2,1):{(1,2):-1/d},
                   (3,0):{(0,3):-eps*d},(3,1):{(1,3):-eps/d}}
        rules={(1,0):old_rules[1,0],(3,2):{(2,3):-sp.Integer(1),(0,1):-2*P}}
        for vi,ui in product(range(2),repeat=2):
            terms={}
            for vold in range(2):
                for (uk,vl),coefficient in old_rules[vold+2,ui].items():
                    for vnew in range(2):
                        key=uk,vnew+2
                        terms[key]=terms.get(key,0)+change[vi,vold]*coefficient*inverse[vl-2,vnew]
            rules[vi+2,ui]={key:red(value) for key,value in terms.items() if red(value)!=0}
        @lru_cache(None)
        def normal(word):
            for slot in range(len(word)-1):
                pair=word[slot:slot+2]
                if pair in rules:
                    out={}
                    for replacement,coefficient in rules[pair].items():
                        for term,value in normal(word[:slot]+replacement+word[slot+2:]).items():
                            out[term]=out.get(term,0)+coefficient*value
                    return {term:red(value) for term,value in out.items() if red(value)!=0}
            return {word:sp.Integer(1)}
        for i,j,k in combinations(range(4),3):
            source,difference=(k,j,i),{}
            for slot,sign in ((0,1),(1,-1)):
                for replacement,coefficient in rules[source[slot:slot+2]].items():
                    for term,value in normal(source[:slot]+replacement+source[slot+2:]).items():
                        difference[term]=difference.get(term,0)+sign*coefficient*value
            assert all(red(value)==0 for value in difference.values())
        wc=target.subs({c:cc,r:1,x:0,t:0,y:d,z:eps*d})
        for slot in range(3):
            reduced={}
            for word,coefficient in zip(WORDS,wc):
                pair=word[slot:slot+2]
                for replacement,value in old_rules.get(pair,{pair:1}).items():
                    term=word[:slot]+replacement+word[slot+2:]
                    reduced[term]=reduced.get(term,0)+coefficient*value
            assert all(red(value)==0 for value in reduced.values())
        minors={}
        for split,(rows,columns) in indices.items():
            mat=sp.Matrix(4**split,4**(4-split),list(wc))
            determinant=red(mat[rows,columns].det())
            assert determinant!=0
            assert sp.invert(determinant,modulus,d,domain=sp.QQ_I.frac_field(P)) is not None
            minors[str(split)]={'rows':rows,'columns':columns,'determinant':str(determinant)}
        extra_reports.append({'epsilon':eps,'PBW':'four zero overlaps','memberships':'all three zero','minors':minors})
    resonances=[alpha for alpha in product(range(5),repeat=4) if sum(alpha)==4 and sp.prod(value**n for value,n in zip(la,alpha))==1]
    # Independently enumerate cyclic compatibility, including shorter orbits.
    seen=set();compatible=[]
    for word in WORDS:
        if word in seen:continue
        current,value=word,sp.Integer(1)
        while True:
            seen.add(current);value*=-la[current[-1]];current=current[-1:]+current[:-1]
            if current==word:break
        if sp.simplify(value)==1:compatible.append(word)
    assert len(resonances)==10 and len(compatible)==16
    report={'status':'PASS','scope':'All finite identities supporting the written exact order-four simple-spectrum classification; not global AS4 coverage.',
            'candidate_dimension':16,'quartic_resonances':resonances,'Cplus':str(cp),'Cminus':str(cm),'Pfaffian':str(pfaffian),
            'all_26_supports':supports,'four_large_support_exclusions':four,'two_exceptional_schur_contradictions':exceptional_report,
            'P_nonzero_Schur':str(schur),'pair_exchange_including_1212':'all 256 coefficients equal',
            'extra_example_field':'Q(i)[d]/(d^4-i), with P arbitrary; normalize nonzero P to 1',
            'extra_regular_charts':extra_reports,
            'minor_note':'Use the existing valid six-by-six minor indices; no sample outside d^4=i is used.',
            'class_count':'four copies of G_m and 28 points, as sets; 8 new points have d^4=i, epsilon=+/-1',
            'remaining':'Separate-reader audit, novelty, repeated boundary a^4=-1 and other spectra.'}
    out=Path(__file__).resolve().parents[1]/'certificates/order4_certificate.json'
    out.write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: ORDER4 sixteen candidates, all rank-one supports, Schur exclusions and eight extra regular examples')


if __name__=='__main__':
    main()
