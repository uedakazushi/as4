"""All regular four-simple all-odd order-eight coefficient charts and support exclusions."""
from itertools import product

import sympy as S
from flint import fmpz_mat
from sympy.polys.matrices import DomainMatrix

from semisimple_eighth_root_support import (WEIGHTS, check_phase, native_ideal, normalized,
                                             ranks, singular_reduction, source, support_masks, u)
from verify_x_full22 import exact_hilbert_from_coefficients


INDEX = 7
WEIGHT = WEIGHTS[INDEX]
MASKS = ((255,),(1720,1721,1976,1977,2040,3771,4027,16120,16376,46350),(467,751))
WORDS = ("aaac aabb abdc accc acdb bbbd bddd ccdd",
         "aaac aabb aadd abcd abdc acbd accc acdb adad adbc adcb bbbd bbcc bcbc bddd ccdd",
         "aaac aadd acbd accc adad adbc bbbd bbcc bcbc bddd")


def phase(k,m,c):
    if k==0:
        return [c[4]+u,2*c[5]+u**2+1,2*c[6]+u**2-1,c[7]+u**2]
    if k==2:
        if m==467:
            return [c[4]**2-u**3,c[8]**2-u]
        return [c[5]+u**3,2*c[6]+u**2+1,c[7]+u**2,2*c[9]-u**2+1]
    if m in (1720,1721,1976,1977,2040):
        eqs = [c[5]*c[9]-c[10],c[4]*c[7]-c[10]]
        if m in (1721,1977):
            eqs.append(c[7]+u**2*c[9])
        if m in (1976,1977,2040):
            eqs.append(c[9]**2+u**3)
        if m==2040:
            eqs.append(c[7]-c[9])
        return eqs
    if m==3771:
        y=c[11]
        return [c[9]-u**3*y,c[7]-u*y,c[5]-y,c[4]-u**2*y,y**2+u*c[10]]
    if m==4027:
        y=c[9]
        return [y**2+u**3,c[10]+1,c[7]+u**2*y,c[4]+u**3*y,c[5]+u*y,c[11]+u*y]
    if m in (16120,16376):
        y=c[9]
        eqs=[c[7]-y,c[5]+u**3*y,c[4]+u**3*y]
        if m==16120:
            return eqs+[u*c[10]-y**2,c[12]*y-u,c[13]*(c[10]+u**2)-2*u**2]
        return eqs+[y**2-u**3,c[10]-u**2,c[11]-2*u**3,c[13]-2*u**3,c[12]-2*u*y]
    assert m==46350
    return [c[8]-c[13],c[13]**2-2*u**3,c[15]**2+u**2,c[12]+u**2*c[15],c[10]-u**3*c[15]]


def orbit_masks(k,m):
    oo=source(INDEX,k)[0]
    ords=[o[2][0][0] for o in oo]
    images=set()
    for h in (1,3,5,7):
        perm=[WEIGHT.index(x*h%8) for x in WEIGHT]
        assert tuple(sorted((ch*h%8,r) for ch,r in ranks(INDEX)[k]))==ranks(INDEX)[k]
        images.add(sum(1<<ords.index(min(tuple(perm[x] for x in word) for word,_ in o[2]))
                       for i,o in enumerate(oo) if m>>i&1))
    return images


def check_pivots(mask):
    orbits,pairs,block_ranks=source(INDEX,1)
    commands,_,_=native_ideal(INDEX,1,mask)
    conditions=[]
    for ch,rank in block_ranks:
        cols=pairs[-ch%8]
        ordered=sorted(range(len(cols)),key=cols.__getitem__,reverse=True)
        for count in range(1,len(cols)+1):
            selected=ordered[:count]
            if mask==46350:
                if ch in (2,6) or count!=len(cols):
                    continue
                selected=[i for i,(a,b) in enumerate(cols) if a in (1,3) and b in (0,2)]
                target=2
            else:
                target=sum(cols[i][0]>cols[i][1] for i in selected)
            name=f"C{ch}a{count}"
            ideal=f"L{ch}a{count}"
            commands.append(f"matrix {name}[{len(pairs[ch])}][{len(selected)}];")
            for i in range(1,len(pairs[ch])+1):
                for j,original in enumerate(selected,1):
                    commands.append(f"{name}[{i},{j}]=M{ch}[{i},{original+1}];")
            if target<min(len(pairs[ch]),len(selected)):
                conditions.append(f"size(reduce(minor({name},{target+1}),G))==0")
            if target:
                commands.append(f"ideal {ideal}=E,minor({name},{target});")
                conditions.append(f"reduce(1,std({ideal}))==0")
    commands.append('if ('+' && '.join('('+s+')' for s in conditions)+'){print("PIVOTS");}')
    singular_reduction(commands,"PIVOTS")


def weight_lattice(k,m):
    oo=source(INDEX,k)[0]
    ii,bs=normalized(oo,m)
    ds=[oo[i][0] for i in ii]
    col=S.Matrix([oo[i][0] for i in bs]).T
    for deg in ds:
        x,_=col.gauss_jordan_solve(S.Matrix(deg))
        assert all(v.is_Integer for v in x) and sum(x)==1
    snf=fmpz_mat([[a-b for a,b in zip(d,ds[0])] for d in ds]).snf()
    diagonal=tuple(int(snf[i,i]) for i in range(min(snf.nrows(),snf.ncols())) if snf[i,i])
    tors=4 if m in (255,4027,751) else 2 if m==46350 else 1
    expected=tuple([1]*(len(bs)-1)) if tors==1 else tuple([1]*(len(bs)-2)+[tors])
    assert diagonal==expected


def actual_relations(k,mask,point,field,root8):
    orbits,pairs,rk=source(INDEX,k)
    picked,basis=normalized(orbits,mask)
    coef={j:field.one for j in basis}
    coef.update(point)
    assert set(coef)==set(picked)
    words={word:coef[i]*root8**(ph//2) for i in picked for word,ph in orbits[i][2]}
    relations=[]
    for h,rank in rk:
        qs=pairs[-h%8]
        matrix=[[words.get(p+q,field.zero) for q in qs] for p in pairs[h]]
        M=DomainMatrix(matrix,(len(matrix),len(qs)),field)
        idx=M.transpose().rref()[1]
        assert len(idx)==rank
        for j in idx:
            relations.append([(a,b,x) for (a,b),x in zip(qs,matrix[j]) if x])
    return relations


def isolated():
    from verify_semisimple_eighth_root_isolated_filtrations import presentations
    v=S.Symbol("v")
    field=S.QQ.algebraic_field(S.CRootOf(v**8+1,0))
    root=field([field.dom.one,field.dom.zero])
    z=root**2
    for a,b in product((1,-1),repeat=2):
        relations=actual_relations(2,467,{4:a*root**3,8:b*root},field,z)
        assert exact_hilbert_from_coefficients(relations,field,3)[0][-1]==22
    # Compare native row spaces over the same cyclotomic field with the explicitly certified examples.
    vals=[(0,255,{4:-z,5:-(z**2+1)/2,6:(1-z**2)/2,7:-z**2}),
          (2,751,{5:-z**3,6:-(z**2+1)/2,7:-z**2,9:(z**2-1)/2})]
    for (k,mask,point),expected in zip(vals,presentations(z)):
        native=actual_relations(k,mask,point,field,z)
        def flatten(rel):
            return [[sum((x for i,j,x in row if (i,j)==p),field.zero)
                     for p in product(range(4),repeat=2)] for row in rel]
        assert DomainMatrix(flatten([*native,*expected]),(12,16),field).rank()==6


def main():
    assert len(ranks(INDEX))==3
    for k,valid in enumerate(MASKS):
        oo=source(INDEX,k)[0]
        assert ["".join("abcd"[i] for i in o[2][0][0]) for o in oo]==WORDS[k].split()
        possible=set(support_masks(INDEX,k))
        assert len(possible)==(84,296,353)[k]
        seen=set()
        for m in sorted(possible):
            if m in seen:
                continue
            images=orbit_masks(k,m)
            assert m==min(images) and images<=possible
            seen.update(images)
            check_phase(INDEX,k,m,(lambda c:phase(k,m,c)) if m in valid else None)
        assert set(valid)<=possible
        for m in valid:
            if m!=467:
                weight_lattice(k,m)
            if k==1:
                check_pivots(m)
    isolated()
    print("PASS: order-eight all-odd: 3 relation characters, 12 regular support orbits, all closed values")


if __name__=="__main__":
    main()
