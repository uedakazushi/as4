"""Classify all sixteen order-eight four-simple spectra of mixed parity."""
import json

from flint import fmpz_mat

from semisimple_eighth_root_support import WEIGHTS, check_phase, normalized, ranks, source, support_masks, u
from verify_semisimple_direct321_bounded_spectra import CERTIFICATE


# The last tuple records the nonzero elementary divisors of the multidegree differences.
ROWS = {0:{63:(),127:(1,),191:(1,)},1:{63:()},2:{95:(2,),127:(1,2)},3:{63:(2,)},
        4:{63:(2,)},5:{238:(2,)},6:{111:(),127:(1,),239:(1,)},8:{238:(),239:(1,),254:(1,)}}
WORDS = [
    "abcd abdc acbd acdb adbc adcb bbbd bddd",
    "abcd abdc acbd acdb adbc adcb",
    "aabd aadb abad bccd bcdc bdbd bdcc cccc",
    "abbd abdb accd acdc adbb adcc bbbc bccc",
    "abbc abcb acbb acdd adcd addc",
    "aaad aabc aacb abac addd bcdd bdcd bddc",
    "abcd abdc acbd acdb adad adbc adcb bcbc",
    "",
    "aaac abcd abdc acbd accc acdb adbc adcb",
]


def equations(j,m,v):
    if j==0:
        if m!=63:
            t,p = (u,u**3) if m==127 else (u**3,u)
            return [v[2]+t*v[3],v[1]+t*v[4],v[3]*v[4]-p*v[5]]
    if j in (0,1):
        return [v[2]*v[4]-v[5],v[1]*v[3]-v[5]]
    if j==2:
        if m==95:
            return [v[1]*v[6]-u**3,v[4]**2-v[6],v[2]**2+u*v[1]]
        return [v[1]+v[6],v[6]**2+u**3,v[4]**2-v[6],v[2]**2-u*v[6]]
    if j==3:
        return [v[4]-v[5],v[3]**2-v[5],v[1]**2-v[5]]
    if j==4:
        return [v[2]*v[5]-1,v[4]**2-v[5],v[1]**2-v[2]]
    if j==5:
        return [v[2]-v[7],v[6]**2-v[7],v[3]**2+u**2*v[7]]
    if j==6:
        eqs = [v[2]*v[5]-v[6],v[1]*v[3]-v[6]]
        if m==127:
            eqs.append(v[5]**2+u**3)
        if m==239:
            eqs.append(v[2]**2+u**2)
        return eqs
    assert j==8
    if m==238:
        return [v[3]*v[6]-v[7],v[2]*v[5]-v[7]]
    if m==239:
        return [v[5]+u**2*v[6],v[2]-u**2*v[3],v[3]*v[6]-v[7]]
    return [v[5]-v[6],v[2]-v[3],v[3]*v[6]-v[7]]


def main():
    entries = [(tuple(w),cnt) for n,w,cnt in json.loads(CERTIFICATE.read_text())['1,1,1,1']['galois_representatives']
               if n==8 and len({i%2 for i in w})==2]
    assert entries==[(WEIGHTS[j],2) for j in ROWS]
    for j,good in ROWS.items():
        assert len(ranks(j))==1
        orbits = source(j)[0]
        assert ["".join("abcd"[x] for x in o[2][0][0]) for o in orbits] == WORDS[j].split()
        masks = support_masks(j)
        assert good.keys() <= set(masks)
        for m in masks:
            if m not in good:
                check_phase(j,0,m,None)
                continue
            check_phase(j,0,m,lambda v:equations(j,m,v))
            ii,bs=normalized(orbits,m)
            ds=[orbits[i][0] for i in ii]
            assert set(ds)=={orbits[i][0] for i in bs}
            h=fmpz_mat([[a-b for a,b in zip(d,ds[0])] for d in ds]).snf()
            assert tuple(int(h[i,i]) for i in range(min(h.nrows(),h.ncols())) if h[i,i])==good[m]
    print("PASS: all 16 mixed-parity order-eight four-simple spectra; 15 normalized charts and their conjugates")


if __name__=="__main__":
    main()
