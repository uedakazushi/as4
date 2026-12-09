"""All infinite quantum-i candidates via eight linear forms and a finite filtration."""
from pathlib import Path
import json
import sympy as sp
from verify_double_jordan22 import candidates, WORDS
from apolar_linear_filtration import certify_apolar_linear_filtration


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0)
    def red(e):return sp.rem(sp.expand(e),a**4+1,a)
    A1=[0,-1,a*a,0,1,0,0,1];A2=[0,0,0,-1,0,a*a,1,0]
    B=[0,0,0,a**3,0,-a,-a**3,0,0,0,-2*a**3,0,0,0,0,-a]
    vals={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}|dict(zip(u[16:],B))
    wc=w.subs(vals).applyfunc(red)
    eigen=[a,a,-a,-a];index={word:j for j,word in enumerate(WORDS)}
    assert all(red(eigen[word[0]]*wc[index[word[1:]+word[:1]]]+co)==0 for word,co in zip(WORDS,wc))
    half=sp.Rational(1,2)
    linear=[
        [1,a,(1-a*a)*half,a**3+a],
        [1,a,(a*a-1)*half,-a**3-a],
        [1,a**3,(a**3-a)*half,0],
        [1,a**3,(a-a**3)*half,0],
        [1,-a**3,(a**3+a)*half,0],
        [1,-a**3,(-a**3-a)*half,0],
        [1,-a,(-a*a-1)*half,a**3-a],
        [1,-a,(a*a+1)*half,a-a**3]]
    filtration={15:(7,3,15),7:(5,1,104),104:(96,3,7),96:(32,6,10),10:(8,1,96),
                8:(0,3,2),2:(0,1,32),32:(0,5,128),128:(0,7,4),4:(0,2,1),
                1:(0,0,16),16:(0,4,64),64:(0,6,8),5:(1,2,5)}
    determinant=red(sp.Matrix(linear[:4]).det())
    sp.invert(determinant,a**4+1,a)
    points = [sp.Matrix(row) for row in linear]
    subspaces = {0: sp.zeros(0, 4)}
    for mask in filtration:
        rows = [row for index, row in enumerate(linear) if mask & (1 << index)]
        subspaces[mask] = sp.Matrix(rows)

    full = 15
    certificate = certify_apolar_linear_filtration(wc, a, subspaces, points, filtration, full)
    # Keep the archived certificate format for the bitmask presentation.
    colon_table = certificate.pop('colon_table')
    certificate['linear_generators'] = [list(map(str, row)) for row in linear]
    certificate['full_augmentation_ideal'] = certificate['ideal_dimensions'][full][1] == 4
    certificate['colon_table'] = {
        mask: {'smaller': edge['smaller'], 'letter': edge['point'], 'colon': edge['colon']}
        for mask, edge in colon_table.items()
    }
    report={'status':'PASS','scope':'All four a roots at lambda=infinity are Koszul/AS regular of dimension four.',
            'all_cyclic_coefficients':'zero','first_four_linear_forms_determinant':str(determinant),'linear_forms':list(map(str,linear)),
            'apolar_filtration':certificate,
            'mathematical_consequence':'Finite Koszul filtration proves the apolar algebra quadratic/Koszul; dual is the specified A with AS dimension four and H=(1-t)^-4.',
            'coverage_consequence':'Combined with the finite-parameter theorems, the quantum-i rank-(3,3) branch is classified by a4=-1 and lambda in P1 minus {1,3+2sqrt2,3-2sqrt2}.',
            'remaining':'Other rank-three hyperplanes, global coverage, independent audit and literature identification.'}
    (root/'certificates/quantum_i33_infinity_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: infinite parameter, eight linear forms and fourteen exact all-degree colon identities')


if __name__=='__main__':main()
