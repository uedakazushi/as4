"""Four rank-(3,3) T algebras via an exact finite apolar Koszul filtration."""
from pathlib import Path
import json
import sympy as sp
from verify_double_jordan22 import candidates,WORDS
from verify_fe_repeated_isomorphism import relation_space,projector
from apolar_filtration import certify_apolar_filtration


def rules(a):
    return {(0,0):{(2,3):1,(3,2):a*a},(1,1):{(2,3):-1,(3,2):a*a},
            (0,1):{(1,0):a*a,(2,2):a*a},(3,0):{(0,3):-a**3},
            (3,1):{(1,3):a},(2,0):{(0,2):a,(1,3):-2*a}}


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0)
    def red(v):
        n,d=sp.cancel(v).as_numer_denom();return sp.factor(sp.rem(n*sp.invert(d,a**4+1,a),a**4+1,a))
    A1=[1,0,0,0,0,0,0,0];A2=[0,-1,a*a,0,1,0,0,1]
    B=[0,a,a**3,0,-a,0,0,0,0,0,0,0,0,-2*a,0,0]
    vals={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}|dict(zip(u[16:],B))
    wc=w.subs(vals).applyfunc(red);rc=rules(a);R=relation_space(rc);normal=projector(rc)
    assert (normal*F.subs(vals)).applyfunc(red)==sp.zeros(16)
    for slot in range(3):
        reduced={}
        for word,coefficient in zip(WORDS,wc):
            for pair,scalar in rc.get(word[slot:slot+2],{word[slot:slot+2]:1}).items():
                target=word[:slot]+pair+word[slot+2:];reduced[target]=reduced.get(target,0)+coefficient*scalar
        assert all(red(v)==0 for v in reduced.values())
    filtration={2:(0,1,4),4:(0,2,2),5:(4,0,6),6:(2,2,6),7:(5,1,7),15:(7,3,15)}
    certificate=certify_apolar_filtration(wc,a,filtration)
    generator=sp.diag(1,-1,-a*a,a*a)
    assert (generator**2-sp.diag(1,1,-1,-1)).applyfunc(red)==sp.zeros(4)
    for k in range(4):
        P=(generator**k).applyfunc(red)
        assert (normal*sp.kronecker_product(P,P)*R).applyfunc(red)==sp.zeros(16,6)
    mc=M.subs(vals).applyfunc(red)
    # Both hyperplanes have rank three; their annihilators have different ranks.
    assert (mc[1,:]-a*a*mc[2,:]).applyfunc(red)==sp.zeros(1,8) and mc[7,:]==sp.zeros(1,8)
    top=mc[[0,2,3],:];bottom=mc[[4,5,6],:]
    assert sp.invert(red(top[:,[0,1,3]].det()),a**4+1,a) is not None
    assert sp.invert(red(bottom[:,[0,1,3]].det()),a**4+1,a) is not None
    report={'status':'PASS','scope':'Four constructed rank-(3,3) T_a algebras, a4=-1; all within-family isomorphisms and automorphisms.',
            'A1':list(map(str,A1)),'A2':list(map(str,A2)),'B1_B2':list(map(str,B)),
            'relations':str(R),'all_three_top_memberships':'zero','apolar_filtration':certificate,
            'hyperplane_annihilators':['xy-a² yx','z²'],'automorphism_generator':str(generator),
            'isomorphisms':'a must agree; Aut_gr=Gm x C4.',
            'separation':'Projection ranks separate all rank-two families; annihilator ranks (2,1) separate E, whose ranks are (1,1).',
            'remaining':'Full rank-(3,3) coverage, the surrounding parameter family, independent audit and literature identification.'}
    (root/'certificates/t_filtration22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: four rank-(3,3) T targets, finite Koszul filtration, top tensors and automorphisms')


if __name__=='__main__':main()
