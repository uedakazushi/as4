"""Exact Koszul filtration at the remaining finite parameter lambda=-1."""
from pathlib import Path
import json
import sympy as sp
from verify_double_jordan22 import candidates, WORDS
from apolar_filtration import certify_apolar_filtration


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0);x=-1
    def red(e):return sp.rem(sp.expand(e),a**4+1,a)
    A1=[1,0,0,-x,0,a*a*x,x,0];A2=[0,-1,a*a,0,1,0,0,1]
    B=[0,a**3*(1-x),-a*(1+x),0,a**3*(x-1),0,0,0,a*x*(1-x),0,0,0,0,-2*a**3,0,0]
    vals={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}|dict(zip(u[16:],B))
    wc=w.subs(vals).applyfunc(red)
    # Columns are the new generators of the apolar algebra; tensor coefficients transform by P^T.
    P=sp.Matrix([[1,1,0,0],[a**3,-a**3,0,0],[0,0,1,1],[0,0,a,-a]])
    assert red(P.det())==-4
    changed=(sp.kronecker_product(P.T,P.T,P.T,P.T)*wc).applyfunc(red)
    eigen=[a,a,-a,-a];index={word:j for j,word in enumerate(WORDS)}
    assert all(red(eigen[word[0]]*changed[index[word[1:]+word[:1]]]+co)==0 for word,co in zip(WORDS,changed))
    filtration={1:(0,0,4),2:(0,1,8),4:(0,2,2),6:(2,2,6),7:(6,0,7),8:(0,3,1),15:(7,3,15)}
    certificate=certify_apolar_filtration(changed,a,filtration)
    report={'status':'PASS','scope':'All four a roots at lambda=-1 are Koszul/AS regular of dimension four.',
            'apolar_basis_columns':str(P),'basis_determinant':'-4',
            'tensor_basis_change':'(P^T)^tensor4 w, because P acts on the dual algebra generators.',
            'all_cyclic_coefficients':'zero','apolar_filtration':certificate,
            'mathematical_consequence':'Finite apolar Koszul filtration proves quadraticity and Koszulity; its quadratic dual is the specified A, AS regular with H=(1-t)^-4.',
            'remaining':'The infinite parameter, other rank-three hyperplanes and independent audit remain.'}
    (root/'certificates/quantum_i33_minus_one_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: lambda=-1, invertible apolar basis and all seven exact colon identities')


if __name__=='__main__':main()
