"""Exact quartic obstruction at the two roots of lambda^2-6lambda+1."""
from pathlib import Path
import json
import sympy as sp
from verify_double_jordan22 import candidates
from verify_x_full22 import exact_hilbert


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0)
    def red(e):return sp.rem(sp.expand(e),a**4+1,a)
    delta=a-a**3;assert red(delta**2-2)==0
    reports=[]
    for sign in [1,-1]:
        x=3+2*sign*delta;assert red(x*x-6*x+1)==0
        A1=[1,0,0,-x,0,a*a*x,x,0];A2=[0,-1,a*a,0,1,0,0,1]
        B=[0,a**3*(1-x),-a*(1+x),0,a**3*(x-1),0,0,0,a*x*(1-x),0,0,0,0,-2*a**3,0,0]
        values={u[2*j]:A1[j] for j in range(8)}|{u[2*j+1]:A2[j] for j in range(8)}|dict(zip(u[16:],B))
        R=F.subs(values).applyfunc(red)
        dimensions,steps=exact_hilbert(R,a,4)
        assert dimensions==[1,4,10,20,36]
        reports.append({'lambda':str(x),'dimensions':dimensions,'exact_quotient_steps':steps})
    report={'status':'PASS','scope':'Both exceptional roots, over Q[zeta8]; every embedding covers all four a roots.',
            'branches':reports,'obstruction':'dim A4=36 instead of the required 35.',
            'dual':'The preceding apolar certificate proves that these quadratic duals are Frobenius with Hilbert (1+t)^4; nevertheless they are not Koszul.',
            'remaining':'lambda=-1 and infinity are not decided by this obstruction.'}
    (root/'certificates/quantum_i33_exceptions_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: both exceptional quadratic roots excluded by exact quartic dimension 36')


if __name__=='__main__':main()
