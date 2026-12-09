"""Additional projective base points on the generic finite-ratio beta-zero boundary."""
import json
from pathlib import Path
import sympy as sp
from scalar_quarter_onepoint_ex332_full_ratio_chart import equations,g


def check():
    cert = json.loads((Path(__file__).resolve().parents[1]/'certificates'/'scalar_quarter_onepoint_ex332_beta_zero.json').read_text())
    a,b,c,d,t = sp.symbols('a b c d t')
    for value,stored in enumerate(cert):
        source,forms = equations(t)
        beta,gamma,ccc = g('112'),g('121'),g('111')
        assert sp.expand(source['1222'].subs(beta,0)-(1-t*t)*gamma)==0
        assert sp.expand(source['1122'].subs({beta:0,gamma:0})-(sp.I-t*t)*ccc)==0
        norm = {g('002'):0,g('012'):0,g('102'):value,beta:0,gamma:0,ccc:0}
        rows = [q for p in source.values() if (q:=sp.expand(p.subs(norm)))!=0]
        forms = [sp.expand(q.subs(norm)) for q in forms]
        assert all(sp.expand(forms[j].subs({a:0,b:0}))==0 for j in (1,2,4))
        f = sp.expand(forms[0].subs(b,0))
        h = sp.expand((c*forms[5].subs(a,0)+(t-sp.I)*d*forms[3].subs(a,0)).subs(b,0))
        assert f.subs({c:0,d:1})==t*t+1
        determinant = sp.resultant(f.subs(c,1),h.subs(c,1),d)
        weights = [sp.sympify(p.replace('^','**'),locals={'ii':sp.I}) for p in stored]
        assert len(weights)==len(rows)
        assert sp.expand(determinant-sum(w*q for w,q in zip(weights,rows)))==0
    print('PASS. In both beta-zero charts a genuine second base point exists when t² is outside {1,i,−1}.')


if __name__=='__main__':
    check()
