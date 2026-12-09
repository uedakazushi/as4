"""Exclude the additional primitive-cube-root cubic, retaining every B coefficient."""
from itertools import combinations
import json
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_double_jordan22 import candidates
from verify_l_full_final22 import exact_linear_kernel


def main():
    root=Path(__file__).resolve().parents[1]
    b,t,q,z=sp.symbols('b:16'),sp.symbols('t'),sp.symbols('q:4'),sp.symbols('z:6')
    x=sp.symbols('x');I=sp.I
    source=json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    chart=next(c for c in source['all_sixteen_B_coefficients_retained'] if c['name']=='L_resonant_line')
    L=sp.sympify(chart['rank_one_residual'],locals={'Matrix':sp.Matrix,'I':I,'t':t,**{str(v):v for v in b}})
    N=sp.Matrix(list(L)).jacobian(b)
    q0,q1,q2,q3=q
    C=sp.Matrix([[-I*q1*(t+1)+q2,-I*q0*t,0,-q1*(t-1),I*q0*(t+1),-2*I*q0*(t+2)],
                 [0,0,-q0,-I*q1*(t+1)+q2,0,-q0*t],
                 [0,-q1,0,0,q2,0],[0,0,-q1,0,0,q2],
                 [q3,-I*q2*t,0,0,-q1,-q1*(t-1)],
                 [0,0,-q2,q3,0,-I*q1*(t+1)],
                 [0,-q3,0,0,q3,0],[0,0,-q3,0,0,q3]])
    domain=sp.QQ_I.frac_field(*b,*q,*z)
    def red(value):
        num,den=sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(num*sp.invert(den,t*t+t+1,t,domain=domain),t*t+t+1,t,domain=domain))
    constraints=sp.Matrix([[sp.expand(v).coeff(qi).coeff(zj) for qi in q for zj in z] for v in C*sp.Matrix(z)])
    assert (constraints*N).applyfunc(red)==sp.zeros(8,16)
    K=sp.QQ.algebraic_field(sp.CRootOf(x**4-x*x+1,0))
    def convert(v):
        num,den=sp.cancel(v.subs({I:x**3,t:x**4},simultaneous=True)).as_numer_denom()
        p=sp.rem(num*sp.invert(den,x**4-x*x+1,x),x**4-x*x+1,x)
        return K([K.dom.convert(c) for c in sp.Poly(p,x,domain=sp.QQ).all_coeffs()])
    for matrix,rank in [(N,16),(constraints,8)]:
        dm=DomainMatrix([[convert(v) for v in row] for row in matrix.tolist()],matrix.shape,K)
        assert len(dm.rref(method='GJ')[1])==rank
    minors=[red(C[list(rows),:].det()) for rows in combinations(range(8),6)]
    patch_reports=[]
    for name,sub,variables,consequences in [
        ('q3_nonzero',{q3:1},[q0,q1,q2,t],[(q1-q2)**2,(q0-q2*q2)**2]),
        ('quantum',{q0:0,q1:1,q3:0},[q2,t],[((q2+I*t*t)*(q2*q2-I*t*t))**2]),
        ('ZS',{q0:0,q1:0,q2:1,q3:0},[t],[sp.Integer(1)]),
        ('Jordan',{q0:1,q1:1,q2:-1,q3:0},[t],[sp.Integer(1)])]:
        gb=sp.groebner([sp.expand(v.subs(sub)) for v in minors]+[t*t+t+1],*variables,domain=sp.QQ_I,order='lex')
        assert all(gb.reduce(sp.expand(v))[1]==0 for v in consequences)
        patch_reports.append({'patch':name,'lex_basis':list(map(str,gb)),'used_consequences':list(map(str,consequences))})
    kernel_reports=[]
    for name,n,ip,tp,qp in [('AB',12,3,4,5),('CD',24,6,8,11)]:
        record,vectors=exact_linear_kernel(N,t,x,sp.CRootOf(sp.cyclotomic_poly(n,x),0),ip,tp,qp,1,0)
        assert len(vectors)==1 and all(not v for v in vectors[0][8:16])
        record['case']=name;kernel_reports.append(record)
    a,u,w,F,M,_=candidates(0,0)
    values=dict.fromkeys(u[:16],0);values.update({u[0]:1,u[2]:1,u[4]:t,u[8]:t*t})
    values.update(dict(zip(u[16:],list(b[:8])+[0]*8)))
    assert M.subs(values)[:,2]==sp.Matrix([-a**3,0,0,0,0,0,0,0])
    report={'status':'PASS','scope':'The additional L_resonant_line cubic (f_t+X³,0), t²+t+1=0, is empty.',
            'constraint_matrix':str(C),'coefficient_map_rank':16,'constraint_rank':8,
            'all_Q_patches':patch_reports,'all_nonzero_residual_kernels':kernel_reports,
            'obstruction':'Every surviving B has B2=0; the actual YS column of M is -a³ X².',
            'rank_two_total':'Four copies of Gm (F), eight copies of A1 (G), and 52 points (H4,J16,K8,M8,Q8,V8), as sets of isomorphism classes.',
            'remaining':'Rank (3,3), other Nakayama spectra, independent audit and global coverage.'}
    (root/'certificates/l_resonant22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: additional resonant L cubic excluded in every Q patch; rank-two projection classification closes')


if __name__=='__main__':main()
