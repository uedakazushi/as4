"""The last two L_line Smith roots reduce to already classified projection planes."""
from itertools import combinations,product
import json
from pathlib import Path
import sympy as sp
from sympy.polys.matrices import DomainMatrix
from verify_double_jordan22 import candidates
from verify_x_full22 import exact_hilbert_from_coefficients


def main():
    root=Path(__file__).resolve().parents[1]
    a,u,w,F,M,_=candidates(0,0)
    b,t,q,z=sp.symbols('b:16'),sp.symbols('t'),sp.symbols('q:4'),sp.symbols('z:6')
    h,r,j,c,x,lam,mu=sp.symbols('h r j c x lam mu')
    source=json.loads((root/'certificates/semisimple22_reduction_certificate.json').read_text())
    chart=next(v for v in source['all_sixteen_B_coefficients_retained'] if v['name']=='L_line')
    L=sp.sympify(chart['rank_one_residual'],locals={'Matrix':sp.Matrix,'I':sp.I,'t':t,**{str(v):v for v in b}})
    N=sp.Matrix(list(L)).jacobian(b)
    prior=json.loads((root/'certificates/l_generic22_certificate.json').read_text())
    C=sp.sympify(prior['constraint_matrix'],locals={'Matrix':sp.Matrix,'I':sp.I,'t':t,**{str(v):v for v in q}})
    C=C.col_join(sp.Matrix([[0,0,0,q[0],0,0]]))
    def red(value):
        num,den=sp.cancel(value).as_numer_denom()
        return sp.factor(sp.rem(num*sp.invert(den,a**4+1,a),a**4+1,a))
    K=sp.QQ.algebraic_field(sp.sqrt(2)*(1+sp.I)/2)
    def convert(value):
        value=red(value)
        return K([K.dom.convert(v) for v in sp.Poly(value,a,domain=sp.QQ).all_coeffs()])
    def g(qq):return [0,0,0,1,0,qq,qq*qq,0]
    kernel=[0]*8+[1]+[0]*7
    reports=[]
    def values(tv,B):
        result=dict.fromkeys(u,0);result.update({u[2]:1,u[4]:tv,u[8]:-a*a})
        result.update(dict(zip(u[16:],B)));return result
    for sign in (1,-1):
        tv=sign*a**3
        subs={t:tv,sp.I:a*a}
        nn=N.subs(subs,simultaneous=True).applyfunc(red)
        cc=C.subs(subs,simultaneous=True).applyfunc(red)
        constraints=sp.Matrix([[sp.expand(f).coeff(qi).coeff(zj) for qi in q for zj in z] for f in cc*sp.Matrix(z)])
        dm=DomainMatrix([[convert(v) for v in row] for row in nn.tolist()],nn.shape,K)
        dc=DomainMatrix([[convert(v) for v in row] for row in constraints.tolist()],constraints.shape,K)
        assert len(dm.rref(method='GJ')[1])==15 and len(dc.rref(method='GJ')[1])==9 and (dc*dm).is_zero_matrix
        cases=[('diagonal',[1,0,0,1],[kernel,[0]*8+[0,1,1,0,1,0,0,1]]),
               ('Jordan',[1,1,-1,0],[kernel]),('SZ',[0,1,0,0],[kernel]),('ZS',[0,0,1,0],[kernel]),
               ('A',[0,1,tv,0],[kernel,[0,0,1,0,0,0,0,0]+[0]*8]),
               ('Dplus',[0,1,1,0],[kernel,[0]*8+g(1)]),
               ('BD',[0,1,-1,0],[kernel,[0]*8+[0,0,1,0,0,0,0,0],[0]*8+g(-1)])]
        for name,Q,basis in cases:
            aug=nn.row_join(-sp.kronecker_product(sp.Matrix(Q),sp.eye(6)))
            matrix=DomainMatrix([[convert(v) for v in row] for row in aug.tolist()],aug.shape,K)
            rank=len(matrix.rref(method='GJ')[1]);assert rank==22-len(basis)
            vectors=[];pivot=next(k for k,v in enumerate(Q) if v)
            for B in basis:
                residual=sp.Matrix(4,6,list(nn*sp.Matrix(B)))
                vector=sp.Matrix(B+list(residual[pivot,:]/Q[pivot]))
                assert all(not convert(v) for v in aug*vector)
                vectors.append([convert(v) for v in vector])
            assert len(DomainMatrix(vectors,(len(vectors),22),K).rref(method='GJ')[1])==len(basis)
            reports.append({'sign_t_over_a3':sign,'case':name,'rank':rank,'all_B_basis':[list(map(str,v)) for v in basis]})
        # Actual relation cycles, including every kernel coefficient.
        for label,B,pair in [('A',[0,0,r,0,0,0,0,0]+[h]+[0]*7,(4,0)),
                             ('BD_r_zero',[0]*8+[h,0,j,0,0,0,0,0],(5,2))]:
            mc=M.subs(values(tv,B)).applyfunc(red)
            amplitude=r if label=='A' else j
            assert mc[5,:]==a**3*amplitude*sp.eye(8)[pair[0],:]
            assert mc[6,:]==a*a*amplitude*sp.eye(8)[pair[1],:]
        # Record the complete V projections with an explicit rank-two basis.
        for name,B,basis in [
            ('Dplus',[0]*8+[h,0,0,r,0,r,r,0],sp.Matrix([[h,0],[0,1],[0,1],[r,0]])),
            ('BD',[0]*8+[h,0,j,r,0,-r,r,0],sp.Matrix([[h,0],[0,1],[j,-1],[r,0]])),
            ('diagonal',[0]*8+[h,r,r,0,r,0,0,r],sp.Matrix([[h,r],[r,0],[r,0],[0,r]]))]:
            vv=M.subs(values(tv,B))[4:,:].applyfunc(red)
            pivot=[1,3]
            coordinates=basis[pivot,:].inv()*vv[pivot,:]
            assert (vv-basis*coordinates).applyfunc(red)==sp.zeros(4,8)
            assert basis.rank()==2
            reports.append({'sign_t_over_a3':sign,'case':name+'_projection','V_plane_basis':str(basis)})
        # The full tensor confirms the shear formula, not just commutative cubics.
        B=[0]*8+[h,0,j,r,0,-r,r,0]
        transformed=[0]*8+[h+j*c+r*c*c,0,j+2*r*c,r,0,-r,r,0]
        P=sp.eye(4);P[2,3]=c
        diff=sp.kronecker_product(P,P,P,P)*w.subs(values(tv,B))-w.subs(values(tv,transformed))
        assert all(red(v)==0 for v in diff)
    # C-support: all pairs a^4=-1, t^2=-a^2, q^2=-t are the two indicated Galois orbits.
    K16=sp.QQ.algebraic_field(sp.CRootOf(x**8+1,0))
    def conv16(v):
        p=sp.rem(sp.expand(v),x**8+1,x)
        return K16([K16.dom.convert(k) for k in sp.Poly(p,x,domain=sp.QQ).all_coeffs()])
    cubic_reports=[]
    for sign in (1,-1):
        B=g(x)+[1]+[0]*7
        vals=dict.fromkeys(u,0);vals.update({u[2]:1,u[4]:-x*x,u[8]:x**4});vals.update(dict(zip(u[16:],B)))
        R=F.subs(vals).subs(a,sign*x**6)
        relations=[[(i,j,conv16(R[4*i+j,k])) for i,j in product(range(4),repeat=2) if R[4*i+j,k]!=0] for k in range(16)]
        dimensions,record=exact_hilbert_from_coefficients(relations,K16,3)
        assert dimensions==[1,4,10,21]
        # Check the entire enlarged coefficient kernel in the same field.
        nn=N.subs({t:-x*x,sp.I:-x**4},simultaneous=True)
        Q=sp.Matrix([0,1,x,0]);aug=nn.row_join(-sp.kronecker_product(Q,sp.eye(6)))
        matrix=DomainMatrix([[conv16(v) for v in row] for row in aug.tolist()],aug.shape,K16)
        assert len(matrix.rref(method='GJ')[1])==20
        for coeff in (kernel,g(x)+[0]*8):
            residual=sp.Matrix(4,6,list(nn*sp.Matrix(coeff)))
            vector=sp.Matrix(coeff+list(residual[1,:]))
            assert all(not conv16(v) for v in aug*vector)
        cubic_reports.append({'a':str(sign*x**6),'t':'-x^2','q':'x','dimensions':dimensions,'ranks':record})
    # Plane determinants distinguish D, X, and the two L boundary ratios.
    determinants={
        'Dplus':sp.det(sp.Matrix([[h*lam,mu],[mu,r*lam]])),
        'BD':sp.det(sp.Matrix([[h*lam,mu],[j*lam-mu,r*lam]])),
        'diagonal':sp.det(sp.Matrix([[h*lam+r*mu,r*lam],[r*lam,r*mu]]))}
    assert sp.expand(determinants['Dplus']-(h*r*lam**2-mu**2))==0
    assert sp.expand(determinants['BD']-(h*r*lam**2-j*lam*mu+mu**2))==0
    assert sp.expand(determinants['diagonal']-(h*r*lam*mu+r*r*mu*mu-r*r*lam*lam))==0
    report={'status':'PASS','scope':'All dependent L_line at t²=-i reduce to F,G,J,K; combined with previous results this completes ordinary L_line.',
            'all_kernels_and_projections':reports,'C_exact_exclusions':cubic_reports,
            'BD_shear':'h -> h+j*c+r*c², j -> j+2*r*c; choose c=-j/(2r).',
            'plane_determinants':{k:str(v) for k,v in determinants.items()},
            'recognition':{'Dplus':'h=0 gives F; h nonzero has D plane and is G.',
                           'BD':'r nonzero; h-j²/(4r)=0 has L_-1 and is F; otherwise X and hence J.',
                           'diagonal':'r nonzero; h²+4r² nonzero has D and hence G; equality has L_1 and hence F or K.'},
            'remaining':'Additional resonant cubic, rank (3,3), independent audit and global coverage.'}
    (root/'certificates/l_line_last_smith22_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print('PASS: last two dependent L Smith roots, all coefficients, cubic obstructions and complete projection recognition')


if __name__=='__main__':main()
