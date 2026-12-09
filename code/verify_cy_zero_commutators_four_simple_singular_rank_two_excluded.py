"""Self-contained full-shared, all-rank-two exclusion at every parameter.
Independent audit, novelty and global classification remain open.
"""
from pathlib import Path
from itertools import combinations,permutations
from functools import reduce
import json
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_inactive_shared_vertex_excluded import isunit,unit_match
from verify_cy_zero_commutators_four_simple_two_rank_one_blocks_excluded import core
from cy_four_simple_rank_two_exact import (FractionField,quotient,strip_known_units,
    alpha_root_model,fzero_model,multiply,transpose,determinant3,symbolic_matrix,to_sympy)


def primitive(expression,variables):
    if expression==0:return s.S.Zero
    return s.Poly(expression,*variables,domain=s.QQ).primitive()[1].as_expr()


def saturated(polynomials,variables,units):
    sat=s.Dummy('inverse');product=s.prod(units)
    return s.groebner([*polynomials,sat*product-1],sat,*variables,domain=s.QQ,order='grevlex')


def exclude(polynomials,variables,units):
    basis=saturated(polynomials,variables,units)
    assert list(basis)==[s.S.One]
    return {'variables':list(map(str,variables)),'units':list(map(str,units)),
            'equations':list(map(str,polynomials)),'basis':['1']}


def minors3(matrix,variables,units):
    K=FractionField(variables);native=[[K.from_sympy(matrix[i,j]) for j in range(3)] for i in range(matrix.rows)]
    polys=[]
    for rows in combinations(range(matrix.rows),3):
        value=determinant3([native[i] for i in rows]);assert value.d.is_constant()
        f=core(to_sympy(value,K.variables),units)
        if f!=0 and f not in polys:polys.append(f)
    return polys


def maximal_minors_corank_two(matrix,variables,units):
    """All maximal minors, up to units, via the exact two-dimensional kernel."""
    matrix=matrix.copy();K=FractionField(variables)
    assert matrix.rows==matrix.cols+2
    for j in range(matrix.cols):
        common=s.polys.polytools.gcd_list(list(matrix[:,j]));unit=s.cancel(common/core(common,units))
        assert isunit(unit,units)
        for i in range(matrix.rows):matrix[i,j]=s.cancel(matrix[i,j]/unit)
    data={j:{i:K.from_sympy(matrix[i,j]) for i in range(matrix.rows) if matrix[i,j]!=0} for j in range(matrix.cols)}
    coord,free,pivots=quotient(data,matrix.rows,K);assert len(free)==2
    selected=[i for i in range(matrix.rows) if i not in free]
    rows=[[data[j].get(i,K.zero) for j in range(matrix.cols)] for i in selected]
    up=[K.from_sympy(u).n for u in units];det=K.one
    for col in range(matrix.cols):
        choices=[i for i in range(col,matrix.cols) if rows[i][col]]
        ii=min(choices,key=lambda i:len(str(rows[i][col].n))+len(str(rows[i][col].d)))
        rows[ii],rows[col]=rows[col],rows[ii]
        if ii!=col:det=-det
        val=rows[col][col];det=strip_known_units(det*val,up);rows[col]=[v/val for v in rows[col]]
        for i in range(col+1,matrix.cols):
            val=rows[i][col]
            if val:rows[i]=[a-val*b for a,b in zip(rows[i],rows[col])]
    out=[]
    for i,j in combinations(range(matrix.rows),2):
        value=det*(coord[i].get(0,K.zero)*coord[j].get(1,K.zero)-coord[i].get(1,K.zero)*coord[j].get(0,K.zero))
        value=strip_known_units(value,up);assert value.d.is_constant()
        f=primitive(to_sympy(value,K.variables),variables)
        if f!=0 and f not in out:out.append(f)
    return out


def preliminary(data):
    la,x,g,U,Km,A,B,C,J,D,R=data;p,q,h,z1,z2,alpha,beta=s.symbols('p q h z1 z2 alpha beta')
    d=p*q-1;M=s.Matrix([[p,1,1],[1,q,1],[1,1,(p+q-2)/d]])
    k=s.Matrix([1-q,1-p,d]);H=A[:3,3:];Sk=h*s.Matrix([[0,-d,k[1]],[d,0,-k[0]],[-k[1],k[0],0]])
    zr=s.Matrix([[z1,z2,alpha-(z1*k[0]+z2*k[1])/d]])
    X=s.Matrix.vstack(M[:2,:2].inv()*(Sk[:2,:]-s.ones(2,1)*zr),zr).applyfunc(s.cancel)
    assert (M*k).applyfunc(s.cancel)==s.zeros(3,1)
    assert (M*X-Sk).applyfunc(s.cancel)==s.zeros(3)
    assert (X*k-alpha*k).applyfunc(s.cancel)==s.zeros(3,1)
    N=(H.T*X).applyfunc(s.cancel)
    values={x[0]:p,x[1]:1,x[2]:q,x[3]:1,x[4]:1,x[5]:(p+q-2)/d}
    values.update(dict(zip([x[i] for i in [6,7,8,10,11,12,15,16,17]],list(N))))
    L=B[:3,3:].subs(values,simultaneous=True);T=(C+g*J)[:3,3:]
    assert list(k.T*T)==[d*(g-la/8),(1-p)*((la+1)/8-g),(1-q)*g]
    equation=(k.T*L-k.T*T/alpha).applyfunc(s.cancel)
    boundary=equation.subs(p,1).applyfunc(s.factor)
    assert s.cancel(boundary[1]-h*la*(q-1))==0
    assert N.subs({p:1,h:0},simultaneous=True)[1,:].applyfunc(s.cancel)==s.zeros(1,3)
    sub={z1:(beta+(p-1)*z2)/(la*(q-1))};ee=equation.subs(sub,simultaneous=True).applyfunc(s.cancel)
    assert all(not e.has(z2) for e in ee)
    two=s.Matrix([ee[1]-ee[0],ee[2]]);mat=two.jacobian([h,beta]);constant=two.subs({h:0,beta:0})
    assert s.factor(mat.det())==(p-1)*(q-1)/2
    solution=dict(zip([h,beta],(-mat.inv()*constant).applyfunc(s.factor)))
    F=la**2*p*(q-1)**2-2*la*(p-1)*(q-1)+q*(p-1)**2
    residual=ee.subs(solution,simultaneous=True).applyfunc(s.factor)
    target=(4*alpha**2+1)*F/(8*alpha*(p-1)*(q-1))
    assert s.cancel(residual[0]-target)==s.cancel(residual[1]-target)==residual[2]==0
    th=s.symbols('theta');pv=th*(2*la+1-th)/(la**2+th);qv=la*((la+2)*th-la)/(th*(la**2+th))
    assert s.cancel(F.subs({p:pv,q:qv},simultaneous=True))==0
    ht=-(4*alpha**2+1)*(la**2+th)/(8*alpha*(la+1)*(la-th))
    assert s.cancel(solution[h].subs({p:pv,q:qv},simultaneous=True)-ht)==0
    bt=(la+1)**2*(la-th)*(4*alpha**2*la**2+4*alpha**2*th+16*g*la-16*g*th-la**2+2*la*th+th)/(8*alpha*(la**2+th)**2)
    assert s.cancel(solution[beta].subs({p:pv,q:qv},simultaneous=True)-bt)==0
    assert s.cancel(solution[h].subs(alpha,s.I/2))==0
    assert s.cancel(solution[beta].subs(alpha,s.I/2)-s.I*d*(8*g-la)/2)==0
    return {'kernel':str(k),'nonzero_alpha':'k^t T=0 would force g=lambda/8,p=q=1,d=0',
            'boundary_p1':'h=0 forces the middle row of N to vanish',
            'linear_solution':{str(v):str(e) for v,e in solution.items()},
            'remaining_factor':str(F),'Fzero_parameters':[str(pv),str(qv)],'Fzero_h':str(ht)}


def permutation_coverage(data):
    la,x,g,U,Km,A,B,C,J,D,R=data;lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
    H=A[:3,3:];X=s.Matrix(3,3,s.symbols('X0:9'));N=H.T*X;report=[]
    for tail in permutations([1,2,3]):
        perm=[0,*tail];P=s.eye(4)[:,perm];PP=s.kronecker_product(P,P);S=lu*PP*U;K=lk*PP*Km
        assert K[:3,:3]==S[:3,:3]
        AA=S*A*S.T;scale=s.factor(2*AA[0,5]);lp=s.factor(2*AA[1,4]/scale)
        CG=(K*(C+g*J)*K.T/scale).applyfunc(s.cancel);gp=s.factor(CG[0,5])
        assert (CG-C.subs(la,lp)-gp*J).applyfunc(s.cancel)==s.zeros(6)
        np=S[3:,3:]*N*K[:3,:3].T/scale;hp=(AA/scale)[:3,3:];st=S[:3,:3]
        assert (hp.T.inv()*np-st.T.inv()*X*st.T).applyfunc(s.cancel)==s.zeros(3)
        ratio=s.factor(gp*(8*gp-lp)*(8*gp-lp-1)/(g*(8*g-la)*(8*g-la-1)))
        assert isunit(ratio,[la,la+1]);report.append({'permutation':perm,'lambda_prime':str(lp),'g_prime':str(gp),'ratio':str(ratio)})
    for gv in [0,la/8,(la+1)/8]:assert any(s.cancel(s.sympify(r['g_prime']).subs(g,gv))==0 for r in report)
    for gv in [-s.Rational(1,8),(2*la+1)/8]:assert any(s.cancel(s.sympify(r['g_prime']).subs(g,gv)-s.Rational(1,8))==0 for r in report)
    for lv in [s.S.One,-s.Rational(1,2)]:assert any(s.cancel(s.sympify(r['lambda_prime']).subs(la,lv)+2)==0 for r in report)
    return report


def alpha_root_zero(la,p,q,g,z,lower):
    units=[la,la+1,p-1,q-1,p*q-1]
    es=[s.cancel(lower[i,j].subs(g,0)).as_numer_denom()[0] for i in range(3) for j in range(i,3)]
    es=[e for e in es if e!=0]
    mat=s.Matrix([[s.Poly(e,z).nth(k) for k in range(3)] for e in es])
    minors=minors3(mat,[la,p,q],units);F=la*p*q+la*p-2*la+p-1
    cofactors=[]
    for e in minors:
        quotient_,remainder=s.div(e,F,p,q,la);assert remainder==0
        cofactors.append(core(quotient_,units))
    first=exclude(cofactors,[p,q,la],units)
    den=la*q+la+1;pv=(2*la+1)/den
    assert list(saturated([den,2*la+1],[q,la],[la,la+1,q-1]))==[s.S.One]
    images=[core(e.subs(p,pv),[la,la+1,q-1,den]) for e in es];Z=2*la*z-1;co=[]
    for e in images:
        quotient_,remainder=s.div(e,Z,z,q,la);assert remainder==0
        co.append(core(quotient_,[la,la+1,q-1,den]))
    second=exclude(co,[z,q,la],[la,la+1,q-1,den])
    K=FractionField([la,q]);lv,qv=[K.from_sympy(v) for v in [la,q]]
    pv_native=(2*lv+1)/(lv*qv+lv+1)
    mm,nn,ll,qq,lo=alpha_root_model(K,lv,pv_native,qv,K.zero,K.one/(2*lv))
    assert all(not e for row in lo for e in row)
    def star(a,b,c):
        return (mm[a][a]*(qq[b][b]*qq[c][c]-qq[b][c]*qq[c][b])
                +ll[a][b]*(nn[b][a]*qq[c][c]-qq[b][c]*nn[c][a])
                -ll[a][c]*(nn[b][a]*qq[c][b]-qq[b][b]*nn[c][a]))
    assert star(1,0,2)==K.from_sympy(-(la+1)*((2*la+1)*q+1)**2/(2048*la**2*(q-1)))
    assert star(2,1,2)==K.from_sympy(-la**2*((2*la+1)*q+1)**2/(2048*(la+1)**3*(q-1)))
    K=FractionField([la]);lv=K.from_sympy(la);b=2*lv+1;a=2*lv*lv+2*lv+1
    mm,nn,ll,qq,lo=alpha_root_model(K,lv,b*b/a,-K.one/b,K.zero,K.one/(2*lv))
    BB=s.Matrix.vstack(s.Matrix.hstack(symbolic_matrix(mm,K),s.I*symbolic_matrix(ll,K)),
                       s.Matrix.hstack(s.I*symbolic_matrix(nn,K),symbolic_matrix(qq,K)))
    for indices in [[1,3,5],[2,4,5]]:
        block=BB[indices,indices]
        assert all(s.cancel(block[list(rr),list(cc)].det())==0 for rr in combinations(range(3),2) for cc in combinations(range(3),2))
    return {'L0':str(F),'L0_nonzero':first,'z_root':str(Z),'z_nonroot':second,
            'allstars_force':'(2lambda+1)q+1=0; then c,d have rank1, contradicting all-rank-two'}


def alpha_root_nonzero(la,p,q,g,z,lower):
    units=[la,la+1,p-1,q-1,p*q-1]
    quad=[s.cancel(lower[0,0]/(8*g-la)).as_numer_denom()[0],
          s.cancel(lower[1,1]/(8*g-la-1)).as_numer_denom()[0],
          s.cancel(lower[2,2]/g).as_numer_denom()[0]]
    es=quad+[e*v for e in quad for v in [g,z]]+[lower[i,j].as_numer_denom()[0] for i,j in [(0,1),(0,2),(1,2)]]
    mon=[(a,b) for a in range(4) for b in range(4-a)]
    matrix=s.Matrix([[s.Poly(e,g,z).coeff_monomial(g**a*z**b) for a,b in mon] for e in es])
    open_minors=maximal_minors_corank_two(matrix,[la,p,q],units)
    basis=saturated(open_minors,[p,q,la],units)
    H=(la**3*p*(q-1)**2+la**2*(2*p*q*q-3*p*q+p-q+1)
       +la*(-2*p*p*q+3*p*q+p-q-1)-q*(p-1)**2)
    assert basis.reduce(H)[1]==0
    print('rank2 alpha-root nonroot maximal minors checked',flush=True)
    th,bvar=s.symbols('theta bvar');pivot=la**2*(la+2)-(2*la+1)*th
    L=la**2+2*la+(2*la+1)*th
    assert s.expand(H.subs({p:1+th*bvar,q:1+bvar},simultaneous=True)-bvar**2*(bvar*th*pivot+(la-th)*L))==0
    pivot_excluded=exclude([pivot,(la-th)*L],[th,la],[la,la+1,th,la-1,2*la+1])
    pv=th*((2*la+1)*th-la**2-la-1)/pivot
    qv=la*((la**2+la+1)*th-la*(la+2))/(th*pivot)
    K=FractionField([la,th,g,z]);lv,tv,gv,zv=[K.from_sympy(v) for v in [la,th,g,z]]
    model=alpha_root_model(K,lv,K.from_sympy(pv),K.from_sympy(qv),gv,zv)
    low=symbolic_matrix(model[4],K)
    u=[la,la+1,th,th-la,pivot,L,la-1,2*la+1]
    quadratic=[core(low[i,i],u+[g,8*g-la,8*g-la-1]) for i in range(3)]
    c=la**2+2*la*th+2*la+th
    G=(8*g-2*la-1)*(8*g-1)*(8*g+1)*(8*g*c-(2*la+1)*(la+1)*th)
    c1=2*la**3+2*la**2-2*la*th-la-th
    c2=la**3+la**2*th+2*la**2-2*la*th-2*th
    for (i,j),factor in zip(combinations(range(3),2),[c1,c2,la+th]):
        resultant=s.resultant(quadratic[i],quadratic[j],z)
        assert isunit(s.cancel(resultant/(G*factor**2)),u+[g,8*g-la,8*g-la-1])
    assert s.cancel(c2.subs(th,-la)-2*la*(2*la+1))==0
    branches={}
    for tag,gv in [('plus',s.Rational(1,8)),('minus',-s.Rational(1,8)),
                   ('middle',(2*la+1)/8),('linear',(2*la+1)*(la+1)*th/(8*c))]:
        allowed=u+([la+2] if tag in ['minus','linear'] else [])+([c] if tag=='linear' else [])
        equations=list(dict.fromkeys(core(e.subs(g,gv),allowed) for e in low));equations=[e for e in equations if e!=0]
        matrix=s.Matrix([[s.Poly(e,z).nth(k) for k in range(3)] for e in equations])
        assert all(s.degree(e,z)<=2 for e in equations)
        minors=minors3(matrix,[la,th],allowed)
        branches[tag]=exclude(minors,[th,la],allowed)
        print('rank2 alpha-root nonroot branch',tag,'excluded',flush=True)
    return {'H':str(H),'maximal_minor_cores':list(map(str,open_minors)),
            'H_chart_pivot_zero':pivot_excluded,'g_factor':str(G),'branches':branches}


def fzero_zero(la,th,aa,g,w,nums):
    es=[e.subs(g,0) for e in nums if e.subs(g,0)!=0]
    assert len(es)==5
    mon=[(2,0),(1,1),(1,0),(0,2),(0,1),(0,0)]
    matrix=s.Matrix([[s.Poly(e,aa,w).coeff_monomial(aa**a*w**b) for a,b in mon] for e in es])
    assert all(set(s.Poly(e,aa,w).monoms())<=set(mon) for e in es)
    K=FractionField([la,th]);data={i:{j:K.from_sympy(matrix[i,j]) for j in range(6) if matrix[i,j]!=0} for i in range(5)}
    coord,free,pivots=quotient(data,6,K);assert len(free)==1
    units=[la,la+1,th,th-la,la**2+th];up=[K.from_sympy(e).n for e in units]
    rows=[[data[i].get(j,K.zero) for j in pivots] for i in range(5)];det=K.one
    for col in range(5):
        choices=[i for i in range(col,5) if rows[i][col]]
        ii=min(choices,key=lambda i:len(str(rows[i][col].n))+len(str(rows[i][col].d)))
        rows[ii],rows[col]=rows[col],rows[ii]
        if ii!=col:det=-det
        val=rows[col][col];det=strip_known_units(det*val,up);rows[col]=[v/val for v in rows[col]]
        for i in range(col+1,5):
            val=rows[i][col]
            if val:rows[i]=[a-val*b for a,b in zip(rows[i],rows[col])]
    c=[det*coord[i].get(0,K.zero) for i in range(6)]
    consistency=[]
    for value in [c[0]*c[5]-c[2]*c[2],c[3]*c[5]-c[4]*c[4],c[1]*c[5]-c[2]*c[4]]:
        value=strip_known_units(value,up);assert value.d.is_constant()
        consistency.append(primitive(to_sympy(value,K.variables),[la,th]))
    R=th+2*la**2+la
    for e in consistency:assert s.div(e,R**2,th,la)[1]==0
    zeroeq=[core(e.subs(th,-2*la**2-la),[la,la+1,2*la+1,aa]) for e in es]
    Rzero=exclude(zeroeq,[w,aa,la],[la,la+1,2*la+1,aa,4*aa+1])
    necessary=[core(e,units+[R]) for e in consistency]
    parameter_basis=saturated(necessary,[th,la],units+[R])
    assert parameter_basis.is_zero_dimensional
    exceptional=500*la**2+500*la-91
    target=(la-1)*(la+2)*exceptional**2
    assert parameter_basis.reduce(target)[1]==0
    lex=parameter_basis.fglm('lex');inverse=lex.gens[0]
    rems=[s.rem(e,exceptional,la) for e in lex if not e.has(inverse)]
    quadratic_basis=s.groebner(rems+[exceptional],th,la,domain=s.QQ,order='lex')
    theta_equation=(th**2-s.Rational(388,285)*la*th-s.Rational(24832,45125)*la
                    +s.Rational(182,1425)*th+s.Rational(99736,1128125))
    assert quadratic_basis.reduce(theta_equation)[1]==0
    branches={}
    for label,lv in [('one',s.S.One),('minus_two',s.Integer(-2))]:
        equations=[e.subs(la,lv) for e in es]
        branches[label]=exclude(equations,[w,aa,th],[th,th-lv,lv**2+th,aa,4*aa+1])
    reduced=[]
    for e in es:
        polynomial=s.Poly(e,aa,w)
        image=sum(quadratic_basis.reduce(co)[1]*aa**m[0]*w**m[1] for m,co in polynomial.terms())
        if image!=0:reduced.append(image)
    branches['quadratic']=exclude(reduced+list(quadratic_basis),[w,aa,th,la],[aa,4*aa+1])
    print('rank2 Fzero g-root all algebraic parameters excluded',flush=True)
    return {'Veronese_consistency':list(map(str,consistency)),'Rzero':Rzero,
            'exceptional_parameter':str(target),'quadratic_theta':str(theta_equation),'branches':branches}


def invariant_blocks(K,la,aa,gg,mm,nt,lt):
    hi=[[K.zero,K.zero,K(-2)/(la+1)],[K.zero,K(2)/la,K.zero],[K(2),K.zero,K.zero]]
    tar=[[K.zero,K.zero,gg],[K.zero,(la+1)/8-gg,K.zero],[gg-la/8,K.zero,K.zero]]
    ti=[[K.zero,K.zero,K.one/(gg-la/8)],[K.zero,K.one/((la+1)/8-gg),K.zero],[K.one/gg,K.zero,K.zero]]
    prod=multiply(multiply(transpose(nt),hi,K),lt,K)
    bb=[[tar[i][j]-prod[i][j]/aa for j in range(3)] for i in range(3)]
    rr=multiply(bb,ti,K);trr=sum((rr[i][i] for i in range(3)),K.zero)/2
    vv=[[rr[i][j]-(trr if i==j else K.zero) for j in range(3)] for i in range(3)]
    return hi,tar,ti,prod,vv


def fzero_G1(la,th,aa,g,w,nums,es,units):
    gv=-(la+1)*th/(8*(la-th));A=2*la+1-th;B=(la+2)*th-la
    small=[core(e.subs(g,gv),units) for e in es]
    L1=s.cancel(small[1]/A);L2=s.cancel(small[2]/B)
    target=12*aa+1
    assert isunit(s.cancel(s.resultant(L1,L2,w)/target),units)
    wv=(la+1)*B/(12*(la-th)**2)
    assert isunit(s.cancel(L2.subs(aa,-s.Rational(1,12))/(w-wv)),units)
    values={g:gv,aa:-s.Rational(1,12),w:wv}
    open_eq=[core(e.subs(values,simultaneous=True),units+[A,B]) for e in nums]
    report={'open':exclude(open_eq,[th,la],units[:5]+[A,B])}
    for label,tv in [('A',2*la+1),('B',la/(la+2))]:
        values={th:tv,g:s.cancel(gv.subs(th,tv))}
        allowed=[core(u.subs(th,tv),[]) for u in units]+([la+2] if label=='B' else [])
        equations=[core(e.subs(values,simultaneous=True),allowed) for e in nums]
        report[label]=exclude(equations,[w,aa,la],allowed)
    print('rank2 Fzero G1 all pivots excluded',flush=True)
    return report


def fzero_C3(la,th,aa,g,w,es,G3,units):
    base=[la,la+1,g,8*g-la,8*g-la-1]
    po=s.Poly(G3,th);pivot=po.LC();constant=po.TC()
    pivot_zero=exclude([pivot,constant],[g,la],base)
    tv=s.factor(-constant/pivot)
    J2=192*g**2-32*g*la-16*g-1
    P3=2560*g**3-768*g**2*la-192*g**2+64*g*la**2+32*g*la-8*g-1
    D3=12800*g**3-3200*g**2*la-1600*g**2+192*g*la**2+192*g*la-8*g+2*la+1
    E=2560*g**3-768*g**2*la-576*g**2+64*g*la**2+96*g*la+24*g+1
    u=base+[pivot]+[s.cancel(v.subs(th,tv)) for v in [th,th-la,la**2+th]]
    assert isunit(J2,u) and isunit(P3,u) and isunit(E,u)
    small=[core(e.subs(th,tv),u) for e in es]
    L1=s.cancel(small[1]/(8*g-2*la-1)**2);L2=s.cancel(small[2]/(8*g+1)**2)
    target=4*D3*aa+(24*g-2*la-1)*J2
    assert isunit(s.cancel(s.resultant(L1,L2,w)/target),u)
    matrix=s.Matrix([[s.diff(e,v) for v in [aa,w]] for e in [L1,L2]])
    assert isunit(s.cancel(matrix.det()/D3),u)
    Dzero=exclude([D3,24*g-2*la-1],[g,la],base)
    av=-(24*g-2*la-1)*J2/(4*D3)
    wv=2*g*(8*g+1)*(8*g-la)*(320*g**2-48*g*la-16*g-2*la-3)*(320*g**2-80*g*la-48*g+4*la**2+6*la+1)*E/(la*J2*P3*D3)
    values={th:tv,aa:av,w:wv}
    for v in values.values():assert isunit(s.cancel(v).as_numer_denom()[1],u+[D3])
    for e in small:assert s.cancel(e.subs(values,simultaneous=True))==0
    print('rank2 Fzero G3 all rational pivots checked',flush=True)
    # The smaller system determines Q uniquely from cross and lower equations.
    K=FractionField([la,g]);lv,gv=[K.from_sympy(v) for v in [la,g]]
    avn,tvn,wvn=[K.from_sympy(v) for v in [av,tv,wv]]
    model=fzero_model(K,lv,tvn,avn,gv,wvn);mm,nt,lt,qq,lower,ht=model
    hi,tar,ti,prod,vv=invariant_blocks(K,lv,avn,gv,mm,nt,lt)
    dd=mm[0][0]*mm[1][1]-1;kk=[1-mm[1][1],1-mm[0][0],dd]
    assert all(vv[i][j]*dd==vv[i][2]*kk[j] for i in range(3) for j in range(2))
    vec=multiply(ti,[[vv[i][2]/dd] for i in range(3)],K);b=[r[0] for r in vec]
    sk=[[K.zero,-b[2],b[1]],[b[2],K.zero,-b[0]],[-b[1],b[0],K.zero]]
    detT=gv*(8*gv-lv)*(8*gv-lv-1)/64
    required=multiply(multiply(nt,transpose(ti),K),sk,K)
    required=[[v*detT/ht for v in row] for row in required]
    cr=multiply(multiply(mm,transpose(hi),K),required,K)
    assert all(cr[i][j]+prod[i][j]/avn==tar[i][j] for i in range(3) for j in range(3))
    lo=multiply(multiply(transpose(lt),transpose(hi),K),required,K)
    assert all(not(lo[i][j]+lo[j][i]) for i in range(3) for j in range(3))
    allowed=u+[D3,8*g+1,8*g-2*la-1,av,4*av+1]
    shared=[nt[0][0],nt[0][1],nt[1][0],nt[1][2],nt[2][1],nt[2][2],
            required[0][1],required[0][2],required[1][2]]
    up=[]
    for expression in allowed:
        value=K.from_sympy(expression);up.extend([value.n,value.d])
    for value in shared:
        assert value
        up.append(value.n)
    cy=[required[0][1]-required[1][0],required[0][2]+required[2][0],required[1][2]-required[2][1]]
    polynomials=[]
    for value in cy:
        value=strip_known_units(value,up);assert value.d.is_constant()
        polynomials.append(primitive(to_sympy(value,K.variables),[g,la]))
    print('rank2 Fzero G3 CY polynomial degrees',[s.Poly(e,g,la).total_degree() for e in polynomials],flush=True)
    basis=s.groebner(polynomials,g,la,domain=s.QQ,order='grevlex')
    assert basis.is_zero_dimensional
    lex=basis.fglm('lex');target=la**12*(la-1)**5*(la+1)**12*(la+2)**5*(2*la+1)**5
    assert lex.reduce(target)[1]==0
    exceptions={}
    for lv in [s.S.One,s.Integer(-2),-s.Rational(1,2)]:
        polys=[s.Poly(e.subs(la,lv),g,domain=s.QQ) for e in polynomials]
        common=reduce(lambda a,b:a.gcd(b),polys).as_expr()
        assert isunit(common,[e.subs(la,lv) for e in base])
        exceptions[str(lv)]=str(common)
    print('rank2 Fzero G3 all algebraic parameters excluded',flush=True)
    return {'theta_pivot_zero':pivot_zero,'amplitude_pivot_zero':Dzero,
            'rational_values':{str(k):str(v) for k,v in values.items()},
            'CY_polynomials':list(map(str,polynomials)),'CY_basis':list(map(str,basis)),
            'lambda_elimination':str(target),'exceptional_gcd':exceptions,
            'nonzero_shared_numerators':[str(v.n) for v in shared]}


def fzero_nonzero(la,th,aa,g,w,model,K,nums):
    mm,nt,lt,qq,low,ht=model
    lv,tv,av,gv=[K.from_sympy(v) for v in [la,th,aa,g]]
    hi,tar,ti,prod,vv=invariant_blocks(K,lv,av,gv,mm,nt,lt)
    dd=mm[0][0]*mm[1][1]-1;kk=[1-mm[1][1],1-mm[0][0],dd]
    units=[la,la+1,th,th-la,la**2+th,aa,4*aa+1]
    allunits=units+[g,8*g-la,8*g-la-1];es=[]
    for i in range(3):
        for j in range(2):
            value=vv[i][j]*dd-vv[i][2]*kk[j]
            f=core(to_sympy(value,K.variables),allunits)
            if f!=0 and f not in es:es.append(f)
    assert len(es)==5 and all(s.Poly(e,aa,w).total_degree()<=1 for e in es)
    mat=s.Matrix([[s.Poly(e,aa,w).coeff_monomial(v) for v in [aa,w,1]] for e in es])
    minors=minors3(mat,[la,th,g],allunits[:5]+allunits[7:])
    G1=8*g*(la-th)+(la+1)*th
    G3=(2560*g**3*(la-th)-384*g**2*la**2+768*g**2*la*th-192*g**2*la+576*g**2*th
         -64*g*la**2*th-96*g*la*th-8*g*la-24*g*th-2*la**2-la-th)
    assert minors and all(isunit(s.cancel(e/(G1*G3)),allunits) for e in minors)
    print('rank2 Fzero invariant G1/G3 split checked',flush=True)
    return {'linear_invariants':list(map(str,es)),'minor_factor':str(G1*G3),
            'G1':fzero_G1(la,th,aa,g,w,nums,es,units),
            'G3':fzero_C3(la,th,aa,g,w,es,G3,units)}


def main():
    data=setup();la=data[0];g=data[2]
    report={'initial_coverage':preliminary(data),'a_fixed_permutations':permutation_coverage(data)}
    print('rank2 initial normalization and permutation coverage checked',flush=True)
    p,q,z=s.symbols('p q z');K=FractionField([la,p,q,g,z])
    model=alpha_root_model(K,*[K.from_sympy(v) for v in [la,p,q,g,z]])
    lower=symbolic_matrix(model[4],K)
    report['alpha_root_g_root']=alpha_root_zero(la,p,q,g,z,lower)
    print('rank2 alpha-root g-root excluded by rank-one blocks',flush=True)
    report['alpha_root_g_nonroot']=alpha_root_nonzero(la,p,q,g,z,lower)
    th,aa,w=s.symbols('theta aa w');K=FractionField([la,th,aa,g,w])
    model=fzero_model(K,*[K.from_sympy(v) for v in [la,th,aa,g,w]])
    low=symbolic_matrix(model[4],K);u=[la,la+1,th,th-la,la**2+th,aa]
    nums=[core(low[i,j],u) for i in range(3) for j in range(i,3)]
    report['Fzero_lower_equations']=list(map(str,nums))
    report['Fzero_g_root']=fzero_zero(la,th,aa,g,w,nums)
    report['Fzero_g_nonroot']=fzero_nonzero(la,th,aa,g,w,model,K,nums)
    out={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
         'scope':'All twelve shared coefficients nonzero; all four vertex principal blocks rank two.',
         'coverage':report,'conclusion':'No solutions of the full D=0 equations in this stratum.',
         'remaining':'P/T regularity at all algebraic special parameters and other geometric/Nakayama strata remain open.',
         'limitations':['Independent audit, novelty search and complete classification remain open.']}
    root=Path(__file__).resolve().parents[1]
    (root/'certificates/cy_zero_commutators_four_simple_singular_rank_two_excluded_certificate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n')
    print('PASS: all-rank-two full-shared stratum completely excluded',flush=True)


if __name__=='__main__':main()
