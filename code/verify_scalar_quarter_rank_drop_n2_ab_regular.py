"""The shared Koszul flag for transverse N2 charts A and B, including both boundary axes."""
import sympy as sp

from verify_scalar_quarter_rank_drop_transverse_nets import fixed, relations


I = sp.I
h,g = sp.symbols("h g")
a,x,y,d = sp.eye(4).columnspace()
def p(u,v):
    return u*v.T
def sym(u,v):
    return p(u,v)+p(v,u)
def comm(u,v):
    return p(u,v)-p(v,u)


def forms(branch):
    crossing = p(d,y)+I*p(y,d)
    common = [p(a,x)-I*p(x,a),p(a,y)+I*p(y,a)]
    if branch=="A":
        middle = [sym(a,d)-h*comm(x,y),p(x,x)-p(y,y),crossing]
    else:
        middle = [sym(a,d),p(x,x)-p(y,y)-h*p(a,d),crossing-h*g/I*p(x,a)]
    return common+middle+[p(a,a)+p(d,d)-g*comm(x,y)]


def check_source(model,branch):
    K,Q = sp.symbols("K Q")
    common = {2:1,4:-Q/2,8:1,11:Q}
    if branch=="A":
        phases = {**common,1:-K,7:K}
        values = {h:I*K/(2*(K**2-Q**2)),g:-I*Q/(2*(K**2-Q**2))}
    else:
        phases = {**common,1:-2*K,5:K,7:-2*K}
        values = {h:-8*I*K,g:I/(2*Q)}
    genuine = relations(model,phases).T
    change = sp.Matrix.hstack(a,x+y,x-y,d)
    rows = sp.Matrix.vstack(*[sp.Matrix(list(change*f.subs(values)*change.T)).T for f in forms(branch)])
    assert genuine.rank()==rows.rank()==genuine.col_join(rows).rank()==6


def unit(value,gate):
    if value==0:
        return False
    value = sp.factor(value)
    return value.as_powers_dict().get(gate,0)>=0 and not (value/gate**value.as_powers_dict().get(gate,0)).free_symbols


def check_flag(branch):
    R = forms(branch)
    u,r = x+y,x-y
    ideals = [[u],[r],[x,y],[r,d]]
    def left(l):
        return sp.Matrix.vstack(*[l.T*m for m in R])
    def right(l):
        return sp.Matrix.vstack(*[l.T*m.T for m in R])
    for gens,n2,n3 in zip(ideals,(3,3,5,5),(3,3,4,4)):
        matrices = [sp.Matrix.hstack(*[left(q) for q in gens]),
                    sp.Matrix.vstack(*[right(q) for q in gens])]
        for m,rank in zip(matrices,(n2,n3)):
            assert m.rank()==rank
            charts = [(g,{h:0,g:1})] if branch=="B" else [(g,{h:0,g:1}),(h,{h:1,g:0})]
            for gate,anchor in charts:
                at = m.subs(anchor)
                jj = at.rref()[1]
                ii = at[:,jj].T.rref()[1]
                minor = m.extract(ii,jj).det(method="domain-ge")
                assert len(ii)==rank and unit(minor,gate),(branch,n2,gate,minor)
    def inclusion(old,z,target):
        base = sp.Matrix.hstack(*[left(w) for w in old]) if old else sp.zeros(6,0)
        assert base.rank()==base.row_join(left(z)*sp.Matrix.hstack(*target)).rank()
    inclusion([],u,[u])
    inclusion([],r,[r])
    inclusion([u],x,[r,d])
    inclusion([r],d,[x,y])
    form = g*R[2]-h*R[5] if branch=="A" else R[2]
    assert form*x==form*y==sp.zeros(4,1) and form==form.T
    assert form.extract((0,3),(0,3)).det()==(h*h-g*g if branch=="A" else -1)


def main():
    model = fixed(2,(0,0,1))
    for branch in ("A","B"):
        check_source(model,branch)
        check_flag(branch)
    print("PASS both native transverse N2 charts, all four flag ranks and global plane colon including h=0 or g=0")


if __name__=="__main__":
    main()
