"""Original closed-point phase covering for B2s with binary projection zw."""
from functools import lru_cache
from itertools import combinations, product

import sympy as sp
from flint import fmpq, fmpq_mpoly_ctx

from scalar_quarter_two_point_b2s_word_model import A, B, phases, word_model
from scalar_quarter_two_point_b2s_zw_final_family import family
from verify_scalar_quarter_two_point_b2s_zw_w_triple_empty import memberships


i = sp.I
q, Z, U, e, d, n = sp.symbols("q Z U e d n")
v = phases
words = ["".join(a) for a in product("xyzw",repeat=2)]
horizontal = ["".join(a) for a in product("xyz",repeat=2)]
anchor = ["wz","wy","zw","yw"]
coordinates = ["xx","xz","yy","yw","xw","zw"]


def chart_unit(value, gates):
    num = sp.cancel(value).as_numer_denom()[0]
    for g in gates:
        if not g.free_symbols:
            continue
        variables = sorted(num.free_symbols | g.free_symbols,key=str)
        while num.free_symbols:
            quo,rem = sp.div(num,g,*variables,extension=i)
            if rem:
                break
            num = quo
    return bool(num) and not num.free_symbols


@lru_cache(None)
def linear_phase(p, ratio, b, outside=False):
    F = word_model("zw")
    root = [-1,p,b+p,0]
    free = {v[0]:U+b*Z,v[1]:p,v[2]:Z,v[3]:1,B:b}
    system = []
    for word in words:
        lhs = sum(c*F["w"+a+word] for a,c in zip("xyzw",root)).xreplace(free)
        rhs = sum(c*F[a+"w"+word] for a,c in zip("xyzw",root)).xreplace(free)
        system.append(sp.expand(lhs if ratio==sp.oo else rhs-ratio*lhs))
    unknowns = [A,v[9],v[8],v[5],v[4],v[11],v[6],v[7]]
    linear,constant = sp.linear_eq_to_matrix(system,unknowns)
    matrix = linear.row_join(-constant)
    gates = [q+1,q-i,q+i] if ratio==q else []
    if outside:
        gates += [B-p]
    pivots = []
    while matrix.rows and any(matrix[:,:-1]):
        choices = []
        for row in range(matrix.rows):
            for column in range(len(unknowns)):
                coeff = matrix[row,column]
                if not coeff:
                    continue
                num = sp.expand(sp.cancel(coeff).as_numer_denom()[0])
                score = (bool(num.free_symbols-{q}),len(sp.Add.make_args(num)),
                         sp.count_ops(num),sum(bool(a) for a in matrix.row(row)),column,row)
                choices.append((score,row,column))
        j,k = next((j,k) for _,j,k in sorted(choices) if chart_unit(matrix[j,k],gates))
        row = (matrix.row(j)/matrix[j,k]).applyfunc(sp.cancel)
        pivots.append((unknowns[k],row))
        matrix = matrix.extract([a for a in range(matrix.rows) if a!=j],range(matrix.cols))
        for a in range(matrix.rows):
            val = matrix[a,k]
            if val:
                matrix[a,:]=(matrix[a,:]-val*row).applyfunc(sp.cancel)
        matrix = matrix.extract([a for a in range(matrix.rows) if any(matrix.row(a))],range(matrix.cols))
    assert not any(matrix)
    solved = {}
    for unknown,row in reversed(pivots):
        val = -row[-1]-sum(a*c for a,c in zip(unknowns,row) if a!=unknown)
        solved[unknown] = sp.cancel(val.xreplace(solved))
    assert all(sp.cancel(polynomial.xreplace(solved))==0 for polynomial in system)
    return free | solved


class GaussianPolynomials:
    """Polynomial arithmetic in Q[variables,i] with reduction by i^2+1."""
    def __init__(self,variables):
        self.variables = variables
        self.ctx = fmpq_mpoly_ctx.get(tuple(["ii"]+list(map(str,variables))),ordering="lex")
        self.imag,*self.vars = self.ctx.gens()
        self.modulus = self.imag**2+1
        self.zero = self.ctx.constant(0)
        self.one = self.ctx.constant(1)

    @lru_cache(None)
    def polynomial(self,value):
        terms = {}
        for powers,coeff in sp.Poly(sp.expand(value),*self.variables,extension=i).terms():
            for j,part in enumerate(coeff.as_real_imag()):
                if part:
                    terms[(j,*powers)] = fmpq(int(part.p),int(part.q))
        return self.ctx.from_dict(terms)

    def to_sympy(self,value):
        return sum(sp.Rational(int(c.p),int(c.q))*i**int(mon[0])*
                   sp.prod(a**int(k) for a,k in zip(self.variables,mon[1:]))
                   for mon,c in value.to_dict().items())

    def mul(self,a,b):
        return (a*b)%self.modulus


def check_chart(p,ratio,b,pivot=4,outside=False):
    base = b if ratio==i and not outside else B
    # Off the double root, constant pivots may depend on a fixed normalization of B.
    if ratio not in (q,i):
        base=b
    solved = linear_phase(p,ratio,base,outside)
    if ratio==q:
        independent = {v[6]:e-i*B*Z-p**2,v[8]:d,v[9]:d,v[10]:n}
        solved = independent | {a:sp.sympify(g).xreplace(independent) for a,g in solved.items()}
    final = {a:sp.sympify(g).subs(B,b) for a,g in solved.items()} | {B:b}
    if ratio==q:
        scale = q-i
    else:
        scale = sp.Integer(1)
    F = word_model("zw")
    @lru_cache(None)
    def value(expr):
        return sp.cancel(scale*expr.xreplace(final))
    table = {word:value(co) for word,co in F.items()}
    root = [-1,p,b+p,0]
    root_words = [a+"w" if ratio==sp.oo else "w"+a for a in "xyzw"]
    contact = [sp.expand(sum(c*table[t+word] for c,t in zip(root,root_words))) for word in horizontal]
    if outside:
        assert all(sp.expand(contact[j]+contact[k])==0 for j,k in
                   [(0,0),(1,3),(2,6),(4,4),(5,7),(8,8)])
        return
    # The root is horizontal. Its only independent symmetric coordinates are xx,xz+zx,yy.
    assert sp.expand(contact[1]+contact[3])==contact[8]==0
    assert sp.expand(contact[4]+contact[5]+contact[7])==0
    if ratio!=-i:
        for co in [contact[0],contact[2]+contact[6]]:
            assert chart_unit(sp.cancel(co/contact[4]).as_numer_denom()[1],
                              [q-i] if ratio==q else [])
    else:
        assert chart_unit(sp.cancel((contact[2]+contact[6])/contact[4]).as_numer_denom()[1],[])
    if pivot==0:
        variables = sorted(set().union(*(co.free_symbols for co in table.values())),key=str)
        remove = next(a for a in variables if sp.diff(contact[4],a)!=0
                      and not sp.diff(contact[4],a).free_symbols)
        change = {remove:sp.expand(-contact[4].subs(remove,0)/sp.diff(contact[4],remove))}
        table = {word:sp.expand(co.xreplace(change)) for word,co in table.items()}
        contact = [sp.expand(co.xreplace(change)) for co in contact]
    if contact[pivot]==0:
        return

    variables = sorted(set().union(*(co.free_symbols for co in table.values())),
                       key=lambda a:(0 if a in [n,v[10]] else 1 if a==v[11] else
                                     5 if a==B else 6 if a==Z else 7 if a==q else 3,str(a)))
    ring = GaussianPolynomials(variables)
    poly,mul = ring.polynomial,ring.mul
    T = {word:poly(co) for word,co in table.items()}
    H = [poly(co) for co in contact]
    gram = sp.Matrix([[sp.cancel(table[a+c]/scale) for c in anchor] for a in anchor])
    assert not set().union(*(a.free_symbols for a in gram)) and gram.det()!=0
    inv = gram.inv()
    rem = {}
    for j,k in combinations(range(9),2):
        x,y = horizontal[j],horizontal[k]
        v0 = mul(poly(scale),T[x+y])
        for ia,ib in product(range(4),repeat=2):
            if inv[ia,ib]:
                v0 += mul(mul(T[x+anchor[ia]],poly(inv[ia,ib])),T[y+anchor[ib]])
        rem[j,k],rem[k,j] = v0,-v0

    # Divide previously proved units, preserving original zero sets on this chart.
    def strip(poly0):
        if ratio!=q or not poly0:
            return poly0
        for g in [e,q+1,q*q+1]:
            factor = poly(g)
            while not poly0%factor:
                poly0 //= factor
        for sign in [1,-1]:
            conjugate = poly(q-sign*i)
            for_norm = poly(q*q+1)
            while True:
                t = mul(poly0,conjugate)
                if t%for_norm:
                    break
                poly0 = t//for_norm
        return poly0

    equations = []
    for j,k in combinations([j for j in range(9) if j!=pivot],2):
        eq = strip(mul(H[pivot],rem[j,k])-mul(H[j],rem[pivot,k])+mul(H[k],rem[pivot,j]))
        if eq:
            equations.append(eq)
    chosen = [[(1,k)] for k in anchor]+[list(zip(root,root_words)),[(1,horizontal[pivot])]]
    bands = [[w] if w==w[::-1] else [w,w[::-1]] for w in coordinates]
    paired = [[sum((mul(poly(c),T[r+w]) for r in rr for c,w in cc),ring.zero)
               for cc in chosen] for rr in bands]
    @lru_cache(None)
    def determinant(row,cols):
        if not cols:
            return ring.one
        return sum(((-1)**j*mul(paired[row][m],determinant(row+1,cols[:j]+cols[j+1:]))
                    for j,m in enumerate(cols)),ring.zero)
    graph_gate=strip(determinant(0,tuple(range(6))))
    if not graph_gate:
        return
    gate=ring.to_sympy(graph_gate)
    if ratio==q:
        gate *= e*(q+1)*(q*q+1)
    targets = [1]
    if ratio==-i and pivot==4 and (p==1 or b==1):
        true = family(p,b)
        wanted = dict(true) | {U:true[v[0]],Z:0}
        targets = [a-wanted[a] for a in variables if a!=B]
        # The free-variable membership also fixes all eliminated phases at every closed point.
        for atom in [A,*v]:
            representative = sp.sympify(final.get(atom,atom))
            repl = {a:wanted[a] for a in variables if a!=B}
            assert sp.cancel(representative.xreplace(repl)-true[atom])==0
    memberships(variables,[ring.to_sympy(eq) for eq in equations],gate,targets)


def main():
    for p in [0,1]:
        bcharts = [0,1] if p==0 else [B]
        for b in bcharts:
            check_chart(p,q,b)
            check_chart(p,sp.oo,b)
            for k in [4,0]:
                check_chart(p,-i,b,k)
        check_chart(p,i,B,outside=True)
        check_chart(p,i,p)
    print("PASS complete original B2s zw phase cover, including both exceptional contact ratios and endpoints")


if __name__=="__main__":
    main()
