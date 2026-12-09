"""Two elementary translations with a common kernel, and the reflected Ore component."""
from itertools import permutations, product

import sympy as sp

from verify_moduli_cy_external_components import check_tangent
from verify_moduli_scalar_sections import cyclic_basis
from verify_moduli_short_unipotent_spaces import stacked_actions, unit


def principal(root):
    words = {}
    for perm in permutations(range(3)):
        word = perm+(3,)
        coefficient = sp.LeviCivita(*perm)
        for _ in range(4):
            words[word] = coefficient
            coefficient *= root**-3 if word[-1] == 3 else root
            word = word[-1:]+word[:-1]
    return words


def check_shear_directions():
    generators = [unit(1,0),unit(2,0)]
    for root in (sp.S.One,-sp.S.One,sp.I,-sp.I):
        # Only x y^2 z and x y z^2 can occur off the multilinear block.
        bases = [t for t in cyclic_basis(1/root)
                 if next(iter(t)).count(0) == 1 and 3 not in next(iter(t))]
        kernel = stacked_actions(bases,generators).nullspace()
        size = 0 if root == -1 else 2
        assert len(kernel) == size
        words = principal(root)
        all_words = list(product(range(3),repeat=4))
        shifts = []
        for target in (1,2):
            terms = dict.fromkeys(all_words,0)
            for word,value in words.items():
                terms[tuple(target if k == 3 else k for k in word)] += value
            shifts.append(sp.Matrix([terms[word] for word in all_words]))
            if size:
                assert any(terms.values())
        assert sp.Matrix.hstack(*shifts).rank() == size


def leading_relations():
    root = sp.Symbol('q',nonzero=True)
    words = principal(root)
    tensor = sp.Matrix(16,16,lambda a,b: words.get((a//4,a%4,b//4,b%4),0))
    down = [4*i+j for i in range(4) for j in range(i)]
    columns = tensor[:,tensor.rref()[1]]
    relations = (columns*columns[down,:].inv()).applyfunc(sp.cancel)
    for index,word in enumerate(down):
        i,j = divmod(word,4)
        target = sp.eye(16)[:,word] + (root if i == 3 else -1)*sp.eye(16)[:,4*j+i]
        assert relations[:,index] == target


def reflected_tangent():
    pars = sp.symbols('a:10')
    a,b,c,d,e,f,g,h,l,m = pars
    basis = sp.eye(16)
    def word(i,j):
        return basis[:,4*i+j]
    def comm(i,j):
        return word(i,j)-word(j,i)
    def anti(i,j):
        return word(i,j)+word(j,i)
    x,y,z,t = range(4)
    yy,yz,zz,tt = word(y,y),word(y,z),word(z,z),word(t,t)
    relations = sp.Matrix.hstack(
        comm(z,y),anti(t,y),anti(t,z),
        comm(x,y)-a*yy-b*yz-c*zz-d*tt,comm(x,z)-e*yy-f*yz-g*zz-h*tt,
        anti(x,t)-l*word(y,t)-m*word(z,t))
    point = dict(zip(pars,(2,3,5,7,11,13,17,19,23,29)))
    check_tangent('reflected differential Ore',relations,point,(44,42,13,10,18),field=sp.QQ)


if __name__ == '__main__':
    check_shear_directions()
    leading_relations()
    reflected_tangent()
    print('PASS common-kernel highest quartics, generic skew relations, reflected Ore tangent')
