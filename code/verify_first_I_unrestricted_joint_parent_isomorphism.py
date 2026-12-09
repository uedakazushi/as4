"""Check the three orbit maps on the ordered nil flags in the original four generators."""
from itertools import combinations
from sympy import Matrix, cancel, diag, eye, symbols


def verify():
    u,A,a = symbols('u A a',nonzero=True)
    C,k,c,j = symbols('C k c j')
    initial = (u,A,C,k,a,c,j)
    def swap(data):
        u,A,C,k,a,c,j = data
        return (1/u,a,c,j,A,C,k)
    def sign(data):
        u,A,C,k,a,c,j = data
        return (-u,-A,-C,k,-a,-c,j)
    def reflect(data):
        u,A,C,k,a,c,j = data
        return (1/u,1/A,u*C/A,k,1/a,c/(u*a),j)
    def same(left,right):
        return all(cancel(x-y)==0 for x,y in zip(left,right))
    def flags(data):
        u,A,C,k,a,c,j = data
        return [(Matrix([0,1,-1/u,0]),Matrix([A,0,C,1])),
                (Matrix([0,1,-u,0]),Matrix([a,0,c,1]))]
    D = diag(1,-1,1,-1)
    J = eye(4)[:,::-1]
    for op,g in ((sign,D),(reflect,J)):
        for (v,e),(w,f) in zip(flags(initial),flags(op(initial))):
            v,e = g*v,g*e
            assert same(v/v[1],w)
            assert same((e-e[1]*w)/e[3],f)
    for op in (swap,sign,reflect):
        assert same(op(op(initial)),initial)
    for left,right in combinations((swap,sign,reflect),2):
        assert same(left(right(initial)),right(left(initial)))
    assert same(swap(reflect(initial)),(u,1/a,c/(u*a),j,1/A,u*C/A,k))
    print('PASS nil exchange, real sign and reflection on both normalized original parent flags.')


if __name__ == '__main__':
    verify()
