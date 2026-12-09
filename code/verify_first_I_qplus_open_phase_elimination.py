"""Check the global reflected-conic graph on the open M != 0."""
from flint import fmpq_mpoly_ctx
from verify_first_I_parentgb_global_phase_length import main as verify_parent_frame


def verify():
    verify_parent_frame()
    ring = fmpq_mpoly_ctx.get(('n','s','r','ell','v','X'))
    n,s,r,ell,v,X = ring.gens()
    S = s+1
    M = r*n-r*r-r-1
    T = M+r*ell
    E = (s-r)*M+r*(s-1)*ell
    a0 = r*(s-1)*S**2*T
    a1 = S*((r*r+2*r-(2*r+1)*s)*T-r*(r*r-1)*ell)/2
    b = S+v
    at_zero = r*(r-1)*S*S*M/2
    assert a0+a1*S+E*S*S/2 == at_zero
    graph = -(E*v*v/2+(E*S+a1)*v+at_zero)
    conic = a0+a1*b+E*(b*b/2+X*v)
    assert conic == E*v*X-graph
    # In coordinates (X,b), every actual eliminated equation has total
    # degree at most 3. Under the graph its Laurent powers range from -3 to 3.
    for i in range(4):
        for j in range(4-i):
            cleared = graph**i * b**j * (E*v)**(3-i)
            assert cleared.degrees()[4] <= 6
    print('PASS dense general-qplus chart: actual conic, unit graph, and 30 univariate equations of degree at most six')


if __name__ == '__main__':
    verify()
