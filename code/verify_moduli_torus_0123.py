"""Integer checks for the two-reference-spectrum cover of weights (0,1,2,3)."""
from itertools import combinations, combinations_with_replacement, permutations

from verify_semisimple_orders_five_ten import indices, source
from verify_semisimple_order_twenty import ORB


def multidegree(word):
    return tuple(word.count(i) for i in range(4))


def admissible_permutations(orbits, mask):
    degrees = [orbits[i][0] for i in indices(mask)]
    return [weights for weights in permutations(range(4))
            if all(sum(a*b for a,b in zip(weights,degree)) == 6 for degree in degrees)]


def main():
    weights = tuple(range(4))
    pairs = [sum(word) for word in permutations(range(4),2)]
    pairs.extend(2*i for i in range(4))
    candidates = [(a,b,c,6-2*(a+b+c)) for a in range(pairs.count(0)+1)
                  for b in range(pairs.count(1)+1) for c in range(pairs.count(2)+1)
                  if 9*a+4*b+c == 5 and 0 <= 6-2*(a+b+c) <= pairs.count(3)]
    assert candidates == [(0,1,1,2)]
    quartics = [word for word in combinations_with_replacement(weights,4) if sum(word)==6]
    shifts = {tuple(n-1 for n in multidegree(w)) for w in quartics}
    p, q = (-1,2,-1,0),(0,-1,2,-1)
    r = tuple(a+b for a,b in zip(p,q))
    assert shifts == {(0,0,0,0),p,q,r,tuple(-a for a in r)}
    # The first two coordinates already give a unimodular minor.
    for a,b in combinations([p,q,r],2):
        assert abs(a[0]*b[1]-a[1]*b[0]) == 1
    assert {(3*(-3+2*j))%5 for j in weights} == {1,2,3,4}
    assert {5+4*(j+1) if j<3 else 1 for j in weights} == {1,9,13,17}

    expected = {
        5:{952:24,953:4,956:8,957:2,1017:0,1020:2,1021:0,1983:2,2044:0,10175:2},
        20:{476:24,477:4,509:0,991:2,1023:0},
    }
    for n,orbits in [(5,source(5)[0]),(20,ORB)]:
        counts = {m:len(admissible_permutations(orbits,m)) for m in expected[n]}
        assert counts == expected[n]
        print('order',n,'compatible weight permutations',counts)
    print('PASS: relation-plane dimensions, saturated support lattices and full source tables')


if __name__ == '__main__':
    main()
