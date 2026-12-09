"""Check the Betti-series identities accompanying the Koszul-complex computation."""
from math import comb


def betti(ranks, degree, homological):
    dimensions = (1,4,6,4,1)
    if degree < homological:
        return 0
    return (dimensions[homological]-ranks[homological]
            -(ranks[homological+1] if degree > homological else 0))


def verify():
    for left,right in ((2,3),(3,2),(3,3)):
        ranks = (0,1,left,right,1,0)
        diagonal = [betti(ranks,i,i) for i in range(5)]
        tail = [betti(ranks,i+1,i) for i in range(5)]
        assert diagonal == [1,3,6-left,4-right,0]
        assert tail == [0,3-left,6-left-right,3-right,0]
        # Cross-multiply the formal Euler identity by 1-t, clearing all five tails.
        numerator = [0]*6
        for i,(b,c) in enumerate(zip(diagonal,tail)):
            numerator[i] += (-1)**i*b
            numerator[i+1] += (-1)**i*(c-b)
        assert numerator == [(-1)**i*comb(4,i) for i in range(5)]+[0]
    print('PASS both left/right Betti tails and all Euler identities for the nil point modules.')


if __name__ == '__main__':
    verify()
