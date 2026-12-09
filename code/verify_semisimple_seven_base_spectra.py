"""Remove the completed order-eight/sixteen and fourth-root 211/simple rows, then take opposites."""
from collections import Counter
import json
from math import gcd

from verify_semisimple_direct326_component_spectra import OUTPUT


def canonical(values, order):
    return tuple(sorted(v%order for v in values))


if __name__=="__main__":
    result = set()
    catalogue = json.loads(OUTPUT.read_text())
    for name, rows in catalogue.items():
        mult = tuple(map(int,name.split(",")))
        for order, powers, count in rows:
            if order & (order-1):
                continue
            conjugates = {(order,canonical((m*v for v,n in zip(powers,mult) for _ in range(n)),order))
                          for m in range(1,order+1) if gcd(order,m)==1}
            assert len(conjugates)==count
            result.update(conjugates)
    assert len(result)==74
    remaining = {(q,w) for q,w in result if q<=4 and not (q==4 and len(set(w))>=3)}
    assert Counter(q for q,w in remaining)=={1:1,2:4,4:5}
    remaining.remove((1,(0,0,0,0)))
    inverse = lambda q,w: (q,canonical((-v for v in w),q))
    assert all(inverse(q,w) in remaining for q,w in remaining)
    reps = {min((q,w),inverse(q,w)) for q,w in remaining}
    assert reps=={(2,(1,1,1,1)),(4,(1,1,1,1)),(2,(0,0,0,1)),(2,(0,1,1,1)),
                  (2,(0,0,1,1)),(4,(1,1,1,3)),(4,(1,1,3,3))}
    print("PASS seven remaining base spectra up to opposite, including the two scalar and five mixed cases")
