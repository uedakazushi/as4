"""Project every verified finite reference spectrum onto its 2-primary part."""
from collections import Counter
from math import gcd
import json
from pathlib import Path


def conjugates(order, entries):
    return {
        tuple(sorted(k*x % order for x in entries))
        for k in range(1, order+1) if gcd(k,order)==1
    }


def verify():
    path = Path(__file__).resolve().parents[1]/"certificates/semisimple_direct321_bounded_spectra.json"
    references = set()
    images = set()
    twist_orders = set()
    for kind,record in json.loads(path.read_text()).items():
        multiplicities = tuple(map(int,kind.split(",")))
        for order,distinct,expected in record["galois_representatives"]:
            original = [x for x,m in zip(distinct,multiplicities) for _ in range(m)]
            entries = conjugates(order,original)
            assert len(entries)==expected
            primary = order & -order
            odd = order//primary
            power = primary*pow(4*primary,-1,odd) if odd!=1 else 0
            assert power%primary==0 and (4*power-1)%odd==0
            twist_orders.add(odd)
            for spectrum in entries:
                references.add((order,spectrum))
                residue = [(1-4*power)*x%order for x in spectrum]
                assert all(x%odd==0 for x in residue)
                base = tuple(sorted(x//odd for x in residue))
                assert gcd(primary,*base)==1
                images.add((primary,base))
                assert all((4*power*x+v-x)%order==0 for x,v in zip(spectrum,residue))
    powers_of_two = {(q,e) for q,e in references if q & (q-1)==0}
    assert len(references)==280 and images==powers_of_two
    counts = Counter(q for q,_ in images)
    assert counts=={1:1,2:4,4:18,8:55,16:26}
    assert twist_orders=={1,3,5,7}
    assert Counter(tuple(sorted(Counter(e).values(),reverse=True)) for _,e in images)=={
        (4,):4,(3,1):8,(2,2):8,(2,1,1):64,(1,1,1,1):20}
    assert len({(q,min(conjugates(q,e))) for q,e in images})==41
    print("PASS all semisimple references reduce to 104 spectra of orders 1, 2, 4, 8 or 16")


if __name__=="__main__":
    verify()
