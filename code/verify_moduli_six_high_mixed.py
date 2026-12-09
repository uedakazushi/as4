"""Integral character and surviving word checks for the rank-five exclusion."""
from itertools import product
from collections import Counter

weights=(0,1,0,-1) # x,y,p,q
def char(word):
    return sum(weights[i] for i in word)%3

mixed=[(0,2),(0,3),(1,2),(1,3)]
assert [w for w in mixed if (char(w)+1)%3==0]==[(0,3)]
assert [w for w in [(0,0),(0,1),(1,1),(2,2),(3,3)] if char(w)==1]==[(0,1),(3,3)]
def pairs(word):
    return zip(word,word[1:]+word[:1])
for word in product(range(4),repeat=4):
    if char(word) or sum(i<2 for i in word)%2:
        continue
    if any(i==j and i!=3 for i,j in pairs(word)):
        continue
    assert 2*(word.count(1)-word.count(3))-3*sum(i<2 for i in word)==-6
chain=(0,1,0,-1)
I=[(0,0),(0,1),(0,3),(1,3),(2,3)]
assert Counter(char(w) for w in I)=={0:2,1:1,2:2}
print("PASS rank-five diagonal characters and all 256 possible words.")

from itertools import combinations, permutations
cycle=(0,2,3,1)
edges=set(combinations(range(4),2))
orbits=[]
while edges:
    e=next(iter(edges))
    orbit=set()
    while e not in orbit:
        orbit.add(e)
        e=tuple(sorted(cycle[i] for i in e))
    orbits.append(orbit)
    edges-=orbit
assert sorted(len(o) for o in orbits)==[3,3]
for orbit in orbits:
    for edge in combinations(range(4),2):
        complement=tuple(sorted(set(range(4))-set(edge)))
        assert (edge in orbit) != (complement in orbit)
for pair in permutations(range(4),2):
    assert tuple(cycle[i] for i in pair)!=pair
print("PASS rank-six edge orbits, complementary pairs and arrow orbit lengths.")
