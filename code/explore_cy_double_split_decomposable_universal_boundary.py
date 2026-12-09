"""Unregistered generic degree7 boundary exploration; no A7 conclusion until completion.

The six universal relations are affine in three parameters. The polynomial
input is useful for extending any eventual generic rank bound to all values.
"""
import sys,json
sys.path.insert(0,'code')
import sympy as s
from exact_localized_quotients import FastDomain
u,v,w=s.symbols('u v w');K=FastDomain([u,v,w]);U,V,W=[K.from_sympy(a) for a in [u,v,w]]
relations=[{'ab':1,'cd':1},{'ba':1,'cd':1},
 {'ac':1,'cb':W,'cc':-(W+U)/2,'cd':-(W+V)/2,'db':V-W,'dc':(W-V)/2,'dd':(W-V)/2},
 {'da':1,'cb':W-U,'cd':-(W-U)/2,'db':-W,'dc':(W-U)/2,'dd':(W-V)/2,'cc':-(W-U)/2},
 {'bc':1,'cb':1,'cc':-1,'cd':-1},{'bd':1,'db':1,'cd':-1,'dd':-1}]

from exact_multivariate_hilbert import hilbert
perm=(0,2,3,1)
rels=[[(perm['abcd'.index(word[0])],perm['abcd'.index(word[1])],K(co)) for word,co in rel.items()] for rel in relations]
dims,steps=hilbert(rels,K,7)
json.dump({'dimensions':dims,'steps':steps},open('work/s4_199_universal_hilbert.json','w'),indent=2)
