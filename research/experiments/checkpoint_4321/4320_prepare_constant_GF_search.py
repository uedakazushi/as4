from pathlib import Path
s=Path('work/2628_y_extra_GF_filtration_search.py').read_text();s=s[s.index('def rowbasis'):];a=s.index("zero,_=addnode");b=s.index("full=lookup",a);s=s[:a]+'''zero,_=addnode([],{'empty':True});standard=[[int(i==j)for j in range(4)]for i in range(4)]
seed_strings=[['1','0','0','0'],['0','0','0','1'],['0','1','I/3','0'],['0','1','-I/3','0'],['0','1','0','0'],['0','0','1','0'],['1','0','0','1'],['1','0','0','-1']]
points=[[modsym(c)for c in row]for row in seed_strings]
for size in range(1,5):
 for subset in itertools.combinations(range(len(points)),size):addnode([points[j]for j in subset],{'span_points':subset})
'''+s[b:];s=s.replace("'parameter':at,",'');s=s.replace("'symbolic_initial_points':[[str(s.factor(c.as_expr()))for c in row]for row in symbolic_points]","'symbolic_initial_points':seed_strings");s=s.replace('2628_y_extra_GF_filtration_search','4320_B_finite_ninth_GF_filtration_search');head='''from pathlib import Path
import json,time,itertools,sympy as s
from flint import nmod_mat,fmpq
start=time.monotonic();prime=1009;im=469;data=json.load(open('work/4318_B_finite_ninth_exact_growth.json'))
def modfrac(a):
 q=fmpq(a);return int(q.numerator)*pow(int(q.denominator),-1,prime)%prime
def modsym(c):
 z=s.expand(s.sympify(c).subs(s.I,im));a,b=z.as_numer_denom();return int(a)*pow(int(b),-1,prime)%prime
ww=[(modfrac(a)+im*modfrac(b))%prime for a,b in data['constant_tensor']];dims=[1,4,6,4,1];coords={0:[[1]]};words={0:[0]}
''';Path('work/4320_B_finite_ninth_GF_search.py').write_text(head+s)
