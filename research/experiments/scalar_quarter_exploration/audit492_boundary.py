exec(open('work/cy0_488_ten_candidate.py').read().split('for a in[')[0])
a=s.Symbol('a',nonzero=True);sub={v:0 for v in z};sub.update({z[6]:1,z[3]:1,z[7]:1,z[17]:1,z[14]:a,z[15]:2*a*a,z[12]:2*a*a,z[2]:-4*a**3,z[1]:4*a**3,z[9]:-1/(2*a*a),z[0]:1/(2*a*a)+4*a*a,z[11]:2*a,z[5]:2*a})
for jk,e in D['E'].items():
 ee=s.factor(s.sympify(e,locals=ns).subs(sub))
 if ee!=0:print('NONZERO_E',jk,ee,flush=True)
print('DONE_E',flush=True)
# Determine the 9-edge boundary orbit exactly,without relying on the chart numbers.
weights=[tuple(v)for v in D['weights']];lookup={v:j for j,v in enumerate(weights)};boundary={1,2,3,6,7,9,12,15,17}
from itertools import permutations
for rec in json.loads(Path('work/487_higher_charts.json').read_text()):
 if rec['support_size']!=9:continue
 orb={tuple(sorted(lookup[tuple(weights[j][pp[k]]for k in range(4))]for j in rec['representative']))for pp in permutations(range(4))}
 if tuple(sorted(boundary))in orb:print('BOUNDARY_ORBIT',rec['case'],rec['representative'],flush=True)
