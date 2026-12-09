import sys;sys.path.insert(0,'code')
import sympy as s
from functools import lru_cache
from scalar_quarter_finite_three_model import build_model
D=build_model(False,'simple3_flag_edge_eps1');v=D['symbols'];C=D['matrix'];r,m,n,p=s.symbols('r m n p');su={v[1]:1,v[8]:0,v[2]:0,v[3]:0,v[4]:0,v[5]:0,v[14]:0,v[0]:r,v[6]:2*r*n,v[9]:2*n,v[7]:-(m+2*n)/2,v[10]:m/2-n,v[11]:m,v[12]:p,v[13]:n};CN=C.subs(su)
@lru_cache(None)
def pf(ids):
 if not ids:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*CN[ids[0],ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))))
Q=s.Matrix(6,6,lambda j,k:0 if j==k else(-1)**(j+k)*pf(tuple(t for t in range(6)if t not in(j,k)))if j<k else-(-1)**(j+k)*pf(tuple(t for t in range(6)if t not in(j,k))))
assert (CN[:6,:6]*Q-pf(tuple(range(6)))*s.eye(6)).applyfunc(s.expand)==s.zeros(6)
print('PF',s.factor(pf(tuple(range(6)))));print('SQUARE',[s.factor(q)for q in CN[6:,:6]*Q[:,5]])
print('FREE',D['free_pairs']);print('S',(s.simplify(D['frame'][:,:6])))
