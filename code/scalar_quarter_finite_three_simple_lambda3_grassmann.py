"""Exact Grassmann coordinates and primitive rank-six equations for lambda111."""
import json
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import sympy as s
from sympy.polys.rings import ring
ROOT=Path(__file__).resolve().parents[1]
def coordinate_data(D):
 rec=json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_simple_lambda3_grassmann_coordinates.json').read_text());v=D['symbols'];B=s.Matrix([[s.sympify(co,locals={str(x):x for x in v})for co in row]for row in rec['skew_matrix']]);coords=[B[j,k]for j,k in combinations(range(5),2)]+[v[j]for j in rec['fiber_indices']];M=s.Matrix([[s.diff(q,x)for x in v]for q in coords]);assert M.det()!=0;return rec,B,M

def chart(D,case):
 rec,B,M=coordinate_data(D);y=s.symbols('y:5');h=s.Symbol('h')
 if case=='F_nonzero':
  b=s.symbols('b:6');bv=[1,*b,b[0]*b[4]-b[1]*b[3],b[0]*b[5]-b[2]*b[3],b[1]*b[5]-b[2]*b[4]]
 elif case=='odd':
  b=s.symbols('b:5');bv=[0,1,b[0],b[1],b[2],b[0]*b[2],b[1]*b[2],b[3],b[4],b[0]*b[4]-b[1]*b[3]]
 elif case=='even':
  b=s.symbols('b:2');bv=[0]*7+[1,*b]
 elif case=='zero':b=();bv=[0]*10
 else:raise ValueError(case)
 V=(M.inv()*s.Matrix([*bv,*y])).applyfunc(s.expand);C=D['matrix'].subs(dict(zip(D['symbols'],V)),simultaneous=True).applyfunc(s.expand);R,*variables=ring([*b,*y,h],s.QQ);CP=[[R.from_expr(C[j,k])for k in range(12)]for j in range(12)]
 @lru_cache(None)
 def pf(ids):
  if not ids:return R.one
  return sum(((-1)**(j+1)*CP[ids[0]][ids[j]]*pf(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),R.zero)
 return {'case':case,'ring':R,'variables':variables,'V':V,'B_upper':bv,'matrix':C,'P':pf(tuple(range(6))),'bordered':[pf(tuple(range(6))+(a,b0))for a,b0 in combinations(range(6,12),2)]}
