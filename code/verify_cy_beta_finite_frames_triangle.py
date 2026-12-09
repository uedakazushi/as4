"""Nonreduced frame comparison and finite torus charts for triangular support."""
from pathlib import Path
from itertools import combinations,permutations
import json
import sympy as sp
from verify_cy_beta_seven_points import X,x,y,z,coefficient_matrix,projective_comparisons
from verify_cy_beta_divisor_quadratic import divergence

PAIRS=[(0,1),(0,2),(1,0),(1,2),(2,0),(2,1)]


def nine_field(values):
 values=list(map(sp.sympify,values))
 b=dict(zip(PAIRS,values[:6]));c=values[6:];q=[]
 for i in range(3):
  others=[j for j in range(3) if j!=i]
  a=-sum(b[h,i] for h in others)/2
  q.append(a*X[i]**2+sum(b[i,j]*X[i]*X[j] for j in others)+c[i]*X[others[0]]*X[others[1]])
 return sp.Matrix(q)


def degree_monomials(n):
 return [x**i*y**j*z**(n-i-j) for i in range(n+1) for j in range(n-i+1)]


def main():
 root=Path(__file__).resolve().parents[1];values=sp.symbols('b12 b13 b21 b23 b31 b32 c1 c2 c3')
 q=nine_field(values);assert divergence(q)==0
 assert sp.Matrix(list(coefficient_matrix(q))).jacobian(values).rank()==9
 for i in range(3):
  point=sp.eye(3)[:,i]
  assert point.cross(q.subs(dict(zip(X,point)),simultaneous=True))==sp.zeros(3,1)
 kappa=sp.Symbol('kappa');b=dict(zip(PAIRS,values[:6]));frame_c=[]
 for i in range(3):
  aa=-sum(b[h,i] for h in range(3) if h!=i)/2
  frame_c.append(kappa-aa-sum(b[i,j] for j in range(3) if j!=i))
 framed=q.subs(dict(zip(values[6:],frame_c)))
 assert framed.subs({x:1,y:1,z:1})==sp.Matrix([kappa]*3)
 assert sp.Matrix(list(coefficient_matrix(framed))).jacobian([*values[:6],kappa]).rank()==7
 # The weights of the complete residual diagonal action, followed by all point permutations.
 weight_types=[(1,0,-1),(0,1,-1),(0,0,-1),(-1,1,-1),(1,-1,-1),(1,1,-1)]
 weights=[weight_types[j] for i,j in PAIRS]+weight_types[3:]
 alpha,beta,scale=sp.symbols('alpha beta scale',nonzero=True);D=sp.diag(alpha,beta,1)
 translated=[v*alpha**w[0]*beta**w[1]*scale**w[2] for v,w in zip(values,weights)]
 assert (q.subs(dict(zip(X,D*X)),simultaneous=True)/scale-D*nine_field(translated)).applyfunc(sp.cancel)==sp.zeros(3,1)
 for sigma in permutations(range(3)):
  P=sp.eye(3)[:,list(sigma)]
  vv=[b[sigma[i],sigma[j]] for i,j in PAIRS]+[values[6+sigma[i]] for i in range(3)]
  assert (q.subs(dict(zip(X,P*X)),simultaneous=True)-P*nine_field(vv)).applyfunc(sp.expand)==sp.zeros(3,1)
 W=sp.Matrix.hstack(*map(sp.Matrix,weight_types));index_reports=[]
 for r in [1,2,3]:
  indices=[]
  for J in combinations(range(6),r):
   A=W[:,J]
   if A.rank()!=r:continue
   index=abs(sp.igcd(0,*[int(A[I,:].det()) for I in combinations(range(3),r)]))
   indices.append({'columns':list(J),'saturation_index':int(index)})
  assert sorted({entry['saturation_index'] for entry in indices})=={1:[1],2:[1,2],3:[1,2,4]}[r]
  index_reports.append({'rank':r,'all_independent_choices':indices})
 # A five-point nonreduced scheme: support automorphisms are strictly larger than scheme automorphisms.
 fat=sp.Matrix([2*x*y+y*z,-y*y+4*x*z,3*x*y]);points=[(1,0,0),(0,1,0),(0,0,1),(1,1,1),(1,-1,1)]
 C=X.cross(fat);assert sp.gcd_list(list(C))==1 and coefficient_matrix(fat).rank()==3
 assert list(sp.groebner([a.subs(x,1) for a in C],y,z))==[y*y-z,y*z-y,z*z-z]
 assert list(sp.groebner([a.subs({x:0,y:1},simultaneous=True) for a in C],z))==[z]
 assert C.subs({x:0,y:0,z:1})==sp.zeros(3,1)
 maps,valid=projective_comparisons(points,points);assert len(maps)==4 and valid==72
 all_maps=[];lifts=[]
 for M in maps:
  lhs=coefficient_matrix(fat.subs(dict(zip(X,M*X)),simultaneous=True));rhs=coefficient_matrix(M*fat)
  pivot=next((i,j) for i in range(3) for j in range(6) if rhs[i,j]);s=sp.cancel(lhs[pivot]/rhs[pivot])
  admissible=bool(s and lhs==s*rhs)
  if admissible:lifts.append(M.T/s)
  all_maps.append({'projective_matrix':[[str(a) for a in row] for row in M.tolist()],'preserves_scheme':admissible})
 assert len(lifts)==2 and all(N*N==sp.eye(3) for N in lifts)
 # An exact three-support example with a positive-dimensional stabilizer.
 triangle=sp.Matrix([x*x-2*x*y,x*y+2*y*y,-3*x*z-2*y*z]);C=X.cross(triangle)
 assert divergence(triangle)==0 and coefficient_matrix(triangle).rank()==3
 G=sp.groebner(list(C),x,y,z)
 assert all(G.reduce(m**7)[1]==0 for m in [x*y,x*z,y*z])
 local_bases=[];lengths=[]
 for coordinate in X:
  other=[a for a in X if a!=coordinate];local=sp.groebner([a.subs(coordinate,1) for a in C],*other)
  leading=[p.LM(order=local.order).exponents for p in local.polys]
  standard=[(i,j) for i in range(8) for j in range(8) if not any(i>=a and j>=b for a,b in leading)]
  lengths.append(len(standard));local_bases.append([str(a) for a in local])
 assert lengths==[2,1,4]
 monomials=degree_monomials(14);lower=degree_monomials(11)
 polynomial_columns=[sp.Poly(c*m,*X) for c in C for m in lower]
 matrix=sp.Matrix([[p.coeff_monomial(m) for p in polynomial_columns] for m in monomials])
 assert matrix.shape==(120,234)
 rank=matrix.rank();assert rank==113
 extra=sp.Matrix([[int(m==v**7) for v in [x*y,x*z,y*z]] for m in monomials])
 assert matrix.row_join(extra).rank()==rank
 t=sp.Symbol('t',nonzero=True);N=sp.diag(1,1,t)
 assert (triangle.subs(dict(zip(X,N*X)),simultaneous=True)-N*triangle).applyfunc(sp.expand)==sp.zeros(3,1)
 report={'status':'PASS','scope':'Complete finite coefficient classification for finite beta schemes with a support frame, and for exactly three noncollinear support points.',
         'frame_parameter_space':'P6, component rank3, constant gcd of the cubic singular equations. Nonreduced schemes included.',
         'frame_comparison_bound':840,'triangle_comparison_bound':24,
         'triangle_admissibility':'Component rank3 and(xy)^7,(xz)^7,(yz)^7 in the cubic singular ideal.',
         'universal_nine_coefficients':[str(a) for a in q],'weights':weights,'all_normalization_lattice_indices':index_reports,
         'five_point_nonreduced_example':{'q':[str(a) for a in fat],'points':points,'valid_frames':valid,'all_support_symmetries':all_maps,
                                         'full_normalized_lifts':[[[str(a) for a in row] for row in N.tolist()] for N in lifts]},
         'triangle_example':{'q':[str(a) for a in triangle],'local_lengths':lengths,'local_groebner_bases':local_bases,
                             'finite_membership_matrix_shape':[120,234],'rank':rank,'full_H':'diag(1,1,t),t!=0'},
         'remaining_beta_geometries':['Two support points','Three collinear support points','Four support points with exactly three collinear'],
         'limitations':['Independent audit, novelty search and other global classification strata remain.']}
 (root/'certificates/cy_beta_finite_frames_triangle_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal P6/nine-coefficient families; all torus weights and lattice indices; support-vs-scheme counterexample; exact triangle admissibility and stabilizer')


if __name__=='__main__':main()
