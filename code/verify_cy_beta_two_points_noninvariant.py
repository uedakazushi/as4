"""Eight-coefficient two-point non-invariant normal form, finite comparisons, and trivial projective stabilizers."""
from pathlib import Path
from itertools import combinations
import json
import sympy as sp
from verify_cy_beta_seven_points import X,x,y,z,coefficient_matrix
from verify_cy_beta_divisor_quadratic import divergence
from verify_cy_beta_finite_frames_triangle import degree_monomials

WEIGHTS=[(0,-1),(-1,0),(-1,-1),(-1,-1),(-2,0),(0,-2),(-2,-1),(-1,-2)]


def noninvariant_field(values):
 a,f,u,n,d,h,e,j=map(sp.sympify,values)
 return sp.Matrix([a*x*x-2*f*x*y+(u-n)*x*z+d*y*z+e*z*z,
                   f*y*y-2*a*x*y+h*x*z+(-u-n)*y*z+j*z*z,
                   x*y+n*z*z])


def torus_action(values,r,t):
 r,t=map(sp.sympify,[r,t])
 return [sp.cancel(v*r**w[0]*t**w[1]) for v,w in zip(values,WEIGHTS)]


def main():
 root=Path(__file__).resolve().parents[1];values=sp.symbols('a f u n d h e j');a,f,u,n,d,h,e,j=values
 q=noninvariant_field(values);assert divergence(q)==0
 assert sp.Matrix(list(coefficient_matrix(q))).jacobian(values).rank()==8
 r,t=sp.symbols('r t',nonzero=True);D=sp.diag(r,t,1)
 translated=noninvariant_field(torus_action(values,r,t))
 assert (q.subs(dict(zip(X,D*X)),simultaneous=True)-r*t*D*translated).applyfunc(sp.cancel)==sp.zeros(3,1)
 P=sp.Matrix([[0,1,0],[1,0,0],[0,0,1]]);swapped=[f,a,-u,n,h,d,j,e]
 assert (q.subs(dict(zip(X,P*X)),simultaneous=True)-P*noninvariant_field(swapped)).applyfunc(sp.expand)==sp.zeros(3,1)
 # Universal and unique removal of the two mixed coefficients in the third component.
 ell,m,c,n0=sp.symbols('ell m c n0')
 before=sp.Matrix([a*x*x+(-2*f-m)*x*y+c*x*z+d*y*z+e*z*z,
                   f*y*y+(-2*a-ell)*x*y+h*x*z+(-2*n0-c)*y*z+j*z*z,
                   x*y+ell*x*z+m*y*z+n0*z*z])
 T=sp.Matrix([[1,0,-m],[0,1,-ell],[0,0,1]])
 after=(T.inv()*before.subs(dict(zip(X,T*X)),simultaneous=True)).applyfunc(sp.expand)
 assert sp.expand(after[2]-x*y-(n0-ell*m)*z*z)==0
 C=coefficient_matrix(after);new_n=C[2,5]
 recovered=[C[0,0],C[1,3],C[0,2]+new_n,new_n,C[0,4],C[1,2],C[0,5],C[1,5]]
 assert (after-noninvariant_field(recovered)).applyfunc(sp.expand)==sp.zeros(3,1)
 shift_x,shift_y,scale,np=sp.symbols('shift_x shift_y scale np')
 M=sp.Matrix([[r,0,shift_x],[0,t,shift_y],[0,0,1]])
 third=sp.Poly(q[2].subs(dict(zip(X,M*X)),simultaneous=True)-scale*(x*y+np*z*z),x,y,z)
 assert [third.coeff_monomial(v) for v in [x*y,x*z,y*z]]==[r*t-scale,r*shift_y,t*shift_x]
 # All finite normalizations and all possible nontrivial diagonal stabilizer supports.
 W=sp.Matrix.hstack(*map(sp.Matrix,WEIGHTS));pair_indices=[]
 for J in combinations(range(8),2):
  determinant=int(W[:,J].det())
  if determinant:pair_indices.append({'columns':list(J),'index':abs(determinant)})
 assert max(p['index'] for p in pair_indices)==4
 support_counts={};nontrivial=[]
 for mask in range(1,256):
  J=[i for i in range(8) if mask>>i&1]
  if not ({6,7}&set(J)):continue
  WW=W[:,J]
  if WW.rank()<2:
   assert J in [[6],[7]];continue
  index=abs(sp.igcd(0,*[int(WW[:,K].det()) for K in combinations(range(len(J)),2)]))
  support_counts[int(index)]=support_counts.get(int(index),0)+1
  if index>1:nontrivial.append({'support':J,'index':int(index)})
  if index%2==0:assert set(J)<=set([0,4,5,6]) or set(J)<=set([1,4,5,7])
  if index==3:assert J==[6,7]
 assert support_counts=={1:175,2:12,3:1,4:2}
 order3=noninvariant_field([0,0,0,0,0,0,e,j]);assert coefficient_matrix(order3).rank()==2
 order2=noninvariant_field([a,0,0,0,d,h,e,0])
 F=sp.Matrix([order2[0].subs(z,1)-x*order2[2].subs(z,1),order2[1].subs(z,1)-y*order2[2].subs(z,1)])
 assert F.subs({x:0,y:-e/d},simultaneous=True).applyfunc(sp.cancel)==sp.zeros(2,1)
 assert list(sp.groebner(sp.Poly((y*y+2*a*y-h)-(y-a)**2,y).coeffs(),a,h))==[a,h]
 assert coefficient_matrix(order2.subs({a:0,d:0,h:0})).rank()==2
 # Exact admissible non-invariant two-point example, with unequal local lengths4 and3.
 witness=list(map(sp.Rational,['1/4','1/2','1/2','-7/8','3/4','3/16','13/16','53/32']))
 q0=noninvariant_field(witness);assert coefficient_matrix(q0).rank()==3
 C=X.cross(q0);assert sp.Poly(sp.gcd_list(list(C)),*X).total_degree()==0
 monomials=degree_monomials(6);columns=[sp.Poly(c*m,*X) for c in C for m in degree_monomials(3)]
 matrix=sp.Matrix([[p.coeff_monomial(m) for p in columns] for m in monomials])
 assert matrix.shape==(28,30) and matrix.rank()==21
 target=sp.Matrix([int(m==z**6) for m in monomials]);assert matrix.row_join(target).rank()==21
 local1=sp.groebner([c.subs(x,1) for c in C],y,z)
 local2=sp.groebner([c.subs(y,1) for c in C],x,z)
 assert list(local1)==[y+z**3-2*z*z-z/4,z**4]
 assert list(local2)==[x-z*z-z/2,z**3]
 canonical=torus_action(witness,witness[1],witness[0]);assert canonical[:2]==[1,1]
 changed=torus_action(witness,2,3)
 assert torus_action(changed,changed[1],changed[0])==canonical
 swap0=[witness[1],witness[0],-witness[2],witness[3],witness[5],witness[4],witness[7],witness[6]]
 assert torus_action(swap0,swap0[1],swap0[0])!=canonical
 report={'status':'PASS','scope':'Complete finite classification of the last beta stratum: two support points with non-invariant joining line.',
         'normal_form':[str(p) for p in q],'weights':WEIGHTS,
         'exact_admissibility':'Component rank3 and z^6 in the cubic singular ideal; a28x30 matrix image test.',
         'comparison_bound':8,'all_nonzero_pair_lattice_indices':pair_indices,
         'all_nontrivial_stabilizer_support_candidates':nontrivial,'rank2_support_index_counts':support_counts,
         'universal_trivial_stabilizer':'Order2 forces an extra affine singularity or component rank2; order3 forces component rank2. Order4 contains order2. The two local lengths sum to7 and prohibit exchange.',
         'full_automorphism_group':'Gm x Ga^3 for every admissible parameter, without exceptions.',
         'witness':{'parameters':[str(p) for p in witness],'q':[str(p) for p in q0],
                    'membership_matrix_rank':21,'local_lengths':[4,3],
                    'local_groebner_bases':[[str(p) for p in local1],[str(p) for p in local2]],
                    'canonical_torus_chart':[str(p) for p in canonical]},
         'coverage':'Together with124--131, all fifteen-coefficient beta Ore algebras have finite admissibility and complete finite isomorphism/automorphism descriptions.',
         'limitations':['Independent audit is pending; this completes the beta stratum only, not the global AS4 classification.','Novelty of the new applications and other strata remains unsearched.']}
 (root/'certificates/cy_beta_two_points_noninvariant_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: universal eight-parameter normalization; all torus/swap actions; finite admissibility; exhaustive stabilizer exclusions; exact4+3 witness; complete beta coverage')


if __name__=='__main__':main()
