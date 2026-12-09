"""All scalar +/-i c=2 algebras in the outside smooth-conic projection."""
from pathlib import Path
from itertools import combinations,product
import json,sympy as s
from verify_scalar_large_commutators import K
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_quarter_three_commutators_complete import pf,pbw
from verify_x_full22 import exact_hilbert_from_coefficients
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_conic_outside_complete'
a,b,c,d=Y

def main():
 src=json.loads((ROOT/'certificates/scalar_quarter_two_commutators_conic_reduction_certificate.json').read_text());r=next(v for v in src['all_four_conic_projection_kernels'] if v['case']=='outside0');B0=s.Matrix([[s.sympify(v) for v in row] for row in r['coefficient_matrix']]);ts=s.symbols('t:7');Z=s.Matrix.hstack(*map(tensor_quad,map(s.sympify,r['quadrics'])),*K)
 rows=Z.T.rref()[1];ZI=Z[list(rows),:].inv();basis=s.Matrix(list(B0)).jacobian(ts);idx=basis.T.rref()[1];BI=basis[list(idx),:].inv()
 def action(images,sub,scale,expected):
  G=s.Matrix(images).jacobian(Y).T;P=s.kronecker_product(G,G)*Z;L=(ZI*P[list(rows),:]).applyfunc(s.factor);assert (P-Z*L).applyfunc(s.expand)==s.zeros(16,10)
  out=(L*B0.subs(sub)*L.T/scale).applyfunc(s.factor);coords=(BI*s.Matrix(list(out))[list(idx),:]).applyfunc(s.factor)
  assert (coords-s.Matrix(expected)).applyfunc(s.cancel)==s.zeros(7,1)
  assert (out-B0.subs(dict(zip(ts,expected)),simultaneous=True)).applyfunc(s.cancel)==s.zeros(10)
  return {'images':list(map(str,images)),'scale':str(scale),'parameter_action':list(map(str,expected)),'determinant':str(s.factor(G.det()))}
 A,B,C,T,e,x,z=s.symbols('A B C T e x z');noniso={ts[4]:0,ts[6]:0,ts[5]:-s.Rational(1,2)-ts[3]};iso={ts[4]:-s.Rational(1,4),ts[6]:0,ts[5]:-ts[3]}
 assert B0[3,:].subs({ts[4]:0,ts[6]:0,ts[5]:-ts[3]})==s.zeros(1,10)
 records=[]
 for name,sub,expected in [('nonisotropic',noniso,[ts[0]*ts[1],ts[0]*ts[2],ts[0]*ts[3],ts[1]*ts[2],ts[1]*ts[3]+ts[1]/2,ts[2]*ts[3]**2+ts[2]*ts[3]/2+ts[2]/8]),('isotropic',iso,[ts[0]*ts[3]**2+ts[2]*ts[3],ts[1]+4*ts[2]*ts[3],ts[2]**2*ts[3],ts[2]*ts[3]**2])]:
  BB=B0.subs(sub);pp=[s.factor(pf(BB.extract(I,I))) for I in combinations(range(10),8)];G=s.groebner([p for p in pp if p],*ts[:4],extension=s.I);assert list(G)==expected;records.append({'chart':name,'pf8_groebner':list(map(str,G))})
 # Full generator actions used for every coefficient normalization and isomorphism.
 diag=[A*a,B*b,C*c,B**2/C*d];parabolic=[A*a,B*b+T*c,C*c,B**2/C*d-2*B*T/C*b-T*T/C*c]
 Dsub={**noniso,ts[0]:0,ts[1]:0,ts[2]:0,ts[3]:e};Dsub[ts[5]]=-s.Rational(1,2)-e
 Jsub={ts[0]:0,ts[1]:0,ts[2]:0,ts[3]:e,ts[4]:-s.Rational(1,4),ts[5]:-e,ts[6]:0}
 actions={
 'noniso_full_diagonal':action(diag,noniso,A*B**3,[A*C*ts[0]/B**2,A*ts[1]/C,A*ts[2]/B,ts[3],0,-s.Rational(1,2)-ts[3],0]),
 'noniso_reverse':action([a,b,d,c],Dsub,1,[0,0,0,-s.Rational(1,2)-e,0,e,0]),
 'iso_stabilizer':action(parabolic,Jsub,A*C*B**2,[0,0,0,B*e/C,-s.Rational(1,4),-B*e/C,0]),
 'iso_boundary':action(parabolic,{ts[0]:x,ts[1]:0,ts[2]:z,ts[3]:0,ts[4]:-s.Rational(1,4),ts[5]:0,ts[6]:0},A*C*B**2,[A*(C*x+2*T*z)/(B*C),0,A*z/C,0,-s.Rational(1,4),0,0])}
 # All branches forced to actual symmetric dimension <=3, without dividing by amplitudes.
 for sub in [{**noniso,ts[0]:0,ts[1]:x,ts[2]:0,ts[3]:-s.Rational(1,2),ts[5]:0}, {**noniso,ts[0]:x,ts[1]:0,ts[2]:0,ts[3]:0,ts[5]:-s.Rational(1,2)}, {**iso,ts[0]:x,ts[1]:0,ts[2]:0,ts[3]:0,ts[5]:0}]:
  BB=B0.subs(sub);assert all(s.expand(BB.extract(range(4),I).det())==0 for I in combinations(range(10),4))
 # Univariate gcds cover every remaining rank specialization.
 rank_records=[]
 for name,sub,expected in [('D',Dsub,e*(2*e+1)),('J',Jsub,e*e)]:
  BB=B0.subs(sub);pp=[s.factor(pf(BB.extract(I,I))) for I in combinations(range(10),6)];g=s.factor(s.gcd_list([p for p in pp if p]));assert g!=0 and not g.free_symbols
  mm=[s.factor(BB.extract(range(4),I).det()) for I in combinations(range(10),4)];g4=s.factor(s.gcd_list([p for p in mm if p]));ratio=s.cancel(g4/expected);assert ratio!=0 and not ratio.free_symbols
  rank_records.append({'family':name,'all_pf6_gcd':str(g),'all_symmetric_rank4_minor_gcd':str(g4)})
 # Exhaustive excluded normalized representatives: two SS-rank4 roots, two D endpoints, and isotropic boundary.
 exclusions=[]
 for kind in ['noniso_rank4','D_endpoint']:
  for root in [(-1+s.I)/4,(-1-s.I)/4]:
   sub={ts[0]:0,ts[1]:0,ts[2]:1 if kind=='noniso_rank4' else 0,ts[3]:root,ts[4]:0,ts[5]:-s.Rational(1,2)-root,ts[6]:0};exclusions.append((kind,sub,21))
 exclusions.append(('iso_boundary',{ts[0]:0,ts[1]:0,ts[2]:1,ts[3]:0,ts[4]:-s.Rational(1,4),ts[5]:0,ts[6]:0},22))
 er=[]
 for name,sub,dim in exclusions:
  FF=(Z*B0.subs(sub)*Z.T).applyfunc(s.expand);R=s.Matrix.hstack(*FF.columnspace());assert R.cols==6
  rel=[[(i,j,s.QQ_I.from_sympy(R[4*i+j,k])) for i,j in product(range(4),repeat=2) if R[4*i+j,k]] for k in range(6)];dims,cert=exact_hilbert_from_coefficients(rel,s.QQ_I,3);assert dims[-1]==dim;er.append({'case':name,'substitution':str(sub),'hilbert':dims,'quotient_certificate':cert})
 # Explicit surviving algebras; each relation is a polynomial in noncommuting words encoded as matrices.
 def relation(items):
  v=s.zeros(16,1)
  for i,j,coef in items:v[4*i+j]+=coef
  return v
 q=s.symbols('q',nonzero=True);p=s.I/q
 RD=s.Matrix.hstack(relation([(0,1,1),(1,0,-s.I)]),relation([(0,2,1),(2,0,-q)]),relation([(0,3,1),(3,0,1/q)]),relation([(1,2,1),(2,1,-1)]),relation([(1,3,1),(3,1,-1)]),relation([(3,2,1),(2,3,-p),(1,1,1-p)]))
 RJ=s.Matrix.hstack(relation([(1,2,1),(2,1,-1)]),relation([(2,3,1),(3,2,-1)]),relation([(3,1,1),(1,3,-1),(1,1,-s.I/2),(2,3,-s.I/2)]),relation([(0,1,1),(1,0,-s.I),(2,0,-s.Rational(1,2))]),relation([(0,2,1),(2,0,-s.I)]),relation([(0,3,1),(3,0,-s.I),(1,0,1),(2,0,-s.I/4)]))
 eta=s.I*(q+1)/(2*(1-s.I)*(q-s.I));parameter_identity=s.cancel(s.I*(2*(1-s.I)*eta+1)/(2*(1-s.I)*eta-s.I)-q);assert parameter_identity==0
 assert s.cancel(eta.subs(q,-1/q)+eta+s.Rational(1,2))==0
 assert s.cancel((-1/q)-1/(-1/q)-(q-1/q))==0
 pbws=[];perm=[1,2,3,0];order=[4*i+j for i in perm for j in perm]
 for name,R,BB in [('D',RD,B0.subs(Dsub).subs(e,eta)),('J',RJ,B0.subs(Jsub).subs(e,1))]:
  FF=(Z*BB*Z.T).applyfunc(s.cancel);piv=R.T.rref()[1];projection=R*R[list(piv),:].inv()*FF[list(piv),:];assert (FF-projection).applyfunc(s.cancel)==s.zeros(16)
  assert R[list(piv),:].det()!=0
  check=pbw(R[order,:]);pbws.append({'family':name,'generator_order':['b','c','d','a'],'PBW':check,'relations':[[str(v) for v in row] for row in R.T.tolist()]})
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched',
 'scope':'Complete scalar +/-i c=2 outside smooth-conic projection O0, all regularity boundaries, isomorphisms and graded automorphisms.',
 'pfaffian_charts':records,'symbolic_actions':actions,'all_remaining_rank_specializations':rank_records,'excluded_representatives':er,'survivors':pbws,
 'D_parameter':'q in k* excluding1,-1,i for positive sign; q identified with -1/q only. Negative sign by coefficient conjugation.',
 'D_automorphisms':'diag(A,B,C,B^2/C), plus c<->d exactly at q=-i (positive sign).',
 'J_automorphisms':'a->A*a, b->B*b+T*c, c->B*c, d->B*d-2*T*b-(T^2/B)*c; A,B nonzero.',
 'limitations':['All line-containing c=2 projections, c<=1, other global strata, independent audit and novelty remain unresolved.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,indent=2,ensure_ascii=False)+'\n');print('PASS: exhaustive conic coefficient charts, all exact boundaries, universal PBW survivors, complete isomorphism actions and automorphism groups')
if __name__=='__main__':main()
