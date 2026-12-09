"""All495 four-weight supports: global inverse-parameter witnesses and dense-open growth obstruction."""
import json,sys
from itertools import combinations,permutations
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from verify_cy_three_commutators_reduction import Y,tensor_quad
from verify_scalar_large_commutators import K
ROOT=Path(__file__).resolve().parents[1];base=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());assert base['status']=='PASS'
z=s.symbols('z0:18');h,l,g=s.symbols('h l g');vs=[z[j]for j in[4,5,8,10,11,14]];ns={str(v):v for v in[*z,h,l,g]}|{'i':s.I}
N=s.Matrix([[s.sympify(v)for v in row]for row in base['kernel']]);C=s.zeros(12)
for val,(j,k)in zip(N.T*s.Matrix(z),combinations(range(12),2)):C[j,k]=val;C[k,j]=-val
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
p=pf(list(range(6)));adj=s.zeros(6)
for j,k in combinations(range(6),2):adj[j,k]=(-1)**(j+k)*pf([a for a in range(6)if a not in[j,k]]);adj[k,j]=-adj[j,k]
B=C[:6,6:];E=(p*C[6:,6:]+B.T*adj*B).applyfunc(s.expand)
proof=json.loads((ROOT/'research_inputs/scalar_quarter_zero_commutator_four_weights_witness.json').read_text());PR,*_=ring(vs+[h,l,g],s.QQ_I);pol=lambda v:PR.from_expr(s.sympify(v.replace('^','**'),locals=ns))
for rec in proof['records']:
 case,sign=rec['case'],rec['sign'];rep=rec['representative'];sub={zz:0 for zz in z};sub.update({z[j]:1 for j in rep})
 if rec['rank']==3:sub[z[rep[-1]]]=l
 sub.update({zz:zz for zz in vs});pv=s.expand(p.subs(sub));PP=s.Poly(pv,*vs);units=[zz for zz in vs if pv!=0 and min(ex[vs.index(zz)]for ex,co in PP.terms())>0];q=[]
 for j,k in combinations(range(6),2):
  ee=s.Poly(s.expand(4*E[j,k].subs(sub)),*vs)
  if ee.is_zero:continue
  mon=s.prod(zz**min(ex[vs.index(zz)]for ex,co in ee.terms())for zz in units);q.append(s.cancel(ee.as_expr()/mon))
 q.append(h*pv-1)
 if rec['rank']==3:q.append(g*l-1)
 if sign:q=[s.expand(e.subs(z[11],-2*sign*s.I*z[14]))for e in q]
 assert[pol(str(e))for e in q]==list(map(pol,rec['generators']))
 if case==0 and not sign:targets=[z[11]**2+4*z[14]**2]
 elif case==0:
  ii=sign*s.I;targets=[z[8]+2*ii*z[10],z[5]-ii*z[10]+ii*z[14],z[4]+2*z[10]+2*z[14]]
 elif case==25:targets=[z[14],z[8],z[4],4*z[5]-z[11],4*z[10]-z[11],z[11]**2-8*(l+1)]
 else:targets=[s.Integer(1)]
 assert[pol(str(e))for e in targets]==list(map(pol,rec['targets']))
 qq=list(map(pol,rec['generators']));LL=[[pol(v)for v in row]for row in rec['lift']]
 for j,target in enumerate(targets):assert sum(qq[k]*LL[k][j]for k in range(len(qq)))==pol(str(target))
print('ALL_GLOBAL_PARAMETER_IDEAL_IDENTITIES_PASS',flush=True)
# Bad case0: four top contractions plus two pure cubic relation paths.
# Their exact minor is nonzero in the function field. Rank(M)<=42 therefore
# holds on the entire irreducible p-open parameter space by vanishing minors.
t,w=s.symbols('t w');pairs=list(combinations(range(4),2));Z=s.Matrix.hstack(*[tensor_quad(Y[a]*Y[b])for a,b in pairs],*[s.I*v for v in K]);eye=s.eye(4)
for sign in[1,-1]:
 ii=sign*s.I;sub={zz:0 for zz in z};sub.update({z[0]:1,z[1]:1,z[2]:1,z[3]:l,z[10]:t,z[14]:w,z[11]:-2*ii*w,z[8]:-2*ii*t,z[5]:ii*(t-w),z[4]:-2*(t+w)});cc=C.subs(sub);assert s.expand(p.subs(sub)-8*t*w*(t+w))==0;Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.cancel)
 for col,co in[(0,-s.Rational(sign,2)),(1,s.Rational(sign,2)),(2,s.Rational(sign,2)),(3,-s.Rational(sign,2)),(4,-s.Rational(sign,2))]:
  for row in range(6):
   if row==0 and col!=0:continue
   assert s.cancel(Th[row,col]-(co if row==col else 0))==0
 delta,eps=Th[0,1],Th[0,2];F=Z*cc*Z.T;wv=s.Matrix(256,1,list(F));Q=s.Matrix.hstack(*[wv[64*j:64*(j+1),0]for j in range(4)])
 if sign==1:pp=[s.kronecker_product(eye[:,1],eye[:,0],eye[:,2]+delta*eye[:,1]),s.kronecker_product(eye[:,1],eye[:,0],eye[:,3]+eps*eye[:,1])]
 else:pp=[s.kronecker_product(eye[:,2]-delta*eye[:,1],eye[:,0],eye[:,1]),s.kronecker_product(eye[:,3]-eps*eye[:,1],eye[:,0],eye[:,1])]
 T=Q.row_join(s.Matrix.hstack(*pp));cert=json.loads((ROOT/f'research_inputs/scalar_quarter_zero_commutator_four_weights_minor_{sign}.json').read_text());assert cert['columns']==list(range(6));value=s.factor(T[cert['rows'],cert['columns']].det());assert s.cancel(value-s.sympify(cert['determinant'],locals={'l':l,'t':t,'w':w}))==0
 expected=-s.I*(l*w+t)/(4*(t if sign==1 else w));assert s.cancel(value-expected)==0
 print('DENSE_OPEN_SIX_CUBIC_VECTORS_PASS',sign,flush=True)
# All 495 supports,including the seven parameter supports,are covered.
weights=[tuple(w)for w in base['weights']];ri=[j for j,w in enumerate(weights)if w!=(1,1,1,1)];allsets={tuple(sorted(weights[j]for j in ss))for ss in combinations(ri,4)};seen=set();ranks=[];sizes=[]
for rec in proof['records']:
 if rec['sign']:continue
 rep=rec['representative'];assert s.Matrix([weights[j]for j in rep]).rank()==rec['rank'];assert s.Matrix([weights[j]for j in rep[:3]]).rank()==3
 orbit={tuple(sorted(tuple(weights[j][perm[k]]for k in range(4))for j in rep))for perm in permutations(range(4))};assert not seen&orbit;seen|=orbit;ranks.append(rec['rank']);sizes.append(len(orbit))
assert len(seen)==495 and seen==allsets and ranks.count(4)==20 and ranks.count(3)==7
for slug in['three_weights','matching_family']:assert json.loads((ROOT/f'certificates/scalar_quarter_zero_commutator_{slug}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c0,four independent base points,at most four repeated-letter multidegrees.',
 'four_supports':495,'orbits':27,'rank4_constant_orbits':20,'rank3_parameter_orbits':7,'global_ideal_witnesses':len(proof['records']),
 'all_parameter_method':'For every rank3 support, polynomial ring includes g*l-1 and h*p-1;no exceptional nonzero l values are omitted.',
 'case0_growth':'Six independent cubic intersection vectors over Q(i)(t,w,l),via two exact nonzero minors. All43-minors of the cubic relation matrix vanish generically,therefore identically on the irreducible p-open parameter space;dim A3>=22 on every boundary.',
 'matching_case':'Only z4=z8=z14=0,z5=z10=u/4,u^2=8(l+1),p=u(l-1)!=0 remain;exactly the H_alpha family with alpha^2!=i.',
 'classification':'Scalar quantum family;B_m;H_alpha (D is its x=0 specialization).',
 'limitations':['The boundary rank-extension step is a structural determinantal argument written in the manuscript;the exact minors and membership identities above supply its hypotheses.','Five or more repeated weights,other c0 base geometries,independent audit and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_four_weights_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all495 four-weight supports,29 global parameter witnesses,all-boundary growth obstruction;at-most-four classification')
