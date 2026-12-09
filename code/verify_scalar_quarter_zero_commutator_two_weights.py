"""Full boundary coverage of nonopposite two-weight supports; no rank-only AS inference."""
import json
from itertools import combinations,permutations
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
ROOT=Path(__file__).resolve().parents[1]
base=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());assert base['status']=='PASS'
z=s.symbols('z0:18');h=s.Symbol('h');vs=[z[k]for k in[4,5,8,10,11,14]];ns={str(v):v for v in[*z,h]}|{'i':s.I}
N=s.Matrix([[s.sympify(e)for e in row]for row in base['kernel']]);ij=list(combinations(range(12),2));C=s.zeros(12)
for val,(j,k)in zip(N.T*s.Matrix(z),ij):C[j,k]=val;C[k,j]=-val
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
p=pf(list(range(6)));adj=s.zeros(6)
for j,k in combinations(range(6),2):adj[j,k]=(-1)**(j+k)*pf([l for l in range(6)if l not in[j,k]]);adj[k,j]=-adj[j,k]
B=C[:6,6:];E=(p*C[6:,6:]+B.T*adj*B).applyfunc(s.expand)
proof=json.loads((ROOT/'research_inputs/scalar_quarter_zero_commutator_two_weights_witness.json').read_text());PR,*_=ring(vs+[h],s.QQ_I)
pol=lambda v:PR.from_expr(s.sympify(v.replace('^','**'),locals=ns))
for rec in proof['records']:
 jj,sign=rec['case'],rec['sign'];sub={zz:0 for zz in z};sub[z[0]]=sub[z[jj]]=1;sub.update({zz:zz for zz in vs});su={z[11]:-2*sign*s.I*z[14]}if sign else{};pv=p.subs(sub).subs(su);q=[]
 # Witnesses use only the independent upper-triangle Schur entries.
 for j,k in combinations(range(6),2):
  e=s.Poly(s.expand(4*E[j,k].subs(sub).subs(su)),*vs)
  if e.is_zero:continue
  mon=s.prod(zz**min(ex[vs.index(zz)]for ex,co in e.terms())for zz in[z[4],z[8],z[11]])
  q.append(s.cancel(e.as_expr()/mon))
 q.append(h*pv-1);assert list(map(lambda e:pol(str(e)),q))==list(map(pol,rec['generators']))
 if jj==12:expected_targets=[s.Integer(1)]
 elif not sign:expected_targets=[z[11]**2+4*z[14]**2]
 elif jj==2:
  ii=sign*s.I;expected_targets=[z[4]-((1-ii)*z[8]+(2*ii-2)*z[10]-4*z[14])/2,z[5]-((ii-1)*z[8]+(2*ii-2)*z[10]-4*ii*z[14])/4]
 else:
  ii=sign*s.I;expected_targets=[z[8]+2*ii*z[10],z[5]-ii*z[10]+ii*z[14],z[4]+2*z[10]+2*z[14]]
 assert list(map(pol,rec['targets']))==[pol(str(e))for e in expected_targets]
 qq=list(map(pol,rec['generators']));LL=[[pol(v)for v in row]for row in rec['lift']]
 for j,target in enumerate(rec['targets']):assert sum(qq[k]*LL[k][j]for k in range(len(qq)))==pol(target)
 assert s.expand(p.subs(sub)-z[4]*z[8]*z[11])==0
 if not sign:continue
 ii=sign*s.I
 if jj==2:
  sub.update({z[11]:-2*ii*z[14],z[4]:((1-ii)*z[8]+(2*ii-2)*z[10]-4*z[14])/2,z[5]:((ii-1)*z[8]+(2*ii-2)*z[10]-4*ii*z[14])/4})
 else:sub.update({z[11]:-2*ii*z[14],z[8]:-2*ii*z[10],z[5]:ii*z[10]-ii*z[14],z[4]:-2*z[10]-2*z[14]})
 cc=C.subs(sub,simultaneous=True);Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.cancel)
 edge_coeff=[(0,-s.Rational(sign,2)),(1,s.Rational(sign,2)),(2,s.Rational(sign,2))]if jj==1 else[(0,-s.Rational(sign,2)),(1,s.Rational(sign,2)),(3,-s.Rational(sign,2))]if jj==2 else[(0,-s.Rational(sign,2)),(2,s.Rational(sign,2)),(3,-s.Rational(sign,2))]
 for col,coeff in edge_coeff:
  assert all(s.cancel(Th[row,col]-(coeff if row==col else 0))==0 for row in range(6))
 if jj==1:
  delta,eps=Th[0,3],Th[0,4];assert delta!=0 and eps!=0
  for col in[3,4]:assert all(s.cancel(Th[row,col]-(-s.Rational(sign,2)if row==col else 0))==0 for row in range(1,6))
# All 66 pairs are covered by exactly five S4 support orbits.
weights=[tuple(w)for w in base['weights']];rep=sorted(set(weights)-{(1,1,1,1)});allpairs={tuple(sorted(pp))for pp in combinations(rep,2)};seen=set();orbit_sizes=[]
for j in[1,2,3,12,17]:
 pair=[weights[0],weights[j]];orbit={tuple(sorted(tuple(w[perm[k]]for k in range(4))for w in pair))for perm in permutations(range(4))};assert not seen&orbit;seen|=orbit;orbit_sizes.append(len(orbit))
assert seen==allpairs and len(seen)==66
assert json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_opposite_pair_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c0,four independent base points,tops with at most two repeated-letter multidegrees.',
 'support_pairs':66,'orbit_sizes':orbit_sizes,'exact_boundary_witnesses':len(proof['records']),
 'nonopposite_cases':{'1':'Two conjugate branches; actual triangle through ell=eps*c-delta*d.','2':'Two conjugate branches; actual coordinate triangle.','3':'Two conjugate branches; actual four-letter pure relation path.','12':'Unit ideal after inverse Pfaffian.'},
 'classification':'Only the scalar quantum subclass and the full opposite-pair Ore family B_m.','limitations':['Three or more repeated weights,other c0 base geometries,independent audit and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_two_weights_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all66 two-weight supports,five orbits,ten exact all-boundary witnesses;at-most-two classification assembled')
