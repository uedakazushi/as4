"""All220 three-weight supports: exact characteristic-zero witnesses and uniform growth obstruction."""
import json
from itertools import combinations,permutations,product
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
ROOT=Path(__file__).resolve().parents[1];base=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());assert base['status']=='PASS'
z=s.symbols('z0:18');h=s.Symbol('h');vs=[z[j]for j in[4,5,8,10,11,14]];ns={str(v):v for v in[*z,h]}|{'i':s.I}
N=s.Matrix([[s.sympify(e)for e in row]for row in base['kernel']]);C=s.zeros(12)
for val,(j,k)in zip(N.T*s.Matrix(z),combinations(range(12),2)):C[j,k]=val;C[k,j]=-val
def pf(ix):
 if not ix:return s.Integer(1)
 return s.expand(sum((-1)**(j+1)*C[ix[0],ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))))
p=pf(list(range(6)));adj=s.zeros(6)
for j,k in combinations(range(6),2):adj[j,k]=(-1)**(j+k)*pf([l for l in range(6)if l not in[j,k]]);adj[k,j]=-adj[j,k]
B=C[:6,6:];E=(p*C[6:,6:]+B.T*adj*B).applyfunc(s.expand)
proof=json.loads((ROOT/'research_inputs/scalar_quarter_zero_commutator_three_weights_witness.json').read_text());PR,*_=ring(vs+[h],s.QQ_I);pol=lambda v:PR.from_expr(s.sympify(v.replace('^','**'),locals=ns))
for rec in proof['records']:
 case,sign=rec['case'],rec['sign'];sub={zz:0 for zz in z};sub.update({z[j]:1 for j in rec['representative']});sub.update({zz:zz for zz in vs});su={z[11]:-2*sign*s.I*z[14]}if sign else{};pv=s.expand(p.subs(sub).subs(su));PP=s.Poly(pv,*vs);units=[zz for zz in vs if pv!=0 and min(ex[vs.index(zz)]for ex,co in PP.terms())>0];q=[]
 for j,k in combinations(range(6),2):
  e=s.Poly(s.expand(4*E[j,k].subs(sub).subs(su)),*vs)
  if e.is_zero:continue
  mon=s.prod(zz**min(ex[vs.index(zz)]for ex,co in e.terms())for zz in units);q.append(s.cancel(e.as_expr()/mon))
 q.append(h*pv-1);assert [pol(str(e))for e in q]==list(map(pol,rec['generators']))
 if case not in[0,6,10]:targets=[s.Integer(1)]
 elif case==10:targets=[z[14],z[8],z[4],4*z[5]-z[11],4*z[10]-z[11],z[11]**2-8]
 elif not sign:targets=[z[11]**2+4*z[14]**2]
 elif case==0:
  ii=sign*s.I;targets=[z[8]+2*ii*z[10],z[5]-ii*z[10]+ii*z[14],z[4]+2*z[10]+2*z[14]]
 else:
  ii=sign*s.I;targets=[z[4]-((1-ii)*z[8]+(2*ii-2)*z[10]-4*z[14])/2,z[5]-((ii-1)*z[8]+(2*ii-2)*z[10]-4*ii*z[14])/4]
 assert [pol(str(e))for e in targets]==list(map(pol,rec['targets']))
 qq=list(map(pol,rec['generators']));LL=[[pol(v)for v in row]for row in rec['lift']]
 for j,target in enumerate(targets):assert sum(qq[k]*LL[k][j]for k in range(len(qq)))==pol(str(target))
print('ALL_IDEAL_IDENTITIES_PASS',flush=True)
pairs=list(combinations(range(4),2));t,w=s.symbols('t w')
def relation_matrix(theta):
 R=s.zeros(16,6)
 for j,(a,b)in enumerate(pairs):
  R[4*a+b,j]+=s.Rational(1,2);R[4*b+a,j]+=s.Rational(1,2)
  for k,(c,d)in enumerate(pairs):R[4*c+d,j]+=theta[k,j];R[4*d+c,j]-=theta[k,j]
 return R
for sign in[1,-1]:
 ii=sign*s.I;sub={zz:0 for zz in z};sub.update({z[0]:1,z[1]:1,z[2]:1,z[10]:t,z[14]:w,z[11]:-2*ii*w,z[8]:-2*ii*t,z[5]:ii*(t-w),z[4]:-2*(t+w)});cc=C.subs(sub);assert s.expand(p.subs(sub)-8*t*w*(t+w))==0;Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.cancel);R=relation_matrix(Th)
 M=s.Matrix.hstack(*[s.kronecker_product(R,s.eye(4)[:,j])for j in range(4)],*[s.kronecker_product(s.eye(4)[:,j],R)for j in range(4)])
 witness=json.loads((ROOT/f'research_inputs/scalar_quarter_zero_commutator_three_weights_syzygies_{sign}.json').read_text());NN=s.Matrix([[s.sympify(e,locals={'t':t,'w':w})for e in row]for row in witness['N']]);assert NN.shape==(6,48)and NN[:,witness['free']]==s.eye(6)
 dom=s.QQ_I.poly_ring(t,w);MM=DomainMatrix.from_Matrix((t*w*(t+w)*M).applyfunc(s.cancel)).convert_to(dom);NNP=DomainMatrix.from_Matrix((w*NN).applyfunc(s.cancel)).convert_to(dom)
 assert(MM*NNP.transpose()).is_zero_matrix
 print('UNIFORM_CUBIC_GROWTH_PASS',sign,flush=True)
 # The second nonempty boundary orbit contains the actual abc triangle.
 sub.update({z[1]:0,z[7]:1,z[8]:z[8],z[10]:z[10],z[14]:w,z[11]:-2*ii*w,z[4]:((1-ii)*z[8]+(2*ii-2)*z[10]-4*w)/2,z[5]:((ii-1)*z[8]+(2*ii-2)*z[10]-4*ii*w)/4});cc=C.subs(sub,simultaneous=True);Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.cancel)
 for col,coeff in[(0,-s.Rational(sign,2)),(1,s.Rational(sign,2)),(3,-s.Rational(sign,2))]:assert all(s.cancel(Th[row,col]-(coeff if row==col else 0))==0 for row in range(6))
# The remaining isolated normalized tops are both the exceptional Ore class.
zeta=(1+s.I)/s.sqrt(2);R=s.zeros(16,6)
terms=[[(1,2,1),(2,1,1)],[(0,1,1),(2,0,-zeta)],[(0,2,1),(1,0,-zeta)],[(3,1,1),(2,3,zeta),(0,2,-1)],[(3,2,1),(1,3,zeta),(0,1,1)],[(3,0,1),(0,3,1)]]
for j,rr in enumerate(terms):
 for a,b,co in rr:R[4*a+b,j]=co
maps=[]
for sign in[1,-1]:
 sub={zz:0 for zz in z};u=sign*2*s.sqrt(2);sub.update({z[0]:1,z[3]:1,z[9]:1,z[11]:u,z[5]:u/4,z[10]:u/4});cc=C.subs(sub);Th=(s.I*cc[6:,:6]*cc[:6,:6].inv()).applyfunc(s.simplify);found=False
 for aa,bb in product([s.I,-s.I],[1,-1]):
  RR=s.kronecker_product(s.diag(aa,bb,1,1),s.diag(aa,bb,1,1))*R;SP=s.Matrix([[RR[4*a+b,j]+RR[4*b+a,j]for j in range(6)]for a,b in pairs]);KP=s.Matrix([[(RR[4*a+b,j]-RR[4*b+a,j])/2 for j in range(6)]for a,b in pairs])
  if(KP-Th*SP).applyfunc(s.simplify)==s.zeros(6):maps.append([sign,str(aa),bb]);found=True;break
 assert found
# Orbit cover, and torus normalization justified by three independent weights.
weights=[tuple(w)for w in base['weights']];ri=[j for j,w in enumerate(weights)if w!=(1,1,1,1)];alltriples={tuple(sorted(weights[j]for j in triple))for triple in combinations(ri,3)};seen=set();orbit_sizes=[]
for rec in proof['records']:
 if rec['sign']:continue
 rep=rec['representative'];assert s.Matrix([weights[j]for j in rep]).rank()==3;orbit={tuple(sorted(tuple(weights[j][perm[k]]for k in range(4))for j in rep))for perm in permutations(range(4))};assert not seen&orbit;seen|=orbit;orbit_sizes.append(len(orbit))
assert len(seen)==220 and seen==alltriples
for slug in['two_weights','exceptional_ore']:assert json.loads((ROOT/f'certificates/scalar_quarter_zero_commutator_{slug}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c0,four independent base points,at most three repeated-letter multidegrees.',
 'three_weight_supports':220,'support_orbits':13,'orbit_sizes':orbit_sizes,'ideal_witnesses':len(proof['records']),
 'case0':'Six independent cubic relation dependencies for every parameter with p!=0;dim A3>=22 excludes the full locus.',
 'case6':'Actual coordinate triangle on both conjugate branches.','case10':'Two normalized tops,both explicitly isomorphic to D.','exceptional_top_maps':maps,
 'classification':'Scalar quantum algebras;B_m;one exceptional derivation Ore class D.',
 'limitations':['Four or more repeated weights,other c0 base geometries,independent audit and global classification remain open.']}
(ROOT/'certificates/scalar_quarter_zero_commutator_three_weights_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all220 three-weight supports,17 all-boundary witnesses,uniform cubic obstruction and exceptional Ore class')
