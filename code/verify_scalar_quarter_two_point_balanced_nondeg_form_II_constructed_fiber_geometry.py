"""Exact coordinate changes and all-parameter fiber strata for a proved AS4 family."""
from pathlib import Path
import hashlib,json,time
import sympy as s
ROOT=Path(__file__).resolve().parents[1]
SLUG='scalar_quarter_two_point_balanced_nondeg_form_II_constructed_fiber_geometry'
start=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');literal=json.loads(ip.read_text())
for dep in literal['dependencies']:
 p=ROOT/dep['path'];assert hashlib.sha256(p.read_bytes()).hexdigest()==dep['sha256'];assert json.loads(p.read_text())['status']==dep['status']
a,b,xi,eta,t=s.symbols('alpha beta xi eta t');local=dict(zip(['alpha','beta','xi','eta','t'],[a,b,xi,eta,t]))
f={local[k]:s.sympify(v,locals=local)for k,v in literal['coordinate_map'].items()};inv={local[k]:s.sympify(v,locals=local)for k,v in literal['inverse_map'].items()}
Q=t*t+xi*t+eta;rho=xi+2*t;A=2*xi+3*t-1;B=t+1;D=xi*xi-4*eta;L=eta-xi+1;C=9*eta-2*xi*xi-xi+1
assert s.expand(Q.subs(f,simultaneous=True))==0
for v in [a,b]:assert s.cancel(inv[v].subs(f,simultaneous=True)-v)==0
for v in [xi,t]:assert s.cancel(f[v].subs(inv,simultaneous=True)-v)==0
assert s.cancel(f[eta].subs(inv,simultaneous=True)+t*(xi+t))==0
K1=b*(a+3)*(a*a-1)-8;K2=b*(a+1)*(a-1)**2-8
assert s.cancel(K1.subs(inv,simultaneous=True)-8*A)==0
assert s.cancel(K2.subs(inv,simultaneous=True)+8*B)==0
assert s.cancel((b*(a*a-1)*K1*K2).subs(inv,simultaneous=True)+256*rho*A*B)==0
assert s.factor(s.discriminant(Q,t))==D
resultants={'rho':s.factor(s.resultant(Q,rho,t)),'tplus1':s.factor(s.resultant(Q,B,t)),'other_forbidden':s.factor(s.resultant(Q,A,t))}
assert resultants=={'rho':-D,'tplus1':L,'other_forbidden':C}
assert s.expand(Q-rho*rho/4+D/4)==0
assert s.expand(D.subs(eta,xi-1)-(xi-2)**2)==0
assert s.expand(C.subs(eta,xi-1)+2*(xi-2)**2)==0
assert s.expand(D.subs(eta,(2*xi*xi+xi-1)/9)-(xi-2)**2/9)==0
assert s.expand(Q.subs(eta,xi-1)-(t+1)*(t+xi-1))==0
assert s.expand(9*Q.subs(eta,(2*xi*xi+xi-1)/9)-(3*t+2*xi-1)*(3*t+xi+1))==0
assert s.expand(s.diff(-t*(t+xi),t)+rho)==0
# The cover with D inverted is finite etale of degree two; its AS open deletes
# t=-1 and 3t+2xi-1=0. Each deleted point lies over L or C respectively.
# Their only mutual/base-discriminant intersection is (2,1), already D=0.
point={xi:2,eta:1};grad=[tuple(s.diff(p,v).subs(point)for v in [xi,eta])for p in [D,L,C]]
assert grad==[(4,-4),(-1,1),(-9,9)]
assert s.expand(Q.subs(eta,xi*xi/4)-(t+xi/2)**2)==0
assert s.factor(L.subs(xi,0))==eta+1 and s.factor(C.subs(xi,0))==9*eta+1
report={'status':'PASS_CONSTRUCTED_B_FAMILY_ALL_BASE_FIBER_GEOMETRY','scope':literal['scope'],'input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'inverse_coordinate_maps_verified':True,'candidate_open_equivalence':'canonical delta = -256*(xi+2t)*(2xi+3t-1)*(t+1); t*(t+xi) units from eta !=0','resultants':{k:str(v)for k,v in resultants.items()},'B_family_fiber_counts':{'D=0':0,'D!=0 and L*C=0':1,'D*L*C!=0':2},'base_image':'eta*D != 0','map':'quasi-finite etale; generically degree two; degree one on (L union C) minus D','boundary_intersection':[2,1],'common_tangent_gradients':[[str(c)for c in row]for row in grad],'xi_zero_crosscheck':'Existing complete y-line theorem: total 3 if eta not in {-1,-1/9}; total 2 at eta=-1 or -1/9. This is an already established theorem, not new general nonzero-chart coverage.','full_isomorphisms':'B(xi,t) ~ B(xi_prime,t_prime) iff xi=xi_prime,t=t_prime, inherited from the exact canonical(alpha,beta) classification through the inverse maps','Aut_gr':'Gm','proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Counts concern the proved B family only at general xi. No upper bound for all original candidates is asserted.','Full original nonzero-chart coverage and global AS4 classification remain open.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['elapsed_seconds'])
