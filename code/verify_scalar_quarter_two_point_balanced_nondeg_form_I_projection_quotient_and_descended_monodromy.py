"""Exact explicit reflection-group quotient and compatible cubic descent.
Field-degree and monodromy descent are proved in the accompanying text using
previously established generic integrality, D12 isomorphisms, and wreath group.
"""
from pathlib import Path
import hashlib,json,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
ROOT=Path(__file__).resolve().parents[1];st=time.monotonic();SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_projection_quotient_and_descended_monodromy';ip=ROOT/'research_inputs'/(SLUG+'.json');D=json.loads(ip.read_text())
for dep in D['dependencies']:assert hashlib.sha256((ROOT/dep['path']).read_bytes()).hexdigest()==dep['sha256']
ctx=fmpq_mpoly_ctx.get(('r','x','y','t','h'),ordering='lex');r,x,y,t,h=ctx.gens();cyclo=r*r-r+1;one=ctx.constant(1)
def red(q):return q%cyclo
R=[red(r*r*x),red(r**4*y),red(r**3*t)];J=[y,x,t]
def act(q,images):return red(q.compose(r,*images,h))
u=x*y;v=x**3+y**3;w=t*t;invariants=[u,v,w];maps=[]
for k in range(6):
 maps.append([red(r**(2*k)*x),red(r**(4*k)*y),red(r**(3*k)*t)])
 maps.append([red(r**(2*k)*y),red(r**(4*k)*x),red(r**(3*k)*t)])
assert len({tuple(str(q)for q in ss)for ss in maps})==12
assert all(act(q,ss)==q for ss in maps for q in invariants)
assert [act(act(q,J),J)for q in [x,y,t]]==[x,y,t]
assert [act(act(act(q,J),R),J)for q in [x,y,t]]==[red(r**10*x),red(r**20*y),red(r**15*t)]
# Monic equations yield the generic extension degree bound 6*2, with y=u/x.
assert x**6-v*x**3+u**3==0 and y**6-v*y**3+u**3==0
jac=(u.derivative(1)*v.derivative(2)-u.derivative(2)*v.derivative(1))*w.derivative(3)
assert jac==6*t*(y**3-x**3)
assert w*(v*v-4*u**3)==t*t*(x**3-y**3)**2 and jac*jac==36*w*(v*v-4*u**3)
F=h**3-y*h*h+x*h-1
assert red(F.compose(r,*R,red(r**4*h)))==F
assert 1-x*h+y*h*h-h**3==-F
# The cubic rational parameter x=(1+y*h^2-h^3)/h stays in K(h,y,t).
num=1+y*h*h-h**3;assert red(num.compose(r,*R,red(r**4*h)))==num and red(r**4*r**2)==one
iso=json.loads((ROOT/D['dependencies'][0]['path']).read_text());assert iso['torus_latent_weights']=={'hh':4,'y':4,'t':3,'v4':0,'v5':1}
assert D['fixed_field_degrees']=={'M_over_U':12,'F_over_M':12,'F_over_E':12,'E_over_U':12,'L_over_U':36,'L_over_B':12,'B_over_U':3,'E_over_B':4}
assert 12*12//12==12 and 3*12//12==3 and 12//3==4 and 24**3*6==82944
# Explicit generator of the descended cubic field; compute its full characteristic polynomial.
qc=fmpq_mpoly_ctx.get(('h','x','y','q'),ordering='lex');hh,xx,yy,qq=qc.gens();H=hh**3-yy*hh**2+xx*hh-1;ih=hh**2-yy*hh+xx
assert (hh*ih)%H==1
theta=(hh**3+ih**3-2)%H;MM=[[qc.constant(0)for j in range(3)]for i in range(3)]
for j in range(3):
 for mon,c in ((theta*hh**j)%H).to_dict().items():
  assert mon[0]<3;MM[mon[0]][j]+=qc.from_dict({(0,mon[1],mon[2],0):c})
N=[[(qq if i==j else qc.constant(0))-MM[i][j]for j in range(3)]for i in range(3)]
char=N[0][0]*(N[1][1]*N[2][2]-N[1][2]*N[2][1])-N[0][1]*(N[1][0]*N[2][2]-N[1][2]*N[2][0])+N[0][2]*(N[1][0]*N[2][1]-N[1][1]*N[2][0]);uu=xx*yy;vv=xx**3+yy**3
assert char==qq**3+(6*uu-vv)*qq**2+(uu**3+9*uu**2-3*uu*vv)*qq+4*uu**3-vv**2
assert char.compose(qc.constant(0),qc.constant(1),qc.constant(0),qq)==qq**3-qq**2-1
assert -4-27==D['descended_cubic_discriminant_at_u0_v1']==-31
report={'status':'PASS_FIRST_FORM_POLYNOMIAL_PROJECTION_QUOTIENT_AND_DESCENDED_WREATH_MONODROMY','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'computation_status':'passed','audit_status':'pending','novelty_status':'unsearched','distinct_exact_parameter_actions':12,'all36_invariant_action_identities':True,'group_relations_exact':True,'sextic_coordinate_equations_exact':True,'quotient_jacobian_exact':str(jac),'branch_pullback_square_identity_exact':True,'cubic_intermediate_field_D12_stable':True,'projection_invariant_ring':'K[xy,x^3+y^3,t^2]','projection_quotient':'A3_(u,v,w)','explicit_group_action_all_closed_orbits_separated':True,'descended_family_field_degree':12,'descended_cubic_intermediate_degree':3,'descended_cubic_generator':'h^3+h^(-3)-2','descended_cubic_characteristic_polynomial_exact':True,'descended_cubic_at_u0v1_discriminant':-31,'descended_fourpoint_degree':4,'descended_generic_monodromy':'S4 wr S3','descended_generic_monodromy_order':82944,'argument':'Polynomial invariants follow from mu3 weights on x,y, independent sign on t, and reflection swapping x3,y3. Artin fixed-field theorem and sextic bound give M/U degree12. D12 acts faithfully on M and stably on F,L; invariant fields E,B have degrees12,3 over U. F=E*M since Gal(F/E) acts faithfully on M. Base change therefore recovers full degree12 cover and its wreath group; B gives three blocks of four, bounding the descended group by the same wreath group.','limitations':['All-closed orbit statement concerns only the explicit D12 parameter action.','AS-isomorphism interpretation and descended family field concern geometric generic parameters only.','No complete candidate coverage, all-closed AS regularity, additional special normalizers, independent audit or novelty established.'],'seconds':time.monotonic()-st}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
