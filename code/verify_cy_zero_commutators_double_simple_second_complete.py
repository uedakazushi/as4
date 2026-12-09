"""Complete invariant x0=0, x15!=0 stratum for the double-simple CY projection.
Exact arithmetic, all boundary cases. Independent audit pending; novelty unsearched.
"""
from pathlib import Path
import json
import sympy as s
from verify_cy_zero_commutators_double_simple_nonzero_complete import setup,flag_regularity
from verify_cy_zero_commutators_curvilinear_two_two_complete import unit_eliminate
from exact_multivariate_hilbert import hilbert

def main():
 x,g,U,Km,A,AP,B,C,J,D,R=setup();reductions=[]
 def reduce(name,initial,consequences=(),empty=False):
  base,DD,G=unit_eliminate(D,initial,x[15])
  if empty:assert list(G)==[1]
  for f in consequences:assert G.reduce(s.expand(f))[1]==0
  reductions.append({'name':name,'localization':'x15 inverse; lex-independent grevlex Groebner computation over QQ','eliminated':{str(k):str(v) for k,v in base.items()},'residual_matrix':str(DD),'Groebner_basis':list(map(str,G)),'consequences':list(map(str,consequences))})
 # x6 or x10 nonzero: W, T and N give x6=1,x1=0;
 # x10=0 with x3=0 or1, or x10=1. All three are empty.
 for name,extra in [('v0_zero',{x[10]:0,x[3]:0}),('v0_nonzero',{x[10]:0,x[3]:1}),('v1',{x[10]:1})]:
  reduce(name,{x[0]:0,x[6]:1,x[1]:0,**extra},empty=True)
 initial={x[0]:0,x[6]:0,x[10]:0}
 # Three upper-left equations force x4*(x4^2-x3*x5)=0.
 DD=D.subs(initial);G=s.groebner([DD[1,1],DD[1,2],DD[2,2]],x[3],x[4],x[5],x[7],x[11],x[12],domain=s.QQ)
 assert G.reduce(x[4]*(x[4]**2-x[3]*x[5]))[1]==0
 reduce('nonzero_x4',{**initial,x[3]:1,x[7]:0,x[5]:x[4]**2},[x[4]**2])
 reduce('nonzero_diagonal',{**initial,x[3]:1,x[4]:0,x[7]:0},[x[15]**2-s.Rational(1,16),x[5]])
 zero={**initial,x[3]:0,x[4]:0,x[5]:0}
 reduce('zero_upper_block',zero,[x[8],x[14],(16*(x[11]-x[15])**2-1)*(2*x[11]-x[15])])
 l,r,t,p,q,u,v,z,d=s.symbols('l r t p q u v z d');defaults={**dict.fromkeys(x,0),g:0}
 # Complete remaining zero-block equations, before dividing by l.
 general={**defaults,x[15]:t,x[11]:l+t,x[9]:r,x[13]:r+d,g:t*d,x[16]:p,x[17]:q,x[18]:u,x[19]:v,x[20]:z}
 DD=D.subs(general,simultaneous=True).applyfunc(s.expand)
 GG=s.groebner(list(DD),l,r,t,p,q,u,v,z,d,domain=s.QQ)
 assert GG.reduce(l*d-l*l-s.Rational(1,16))[1]==0
 assert GG.reduce((16*l*l-1)*(2*l+t))[1]==0
 reductions.append({'name':'remaining_zero_block','variables':'l=x11-x15,t=x15,r=x9,d=x13-x9,p=x16,q=x17,u=x18,v=x19,z=x20','residual_matrix':str(DD),'nonzero_l':'l*d-l^2=1/16','factor':'(16*l^2-1)*(2*l+t)=0'})
 # All discarded families have excess degree-three dimension. This generic
 # rank upper bound also excludes every specialization in each stated family.
 excluded={}
 def exclude(name,values,K,expected):
  assert D.subs(values,simultaneous=True).applyfunc(s.cancel)==s.zeros(6)
  RR=R.subs(values,simultaneous=True);rels=[[(i//4,i%4,K.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)]
  dims,report=hilbert(rels,K,3);assert dims==[1,4,10,expected]
  excluded[name]={'coefficients':{str(k):str(vv) for k,vv in values.items()},'generic_dimensions':dims,'specializations':'Full word relation matrix has no larger rank after specialization; all specializations excluded.'}
 for eps in [-1,1]:
  values={**defaults,x[3]:1,x[15]:s.Rational(eps,4),x[13]:-s.Rational(eps,4),x[9]:s.Rational(eps,4),g:-s.Rational(1,8),x[16]:p,x[18]:u,x[19]:-eps*p/4,x[20]:-p*p}
  exclude('diagonal_'+str(eps),values,s.QQ.frac_field(p,u),21)
 # l=1/4; l=-1/4 is obtained by W. If t!=-1/2, N kills r.
 values={**defaults,x[15]:t,x[11]:t+s.Rational(1,4),x[13]:s.Rational(1,2),g:t/2,x[18]:u,x[19]:v}
 exclude('quarter_generic',values,s.QQ.frac_field(t,u,v),22)
 # t=-1/2: (r+1/4)p=(r+1/4)q=0. These two closed families cover it.
 values={**defaults,x[15]:-s.Rational(1,2),x[11]:-s.Rational(1,4),x[9]:r,x[13]:r+s.Rational(1,2),g:-s.Rational(1,4),x[18]:u,x[19]:v}
 exclude('quarter_boundary_zero_pq',values,s.QQ.frac_field(r,u,v),22)
 values={**values,x[9]:-s.Rational(1,4),x[13]:s.Rational(1,4),x[16]:p,x[17]:q,x[20]:4*p*q-4*p*v+4*q*u}
 exclude('quarter_boundary_special_r',values,s.QQ.frac_field(p,q,u,v),22)
 # In the other branch t=-2l, l!=0,+/-1/4. The remaining equations force
 # p=q=u=v=0 and z*(16l^2+1)=0. Check the exact residual with these forced zeros.
 values={**defaults,x[15]:-2*l,x[11]:-l,x[9]:r,x[13]:r+l+1/(16*l),g:-2*l*l-s.Rational(1,8),x[20]:z}
 DD=D.subs(values,simultaneous=True).applyfunc(s.factor)
 assert set(DD)-{0}=={-z*(16*l*l+1)/(8*l)}
 normals={'A':{**values,x[20]:0},'B':{kk:s.cancel(s.sympify(vv).subs({l:s.I/4,z:1})) for kk,vv in values.items()}}
 regular={}
 for name,vals in normals.items():
  assert D.subs(vals,simultaneous=True).applyfunc(s.cancel)==s.zeros(6)
  regular[name]=flag_regularity(R.subs(vals,simultaneous=True),s.QQ_I.frac_field(l,r),[l,4*l-1,4*l+1] if name=='A' else [],'acbd')
  for pairing in regular[name]['Frobenius_pairings']:pairing['determinant']=str(s.factor(s.sympify(pairing['determinant'])))
  regular[name]['ring']='QQ(i)[l,r,l^-1,(4l-1)^-1,(4l+1)^-1]' if name=='A' else 'QQ(i)[r]'
 # Exact full marked group action on the surviving normal forms.
 lu=(U.T*U).inv()*U.T;lk=(Km.T*Km).inv()*Km.T
 N=s.eye(4);N[1,0]=p;T=s.diag(1,1,u,v)
 W=s.Matrix([[1,0,0,0],[0,-1,0,0],[0,0,0,1],[0,0,1,0]])
 def mixed_transform(P,scale,vals):
  PP=s.kronecker_product(P,P);S=lu*PP*U;K=lk*PP*Km
  return (S*B.subs(vals,simultaneous=True)*K.T/scale).applyfunc(s.cancel)
 assert (mixed_transform(N,1,values)-B.subs(values,simultaneous=True)).applyfunc(s.cancel)==s.zeros(6)
 assert (mixed_transform(T,u*v,values)-B.subs({**values,x[20]:z*u*v},simultaneous=True)).applyfunc(s.cancel)==s.zeros(6)
 target={kk:s.cancel(s.sympify(vv).subs({l:-l,r:r+l+1/(16*l),z:-z},simultaneous=True)) for kk,vv in values.items()}
 assert (mixed_transform(W,1,values)-B.subs(target,simultaneous=True)).applyfunc(s.cancel)==s.zeros(6)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete invariant x0=0,x15!=0 stratum of finite base partition 2+1+1','normal_forms':{name:{str(k):str(vv) for k,vv in vals.items()} for name,vals in normals.items()},'parameters':{'A':'l !=0,+/-1/4; r arbitrary; (l,r)~(-l,r+l+1/(16l)) only','B':'r arbitrary, no identifications; x20=1,l=i/4','cross_family':'never isomorphic: vanishing of x20 is invariant here'},'automorphisms':{'A':'lambda*N(p)*T(u,v): Gm^3 x Ga','B':'lambda*N(p)*T(u,1/u): Gm^2 x Ga'},'reductions':reductions,'excluded':excluded,'regularity':regular,'limitations':['x0=x15=0 stratum and the other projection types remain incomplete.','Independent audit, novelty search and global classification incomplete.']}
 Path('certificates/cy_zero_commutators_double_simple_second_complete_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: complete invariant x0=0,x15!=0 stratum; two-parameter and exceptional one-parameter regular families; full isomorphisms and automorphisms')
if __name__=='__main__':main()
