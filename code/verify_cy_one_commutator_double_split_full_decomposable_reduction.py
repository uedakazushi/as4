"""Both-external, four-cross decomposable support: uniform volume reduction and candidate charts."""
from pathlib import Path
import json,time
import sympy as s
from verify_cy_one_commutator_double_split_full_zero_external import x,g,ss,tt,hh,kk,Q,R,F,U,Km

def verify_swap():
 chart={x[9]:ss,x[10]:1,x[11]:1,x[12]:hh,x[13]:kk,x[14]:tt}
 P=s.eye(4);P[0,0]=P[1,1]=0;P[0,1]=P[1,0]=1
 N=s.diag(1,hh*kk,-kk,-hh)*P;eta=-hh*hh*kk*kk;assert N.det()==eta
 normal={x[0]:-x[4]/hh**2,x[1]:-x[7]/(hh*kk),x[2]:-x[8]/kk**2,x[3]:-kk*x[3]/hh,
 x[4]:-kk**2*x[0],x[5]:ss-x[5],x[6]:-hh*x[6]/kk,x[7]:-hh*kk*x[1],x[8]:-hh**2*x[2],
 x[9]:ss,x[10]:1,x[11]:1,x[12]:kk,x[13]:hh,x[14]:-tt,g:g}
 Z=s.kronecker_product(N,N)
 assert (Z*F.subs(chart)*Z.T-eta*F.subs(normal,simultaneous=True)).applyfunc(s.cancel)==s.zeros(16)
 return {'matrix':str(N),'top_normalization':str(eta),'parameter_action':{str(a):str(b) for a,b in normal.items()},
 'coverage':'s+t=0 with s*t!=0 is sent to s-t=2*s!=0. The decomposable equation s*t+h-k=0 is preserved up to sign.'}

def verify_reduction():
 pp,mm=s.symbols('pp mm');sv=(pp+mm)/2;tv=(pp-mm)/2;hv=kk-sv*tv;gv=8*kk+2*mm*mm;LL=mm/(kk*pp)
 base=g*ss*tt+2*hh*(ss-tt)**2-2*kk*(ss+tt)**2
 assert s.expand(tt**2*Q[0,0]+ss**2*Q[5,5]-2*ss*tt*Q[0,5]+2*base)==0
 assert s.expand(base.subs(hh,kk-ss*tt)-ss*tt*(g-8*kk-2*(ss-tt)**2))==0
 chart={ss:sv,tt:tv,hh:hv,g:gv};quad=Q.subs(chart,simultaneous=True).applyfunc(s.expand)
 targets=[x[5]-LL*(x[7]-hv*x[6])-x[8]/kk,
 x[1]-LL*(x[5]-hv*x[2]-sv)-x[6]/kk,
 x[3]-LL*(x[4]-hv*x[5]-hv*tv)-x[7]/kk,
 x[0]-LL*(x[3]-hv*x[1])-(x[5]-mm)/kk]
 combinations=[tv*quad[0,4]-kk*tv/sv*quad[0,0]-sv*quad[4,5]+kk*quad[0,5],
 -tv/sv*quad[0,0]+tv*quad[0,2]+quad[0,5]-sv*quad[2,5],
 tv*quad[0,3]-hv*tv/sv*quad[0,0]-sv*quad[3,5]+hv*quad[0,5],
 -tv/sv*quad[0,0]+quad[0,5]]
 assert all(s.cancel(c-2*kk*pp*f)==0 for c,f in zip(combinations,targets))
 normal={}
 for target,j in zip(targets,[5,1,3,0]):normal[x[j]]=s.factor((x[j]-target).subs(normal,simultaneous=True))
 reduced=quad.subs(normal,simultaneous=True).applyfunc(s.cancel)
 witness=reduced[3,4]+mm/pp*reduced[3,3]-mm*hv/pp*reduced[2,3]
 assert s.cancel(witness-tv*hv*(8*gv-1)/(4*pp))==0
 kv=s.Rational(1,64)-mm*mm/4;he=s.Rational(1,64)-pp*pp/4
 assert s.cancel(gv.subs(kk,kv)-s.Rational(1,8))==0 and s.cancel(hv.subs(kk,kv)-he)==0
 normal_eighth={a:s.factor(b.subs(kk,kv)) for a,b in normal.items()}
 equations=[s.factor(reduced[i,j].subs(kk,kv)) for i in [0,2,3,4,5] for j in [0,2,3,4,5] if j>=i]
 print('UNIFORM VOLUME AND FIVE-COORDINATE CHART PASS',flush=True)
 # A two-free-coordinate open chart, with every excluded divisor retained in the implicit chart above.
 zz,vv=s.symbols('zz vv');ee=vv+kv*kv/sv;ff=vv-kv*kv/tv;dd=kv*pp*zz-mm*vv-2*kv*kv
 nn=mm*he*zz*vv+2*kv*kv*he*zz+kv*mm*pp*vv-pp*vv*vv+kv**3*pp
 c7=-nn/dd;c4=(x[7]*x[7]-he*he*vv/tv)/ff;c2=(zz*zz+vv/sv)/ee
 open_chart={x[2]:c2,x[4]:c4,x[6]:zz,x[7]:c7,x[8]:vv}
 from exact_localized_quotients import FastDomain
 native=FastDomain([pp,mm,zz,vv]);P,M,Z,V=[native.from_sympy(a) for a in [pp,mm,zz,vv]]
 S=(P+M)/2;T=(P-M)/2;H=native(1)/64-P*P/4;K=native(1)/64-M*M/4;L=M/(K*P)
 E=V+K*K/S;FF=V-K*K/T;D=K*P*Z-M*V-2*K*K
 N=M*H*Z*V+2*K*K*H*Z+K*M*P*V-P*V*V+K**3*P
 values={x[2]:(Z*Z+V/S)/E,x[6]:Z,x[7]:-N/D,x[8]:V}
 values[x[4]]=(values[x[7]]**2-H*H*V/T)/FF
 values[x[5]]=L*(values[x[7]]-H*Z)+V/K
 values[x[1]]=L*(values[x[5]]-H*values[x[2]]-S)+Z/K
 values[x[3]]=L*(values[x[4]]-H*values[x[5]]-H*T)+values[x[7]]/K
 values[x[0]]=L*(values[x[3]]-H*values[x[1]])+(values[x[5]]-M)/K
 for f in quad:
  poly=s.Poly(s.expand(f.subs(kk,kv)),*x[:9]);value=native.zero
  for powers,coefficient in poly.terms():
   term=native.from_sympy(coefficient)
   for j,power in enumerate(powers):
    if power:term=term*values[x[j]]**int(power)
   value=value+term
  assert not value
 print('RATIONAL OPEN CHART PASS',flush=True)
 # On e*f*d!=0 these three equations recover x2,x7,x4 uniquely.
 relations=[(x[8]+kv*kv/sv)*x[2]-x[6]**2-x[8]/sv,
 (x[8]-kv*kv/tv)*x[4]-x[7]**2+he*he*x[8]/tv,
 (kv*pp*x[6]-mm*x[8]-2*kv*kv)*x[7]+mm*he*x[6]*x[8]+2*kv*kv*he*x[6]+kv*mm*pp*x[8]-pp*x[8]**2+kv**3*pp]
 # Membership with uniform coefficients is checked independently by a finite polynomial coefficient system.
 monoms=sorted(set(mon for f in equations+relations for mon in s.Poly(f,*[x[i] for i in [2,4,6,7,8]]).monoms()),reverse=True)
 variables=[x[i] for i in [2,4,6,7,8]];M=s.Matrix([[s.Poly(f,*variables).coeff_monomial(mon) for mon in monoms] for f in equations])
 from sympy.polys.matrices import DomainMatrix
 field=s.QQ.frac_field(pp,mm);aug=M.T.row_join(s.Matrix([[s.Poly(f,*variables).coeff_monomial(mon) for f in relations] for mon in monoms]))
 rr,piv=DomainMatrix.from_Matrix(aug).convert_to(field).rref();rr=rr.to_Matrix()
 assert all(j<len(equations) for j in piv)
 coefficients=[]
 for ind in range(3):
  vector=[s.Integer(0)]*len(equations)
  for i,j in enumerate(piv):vector[j]=s.factor(rr[i,len(equations)+ind])
  assert s.cancel(sum(a*b for a,b in zip(vector,equations))-relations[ind])==0
  coefficients.append(vector)
 allowed=[pp,mm,mm-pp,mm+pp,4*pp-1,4*pp+1,4*mm-1,4*mm+1]
 def good_denominator(c,variables,allowed):
  return all(any(s.Poly(f,*variables).monic()==s.Poly(v,*variables).monic() for v in allowed) for f,power in s.factor_list(s.denom(s.cancel(c)))[1])
 assert all(good_denominator(c,[pp,mm],allowed) for row in coefficients for c in row)
 # m=0 is included by an independent exact coefficient calculation.
 spec_equations=[s.cancel(f.subs(mm,0)) for f in equations];spec_relations=[s.cancel(f.subs(mm,0)) for f in relations]
 spec_aug=aug.subs(mm,0);spec_field=s.QQ.frac_field(pp)
 sr,sp=DomainMatrix.from_Matrix(spec_aug).convert_to(spec_field).rref();sr=sr.to_Matrix()
 assert all(j<len(equations) for j in sp);spec_coefficients=[]
 for ind in range(3):
  vector=[s.Integer(0)]*len(equations)
  for i,j in enumerate(sp):vector[j]=s.factor(sr[i,len(equations)+ind])
  assert all(good_denominator(c,[pp],[pp,4*pp-1,4*pp+1]) for c in vector)
  assert s.cancel(sum(a*b for a,b in zip(vector,spec_equations))-spec_relations[ind])==0
  spec_coefficients.append(vector)
 print('UNIFORM OPEN-CHART NECESSITY PASS',flush=True)
 return {'base_identity':str(base),'decomposable_external_relation':'h=k-s*t; gamma=8*k+2*(s-t)^2',
 'coordinates':'p=s+t!=0, m=s-t, k=1/64-m^2/4, h=1/64-p^2/4, L=m/(k*p)',
 'domain':'s*t*h*k*p!=0; the p=0 locus is covered by the actual swap.',
 'linear_equations':list(map(str,targets)),'linear_combinations':[str(c) for c in combinations],
 'volume_witness':'Q34+(m/p)Q33-(m*h/p)Q23=t*h*(8*gamma-1)/(4*p), after the four linear substitutions.',
 'complete_five_coordinate_chart':{'free_coordinates':['x2','x4','x6','x7','x8'],'other_coordinates':{str(a):str(b) for a,b in normal_eighth.items()},'equations':list(map(str,equations)),
 'necessity_and_sufficiency':'The four linear identities are necessary everywhere in the stated domain; substitution into all fifteen original Schur equations is equivalent and retains every boundary.'},
 'rational_open_chart':{'parameters':['p','m','z=x6','v=x8'],'extra_domain':'e*f*d!=0','e':str(ee),'f':str(ff),'d':str(dd),'N':str(nn),
 'recursive_normal_form':{str(a):str(b) for a,b in open_chart.items()},'all_original_equations_zero':True,
 'claim_scope':'Exactly all candidates with e*f*d!=0; the three uniformly necessary equations uniquely recover x2,x7,x4.'},
 'three_useful_equations':list(map(str,relations)),'generic_membership_coefficients':[[str(c) for c in row] for row in coefficients],'m_zero_membership_coefficients':[[str(c) for c in row] for row in spec_coefficients]}

def main():
 root=Path(__file__).resolve().parents[1];start=time.monotonic();swap=verify_swap();reduction=verify_reduction()
 report={'status':'PASS','scope':'All four-cross S4_22 candidates with s*t*h*k!=0 and decomposable actual commutator.',
 'swap':swap,'reduction':reduction,'elapsed_seconds':time.monotonic()-start,
 'limitations':['AS regularity, full isomorphisms and all candidate boundary strata remain.','Nondecomposable four-cross support, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_decomposable_reduction_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: uniform eighth-volume reduction, complete five-coordinate candidate chart, explicit rational candidate subchart',flush=True)
if __name__=='__main__':main()
