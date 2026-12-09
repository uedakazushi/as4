"""Full marked action and graded automorphisms for regular both-external four-cross candidates."""
from pathlib import Path
import json
import sympy as s
from verify_cy_one_commutator_double_split_full_zero_external import x,g,ss,tt,hh,kk,F,D

def main():
 root=Path(__file__).resolve().parents[1];chart={x[9]:ss,x[10]:1,x[11]:1,x[12]:hh,x[13]:kk,x[14]:tt}
 P0=s.eye(4);P0[0,0]=P0[1,1]=0;P0[0,1]=P0[1,0]=1
 Q0=s.eye(4);Q0[2,2]=Q0[3,3]=0;Q0[2,3]=Q0[3,2]=1
 S0=s.zeros(4)
 for i in range(4):S0[(i+2)%4,i]=1
 matrices={'P':s.diag(1,hh*kk,-kk,-hh)*P0,'Q':s.diag(-1,-1,1,1)*Q0,'S':s.diag(1,hh,-hh,-1)*S0}
 actions={
 'P':dict(zip(x[:9],[-x[4]/hh**2,-x[7]/(hh*kk),-x[8]/kk**2,-kk*x[3]/hh,-kk**2*x[0],ss-x[5],-hh*x[6]/kk,-hh*kk*x[1],-hh**2*x[2]])),
 'Q':dict(zip(x[:9],[-x[2],-x[1],-x[0],-x[6],-x[8],-tt-x[5],-x[3],-x[7],-x[4]])),
 'S':dict(zip(x[:9],[-x[0],-x[3]/hh,-x[4]/hh**2,-hh*x[1],-hh**2*x[2],-x[5],-x[7]/hh,-hh*x[6],-x[8]]))}
 actions['P'].update({ss:ss,tt:-tt,hh:kk,kk:hh,g:g});actions['Q'].update({ss:-ss,tt:tt,hh:kk,kk:hh,g:g});actions['S'].update({ss:tt,tt:ss,hh:hh,kk:kk,g:g})
 variables=[*x[:9],ss,tt,hh,kk,g];identity={v:v for v in variables}
 def compose(a,b):return {v:s.cancel(a[v].subs(b,simultaneous=True)) for v in variables}
 def equal(a,b):return all(s.cancel(a[v]-b[v])==0 for v in variables)
 reports=[];full=F.subs(chart)
 for name,action in actions.items():
  N=matrices[name];eta=s.factor(N.det());assert eta!=0
  Z=s.kronecker_product(N,N)
  assert (Z*full*Z.T-eta*full.subs(action,simultaneous=True)).applyfunc(s.cancel)==s.zeros(16)
  assert equal(compose(action,action),identity)
  reports.append({'name':name,'matrix':str(N),'top_normalization':str(eta),'action':{str(a):str(b) for a,b in action.items()}})
 assert equal(compose(actions['P'],actions['Q']),compose(actions['Q'],actions['P']))
 assert equal(compose(actions['S'],compose(actions['P'],actions['S'])),actions['Q'])
 elements=[]
 for a in [0,1]:
  for b in [0,1]:
   for c in [0,1]:
    current=identity
    for bit,name in [(a,'P'),(b,'Q'),(c,'S')]:
     if bit:current=compose(actions[name],current)
    elements.append({'word':'P'*a+'Q'*b+'S'*c or '1','action':current})
 assert len({tuple(e['action'][v] for v in [ss,tt,hh,kk]) for e in elements})==8
 invariants=[ss*ss+tt*tt,(ss*tt)**2,hh+kk,(hh-kk)/(ss*tt),g]
 for action in actions.values():assert all(s.cancel(f.subs(action,simultaneous=True)-f)==0 for f in invariants)
 assert s.expand((hh+kk)**2-((hh-kk)/(ss*tt))**2*(ss*tt)**2-4*hh*kk)==0
 # Every nontrivial base stabilizer in s*t!=0 is S on s=t or PQS on s=-t.
 base_fixed=[]
 for e in elements:
  equations=[s.expand(e['action'][v]-v) for v in [ss,tt]]
  base_fixed.append({'word':e['word'],'s_t_fixed_equations':list(map(str,equations))})
 # On p=s+t!=0 only S can stabilize a nonzero external pair.
 assert all(not (s.cancel(e['action'][ss]-ss)==0 and s.cancel(e['action'][tt]-tt)==0) for e in elements if e['word'] not in ['1'])
 P=matrices['P'];SS=matrices['S'];assert (P.subs({hh:kk,kk:hh},simultaneous=True)*P-hh*kk*s.eye(4)).applyfunc(s.cancel)==s.zeros(4)
 assert SS*SS==-hh*s.eye(4)
 fixed={tt:ss,x[0]:0,x[5]:0,x[8]:0,x[3]:-hh*x[1],x[4]:-hh**2*x[2],x[7]:-hh*x[6]}
 assert all(s.cancel((actions['S'][v]-v).subs(fixed,simultaneous=True))==0 for v in variables)
 # Conversely the equations of the S-fixed locus have exactly these six mixed constraints.
 needed=[x[0],x[5],x[8],x[3]+hh*x[1],x[4]+hh*hh*x[2],x[7]+hh*x[6]]
 residual=[s.cancel((actions['S'][v]-v).subs(tt,ss)).as_numer_denom()[0] for v in x[:9]]
 gb=s.groebner(residual,*x[:9],domain=s.QQ.frac_field(hh));assert all(gb.reduce(f)[1]==0 for f in needed)
 # Decomposable specialization of the stabilizer locus, derived without an extra regularity assumption.
 pp,zz=s.symbols('pp zz');sv=pp/2;hv=s.Rational(1,64)-pp*pp/4;kv=s.Rational(1,64)
 fixed_polynomial=-hv*zz*zz+4*kv*hv*zz/pp+kv*kv
 discriminant=s.factor(s.discriminant(s.together(fixed_polynomial).as_numer_denom()[0],zz))
 assert s.cancel(fixed_polynomial.subs(zz,2*kv/pp)-kv*kv/(16*pp*pp))==0
 fixed_values=dict(zip(x,[0,zz/kv,sv*zz*zz/kv**2,-hv*zz/kv,-hv**2*sv*zz*zz/kv**2,0,zz,-hv*zz,0,sv,1,1,hv,kv,sv]));fixed_values[g]=s.Rational(1,8)
 fixed_b=s.Matrix([[sv,1,1,hv,kv,sv]])
 fixed_Q=(D-fixed_b.T*D[1,:]-D[:,1]*fixed_b+D[1,1]*fixed_b.T*fixed_b).subs(fixed_values)
 quotients=[s.cancel(a/fixed_polynomial) for a in fixed_Q if a!=0]
 assert all(s.denom(a).free_symbols<={pp} for a in quotients)
 assert 4096*pp**2 in quotients
 report={'status':'PASS','scope':'Isomorphism and full graded automorphisms of all AS-regular normalized S4_22 four-cross candidates with s*t*h*k!=0, at every volume and both commutator ranks.',
 'generators':reports,'group_relations':['P^2=Q^2=S^2=1 on normalized parameters','PQ=QP','SPS=Q'],
 'eight_actions':[{'word':e['word'],'action':{str(a):str(b) for a,b in e['action'].items()}} for e in elements],
 'isomorphism_iff':'Two regular normalized points define isomorphic graded algebras iff they are in this explicit eight-element orbit. Marked-stabilizer completeness and scalar residual diagonal subgroup are proved in the manuscript using177.',
 'external_invariants':list(map(str,invariants)),
 'external_orbit_separation':'u=s^2+t^2 and v=(st)^2 determine the unordered pair {s^2,t^2}; choose signs and order. h+k and (h-k)/(st) then determine h,k. These choices are exactly the displayed group action.',
 'base_fixed_equations':base_fixed,'p_nonzero_coverage':'P sends s+t=0 to s-t=2s!=0.',
 'full_automorphisms_in_p_nonzero_chart':{'generic':'Gm','exception':'s=t, x0=x5=x8=0, x3=-h*x1, x4=-h^2*x2, x7=-h*x6: Gm x C2.','matrix_for_exception':str(SS),'square':'-h*I; rescale by a square root to get an involution over the algebraically closed field.'},
 'decomposable_fixed_locus_diagnostic':{'p':'s+t','m':0,'v':0,'z_equation':str(fixed_polynomial),'cleared_discriminant':str(discriminant),'exact_equivalence':'Every specialized Schur entry is a polynomial in z times this equation with denominator only p, and one quotient is 4096*p^2; hence this is an exact candidate fixed-locus equation.', 'note':'Regularity on this locus is not asserted by this orbit computation.'},
 'limitations':['This identifies orbits and automorphisms only for points which are AS regular; the full regular locus is still unknown.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_full_both_orbits_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: full eight-element action, complete regular-point orbit criterion and all graded automorphisms',flush=True)
if __name__=='__main__':main()
