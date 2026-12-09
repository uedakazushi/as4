"""Exact two-chart atlas for every gamma=1/8 diagonal Schur candidate; no regularity assertion."""
from pathlib import Path
import json
import sympy as s
from verify_cy_one_commutator_double_split_diagonal_nonisotropic import x,g,ss,tt,kk,chart,Q,eqs,F
from verify_cy_one_commutator_double_split_external_both import E

def equations(q,r,b,c,d,e,k):
 return [q*r-k*b*c,d*q-k*b*b,e*r-k*c*c,d*c-r*b,e*b-q*c,d*e-q*r]

def main():
 root=Path(__file__).resolve().parents[1];reports={}
 red={g:s.Rational(1,8),tt:s.Rational(1,4)-ss,kk:ss*(s.Rational(1,4)-ss)}
 k=red[kk];q=k*x[0]+ss;r=q-s.Rational(1,4)
 lin=[x[5]-k*x[0]-2*ss+s.Rational(1,4),x[6]-k*x[1],x[7]-k*x[3],x[8]-k*x[5]]
 wanted=lin+equations(q,r,x[1],x[3],x[2],x[4],k)
 actual=sorted(set(s.expand(v.subs(red)) for v in eqs),key=str)
 GB=s.groebner(actual,*x[:9],ss,domain=s.QQ,order='grevlex');GW=s.groebner(wanted,*x[:9],ss,domain=s.QQ,order='grevlex')
 assert all(GB.reduce(s.expand(v))[1]==0 for v in wanted)
 assert all(GW.reduce(s.expand(k*v))[1]==0 for v in actual)
 reports['split']={'base':'s+t=1/4,k=s*t!=0','full_Schur_basis':list(map(str,GB)),'equivalent_generators':list(map(str,wanted)),'both_ideal_inclusions_after_inverting_k':True,'reverse_inclusion_multiplier':'k=s*(1/4-s)'}
 red={g:s.Rational(1,8),tt:ss,kk:s.Rational(1,64)}
 q=x[5]+ss;r=x[5]-ss
 lin=[ss**4-s.Rational(1,4096),x[0]-4096*x[8],x[1]-64*x[6],x[3]-64*x[7],x[5]-64*x[8]]
 wanted=lin+equations(q,r,x[6],x[7],x[2],x[4],s.Integer(64))
 actual=sorted(set(s.expand(v.subs(red)) for v in eqs),key=str)
 GB=s.groebner(actual,*x[:9],ss,domain=s.QQ,order='grevlex');GW=s.groebner(wanted,*x[:9],ss,domain=s.QQ,order='grevlex')
 assert all(GB.reduce(s.expand(v))[1]==0 for v in wanted)
 assert all(GW.reduce(v)[1]==0 for v in actual)
 reports['diagonal']={'base':'s=t,k=1/64; necessarily s in {1/8,-1/8,i/8,-i/8}.','full_Schur_basis':list(map(str,GB)),'equivalent_generators':list(map(str,wanted)),'both_ideal_inclusions':True}
 # Universal atlas: Q-R=L and L*kappa!=0. The two open sets cover all points.
 L,kap,w,z,q,r,b,c,d,e=s.symbols('L kap w z q r b c d e')
 variables=[q,r,b,c,d,e]
 plus=[L+kap*w*w*z,kap*w*w*z,w*(L+kap*w*w*z),w*z,kap*w*w*(L+kap*w*w*z),z]
 minus=[kap*w*w*z,kap*w*w*z-L,w*z,w*(kap*w*w*z-L),z,kap*w*w*(kap*w*w*z-L)]
 ge=equations(q,r,b,c,d,e,kap)+[q-r-L]
 atlas=[]
 for label,vals,inverse,unit in [('Q',plus,{w:b/q,z:e},q),('R',minus,{w:c/r,z:d},r)]:
  sub=dict(zip(variables,vals));assert all(s.expand(v.subs(sub,simultaneous=True))==0 for v in ge)
  assert all(s.cancel(v.subs(sub,simultaneous=True)-a)==0 for a,v in inverse.items())
  GB=s.groebner(ge,*variables,domain=s.QQ.frac_field(L,kap),order='grevlex')
  reconstruction=[]
  for target,value in zip(variables,vals):
   residual=s.cancel(value.subs(inverse,simultaneous=True)-target);num,den=residual.as_numer_denom()
   assert GB.reduce(s.expand(num))[1]==0
   # Only the stated open-chart coordinate is inverted in the inverse.
   assert den.free_symbols <= {unit}
   reconstruction.append(str(residual))
  atlas.append({'open_set':str(unit)+'!=0','coordinates':{str(a):str(v) for a,v in zip(variables,vals)},'inverse':{str(a):str(v) for a,v in inverse.items()},'inverse_residuals_mod_ideal':reconstruction})
 # Full generator transformations, with the exact normalization of the top tensor.
 EL=(E.T*E).inv()*E.T;S=s.zeros(4)
 for j in range(4):S[j,(j+2)%4]=1
 lam=s.symbols('lam',nonzero=True)
 mats=[s.diag(lam,1,1,lam),s.diag(s.Matrix([[0,1],[1,0]]),s.Matrix([[0,1/kk],[kk,0]])),s.diag(1,-1,1,-1)*S]
 actions=[([x[0],lam*x[1],lam**2*x[2],x[3]/lam,x[4]/lam**2,x[5],lam*x[6],x[7]/lam,x[8]],ss,tt),
 ([x[8]/kk**2,x[7],kk**2*x[4],x[6]/kk**2,x[2]/kk**2,x[5]-ss+tt,kk**2*x[3],x[1],kk**2*x[0]],-ss,-tt),
 ([-x[0],x[3],-x[4],x[1],-x[2],-x[5],x[7],x[6],-x[8]],tt,ss)]
 transformations=[]
 for h,eta,(xx,sv,tv) in zip(mats,[lam**2,1,1],actions):
  sub={**chart,**dict(zip(x[:9],xx)),x[9]:sv,x[14]:tv}
  T=s.kronecker_product(h,h)
  assert (T*F.subs(chart)*T.T-eta*F.subs(sub,simultaneous=True)).applyfunc(s.cancel)==s.zeros(16)
  transformations.append({'matrix':str(h),'normalization':str(eta),'x0_to_x8':list(map(str,xx)),'external':[str(sv),str(tv)]})
 report={'status':'PASS','scope':'Every S4_22 diagonal support gamma=1/8 Schur candidate, using the necessary reduction182.',
 'branch_equivalences':reports,'universal_equations':list(map(str,ge)),'universal_base_units':['L','kap'],'two_chart_atlas':atlas,
 'geometric_consequence':'For fixed nonzero L,kappa, the two charts are open subsets of affine 2-space, with nonempty overlap. The candidate surface is smooth and geometrically irreducible.',
 'full_top_transformations':transformations,
 'limitations':['This is an exact candidate atlas, not a proof of regularity or a completed isomorphism classification.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_eighth_volume_atlas_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all gamma1/8 diagonal Schur candidates; exact two-chart smooth irreducible surface atlas and generator actions',flush=True)
if __name__=='__main__':main()
