"""Complete candidate reduction for z!=0, st=0; all but one curve excluded."""
from pathlib import Path
import json
import sympy as s
from verify_cy_one_commutator_segre_two_squares_external import x,g,A,B,C,D,F,U,Km,E,J
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank
from verify_frobenius_nonkoszul_q212 import full_relations
z,iz,m=s.symbols('z iz m');gg,ww=s.symbols('gg ww',nonzero=True)
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*B[4,:].T,U[:,4]+Km*D[:,4]/x[13])

def normal(parameter=m):
 mm=s.sympify(parameter);out={v:s.Integer(0) for v in x}
 out.update({x[14]:1,x[13]:s.Rational(1,8),g:s.Rational(1,8),x[0]:1,x[1]:-32*mm,x[2]:1024*mm*mm-64*mm,x[8]:mm});return out

def main():
 root=Path(__file__).resolve().parents[1];bases={};schurs={};reports=[]
 for tv,uv in [(1,0),(1,1),(0,0),(0,1)]:
  sub={x[9]:0,x[10]:uv,x[11]:0,x[12]:0,x[13]:z,x[14]:tv}
  b=B[4,:].subs(sub);T=s.Matrix.hstack(*b.nullspace());S=(T.T*D.subs(sub)*T).applyfunc(s.expand)
  polys=[s.cancel(v).as_numer_denom()[0] for v in S]
  G=s.groebner(polys+[iz*z-1],iz,g,*x[:9],z,domain=s.QQ,order='grevlex');bases[tv,uv]=G;schurs[tv,uv]=S
  reports.append({'t':tv,'u':uv,'localization':'iz*z=1','groebner_basis':[str(v.as_expr()) for v in G.polys]})
 G=bases[1,1]
 for f in [g-s.Rational(1,8),z*z-s.Rational(1,64),*x[1:9]]:assert G.reduce(f)[1]==0
 G=bases[0,0]
 for f in [g-s.Rational(1,8),z*z-s.Rational(1,64),*x[1:6],x[0]*x[6],x[0]*x[7]]:assert G.reduce(f)[1]==0
 G=bases[0,1]
 for f in [(g-s.Rational(1,8))**2,x[1]**2,x[3]**2,x[6]**2,x[7]**2,*[x[i] for i in [2,4,5]],g-8*z*z,8*g+16*x[0]*x[8]-1]:assert G.reduce(f)[1]==0
 # The remaining t=1,u=0 chart has two exact branches at x0=0 and x0!=0.
 G=bases[1,0]
 for f in [*x[3:7],x[0]*(8*g-1),x[0]*x[7],g+4*x[7]-8*z*z,
  4*g*x[1]+8*g+16*x[0]*x[8]-1,g*x[2]+4*x[1]*x[8]+8*x[8],8*g*g-g-4*x[7]]:
  assert G.reduce(f)[1]==0
 zero={v:s.Integer(0) for v in x};zero.update({x[14]:1,x[13]:gg,g:gg,x[1]:1/(4*gg)-2,x[2]:-ww/gg**2,x[7]:gg*(8*gg-1)/4,x[8]:ww})
 assert schurs[1,0].subs(z,gg).subs(zero).applyfunc(s.cancel)==s.zeros(5)
 assert schurs[1,0].subs(z,s.Rational(1,8)).subs(normal()).applyfunc(s.expand)==s.zeros(5)
 # All exclusion ranks are over rational function fields, with polynomial entries or denominators known to be units.
 base={v:s.Integer(0) for v in x};base.update({x[13]:s.Rational(1,8),g:s.Rational(1,8)})
 cases=[('t1u1',{x[14]:1,x[10]:1,x[0]:x[0]},[x[0]],3,42),
  ('t0u1_x0',{x[10]:1,x[0]:x[0]},[x[0]],3,42),
  ('t0u1_x8',{x[10]:1,x[8]:x[8]},[x[8]],4,218),
  ('t0u0_x0x8',{x[0]:x[0],x[8]:x[8]},[x[0],x[8]],4,218),
  ('t0u0_x0zero',{x[6]:x[6],x[7]:x[7],x[8]:x[8]},[x[6],x[7],x[8]],3,42)]
 exclusions=[]
 for name,sub,variables,n,rank in cases:
  RR=R.subs({**base,**sub});rep=symbolic_relation_rank(RR,n,variables);assert rep['generic_rank']==rank
  rep.update({'name':name,'degree':n});exclusions.append(rep)
 RR=R.subs(zero).applyfunc(s.cancel);denom=s.lcm([s.denom(v) for v in RR]);cleared=(denom*RR).applyfunc(s.cancel)
 assert all(not s.denom(v).free_symbols for v in cleared)
 rep=symbolic_relation_rank(cleared,3,[gg,ww]);assert rep['generic_rank']==43
 rep.update({'name':'t1u0_x0zero','degree':3,'cleared_unit_denominator':str(denom),'domain_condition':'gg!=0'});exclusions.append(rep)
 mat,_=full_relations(R.subs(normal(0)),3);assert mat.rank()==42
 exclusions.append({'name':'remaining_curve_m0','degree':3,'rank':42,'dimension':22})
 # The remaining curve consists of exact rank-six cyclic candidates for every m.
 RC=s.zeros(11,6);RC[:4,:4]=s.eye(4);RC[5:,:4]=B[:4,:].T*A.inv();RC[5:,4]=B[4,:].T;RC[4,5]=1;RC[5:,5]=D[:,4]/x[13]
 RCn=RC.subs(normal());rows=[0,1,2,3,4,9];assert RCn[rows,:].det()==-s.Rational(1,8)
 small=s.diag(A,0).row_join(B).col_join(B.T.row_join(C+g*J)).subs(normal())
 assert (small-RCn*RCn[rows,:].inv()*small[rows,:]).applyfunc(s.expand)==s.zeros(11)
 # Residual diagonal action fixes x0*x8 and the normalized curve only by scalars.
 r,d=s.symbols('r d',nonzero=True);G=s.diag(r,r,r,d);GG=s.kronecker_product(s.diag(r,r),s.diag(r,d))
 H=B[:4,1:5];Hp=GG*H*GG.T/(r**3*d)
 assert s.cancel(Hp[0,0]-r*x[0]/d)==0 and s.cancel(Hp[3,3]-d*x[8]/r)==0
 report={'status':'PASS','scope':'U=<ac,ad,bc,bd,a²+c²>, z=b_bd!=0 and s*t=0.',
 'complete_position_groebner_bases':reports,'uniform_exclusion_certificates':exclusions,
 'only_remaining_candidate_curve':{'parameter':'m!=0','gamma':'1/8','beta':'cd+(1/8)bd',
 'nonzero_coefficients':{str(v):str(w) for v,w in normal().items() if w!=0}},
 'normalized_top_orbits':'m is an exact invariant; all top stabilizers are scalar matrices.',
 'conditional_AS_consequence':'Every AS algebra in this boundary range must lie on this curve; regularity of the curve is not proved.',
 'limitations':['AS regularity of this curve and the two open-chart candidate surfaces remains unproved.','The z=0 crossed branches, other projections, rank-five systems, independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_two_squares_cross_boundary_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: z-nonzero crossed boundary; six uniform rank exclusions and one remaining candidate curve with exact parameter invariant')
if __name__=='__main__':main()
