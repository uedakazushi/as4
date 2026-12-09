"""S4_22: a single nonzero crossed component gives exactly one isolated regular class."""
from pathlib import Path
import json
import sympy as s
from verify_cy_one_commutator_double_split_external_both import x,g,A,B,D,U,K,Km,F,PBW_check,verify_dual
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank
from verify_x_full22 import exact_hilbert_from_coefficients
ss,tt=s.symbols('ss tt');loc=s.symbols('loc')
chart={x[9]:ss,x[10]:1,x[11]:0,x[12]:0,x[13]:0,x[14]:tt}
b=B[4,:].subs(chart);DD=D.subs(chart)
Q=(DD-b.T*DD[1,:]-DD[:,1]*b+DD[1,1]*b.T*b).applyfunc(s.expand)
eqs=sorted(set(v for v in Q if v!=0),key=str)
R=s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*B[4,:].T,U[:,4]+Km*D[:,1])
base={**{xx:0 for xx in x},x[10]:1,g:0}
def normal():
 return {**base,x[9]:s.I/4,x[14]:-s.I/4,x[0]:-4*s.I,x[2]:1,x[4]:s.Rational(1,16),x[5]:s.I/4}
def schur(sub):return Q.subs({ss:sub[x[9]],tt:sub[x[14]]}).subs(sub).applyfunc(s.expand)

def main():
 root=Path(__file__).resolve().parents[1]
 GB=s.groebner(eqs,*x[:9],ss,tt,g,domain=s.QQ,order='grevlex')
 structural=[x[6]**2,x[7]**2,x[8]**2,g*ss*tt,(ss+tt)**2-4*g*g,-g/2+2*ss*tt+(ss-tt)*x[5]]
 assert all(GB.reduce(z)[1]==0 for z in structural)
 reduced={x[6]:0,x[7]:0,x[8]:0}
 # Gamma zero, s nonzero: exact saturation, with no omitted special value.
 red={**reduced,g:0,tt:-ss};ee=sorted(set(s.expand(e.subs(red)) for e in eqs),key=str)+[loc*ss-1]
 G0=s.groebner(ee,*x[:6],ss,loc,domain=s.QQ,order='grevlex')
 desired=[ss**2+s.Rational(1,16),x[0]-loc,x[1],x[3],x[5]-ss,x[2]*x[4]-s.Rational(1,16)]
 assert all(G0.reduce(z)[1]==0 for z in desired)
 # Gamma=s=t=0: all remaining equations are exactly the four listed equations.
 ez=sorted(set(s.expand(e.subs({**reduced,g:0,ss:0,tt:0})) for e in eqs),key=str)
 Gz=s.groebner(ez,*x[:6],domain=s.QQ,order='grevlex')
 assert set(Gz)=={x[5]**3-x[5]/16,x[2]*x[4]+x[5]**2-s.Rational(1,16),x[2]*x[5],x[4]*x[5]}
 gamma_charts=[]
 for ep in [1,-1]:
  red={**reduced,tt:0,ss:ep*2*g,x[5]:s.Rational(ep,4)}
  ee=sorted(set(s.expand(e.subs(red)) for e in eqs),key=str)+[loc*g-1]
  Ge=s.groebner(ee,*x[:5],g,loc,domain=s.QQ,order='grevlex')
  wanted=[x[2],(g-s.Rational(1,8))*x[3],(g-s.Rational(1,8))*x[4],ep*2*g*x[0]-x[1]*x[3]-1]
  assert all(Ge.reduce(z)[1]==0 for z in wanted)
  special=[s.expand(e.subs(g,s.Rational(1,8))) for e in ee[:-1]]
  Gs=s.groebner(special,*x[:5],domain=s.QQ,order='grevlex')
  assert all(Gs.reduce(z)[1]==0 for z in [x[2],x[3]-4*ep*x[1]*x[4],x[0]-4*ep-16*x[1]**2*x[4]])
  gamma_charts.append({'sign':ep,'saturated_groebner':list(map(str,Ge)),'special_groebner':list(map(str,Gs))})
 # Full diagonal residual action, used for the nonzero amplitude normalization.
 lam=s.symbols('lam',nonzero=True);G=s.diag(lam,1,1,lam);Z=s.kronecker_product(G,G)
 subaction={x[1]:lam*x[1],x[2]:lam**2*x[2],x[3]:x[3]/lam,x[4]:x[4]/lam**2,x[6]:lam*x[6],x[7]:x[7]/lam}
 FC=F.subs(chart)
 assert (Z*FC*Z.T-lam**2*FC.subs(subaction,simultaneous=True)).applyfunc(s.cancel)==s.zeros(16)
 sub=normal();FF=F.subs(sub);RT=R.subs(sub)
 assert schur(sub)==s.zeros(6) and RT.rank()==6 and s.Matrix(4,64,list(FF)).rank()==4
 pbw=PBW_check(RT,[0,2,1,3]);dual=verify_dual(RT)
 source=F.subs({**sub,x[2]:1/lam**2,x[4]:lam**2/16})
 assert (Z*source*Z.T-lam**2*FF).applyfunc(s.cancel)==s.zeros(16)
 S=s.zeros(4)
 for j in range(4):S[j,(j+2)%4]=1
 # Block swap exchanges the two external coordinates and reverses the ac component.
 GS=s.diag(1,-1,1,-1)*S;ZS=s.kronecker_product(GS,GS)
 assert ZS*U[:,4]==-U[:,4]
 assert (ZS*Km*b.T+Km*b.subs({ss:tt,tt:ss},simultaneous=True).T).applyfunc(s.expand)==s.zeros(16,1)
 assert ZS*(U[:,:4]*A*U[:,:4].T)*ZS.T==U[:,:4]*A*U[:,:4].T
 # Direct full top identities for sign identification and all automorphisms.
 G=s.diag(4*s.I,-1,1,-4*s.I)*S;Z=s.kronecker_product(G,G)
 assert (Z*FF*Z.T+16*FF.xreplace({s.I:-s.I})).applyfunc(s.expand)==s.zeros(16)
 u=s.symbols('u',nonzero=True)
 for ep in [1,-1]:
  G=s.diag(ep*u,u,u,ep*u);Z=s.kronecker_product(G,G)
  assert (Z*FF*Z.T-u**4*FF).applyfunc(s.expand)==s.zeros(16)
 # Uniform rank bounds for every excluded chart, with all free coefficients retained.
 aa,bb,cc=s.symbols('aa bb cc');excluded=[]
 for qq in [s.Integer(0),s.Rational(1,4),-s.Rational(1,4)]:
  su={**base,x[0]:aa,x[1]:bb,x[3]:cc,x[5]:qq,**({x[2]:1,x[4]:s.Rational(1,16)} if qq==0 else {})}
  assert schur(su)==s.zeros(6)
  rb=R.subs(su).applyfunc(s.cancel);rep=symbolic_relation_rank(rb,3,[aa,bb,cc]);assert rep['uniform_dimension_lower_bound']==22
  excluded.append({'chart':'gamma=s=t=0','x5':str(qq),**rep})
 for ep in [1,-1]:
  su={**base,x[9]:ss,x[0]:1/ss,x[1]:aa,x[5]:s.Rational(ep,4),g:ep*ss/2}
  assert schur(su)==s.zeros(6)
  rb=R.subs(su).applyfunc(s.cancel);rep=symbolic_relation_rank(rb,3,[ss,aa]);assert rep['uniform_dimension_lower_bound']==21
  excluded.append({'chart':'gamma!=0,1/8; t=0','sign':ep,**rep})
  su={**base,x[9]:s.Rational(ep,4),x[0]:4*ep+16*aa**2*bb,x[1]:aa,x[3]:4*ep*aa*bb,x[4]:bb,x[5]:s.Rational(ep,4),g:s.Rational(1,8)}
  assert schur(su)==s.zeros(6)
  rb=R.subs(su).applyfunc(s.cancel);K0=s.QQ.frac_field(aa,bb)
  assert all(not s.denom(vv).free_symbols for vv in rb)
  rels=[[(i//4,i%4,K0.from_sympy(vv)) for i,vv in enumerate(rb[:,j]) if vv!=0] for j in range(6)]
  dims,stages=exact_hilbert_from_coefficients(rels,K0,4);assert dims==[1,4,10,20,37]
  excluded.append({'chart':'gamma=1/8, s=sign/4, t=0','sign':ep,'field':str(K0),'dimensions':dims,'stages':stages,'full_degree_four_rank':219,'uniform_dimension_lower_bound':37})
 report={'status':'PASS','scope':'S4_22, exactly one nonzero crossed component; normalized b=s[ab]+[ac]+t[cd].',
 'full_schur_groebner_basis':list(map(str,GB)),'structural_consequences':list(map(str,structural)),
 'gamma_zero_nonzero_external_saturation':list(map(str,G0)),'gamma_zero_zero_external_groebner':list(map(str,Gz)),
 'gamma_nonzero_charts':gamma_charts,'unique_normal_form':{str(k):str(v) for k,v in sub.items()},'PBW':pbw,'dual_Frobenius':dual,
 'excluded_charts':excluded,'full_isomorphisms':'One isolated regular isomorphism class; both s=+/-I/4 signs identified by an explicit actual GL(V) map.',
 'full_automorphisms':'diag(epsilon*u,u,u,epsilon*u), u!=0, epsilon=+/-1; Gm x C2.',
 'limitations':['Crossed support of size two, three and four remains.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_double_split_cross_single_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: S4_22 single crossed component; unique isolated PBW class, all candidate charts and every exclusion, full automorphisms',flush=True)
if __name__=='__main__':main()
