"""Exclude S4_12 crossed top row with zero ab component, including t=+/-i."""
from pathlib import Path
from itertools import combinations
import json
import sympy as s
from verify_cy_one_commutator_square_split_transverse import x,g,A,B,D,U,K,Km,F
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank

tt=s.symbols('tt')
def parameters(v,t):return {x[9]:0,x[10]:1,x[11]:s.sympify(v),x[12]:0,x[13]:0,x[14]:s.sympify(t),g:0}
def schur(sub):
 b=B[4,:].subs(sub);assert b[1]==1;DD=D.subs(sub)
 return (DD-b.T*DD[1,:]-DD[:,1]*b+DD[1,1]*b.T*b).applyfunc(s.expand)
def relations(sub):
 return s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*B[4,:].T,U[:,4]+Km*D[:,1]).subs(sub).applyfunc(s.cancel)

def main():
 root=Path(__file__).resolve().parents[1];GB={};positions=[]
 for name,v,t in [('both',1,tt),('one0',0,0),('one1',0,1)]:
  eq=schur(parameters(v,t));symbols=list(x[:9])+([tt] if name=='both' else [])
  G=s.groebner(list(eq),*symbols,domain=s.QQ,order='grevlex');GB[name]=G
  positions.append({'name':name,'ring':str(G.domain),'variables':list(map(str,symbols)),'order':'grevlex','basis':[str(pp) for pp in G]})
 assert list(GB['one1'])==[1]
 assert GB['both'].reduce(tt*(tt*tt+1))[1]==0
 expected=[x[0]-x[2],x[3]-x[6],x[4],x[7],x[8],x[5]**2-x[3]**2-s.Rational(1,16)]
 G0=s.groebner(list(schur(parameters(1,0))),*x[:9],domain=s.QQ,order='grevlex')
 E0=s.groebner(expected,*x[:9],domain=s.QQ,order='grevlex')
 assert all(G0.reduce(pp)[1]==0 for pp in expected)
 assert all(E0.reduce(pp)[1]==0 for pp in schur(parameters(1,0)))
 for pp in [x[6],x[7],x[8],x[5]*(16*x[5]**2-1),x[2]*x[5],x[4]*x[5],x[2]*x[4]+x[5]**2-s.Rational(1,16)]:assert GB['one0'].reduce(pp)[1]==0
 # t=i is exactly a translated rank-one determinant-product variety.
 M=s.Matrix([[x[0]-s.I,x[1]+s.I,x[2]+s.I],[x[3],x[5],x[6]],[x[4],x[7],x[8]]])
 minors=[M[list(ii),list(jj)].det() for ii in combinations(range(3),2) for jj in combinations(range(3),2)]
 norm=x[0]*x[8]-x[1]*x[7]-x[3]*x[6]+x[5]**2-s.I*(x[7]+x[8])-s.Rational(1,16)
 Ei=schur(parameters(1,s.I));Gi=s.groebner(list(Ei),*x[:9],extension=s.I,order='grevlex');GM=s.groebner(minors+[norm],*x[:9],extension=s.I,order='grevlex')
 assert all(Gi.reduce(pp)[1]==0 for pp in minors+[norm])
 assert all(GM.reduce(pp)[1]==0 for pp in Ei)
 aa,bb,cc,mm,p,h,j,k=s.symbols('aa bb cc mm p h j k');zero={xx:s.Integer(0) for xx in x[:9]}
 cases=[('both_t0',parameters(1,0),{**zero,x[0]:aa,x[1]:bb,x[2]:aa,x[3]:(mm-1/mm)/8,x[5]:(mm+1/mm)/8,x[6]:(mm-1/mm)/8},[aa,bb,mm],43)]
 for ep in [1,-1]:cases.append(('one_plus' if ep==1 else 'one_minus',parameters(0,0),{**zero,x[0]:aa,x[1]:bb,x[3]:cc,x[5]:s.Rational(ep,4)},[aa,bb,cc],41))
 cases.append(('one_zero',parameters(0,0),{**zero,x[0]:aa,x[1]:bb,x[3]:cc,x[2]:mm,x[4]:1/(16*mm)},[aa,bb,cc,mm],42))
 ranks=[]
 for name,base,sub,variables,rank in cases:
  assert schur(base).subs(sub).applyfunc(s.cancel)==s.zeros(6)
  RR=relations(base).subs(sub).applyfunc(s.cancel);rep=symbolic_relation_rank(RR,3,variables);assert rep['generic_rank']==rank
  ranks.append({'name':name,'domain':'mm!=0 when present; otherwise all parameters',**rep})
 delta=h*k-j*j;f=p*p+1/(16*delta)
 sub={x[0]:s.I*(1-f*h),x[1]:s.I*(-f*j-1),x[2]:s.I*(-f*k-1),x[3]:p*h,x[4]:s.I*h,x[5]:p*j,x[6]:p*k,x[7]:s.I*j,x[8]:s.I*k}
 assert Ei.subs(sub).applyfunc(s.cancel)==s.zeros(6)
 RR=relations(parameters(1,s.I)).subs(sub).applyfunc(s.cancel)
 G=s.diag(s.I,1,1,1);column=s.diag(-s.I,-s.I,1,1,-s.I,1)
 RR=(s.kronecker_product(G,G)*RR*column).applyfunc(s.cancel);assert all(not z.has(s.I) for z in RR)
 rep=symbolic_relation_rank(RR,3,[p,h,j,k]);assert rep['generic_rank']==42
 ranks.append({'name':'both_t_i','domain':'h*k-j^2!=0; dense chart in the irreducible determinant-product variety','generator_change':str(G),'column_rescaling':str(column),**rep})
 # The six relation columns stay independent on all charts, including all boundaries.
 RC=s.zeros(11,6);RC[:4,:4]=s.eye(4);RC[5:,:4]=B[:4,:].T*A.inv();RC[5:,4]=B[4,:].T;RC[4,5]=1;RC[5:,5]=D[:,1]
 assert s.expand(RC[[0,1,2,3,4,6],:].det())==-x[10]
 report={'status':'PASS','scope':'S4_12, actual commutator u[ac]+v[ad]+t[cd], (u,v)!=(0,0).',
 'gamma_forced_zero':'The ab row gives ell_ab=0 from a nonzero crossed entry, then D_ab,cd=gamma=0.',
 'complete_position_groebner_bases':positions,'both_t_values':'0,+i,-i; the two imaginary values are isomorphic by diag(1,-1,-1,-1).',
 'translated_rank_one_matrix':str(M),'norm_equation':str(norm),
 'irreducibility':'M=Lvec*Rvec.T with det(Lsym)*det(Rsym)=1/16. The primitive polynomial, linear in L0, is irreducible; all rank-one matrices factor. Closed minor vanishing extends from the dense chart to all points.',
 'uniform_degree_three_rank_certificates':ranks,'fixed_relation_basis_minor':'-1',
 'conclusion':'All cases have dim A3>=21; none has Hilbert series (1-t)^(-4). Together with 169, the full nonzero crossed top row is exactly its one regular family.',
 'limitations':['Crossed bottom-row cases remain.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_square_split_cross_zero_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: S4_12 crossed top row with s=0 completely excluded; all five uniform cubic rank bounds including t=+/-i')

if __name__=='__main__':main()
