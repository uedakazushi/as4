"""Complete H_ab!=0 edge chart, not the remaining H_ab=0 cross chart."""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import json
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_edge_nonzero_line_chart_complete'

def main():
 u=s.symbols('u:12');src=json.loads((ROOT/'certificates/scalar_quarter_edge_matrix_component_complete_certificate.json').read_text());assert src['status']=='PASS';C=s.Matrix(src['C']);selected=list(combinations(range(5),2))+[(0,9),(1,8)];assert [C[j,k]for j,k in selected]==list(u)
 D=s.diag(*([1]*5+[s.I]*6));B=(D*C*D).applyfunc(s.expand);a,b,c,d=Y;Z=s.Matrix.hstack(*map(tensor_quad,[a*c,a*d,b*c,b*d,c*d]),*K);assert cyclic(s.Matrix(list(Z*B*Z.T)),s.I).applyfunc(s.expand)==s.zeros(256,1)
 rr,*_=ring(u,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 def primitive(p):return rr.from_expr(s.Poly(p.as_expr(),*u,domain=s.QQ).primitive()[1].as_expr())
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==157;pp=[primitive(pf(ix))for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[primitive(sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero))for k in range(6)]
 proof=json.loads((ROOT/'research_inputs/scalar_quarter_edge_nonzero_line_chart_witness.json').read_text());assert proof['variables']==list(map(str,u))and proof['pf_indices']==[list(ix)for ix in indices]
 F=[rr.from_expr(s.sympify(v))for v in proof['generators']];W=proof['witness'];assert len(F)==26 and len(W)==157 and all(len(row)==26 for row in W);assert proof['powers']==[2]*21+[1]*5
 for k,f0 in enumerate(F):assert sum((p0*rr.from_expr(s.sympify(row[k]))for p0,row in zip(pp,W)),rr.zero)==f0*H[0]**proof['powers'][k]
 WW=[rr.from_expr(s.sympify(v))for v in proof['boundary_witness']];assert len(WW)==158 and proof['boundary_power']==4;assert sum((p0*q0 for p0,q0 in zip(pp+[H[0]],WW)),rr.zero)==H[5]**4
 print('ALL27_UNIVERSAL_PFAFFIAN_IDENTITIES_PASS',flush=True)
 aa,p,ss,e,tt,q,f,g,h,j,r,v=u;expected=[]
 for z in [p,q]:expected.extend([z*u[k]for k in [0,3,6,7,8,9,10,11]]+[z*(ss-tt),z*(tt**2-2*p*q)])
 expected += [2*aa*g+ss*tt-2*p*q-2*tt*r-2*ss*v-4*r*v,(f*h-e*j)*(r+v),(f*h-e*j)*g,(f*h-e*j)*(ss-tt),e**2*g-ss*e*h+tt*e*h+aa*h*h,2*ss*e*g+tt*tt*h-2*aa*g*h-4*e*g*v+4*h*v*v]
 assert F==[rr.from_expr(z)for z in expected]
 def action(G,lc=s.S.One,ld=s.S.One):
  PS=s.zeros(5);PK=s.zeros(6)
  for inds,L in [([0,2],lc),([1,3],ld)]:
   for ii in range(2):
    for jj in range(2):PS[inds[ii],inds[jj]]=L*G[ii,jj]
  PS[4,4]=lc*ld;PK[0,0]=G.det();PK[5,5]=lc*ld
  for inds,L in [([1,3],lc),([2,4],ld)]:
   for ii in range(2):
    for jj in range(2):PK[inds[ii],inds[jj]]=L*G[ii,jj]
  T=s.diag(PS,PK);Cp=(T*C*T.T).applyfunc(s.expand);us=[Cp[jj,kk]for jj,kk in selected];assert(C.subs(dict(zip(u,us)),simultaneous=True)-Cp).applyfunc(s.expand)==s.zeros(11);return T,us
 x,y,z,w,lc,ld=s.symbols('x y z w lc ld');G=s.Matrix([[x,y],[z,w]]);T,us=action(G);sub=dict(zip(u,us));assert s.expand(H[0].as_expr().subs(sub,simultaneous=True)-G.det()**3*H[0].as_expr())==0
 assert s.Matrix([us[3],us[8]])==G*s.Matrix([e,h])and s.Matrix([us[6],us[9]])==G*s.Matrix([f,j]);assert s.expand(us[1]-G.det()*p)==s.expand(us[5]-G.det()*q)==0
 _,diag_u=action(s.eye(2),lc,ld);assert s.expand(H[0].as_expr().subs(dict(zip(u,diag_u)),simultaneous=True)-(lc*ld)**3*H[0].as_expr())==0
 # The c,d swap preserves H0 and interchanges the two V columns.
 PS=s.zeros(5);PS[1,0]=PS[0,1]=PS[3,2]=PS[2,3]=PS[4,4]=1;PK=s.zeros(6);PK[0,0]=1;PK[2,1]=PK[1,2]=PK[4,3]=PK[3,4]=1;PK[5,5]=-1;Tswap=s.diag(PS,PK);Cp=Tswap*C*Tswap.T;su={uu:Cp[jj,kk]for uu,(jj,kk)in zip(u,selected)};assert(C.subs(su,simultaneous=True)-Cp).applyfunc(s.expand)==s.zeros(11);assert s.expand(H[0].as_expr().subs(su,simultaneous=True)-H[0].as_expr())==0
 # With u1=u5=0, a nonzero V column can always be normalized to (0,1).
 slice_sub={p:0,q:0,e:0,h:1};assert s.expand(expected[24].subs(slice_sub))==aa;assert s.expand(expected[25].subs(slice_sub))==tt**2-2*aa*g+4*v**2
 assert s.factor(H[0].as_expr().subs(slice_sub).subs(aa,0))==-ss*tt*(-2*r-2*v+ss+tt)
 for eps in [1,-1]:
  assert s.expand(expected[20].subs(slice_sub).subs({aa:0,tt:-2*eps*s.I*v})+2*(1+eps*s.I)*v*(ss-2*eps*s.I*r))==0
 assert all(s.expand(expected[k].subs(slice_sub)-target)==0 for k,target in zip([21,22,23],[f*(r+v),f*g,f*(ss-tt)]))
 print('FULL_COEFFICIENT_ACTION_AND_EXHAUSTIVE_BRANCH_REDUCTION_PASS',flush=True)
 # Full original 11-column relation matrix is used: rank upper bounds extend
 # to every specialization because all 43-minors are polynomial identities.
 r0,v0,g0,f0,j0=s.symbols('r v g f j');bad=[]
 for eps in [1,-1]:
  for name,vals,vars_ in [('B',[0,0,-2*eps*s.I*v0,0,-2*eps*s.I*v0,0,f0,0,1,j0,-v0,v0],[v0,f0,j0]),('C',[0,0,2*eps*s.I*r0,0,-2*eps*s.I*v0,0,0,g0,1,j0,r0,v0],[r0,v0,g0,j0])]:
   BB=B.subs(dict(zip(u,vals)),simultaneous=True);FF=(Z*BB).applyfunc(s.expand);dom=s.QQ_I.frac_field(*vars_);rB=len(DomainMatrix.from_Matrix(BB).convert_to(dom).rref()[1]);TT=s.kronecker_product(s.eye(4),FF).row_join(s.kronecker_product(FF,s.eye(4)));r3=len(DomainMatrix.from_Matrix(TT).convert_to(dom).rref()[1]);assert rB==6 and r3==42;bad.append({'case':name,'sign':eps,'coefficients':list(map(str,vals)),'field_variables':list(map(str,vars_)),'generic_B_rank':rB,'degree3_rank':r3});print('UNIVERSAL_BAD_SLICE_RANK_PASS',name,eps,r3,flush=True)
 # Positive branch u1 or u5 nonzero: p*q=t^2/2, and H0!=0 forces p,t!=0.
 pp0,tt0=s.symbols('p t');vals=[0,pp0,tt0,0,tt0,tt0**2/(2*pp0),0,0,0,0,0,0];sub=dict(zip(u,vals));BB=B.subs(sub,simultaneous=True);B0=BB.subs({pp0:1,tt0:2});Pnorm,_=action(s.eye(2),s.S.One,2*pp0/tt0);assert(Pnorm*BB*Pnorm.T/pp0-B0).applyfunc(s.cancel)==s.zeros(11);assert s.cancel(H[0].as_expr().subs(sub,simultaneous=True)+tt0**3)==0
 FF=Z*B0;R=DomainMatrix.from_Matrix(FF.T).convert_to(s.QQ_I).rref()[0].to_Matrix()[:6,:].T;piv=[1,2,3,6,7,11];assert R[piv,:]==s.eye(6)and(FF-R*FF[piv,:]).applyfunc(s.expand)==s.zeros(16,11);assert B0.rank()==6
 sig=s.Matrix([[0,(s.I-1)/2],[s.I-1,0]]);assert(sig**2+s.I*s.eye(2)).applyfunc(s.expand)==s.zeros(2)
 def contained(F0):assert(F0-R*F0[piv,:]).applyfunc(s.cancel)==s.zeros(16,F0.cols)
 k,l=s.symbols('k l');GG=s.diag(G,k,k);contained(s.kronecker_product(GG,GG)*R);swap=s.diag(s.eye(2),s.Matrix([[0,1/s.sqrt(2)],[s.sqrt(2),0]]));assert swap**2==s.eye(4);contained(s.kronecker_product(swap,swap)*R)
 residual=[]
 for GG,fac in [(s.diag(s.eye(2),k,l),k-l),(s.diag(s.eye(2),s.Matrix([[0,l],[k,0]])),k-2*l)]:
  F0=s.kronecker_product(GG,GG)*R;res=(F0-R*F0[piv,:]).applyfunc(s.expand);co=[s.cancel(z/fac)for z in res if z];assert co and all(not z.free_symbols for z in co);residual.append(str(fac))
 for rows in [[2,6,8,9],[3,7,12,13]]:assert R[[j for j in range(16)if j not in rows],:].rank()==6
 print('POSITIVE_SWAP_CLASS_ORE_AUT_AND_NONISOMORPHISM_PASS',flush=True)
 report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Complete scalar-quarter edge H_ab!=0 chart: matrix component plus one additional swap-Ore class. Also H_ab=0 implies H_cd=0.','pf_indices':indices,'primitive_cubics':list(map(lambda h0:str(h0.as_expr()),H)),'coverage_generators':list(map(str,expected)),'coverage_powers':proof['powers'],'boundary_identity':'H_cd^4 belongs to (all Pf8,H_ab)','GL2_H_ab_weight':'det(G)^3; c,d scalings contribute (lc*ld)^3','bad_slices':bad,'positive_coefficients':list(map(str,vals)),'positive_relation_basis':R.tolist(),'positive_Ore_sigma':sig.tolist(),'positive_automorphisms':'GL2 x Gm x C2; normalized c,d exchange has order2','diagonal_and_exchange_conditions':residual,'separation':'Swap class has R intersection (Wc+cW)=R intersection (Wd+dW)=0; matrix family has dimension2 in each.','limitations':['H_ab=H_cd=0 edge cross chart remains open; no full edge-support classification yet.','Generic six-edge coefficients, other base configurations, c0 and global strata remain open.','Independent audit and novelty search remain pending.']}
 (ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2,default=str)+'\n');print('PASS: complete nonzero-line edge chart, exact coverage and all degenerate slices')
if __name__=='__main__':main()
