"""Exclude every crossed z=0 chart of the two-square Segre projection."""
from pathlib import Path
import json
import sympy as s
from verify_cy_one_commutator_segre_two_squares_external import x,g,A,B,C,D,F,U,Km
from verify_cy_one_commutator_segre_split_isotropic import symbolic_relation_rank
ss,tt=s.symbols('ss tt')

def schur(sub,pivot):
 b=B[4,:].subs(sub);assert b[pivot]==1
 T=s.zeros(6,5)
 for col,j in enumerate(i for i in range(6) if i!=pivot):T[j,col]=1;T[pivot,col]=-b[j]
 return (T.T*D.subs(sub)*T).applyfunc(s.expand)

def relation_matrix(sub,pivot):
 return s.Matrix.hstack(U[:,:4]+Km*B[:4,:].T*A.inv(),Km*B[4,:].T,U[:,4]+Km*D[:,pivot]).subs(sub).applyfunc(s.cancel)

def main():
 root=Path(__file__).resolve().parents[1];positions=[];GB={}
 for name,vv,ww,uu,pivot in [('both',1,1,0,2),('one',1,0,0,2),('only_u',0,0,1,1)]:
  sub={x[9]:ss,x[10]:uu,x[11]:vv,x[12]:ww,x[13]:0,x[14]:tt}
  G=s.groebner(list(schur(sub,pivot)),g,*x[:9],ss,tt,domain=s.QQ,order='grevlex');GB[name]=G
  positions.append({'name':name,'beta':[str(v) for v in B[4,:].subs(sub)],'order':'grevlex','ring':'QQ[gamma,x0,...,x8,s,t]','groebner_basis':[str(v.as_expr()) for v in G.polys]})
 for f in [g,ss+tt,tt*tt-1]:assert GB['both'].reduce(f)[1]==0
 for f in [g*g,ss*ss,tt*(tt*tt-1)]:assert GB['one'].reduce(f)[1]==0
 for f in [g*g,ss**3,tt**3]:assert GB['only_u'].reduce(f)[1]==0
 zero={v:s.Integer(0) for v in x};zero[g]=0
 M=s.Matrix([[x[0],x[1],x[2]],[x[3],x[5],x[6]],[x[4],x[7],x[8]]])
 from itertools import combinations
 minors=[M[list(rr),list(cc)].det() for rr in combinations(range(3),2) for cc in combinations(range(3),2)]
 norm=x[0]*x[8]-x[1]*x[7]-x[3]*x[6]+x[5]**2-s.Rational(1,16)
 GM=s.groebner(minors+[norm],*x[:9],domain=s.QQ,order='grevlex')
 for name,ext in [('both',{x[9]:-1,x[11]:1,x[12]:1,x[14]:1}),('one_t1',{x[11]:1,x[14]:1})]:
  sub={**{x[i]:0 for i in range(9,15)},g:0,**ext};SC=schur(sub,2);G=s.groebner(list(SC),*x[:9],domain=s.QQ,order='grevlex')
  assert all(G.reduce(v)[1]==0 for v in minors+[norm])
  assert all(GM.reduce(v)[1]==0 for v in SC)
 one0={**{x[i]:0 for i in range(9,15)},g:0,x[11]:1};SC=schur(one0,2)
 G=s.groebner(list(SC),*x[:9],domain=s.QQ,order='grevlex')
 expected=[x[i] for i in [1,4,5,7,8]]+[16*x[3]*x[6]+1]
 GE=s.groebner(expected,*x[:9],domain=s.QQ,order='grevlex')
 assert all(G.reduce(v)[1]==0 for v in expected) and all(GE.reduce(v)[1]==0 for v in SC)
 only={**{x[i]:0 for i in range(9,15)},g:0,x[10]:1};SC=schur(only,1)
 G=s.groebner(list(SC),*x[:9],domain=s.QQ,order='grevlex')
 for f in [x[1]*x[8]-x[2]*x[7],x[3]*x[8]-x[4]*x[6],x[5]*x[8]-x[6]*x[7],
  x[1]*x[7]-x[2]*x[4]+x[3]*x[6]-x[5]**2+s.Rational(1,16)]:assert G.reduce(f)[1]==0
 G0=s.groebner(list(SC.subs(x[8],0)),*x[:8],domain=s.QQ,order='grevlex')
 for f in [x[6]*x[7],x[2]*x[7],x[4]*x[6],x[1]*x[6]-x[2]*x[5],x[3]*x[7]-x[4]*x[5],
  x[1]*x[7]-x[2]*x[4]+x[3]*x[6]-x[5]**2+s.Rational(1,16)]:assert G0.reduce(f)[1]==0
 p,h,j,k,aa,q,r,bb,cc,nz=s.symbols('p h j k aa q r bb cc nz')
 determinant=h*k-j*j;L=1/(16*determinant);f=L+p*p
 factor={x[0]:f*h,x[1]:f*j,x[2]:f*k,x[3]:p*h,x[4]:h,x[5]:p*j,x[6]:p*k,x[7]:j,x[8]:k}
 u8={x[0]:aa,x[2]:p+q*q/h,x[4]:1/(16*p)+r*r/h,x[5]:q*r/h,x[6]:q,x[7]:r,x[8]:h}
 u8[x[1]]=u8[x[2]]*r/h;u8[x[3]]=u8[x[4]]*q/h
 cases=[('both',{**factor,x[9]:-1,x[11]:1,x[12]:1,x[14]:1},2,[p,h,j,k],42,'h*k-j²!=0; dense chart of the irreducible rank-one factor variety'),
 ('one_t1',{**factor,x[11]:1,x[14]:1},2,[p,h,j,k],42,'h*k-j²!=0; dense chart of the same irreducible variety'),
 ('one_t0',{x[11]:1,x[0]:aa,x[2]:bb,x[3]:nz,x[6]:-1/(16*nz)},2,[aa,bb,nz],43,'nz!=0'),
 ('only_u_x8',{**u8,x[10]:1},1,[aa,p,q,r,h],42,'p*h!=0'),
 ('only_u_x6',{x[10]:1,x[0]:aa,x[2]:bb,x[5]:cc,x[6]:nz,x[1]:bb*cc/nz,x[3]:(cc*cc-s.Rational(1,16))/nz},1,[aa,bb,cc,nz],42,'nz!=0'),
 ('only_u_x7',{x[10]:1,x[0]:aa,x[4]:bb,x[5]:cc,x[7]:nz,x[3]:bb*cc/nz,x[1]:(cc*cc-s.Rational(1,16))/nz},1,[aa,bb,cc,nz],42,'nz!=0'),
 ('only_u_56zero',{x[10]:1,x[0]:aa,x[1]:bb,x[3]:cc,x[2]:nz,x[4]:1/(16*nz)},1,[aa,bb,cc,nz],42,'nz!=0'),
 ('only_u_5plus',{x[10]:1,x[0]:aa,x[1]:bb,x[3]:cc,x[5]:s.Rational(1,4)},1,[aa,bb,cc],40,'all parameters'),
 ('only_u_5minus',{x[10]:1,x[0]:aa,x[1]:bb,x[3]:cc,x[5]:-s.Rational(1,4)},1,[aa,bb,cc],40,'all parameters')]
 ranks=[]
 for name,sub,pivot,variables,rank,domain in cases:
  sub={**zero,**sub};assert schur(sub,pivot).applyfunc(s.cancel)==s.zeros(5),name
  RR=relation_matrix(sub,pivot);den=s.lcm([s.denom(v) for v in RR]);RR=(den*RR).applyfunc(s.cancel)
  rep=symbolic_relation_rank(RR,3,variables);assert rep['generic_rank']==rank,(name,rep['generic_rank'])
  rep.update({'name':name,'domain':domain,'cleared_denominator':str(den),'degree':3,'Hilbert_lower_bound':64-rank});ranks.append(rep)
 # The fixed basis minor is independent of all remaining coefficients in both pivot charts.
 for pivot in [1,2]:
  RC=s.zeros(11,6);RC[:4,:4]=s.eye(4);RC[5:,:4]=B[:4,:].T*A.inv();RC[5:,4]=B[4,:].T;RC[4,5]=1;RC[5:,5]=D[:,pivot]
  rows=[0,1,2,3,4,5+pivot];assert s.expand(RC[rows,:].det())==-B[4,pivot]
 report={'status':'PASS','scope':'S4_11, z=b_bd=0, at least one of u=b_ac,v=b_ad,w=b_bc nonzero.',
 'complete_position_groebner_bases':positions,'rank_one_matrix':str(M),'rank_one_norm_condition':str(norm),
 'rank_one_identity':'M=Lvec*Rvec.T, det(Lsym)*det(Rsym)=1/16; irreducible factor variety, dense chart sufficient for closed rank bounds.',
 'uniform_degree_three_rank_certificates':ranks,
 'conclusion':'All crossed z=0 branches have dim A3>=21, hence none has Hilbert series (1-t)^(-4).',
 'limitations':['The remaining z!=0 candidate surfaces and curve have unproved AS regularity.','Independent audit, novelty search and global classification remain incomplete.']}
 (root/'certificates/cy_one_commutator_two_squares_zero_corner_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
 print('PASS: all crossed z=0 branches excluded, nine uniform degree-three rank bounds')
if __name__=='__main__':main()
