"""Global Sunit Laurent necessity from original odd ranks and quadratic Cramer identities.

The coefficient open is xy!=1, x^3!=y^3, Delta!=0; Hroot is supplied
by the preceding theorem. No resonant-curve equation is imposed.
"""
from pathlib import Path
import time,itertools
from flint import fmpq_mpoly_ctx
from first_I_resonant_Sunit_marked_root_necessity import sources_from_original

def verify_Sunit_global_Laurent_normal_form(root):
 st=time.monotonic();old=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));raw,P=sources_from_original(root,old)
 c=fmpq_mpoly_ctx.get(('f','j','p','E','I','H','C','y'));f,j,p,E,I,H,C,y=c.gens();z=c.constant(0);o=c.constant(1);unit=H*I-1;red=lambda q:divmod(q,unit)[1]
 x=I+y*H-H*H;A=2*H*(y-2*H-C)-2*E;D=E-H*C;w=H*y*y-4*H**3-2*H*(H+y)*C-3-2*H*E
 DH=2*H**3-H*H*y+1;K0=H**3-2*H*H*y+H*y*y-4
 assert not red(H**3*(x*x*y*y-4*x**3-4*y**3+18*x*y-27)-K0*DH*DH)
 assert not red(x*y-1-(y-H)*(H*H*y+1)*I)
 assert not red(x-H*y+(H**3-1)*I)
 Q=[red(q.compose(A,H,C,D,f,j,p,w,x,y))for q in raw[:30]];PP=red(P.compose(A,H,C,D,f,j,p,w,x,y));ids=[0,2,4,5,6,14]
 M=[[q.compose(o,z,z,E,I,H,C,y),q.compose(z,o,z,E,I,H,C,y),q.compose(z,z,o,E,I,H,C,y)]for q in [Q[k]for k in ids]]
 assert all(not red(row[0]+row[1]*I*I+2*I*row[2])for row in M)
 def clear(q,Ipos=4,Hpos=5,ctx=c):
  if not q:return 0,q
  power=max(ex[Ipos]for ex in q.monoms());out=ctx.constant(0)
  for ex,a in q.to_dict().items():ee=list(ex);ee[Hpos]+=power-ee[Ipos];ee[Ipos]=0;out+=ctx.from_dict({tuple(ee):a})
  assert not divmod(ctx.gens()[Hpos]**power*q-out,ctx.gens()[Hpos]*ctx.gens()[Ipos]-1)[1]
  return int(power),out
 def cross(a,b):return [red(a[1]*b[2]-a[2]*b[1]),red(a[2]*b[0]-a[0]*b[2]),red(a[0]*b[1]-a[1]*b[0])]
 for a,b in itertools.combinations(M,2):
  v=cross(a,b);assert not red(v[1]-v[0]*I*I)and not red(v[2]-2*I*v[0])
 F2=2*E*H*H+4*H**4+2*H**3*C-2*H**3*y-H*H*C*y+2*H+C
 K1=(H+C)*(E+2*H*H+H*C-H*y)+1;W=4*H**3+2*H*H*C-H*H*y-1
 assert clear(cross(M[0],M[1])[0])[1]==2*(H-y)*F2
 assert clear(cross(M[0],M[2])[0])[1]==-2*(H-y)*H*H*K1
 assert clear(cross(M[0],M[3])[0])[1]==-2*C*(H-y)*W
 # Rank below two and C!=0 would force C=0 by three original minors.
 C0=(-4*H**3+H*H*y+1)*I*I/2
 E0=red(-2*H*H-H*C0+H*y+C0*y/2-I-C0*I*I/2)
 assert not red(F2.compose(f,j,p,E0,I,H,C0,y))
 k=red(K1.compose(f,j,p,E0,I,H,C0,y));power,k=clear(k)
 assert k==(H*H*y+1)*(2*H**3-H*H*y+1)*(4*H**3-H*H*y-1)/8
 rank_one_Cunit_power=power
 # Remaining rank-one branch C=0, E=-H derivative. Solve Q0 for j.
 rc=fmpq_mpoly_ctx.get(('f','p','I','H','y'));ff,pp,ii,hh,yy=rc.gens();zz=rc.constant(0);rr=lambda q:divmod(q,hh*ii-1)[1]
 xx=ii+yy*hh-hh*hh;aa=2*ii;dd=-ii-2*hh*hh+hh*yy;ww=hh*yy*yy-2*hh*hh*yy-1
 jj=rr((hh-yy)*ff/2+(hh*xx+1)*pp*ii/4)
 RQ=[rr(q.compose(aa,hh,zz,dd,ff,jj,pp,ww,xx,yy))for q in raw[:30]];RP=rr(P.compose(aa,hh,zz,dd,ff,jj,pp,ww,xx,yy))
 DH=2*hh**3-hh*hh*yy+1;K0=hh**3-2*hh*hh*yy+hh*yy*yy-4;S=2*hh*(3*hh-yy)*ff+(hh**3-hh*hh*yy+2)*pp
 power,RPC=clear(RP,2,3,rc);assert 4*RPC==DH*S*S;rank_one_P_power=power
 # Three exact original quadrics give a unit Cramer determinant, but S²=0.
 mons=[(2,0),(1,1),(0,2),(0,0)];rows=[];row_powers=[]
 for k in [1,3,7]:
  power,q=clear(RQ[k],2,3,rc);row_powers.append(power);assert all(ex[:2]in mons and ex[2]==0 for ex in q.monoms());row=[]
  for m in mons:row.append(rc.from_dict({(0,0)+ex[2:]:a for ex,a in q.to_dict().items()if ex[:2]==m}))
  rows.append(row)
 def det3(a):return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])-a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])+a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0])
 assert row_powers==[1,1,2]
 mat=[r[:3]for r in rows];det=det3(mat)
 assert det==2*(hh**3-1)*K0*DH*hh*hh*(hh-yy)**2/3
 nums=[]
 for column in range(3):
  a=[row[:]for row in mat]
  for k in range(3):a[k][column]=-rows[k][3]
  nums.append(det3(a))
 sf=2*hh*(3*hh-yy);sp=hh**3-hh*hh*yy+2
 assert sf*sf*nums[0]+2*sf*sp*nums[1]+sp*sp*nums[2]==zz
 # Rank exactly two gives the standard odd vector; now exclude E!=0.
 standard=[red(q.compose(f,f*I*I,2*f*I,E,I,H,C,y))for q in Q]
 LE=2*E*H+5*H**3+4*H*H*C-2*H*H*y+1
 assert red(standard[3]-H*H*standard[1]+4*E*LE)==z
 branchE=-(5*H**3+4*H*H*C-2*H*H*y+1)*I/2
 branch=[red(q.compose(f,z,z,branchE,I,H,C,y))for q in standard]
 power,q=clear(branch[1]);a=z;b=z
 for ex,co in q.to_dict().items():assert ex[0]in[0,2];ee=(0,)+ex[1:];v=c.from_dict({ee:co});a+=v if ex[0]else z;b+=v if not ex[0]else z
 assert a==-2*(H-y)*(2*H**3-H*H*y+1)
 assert -b==2*H**3*(4*H*H*C+2*H*H*y+4*H*C*C-H*y*y+3)
 rhs=-b;quad=a*f*f-rhs;phi=branch[11];num=z;quot=z
 for ex,co in phi.to_dict().items():
  n=ex[0]//2;assert n<=1;ee=(ex[0]%2,)+ex[1:];base=c.from_dict({ee:co});num+=base*rhs**n*a**(1-n)
  quot+=base*a**(1-n)*sum(((a*f*f)**(n-1-bb)*rhs**bb for bb in range(n)),z)
 num=red(num);assert not red(a*phi-num-quad*quot)
 power,cleared=clear(num)
 assert cleared==4*(H-y)*(H**3-2*H*H*y+H*y*y-4)*(2*H**3-H*H*y+1)*(5*H**3+4*H*H*C-2*H*H*y+1)
 Ebranch_Q11_power=power
 # The surviving E=0 model has exactly one necessary Q, monic in C.
 model=[red(q.compose(f,f*I*I,2*f*I,z,I,H,C,y))for q in Q]
 qpoly=4*H**4*C*C+(12*H**5-4*H**4*y)*C+10*H**6-7*H**5*y+H**4*y*y+5*H**3-H*H*y+(H-y)*(2*H**3-H*H*y+1)*f*f
 assert not red(H**3*model[1]+2*qpoly)
 qc=fmpq_mpoly_ctx.get(('C','f','I','H','y'));CC,ff,ii,hh,yy=qc.gens();zero=qc.constant(0);unit=hh*ii-1;redq=lambda p:divmod(p,unit)[1]
 im=[ff,zero,zero,zero,ii,hh,CC,yy];monic=redq(qpoly.compose(*im)*ii**4/4);assert monic.leading_coefficient()==1 and monic.monoms()[0]==(2,0,0,0,0)
 assert all(not redq(divmod(q.compose(*im),monic)[1])for q in model[:15])
 return {'status':'PASS_GLOBAL_ORIGINAL_SUNIT_LAURENT_NORMAL_FORM_AND_D_EQUALS_MINUS_HC_ON_COEFFICIENT_OPEN','all_original_sources_rebuilt_without_Gamma':True,'all15_odd_row_pair_cross_standard_kernel_identities':True,'rank_one_Cunit_contradiction_clearing_H_power':rank_one_Cunit_power,'rank_one_Czero_original_Pfaffian_square_H_clearing_power':rank_one_P_power,'rank_one_original_Q1_Q3_Q7_unit_Cramer_and_zero_Psquare':True,'Eunit_Q11_exact_telescope_nonzero_unit_product_H_clearing_power':Ebranch_Q11_power,'all_global_odd_coordinates':'j=f/H²,p=2f/H','all_global_even_coordinates':'D=-HC,A=2H(y-2H-C),w=Hy²-4H³-2H(H+y)C-3','all15Q_equivalent_to_one_monic_C_quadratic':True,'all_Phi_or_AS_sufficiency_claimed':False,'audit_status':'pending','novelty_status':'unsearched','full_AS4_complete':False,'seconds':time.monotonic()-st}
