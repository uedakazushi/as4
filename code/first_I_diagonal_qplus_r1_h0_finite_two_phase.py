"""All-closed qplus/r=uA=1/h=0 source: two normalized phase points at most.

Only actual physical coordinates and a monic quadratic in the phase X are
used. Original k stays in QQ[k]/(k^2+2*k-1), with every conjugate retained.
"""
import itertools,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,primitive,finish
from first_I_reflected_regular_points import archive
INPUT='research_inputs/first_I_diagonal_qplus_r1_h0_leading_norm_seven_positive_weights_and_closed_H_univariate_positive_GCD.json.gz'

def physical_closed_source(previous):
 st=time.monotonic();signal.alarm(120);old=arithmetic(('n','u','A','C','k'));on,ou,oA,oC,ok=old.C.gens();f=ok*ok+2*ok-1;a=arithmetic(('n','u','r','l','k'));n,u,r,l,k=a.C.gens();J=a.bound(r*n*n+((r+1)*l-r*r-4*r-1)*n+l*l-3*(r+1)*l+3*(r*r+r+1));a.units=[u,u-1,u+1,u*u+1,r,l,J,n,n-1,n+1,n-3,k,k-1,k+1];records=[]
 originalJ=fmpq_mpoly(previous['fresh_actual_original_main_P_beta_square_linear_AS_unit_and_qplus_closed_parameter_units']['actual_qplus_closed_new_parameter_AS_unit_J'],old.C);backJ=old.z
 for mo,v in J.to_dict().items():
  T=old.bound(old.C.constant(v)*on**int(mo[0])*ou**int(mo[1]+mo[2])*oA**int(mo[2])*ok**int(mo[4]));T=old.pmul(T,(ou*(oA+oC)+1)**int(mo[3]));backJ=old.bound(backJ+T)
 assert backJ==originalJ
 src=previous['fresh_all15_literal_original_Q_in_physical_beta_unit_phase']['all15_literal_original_Q_in_physical_unit_phase']
 for rec in src:
  signal.alarm(120);idx=rec['owner'];reduced={};reductions=[]
  for mo,text in rec['actual_x0_x1_x2_b_quadric']:
   P=old.bound(fmpq_mpoly(text,old.C));Q,R=divmod(P,f);assert old.bound(old.pmul(Q,f)+R)==P;reduced[tuple(mo)]=R;reductions.append({'phase_monomial':mo,'full_qplus_quotient':str(Q)})
  shift=max([0]+[int(mo[2])+int(mo[3])-int(mo[1])for P in reduced.values()for mo in P.to_dict()]);mapped={}
  for mo,P in reduced.items():
   if not P:continue
   ans=a.z
   for j in range(int(P.degrees()[3])+1):
    U=a.bound(a.C.from_dict({(int(mm[0]),int(mm[1])-int(mm[2])-int(mm[3])+shift,int(mm[2]),0,int(mm[4])):v for mm,v in P.to_dict().items()if int(mm[3])==j}));ans=a.bound(ans+a.pmul(U,(l-r-1)**j))
   back=old.z
   for j in range(int(ans.degrees()[3])+1):
    U=old.bound(old.C.from_dict({(int(mm[0]),int(mm[1])+int(mm[2]),int(mm[2]),0,int(mm[4])):v for mm,v in ans.to_dict().items()if int(mm[3])==j}));back=old.bound(back+old.pmul(U,(ou*(oA+oC)+1)**j))
   assert back==old.pmul(ou**shift,P);mapped[mo]=ans
  before=dict(mapped);U=a.o
  if mapped:
   for un in a.units:
    while all(not P%un for P in mapped.values()):mapped={m:a.bound(P//un)for m,P in mapped.items()};U=a.pmul(U,un)
   for m,P in mapped.items():assert a.pmul(P,U)==before[m]
  assert sum(len(P.to_dict())for P in mapped.values())<=100000
  assert all(not int(mm[1])%2 for P in mapped.values()for mm in P.to_dict())
  records.append({'owner':idx,'actual_positive_qplus_reductions':reductions,'known_u_clear_power':shift,'actual_removed_proved_closed_AS_unit_content':str(U),'actual_physical_r_l_Q':[[list(m),str(P)]for m,P in sorted(mapped.items())],'all_full_backward_maps_exact':True})
 assert len(records)==15
 return finish(a,st,{'records':records,'actual_J_in_r_l':str(J),'J_graph_full_backward_exact':True,'all_u_exponents_even':True,'backward_native_products':old.products,'backward_native_max_degrees':old.maxdegrees,'backward_native_max_bits':old.maxbits})

class Closed:
 def __init__(self,units=None):
  self.a=a=arithmetic(('n','s','r','l','k'));self.n,self.s,self.r,self.l,self.k=a.C.gens();n,s,r,l,k=a.C.gens();self.f=k*k+2*k-1;a.units=units or [n,n-1,n+1,n-3,s,s-1,s+1,l,n+l-3];basebound=a.bound
  def bound(P):
   P=basebound(P)
   for m in P.to_dict():assert 2*int(m[1])+int(m[2])+int(m[3])<=100 and int(m[2])+int(m[3])<=100
   return P
  a.bound=bound
 def red(self,P):
  a=self.a;k=self.k;f=self.f
  while P and P.degrees()[4]>=2:
   d=int(P.degrees()[4]);W=a.pmul(coefficient(a,P,4,d),k**(d-2));before=P;P=a.bound(P-a.pmul(W,f));assert a.bound(P+a.pmul(W,f))==before
  return P
 def norm(self,F):return self.a.norm(self.red(F[0]),F[1])
 def mul(self,F,G):return self.norm(self.a.mul(F,G))
 def add(self,F,G):return self.norm(self.a.add(F,G))
 def sub(self,F,G):return self.norm(self.a.sub(F,G))
 def fieldnorm(self,P):
  a=self.a;P=self.red(P);p0=coefficient(a,P,4,0);p1=coefficient(a,P,4,1);conj=a.bound(p0-2*p1-a.pmul(p1,self.k));N=self.red(a.pmul(P,conj));assert not any(m[4]for m in N.to_dict());return N,conj
 def unit(self,P):
  if not P:return False
  N,_=self.fieldnorm(P)
  try:self.a.unit(N);return True
  except AssertionError:return False
 def inv(self,F):
  a=self.a;N,C=self.fieldnorm(F[0]);a.unit(N);a.unit(F[1]);return self.norm((a.pmul(C,F[1]),N))
 def normalize(self,row,weights):
  a=self.a;D=a.o
  for F in row:D=a.pmul(D//D.gcd(F[1]),F[1])
  a.unit(D);NN=[a.pmul(F[0],D//F[1])for F in row];G=a.z
  for P in NN:
   for h in range(2):G=G.gcd(coefficient(a,P,4,h))
  U=a.o
  for un in a.units:
   while G and not G.is_constant()and not G%un:G=a.bound(G//un);U=a.pmul(U,un)
  a.unit(U);scale=a.norm(D,U);new=[a.poly(a.bound(P//U))for P in NN]
  for F,H in zip(row,new):assert self.mul(F,scale)==H
  return new,[self.mul(scale,F)for F in weights]
 def gauss(self,O):
  a=self.a;R=[row[:]for row in O];size=len(O);width=len(O[0]);W=[[a.O if i==j else a.Z for j in range(size)]for i in range(size)];rank=0;piv=[];owners=list(range(size))
  for i in range(size):R[i],W[i]=self.normalize(R[i],W[i])
  while rank<width:
   choices=[]
   for i in range(rank,size):
    for j in range(width):
     if j not in piv and R[i][j][0]and self.unit(R[i][j][0]):choices.append(((len(R[i][j][0].to_dict())+len(R[i][j][1].to_dict()),j,i),i,j))
   if not choices:break
   _,i,j=min(choices);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];owners[rank],owners[i]=owners[i],owners[rank];iv=self.inv(R[rank][j]);R[rank]=[self.mul(F,iv)for F in R[rank]];W[rank]=[self.mul(F,iv)for F in W[rank]]
   for i in range(size):
    if i==rank or not R[i][j][0]:continue
    val=R[i][j];R[i]=[self.sub(F,self.mul(val,G))for F,G in zip(R[i],R[rank])];W[i]=[self.sub(F,self.mul(val,G))for F,G in zip(W[i],W[rank])];R[i],W[i]=self.normalize(R[i],W[i])
   piv.append(j);rank+=1
  for i in range(rank):
   for j in range(width):
    v=a.Z
    for h in range(size):v=self.add(v,self.mul(W[i][h],O[h][j]))
    assert v==R[i][j]
  return R,W,rank,piv,owners

def r_one_and_h_zero(source):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();old=arithmetic(('n','u','r','l','k'));mons=sorted({tuple(m)for rec in source['records']for m,t in rec['actual_physical_r_l_Q']});assert len(mons)==9;O=[]
 for rec in source['records']:
  dd={}
  for mo,text in rec['actual_physical_r_l_Q']:
   P=fmpq_mpoly(text,old.C);D={};oldD={}
   for mm,v in P.to_dict().items():
    assert not mm[1]%2;key=(int(mm[0]),int(mm[1])//2,0,int(mm[3]),int(mm[4]));D[key]=D.get(key,0)+v;oldkey=(int(mm[0]),int(mm[1]),0,int(mm[3]),int(mm[4]));oldD[oldkey]=oldD.get(oldkey,0)+v
   P=a.bound(a.C.from_dict(D));back=old.bound(old.C.from_dict({(int(m[0]),2*int(m[1]),0,int(m[3]),int(m[4])):v for m,v in P.to_dict().items()}));assert back==old.C.from_dict(oldD);dd[tuple(mo)]=a.poly(P)
  O.append([dd.get(m,a.Z)for m in mons])
 J=fmpq_mpoly(source['actual_J_in_r_l'],a.C);assert sum((coefficient(a,J,2,j)for j in range(int(J.degrees()[2])+1)),a.z)==(n+l-3)**2
 anchor=O[10];lookup={m:j for j,m in enumerate(mons)};lead=c.mul(anchor[lookup[(0,1,1,0)]],a.norm(a.o,4*s));assert c.unit(lead[0]);a.unit(lead[1]);assert anchor[lookup[(1,0,1,0)]]==c.mul(lead,a.poly(2*(s*s-1)));assert anchor[lookup[(0,0,1,1)]]==c.mul(lead,a.poly(3*s+1))
 R,W,rank,piv,owners=c.gauss(O);assert rank==1 and owners[0]==10
 alpha=a.norm(-(s*s-1),2*s);delta=a.norm(-(3*s+1),4*s);z0=(1,0,0);z2=(0,1,0);zb=(0,0,1);forms=[{z0:a.O},{z0:alpha,zb:delta},{z2:a.O},{zb:a.O}];rows=[]
 for oldrow in R:
  out={}
  for mo,F in zip(mons,oldrow):
   if not F[0]:continue
   i,j=[h for h,e in enumerate(mo)for _ in range(int(e))]
   for m,V in forms[i].items():
    for mm,U in forms[j].items():loc=tuple(x+y for x,y in zip(m,mm));out[loc]=c.add(out.get(loc,a.Z),c.mul(F,c.mul(V,U)))
  rows.append({m:F for m,F in out.items()if F[0]})
 assert not rows[0].get((1,1,0),a.Z)[0]and not rows[0].get((0,1,1),a.Z)[0]
 hmons=sorted({m for row in rows for m in row});assert len(hmons)==5 and(0,2,0)not in hmons;HO=[[row.get(m,a.Z)for m in hmons]for row in rows];HR,HW,hrank,hpiv,howners=c.gauss(HO);assert hrank==0
 return finish(a,st,{'actual_original_nine_phase_monomials':list(map(list,mons)),'actual_r_one_Q_positive_unit_Gauss_weights':[[a.encode(v)for v in row]for row in W],'actual_r_one_necessary_frame':[[a.encode(v)for v in row]for row in R],'actual_r_one_phase_pivot_owner_order':owners,'actual_h_linear_form':'2*(s²-1)*x0+4*s*x1+(3*s+1)*b','actual_h_zero_x1_coefficients_x0_b':[a.encode(alpha),a.encode(delta)],'actual_phase2_monomials':list(map(list,hmons)),'actual_h_zero_known_unit_row_normalization_weights':[[a.encode(v)for v in row]for row in HW],'actual_h_zero_necessary_frame':[[a.encode(v)for v in row]for row in HR],'true_s_u_square_back_maps_exact':True,'actual_r_one_J':'(n+l-3)^2'})

def closed_H_empty(h0,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();H=(s-1)**2+s*l;M=s*n-s*s-s-1;E=(k+1)*s-k+3;C=(k+1)*s*s+2*k*s-k+3;a.units=[n,n-1,n+1,n-3,s,s-1,s+1,M,E];mons=list(map(tuple,h0['actual_phase2_monomials']));oldR=[[a.decode(v)for v in row]for row in h0['actual_h_zero_necessary_frame']];O=[];graph=[]
 for row in oldR:
  assert all(F[1]==a.o for F in row);degree=max([0]+[int(F[0].degrees()[3])for F in row]);rr=[];quotients=[]
  for P,D in row:
   V=a.z
   for j in range(degree+1):V=a.bound(V+a.pmul(coefficient(a,P,3,j),a.pmul((-(s-1)**2)**j,s**(degree-j))))
   before=a.pmul(s**degree,P);assert not(before-V)%H;Q=a.bound((before-V)//H);assert a.bound(a.pmul(Q,H)+V)==before;rr.append(a.poly(V));quotients.append(str(Q))
  O.append(rr);graph.append({'known_s_clear_power':degree,'full_H_graph_positive_quotients':quotients})
 # On H=0, l=-(s-1)^2/s and n+l-3=M/s, all AS units.
 assert c.red(C-a.pmul(s-3*k,E))==14*k and c.red(k*(k+2))==a.o
 raw=O[0];lead=raw[mons.index((2,0,0))];assert not lead[0]
 # The entire Q10 row has a proved-unit multiple of the displayed linear form.
 qconst=raw[mons.index((0,0,2))];qlin=raw[mons.index((1,0,1))];factor=c.norm((qlin[0],a.pmul(qlin[1],-2*(s*s-1)*E)));a.unit(factor[0]);a.unit(factor[1]);assert not c.sub(qconst,c.mul(factor,a.poly(-C)))[0]
 # If E vanished, Q10 and b!=0 would force 14*k=0. Thus E is an AS unit.
 X=a.norm(-C,a.pmul(2*(s*s-1),E));a.unit(X[1]);after=[]
 for row in O:
  out=[a.Z,a.Z]
  for mo,F in zip(mons,row):
   T=F
   for _ in range(mo[0]):T=c.mul(T,X)
   out[mo[1]]=c.add(out[mo[1]],T)
  after.append(out)
 assert not any(v[0]for v in after[0]);R=[];scales=[]
 for row in after:
  D=a.o
  for F in row:D=a.pmul(D//D.gcd(F[1]),F[1])
  a.unit(D);NN=[c.red(a.pmul(F[0],D//F[1]))for F in row];G=a.z
  for P in NN:G=G.gcd(P)
  U=a.o
  for un in a.units:
   while G and not G.is_constant()and not G%un:G=a.bound(G//un);U=a.pmul(U,un)
  a.unit(U);scale=a.norm(D,U);new=[a.poly(a.bound(P//U))for P in NN]
  for F,V in zip(row,new):assert not c.sub(c.mul(F,scale),V)[0]
  R.append(new);scales.append(a.encode(scale))
 selected=[2,3,5];linears=[];lrecords=[]
 for i in selected:
  Ci=R[i][1][0];C1=R[1][1][0];assert R[i][1][1]==R[1][1][1]==a.o
  if Ci==C1:K=a.o
  else:assert Ci==-C1;K=-a.o
  full=a.bound(R[i][0][0]-a.pmul(K,R[1][0][0]));P=full;U=a.o
  for un in a.units:
   while P and not P.is_constant()and not P%un:P=a.bound(P//un);U=a.pmul(U,un)
  P=primitive(a,P);scale=a.bound(full//P);assert a.pmul(P,scale)==full;a.unit(scale);assert P.degrees()[0]==1;linears.append(P);lrecords.append({'row':i,'actual_x2_cancel_multiplier':str(K),'actual_removed_known_unit_and_numeric_content':str(scale)})
 assert list(map(str,linears))==fixed['closed_H_selected_scalar_linears'];resultants=[];rrecords=[]
 for i,j in itertools.combinations(range(3),2):
  F,G=linears[i],linears[j];full=a.bound(c.red(a.pmul(coefficient(a,F,0,1),coefficient(a,G,0,0)))-c.red(a.pmul(coefficient(a,G,0,1),coefficient(a,F,0,0))));P=full;U=a.o
  for un in a.units:
   while P and not P.is_constant()and not P%un:P=a.bound(P//un);U=a.pmul(U,un)
  P=primitive(a,P);scale=a.bound(full//P);assert a.pmul(P,scale)==full;a.unit(scale);assert not any(m[0]or m[2]or m[3]for m in P.to_dict());resultants.append(P);rrecords.append({'rows':[i,j],'actual_removed_known_unit_and_numeric_content':str(scale)})
 assert list(map(str,resultants))==fixed['closed_H_univariate_scalars'];weights=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['closed_H_positive_gcd_weights']];g=a.bound(fmpq_mpoly(fixed['closed_H_positive_gcd'],a.C));full=a.z
 for W,P in zip(weights,resultants):full=a.bound(full+a.pmul(W,P))
 Q,rem=divmod(full-g,c.f);assert not rem;assert a.bound(a.pmul(Q,c.f)+g)==full;assert g==s+2*k+1;assert c.red(a.pmul(k+1,g))==E;assert c.red((k+1)*(k+1))==2*a.o
 return finish(a,st,{'actual_H_closed_parameter_graph':'s*l+(s-1)^2=0','actual_entire15Q_positive_closed_H_graph_maps':graph,'actual_H_closed_Q10_unit_factor':a.encode(factor),'actual_H_closed_E_AS_unit':str(E),'actual_H_closed_C':str(C),'actual_E_zero_contradiction_C_minus_s_minus3k_E':'14*k','actual_unique_X_on_H_zero':a.encode(X),'actual_all15_after_X_necessary_frame':[[a.encode(v)for v in row]for row in R],'actual_known_unit_row_scales_after_X':scales,'actual_three_linear_n_scalar_necessary':list(map(str,linears)),'actual_positive_linear_n_row_combinations':lrecords,'actual_three_univariate_s_scalar_necessary':list(map(str,resultants)),'actual_positive_univariate_s_row_combinations':rrecords,'actual_literal_positive_GCD_weights':list(map(str,weights)),'actual_full_univariate_positive_identity_f_quotient':str(Q),'actual_positive_GCD_AS_unit':str(g),'all_closed_H_zero_original_AS_empty':True,'H_is_AS_unit_ON_qplus_r1_h0_only':True,'logical_unit_audit':'E itself ASunit by Q10 and C-(s-3k)E=14k; k(k+2)=1. NormE is NEVER inverted or declared ASunit. Literal weights give g=s+2k+1, and (k+1)g=E, (k+1)^2=2 modulo f. Hence g ASunit contradicts all scalar necessities. All actual k conjugates retained.'})

def leading_two_and_phase_graph(h0,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();mons=list(map(tuple,h0['actual_phase2_monomials']));R=[[a.decode(v)for v in row]for row in h0['actual_h_zero_necessary_frame']];cols=[mons.index((1,1,0)),mons.index((0,1,1))];target=a.bound(fmpq_mpoly(fixed['leading_target'],a.C));a.unit(target);W=[[a.Z]*15 for _ in range(2)];total=a.z;norms=[]
 for rec in fixed['leading_seven']:
  i,j=rec['rows'];de=c.sub(c.mul(R[i][cols[0]],R[j][cols[1]]),c.mul(R[i][cols[1]],R[j][cols[0]]));num,den=de;NN,conj=c.fieldnorm(num);P=a.bound(fmpq_mpoly(rec['primitive_norm'],a.C));U=a.bound(NN//P);assert a.pmul(U,P)==NN;a.unit(U);wi=a.bound(fmpq_mpoly(rec['weight'],a.C));total=a.bound(total+a.pmul(wi,P));weight=a.norm(a.pmul(a.pmul(wi,den),conj),a.pmul(target,U));a.unit(weight[1]);terms=[[R[j][cols[1]],a.neg(R[i][cols[1]])],[a.neg(R[j][cols[0]]),R[i][cols[0]]]]
  for h in range(2):
   for row,F in zip([i,j],terms[h]):W[h][row]=c.add(W[h][row],c.mul(weight,F))
  norms.append({'rows':[i,j],'actual_original_leading_determinant':a.encode(de),'actual_full_norm_of_numerator':str(NN),'actual_primitive_norm':str(P),'actual_known_unit_norm_content':str(U),'actual_literal_positive_weight':str(wi)})
 assert total==target;pivot=[]
 for h in range(2):
  row=[]
  for q in range(5):
   val=a.Z
   for i in range(15):
    if W[h][i][0]and R[i][q][0]:val=c.add(val,c.mul(W[h][i],R[i][q]))
   row.append(val)
  pivot.append(row)
 assert [[row[j]for j in cols]for row in pivot]==[[a.O,a.Z],[a.Z,a.O]]
 # Q10 is monic in X on H!=0. H's AS-unit proof is closed_H_empty above.
 H=a.bound((s-1)**2+s*l);a.units.append(H);idx={mo:j for j,mo in enumerate(mons)};lead=R[0][idx[(2,0,0)]];assert lead[1]==a.o and lead[0]==a.bound(-(s*s-1)**2*H/8);a.unit(lead[0]);iv=a.inv(lead);delta=c.mul(a.neg(R[0][idx[(0,0,2)]]),iv);alpha=c.mul(a.neg(R[0][idx[(1,0,1)]]),iv)
 # The second positive row is Y+p0+p1*X+p2*X^2. Reduce using the actual monic quadratic.
 signal.alarm(120);p=pivot[1];p0=p[idx[(0,0,2)]];p1=p[idx[(1,0,1)]];p2=p[idx[(2,0,0)]];y0=a.neg(c.add(p0,c.mul(p2,delta)));y1=a.neg(c.add(p1,c.mul(p2,alpha)));actualY=[[y0,c.mul(y1,delta)],[y1,c.add(y0,c.mul(y1,alpha))]]
 for row in actualY:
  for F in row:a.unit(F[1])
 return finish(a,st,{'actual_phase2_monomials':list(map(list,mons)),'actual_leading_two_columns':cols,'actual_seven_primitive_norms_and_positive_weights':norms,'actual_positive_norm_known_unit_target':str(target),'actual_Q_positive_leading_two_unit_pivot_weights':[[a.encode(v)for v in row]for row in W],'actual_two_leading_unit_pivot_necessary_quadrics':[[a.encode(v)for v in row]for row in pivot],'all10_positive_leading_pivot_coefficients_backchecked':True,'actual_monic_X_quadratic_alpha':a.encode(alpha),'actual_monic_X_quadratic_delta':a.encode(delta),'actual_global_unique_Y_graph_coefficients_one_X':[a.encode(y0),a.encode(y1)],'actual_true_Y_action_on_free_quadratic_basis_one_X':[[a.encode(v)for v in row]for row in actualY],'all_global_graph_denominators_only_proved_AS_units':True,'all_closed_normalized_original_AS_phase_fibres_at_most_two_for_fixed_n_u_l_k':True,'logical_bridge':'Seven actual leading2 minors have numerator norms N_i=knownunit*P_i. Literal QQ positive sum w_iP_i=knownunitT gives global leading right inverse by embedded 2x2 adjugates times conjugate(numerator)*denominator/(T*content); no individual minor/norm inverse. All10 coefficients verified from original15 Q. Its second row gives Y polynomial in X; closedH empty makes Q10 a genuine monic quadratic X²=alpha X+delta over the localized original parameter ring. Unique Y and at most2 normalized X points for each fixed n,u,l,k. Free rank2 reference algebra, AS is only a necessary sublocus and need not be flat/rank2/nonempty.'})

CUBIC_INPUT='research_inputs/first_I_diagonal_qplus_r1_h0_binary_three_determinant_leading_cubic_positive_s_unit_weights.json.gz'

def binary_global_monic_n(h0,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();H=(s-1)**2+s*l;a.units.append(H);R=[[a.decode(v)for v in row]for row in h0['actual_h_zero_necessary_frame']];O=[R[0]];combinations=[{'row':0,'subtract_row1_multiplier':None}]
 for i in [2,3,5]:
  K=1 if R[i][1]==R[1][1]else-1;assert R[i][1]==c.mul(a.poly(a.C.constant(K)),R[1][1])and R[i][3]==c.mul(a.poly(a.C.constant(K)),R[1][3]);row=[c.sub(F,c.mul(a.poly(a.C.constant(K)),G))for F,G in zip(R[i],R[1])];assert not row[1][0]and not row[3][0];O.append(row);combinations.append({'row':i,'subtract_row1_multiplier':K})
 cols=[0,2,4];B=[];scales=[]
 for row in O:
  rr,WW=c.normalize([row[j]for j in cols],[a.O]);assert all(F[1]==a.o for F in rr);B.append([F[0]for F in rr]);scales.append(a.encode(WW[0]))
 dets=[];records=[]
 for rows in list(itertools.combinations(range(4),3))[:3]:
  M=[B[j]for j in rows];adj=[a.bound(c.red(a.pmul(M[1][1],M[2][2]))-c.red(a.pmul(M[1][2],M[2][1]))),a.bound(c.red(a.pmul(M[0][2],M[2][1]))-c.red(a.pmul(M[0][1],M[2][2]))),a.bound(c.red(a.pmul(M[0][1],M[1][2]))-c.red(a.pmul(M[0][2],M[1][1])))];full=a.z
  for perm in itertools.permutations(range(3)):
   T=a.C.constant((-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3)))
   for i in range(3):T=c.red(a.pmul(T,M[i][perm[i]]))
   full=a.bound(full+T)
  for j in range(3):assert c.red(sum((a.pmul(adj[i],M[i][j])for i in range(3)),a.z))==(full if j==0 else a.z)
  P=full;U=a.o
  for un in a.units:
   while P and not P.is_constant()and not P%un:P=a.bound(P//un);U=a.pmul(U,un)
  a.unit(U);assert a.pmul(P,U)==full;assert P.degrees()[0]==3;dets.append(P);records.append({'rows':list(rows),'actual_full_binary_three_determinant':str(full),'actual_positive_adjugate_first_row':list(map(str,adj)),'actual_removed_known_unit_content':str(U),'actual_primitive_n_cubic_necessary':str(P)})
 assert list(map(str,dets))==fixed['expected_three_primitive_binary_determinants'];weights=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_cubic_leading_positive_weights']];full=a.z;lc=a.z
 for W,P in zip(weights,dets):full=a.bound(full+c.red(a.pmul(W,P)));lc=a.bound(lc+c.red(a.pmul(W,coefficient(a,P,0,3))))
 assert lc==s and coefficient(a,full,0,3)==s;coefs=[a.norm(coefficient(a,full,0,j),s)for j in range(4)];assert coefs[3]==a.O
 for F in coefs:assert not any(m[0]or m[2]for m in F[0].to_dict());a.unit(F[1])
 N=[[a.Z,a.Z,a.neg(coefs[0])],[a.O,a.Z,a.neg(coefs[1])],[a.Z,a.O,a.neg(coefs[2])]]
 return finish(a,st,{'actual_binary_phase_columns_b2_x0b_x02':cols,'actual_four_positive_binary_source_combinations':combinations,'actual_four_known_unit_binary_source_scales':scales,'actual_four_binary_original_necessary_coefficient_rows':[[str(P)for P in row]for row in B],'actual_three_positive_binary_adjugate_determinant_necessary_polynomials':records,'actual_literal_QQ_k_s_cubic_leading_weights':list(map(str,weights)),'actual_positive_cubic_leading_known_unit_target':str(lc),'actual_positive_n_cubic_before_s_division':str(full),'actual_monic_n_cubic_coefficients_n0_n1_n2_n3':[a.encode(F)for F in coefs],'actual_true_n_action_on_free_cubic_basis_one_n_n2':[[a.encode(F)for F in row]for row in N],'all_original_AS_in_branch_satisfy_global_monic_n_cubic':True,'logical_bridge':'Fouractualbinaryquadratics fromQ0,Q2+Q1,Q3-Q1,Q5+Q1. Each3x3adjugatefirstrowbackcheckedall3columns givesdet*b² aspositiveoriginalnecessarycombination. Onlyknownunitcontentremoved; firstthreeprimitivedetsareactualn3. LiteralQQ[k,s]/f LCweights giveunit s, so weightedpositivecubic/s ismonicn3 withcoefficientsinpurebaseQQ[s,l,k]/f localizedonlypurebaseunits. No unknownLC inverted, all itsclosedzeroscovered.'})

def combined_six_reference_actions(graph,cubic):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();a.units=[s,s-1,s+1,l,(s-1)**2+s*l];co=[a.decode(F)for F in cubic['actual_monic_n_cubic_coefficients_n0_n1_n2_n3']];alpha=a.decode(graph['actual_monic_X_quadratic_alpha']);delta=a.decode(graph['actual_monic_X_quadratic_delta']);assert co[3]==a.O
 for F in co+[alpha,delta]:a.unit(F[1]);assert F[1].degrees()[0]<=0
 for F in[alpha,delta]:assert F[0].degrees()[0]<=1
 N=[[a.decode(F)for F in row]for row in cubic['actual_true_n_action_on_free_cubic_basis_one_n_n2']];powv=[[a.O,a.Z,a.Z],[a.Z,a.O,a.Z],[a.Z,a.Z,a.O],[a.neg(F)for F in co[:3]]];X=[[a.Z for _ in range(6)]for _ in range(6)];NN=[[a.Z for _ in range(6)]for _ in range(6)]
 for block in range(2):
  for i in range(3):
   for j in range(3):NN[3*block+i][3*block+j]=N[i][j]
 for j in range(3):
  X[3+j][j]=a.O
  for block,F in enumerate([delta,alpha]):
   for d in range(2):
    V=a.norm(coefficient(a,F[0],0,d),F[1])
    for i in range(3):X[3*block+i][3+j]=c.add(X[3*block+i][3+j],c.mul(V,powv[j+d][i]))
 def mm(A,B):
  return[[a.total(c.mul(A[i][h],B[h][j])for h in range(len(B))if A[i][h][0]and B[h][j][0])for j in range(len(B[0]))]for i in range(len(A))]
 def reduced(A):return[[c.norm(F)for F in row]for row in A]
 assert reduced(mm(NN,X))==reduced(mm(X,NN));AM=[[a.Z for _ in range(6)]for _ in range(6)];DM=[[a.Z for _ in range(6)]for _ in range(6)]
 for matrix,F in[(AM,alpha),(DM,delta)]:
  f0=a.norm(coefficient(a,F[0],0,0),F[1]);f1=a.norm(coefficient(a,F[0],0,1),F[1])
  for i in range(6):
   for j in range(6):matrix[i][j]=c.add(f0 if i==j else a.Z,c.mul(f1,NN[i][j]))
 XX=reduced(mm(X,X));AX=reduced(mm(AM,X))
 for i in range(6):
  for j in range(6):assert not c.sub(XX[i][j],c.add(AX[i][j],DM[i][j]))[0]
 N2=reduced(mm(N,N));N3=reduced(mm(N2,N))
 for i in range(3):
  for j in range(3):assert not c.add(c.add(c.add(N3[i][j],c.mul(co[2],N2[i][j])),c.mul(co[1],N[i][j])),co[0]if i==j else a.Z)[0]
 return finish(a,st,{'actual_free_six_reference_basis':['1','n','n²','X','nX','n²X'],'actual_true_original_n_action':[[a.encode(F)for F in row]for row in NN],'actual_true_phase_X_action':[[a.encode(F)for F in row]for row in X],'all36_n_X_commutation_coefficients_exact':True,'all36_monic_X_quadratic_action_coefficients_exact':True,'all9_monic_n_cubic_action_coefficients_exact':True,'actual_pure_parameter_base_units':['s','s-1','s+1','l','(s-1)^2+s*l'],'all_normalized_AS_in_branch_at_most_six_for_fixed_u_l_k':True,'logical_base_warning':'Free6 reference tower overpureparameterbase beforeinverting n/n±1/n-3/M. GlobalYgraphdefinedafterthoseASunitlocalizations; doNOTassertthatlocalizedreference orASlocusisfree6/flat/nonempty. ASnecessarysubschemehasatmost6 geometric(n,X,Y)pointsforfixedu,l,k, andatmost12includingbothurootsforfixeds,l,k.'})
