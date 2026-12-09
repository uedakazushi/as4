"""Global nonexceptional parent rank eight and five all-closed kernel charts."""
import itertools,signal,time
from flint import fmpq,fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,primitive,coefficient,finish
INPUT='research_inputs/first_I_diagonal_general_parent_A_D_unit_global_rank8_five_positive_minor_weights.json.gz'

def unit_six_reduction(src,fixed):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('n','u','A','C','k'));n,u,A,c,k=a.C.gens();a.units=[u,u-1,u+1,u*u+1,k-1,k+1,A]
 def dec(co):
  assert not co['imag'];p=lambda row:a.C.from_dict({tuple(m):fmpq(q)for m,q in row});return a.norm(p(co['real']),p(co['den']))
 M=[[dec(c)for c in row]for row in src['actual_parent_matrix']];R=[[v for v in row]for row in M];W=[[a.O if i==j else a.Z for j in range(12)]for i in range(12)];T=[[a.O if i==j else a.Z for j in range(12)]for i in range(12)];rank=0;piv=[];ops=[]
 def unit(P):
  try:a.unit(P);return True
  except AssertionError:return False
 def combination(P,Q,var):
  if not P[0]or not Q[0]or P[0].degrees()[var]!=1 or Q[0].degrees()[var]!=1 or P[1].degrees()[var]>0 or Q[1].degrees()[var]>0:return None
  cp=coefficient(a,P[0],var,1);cq=coefficient(a,Q[0],var,1)
  if not unit(cq):return None
  weight=a.norm(-a.pmul(cp,Q[1]),a.pmul(cq,P[1]));a.unit(weight[1]);new=a.add(P,a.mul(weight,Q))
  if new[0]and unit(new[0]):return weight,new
  return None
 while rank<12:
  choices=[]
  for i in range(rank,12):
   for j in range(12):
    if j not in piv and R[i][j][0]and unit(R[i][j][0]):choices.append(((len(R[i][j][0].to_dict())+len(R[i][j][1].to_dict()),j,i),i,j))
  if not choices:
   chosen=None
   for var in [2,3]:
    for i in range(rank,12):
     for j,l in itertools.permutations([v for v in range(12)if v not in piv],2):
      found=combination(R[i][j],R[i][l],var)
      if found:chosen=('column',i,j,l,found);break
     if chosen:break
    if chosen:break
    for j in range(12):
     if j in piv:continue
     for i,l in itertools.permutations(range(rank,12),2):
      found=combination(R[i][j],R[l][j],var)
      if found:chosen=('row',j,i,l,found);break
     if chosen:break
    if chosen:break
   if chosen is None:break
   kind,at,j,l,(weight,new)=chosen
   if kind=='column':
    for i in range(12):R[i][j]=a.add(R[i][j],a.mul(weight,R[i][l]));T[i][j]=a.add(T[i][j],a.mul(weight,T[i][l]))
    assert R[at][j]==new
   else:
    R[j]=[a.add(p,a.mul(weight,q))for p,q in zip(R[j],R[l])];W[j]=[a.add(p,a.mul(weight,q))for p,q in zip(W[j],W[l])];assert R[j][at]==new
   ops.append({'kind':kind,'index':j,'add_index':l,'weight':a.encode(weight),'resulting_unit':a.encode(new)});None;continue
  _,i,j=min(choices);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];a.unit(R[rank][j][0]);a.unit(R[rank][j][1]);iv=a.inv(R[rank][j]);R[rank]=[a.mul(v,iv)for v in R[rank]];W[rank]=[a.mul(v,iv)for v in W[rank]]
  for i in range(12):
   if i==rank or not R[i][j][0]:continue
   value=R[i][j];R[i]=[a.sub(v,a.mul(value,w))for v,w in zip(R[i],R[rank])];W[i]=[a.sub(v,a.mul(value,w))for v,w in zip(W[i],W[rank])]
  piv.append(j);rank+=1;None
 remaining=[i for i in range(rank,12)if any(v[0]for v in R[i])];None
 def mm(A,B):return [[a.total(a.mul(A[i][h],B[h][j])for h in range(len(B))if A[i][h][0]and B[h][j][0])for j in range(len(B[0]))]for i in range(len(A))]
 assert mm(mm(W,M),T)==R
 assert rank==6 and piv==fixed['expected_six_unit_pivot_columns']and remaining==fixed['expected_remaining_rows']
 for row in W+T+R:
  for v in row:a.unit(v[1])
 return finish(a,st,{'actual_original_M':[[a.encode(v)for v in row]for row in M],'actual_six_pivot_R':[[a.encode(v)for v in row]for row in R],'actual_positive_row_change':[[a.encode(v)for v in row]for row in W],'actual_column_change':[[a.encode(v)for v in row]for row in T],'actual_elementary_Bezout_operations':ops,'actual_pivot_columns':piv,'actual_remaining_rows':remaining,'all144_full_W_M_T_equal_R_coefficients_exact':True,'working_unit_texts':list(map(str,a.units))})

def two_rows_and_positive_unit(six,fixed):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('n','u','A','C','k'));n,u,A,c,k=a.C.gens();a.units=[fmpq_mpoly(v,a.C)for v in six['working_unit_texts']];R=[[a.decode(v)for v in row]for row in six['actual_six_pivot_R']];rows=fixed['expected_independent_remaining_rows'];col=[j for j in range(12)if j not in six['actual_pivot_columns']];assert col==fixed['expected_remaining_columns'];ratios=[]
 for i,j in [(8,6),(11,9)]:
  at=next(q for q in col if R[j][q][0]);ratio=a.mul(R[i][at],a.inv(R[j][at]));a.unit(ratio[0]);a.unit(ratio[1]);assert all(R[i][q]==a.mul(ratio,R[j][q])for q in range(12));ratios.append({'row':i,'base':j,'ratio':a.encode(ratio)})
 clear=[];rowtexts=[]
 for i in rows:
  D=a.o
  for j in col:
   de=R[i][j][1];D=a.pmul(D//D.gcd(de),de)
  a.unit(D);P=[a.pmul(v[0],D//v[1])for j in col for v in[R[i][j]]];G=a.z
  for N in P:G=G.gcd(N)
  a.unit(G);P=[a.bound(N//G)for N in P];clear.append({'row':i,'denominator':str(D),'content_known_AS_unit':str(G)});rowtexts.append(P)
 records=[];lhs=a.z
 for rec in fixed['actual_five_minor_records']:
  i,j=map(col.index,rec['columns']);raw=a.bound(a.pmul(rowtexts[0][i],rowtexts[1][j])-a.pmul(rowtexts[0][j],rowtexts[1][i]));N=raw;U=a.o
  for un in a.units:
   while N and not N.is_constant()and not N%un:N=a.bound(N//un);U=a.pmul(U,un)
  assert a.pmul(N,U)==raw;a.unit(U);Nprim=primitive(a,N);scale=N.leading_coefficient()/Nprim.leading_coefficient();assert a.bound(Nprim*scale)==N;assert str(Nprim)==rec['actual_primitive_minor'];W=a.bound(fmpq_mpoly(rec['actual_positive_QQ_weight'],a.C));lhs=a.bound(lhs+a.pmul(W,Nprim));records.append({**rec,'actual_raw_minor':str(raw),'actual_known_unit_removed':str(U),'actual_numeric_primitive_scale':str(scale)})
 target=a.bound(fmpq_mpoly(fixed['actual_known_unit_target'],a.C));assert target==a.bound(8*A*(u*u+1)*(u*u-1)**2*(k*k-1));a.unit(target);assert lhs==target,'five full QQ minor weights must equal a proved global parameter unit'
 return finish(a,st,{'actual_independent_remaining_rows':rows,'actual_remaining_columns':col,'all_closed_extra_row_unit_ratios':ratios,'actual_row_clearing_and_unit_contents':clear,'actual_two_by_six_rows':[[str(P)for P in row]for row in rowtexts],'actual_five_positive_unit_minor_records':records,'actual_known_unit_target':str(target),'five_full_QQ_minor_weight_identity_exact':True,'original_parent_rank_exactly_eight_at_all_closed_parameters':True})

def all_five_kernel_charts(six,rank):
 assert rank['original_parent_rank_exactly_eight_at_all_closed_parameters'];allrecords=[]
 for rec in rank['actual_five_positive_unit_minor_records']:
  st=time.monotonic();signal.alarm(120);a=arithmetic(('n','u','A','C','k'));a.units=[fmpq_mpoly(v,a.C)for v in six['working_unit_texts']];M=[[a.decode(v)for v in row]for row in six['actual_original_M']];R=[[a.decode(v)for v in row]for row in six['actual_six_pivot_R']];T=[[a.decode(v)for v in row]for row in six['actual_column_change']];Ti=[[a.O if i==j else a.Z for j in range(12)]for i in range(12)]
  for op in reversed(six['actual_elementary_Bezout_operations']):
   if op['kind']!='column':continue
   j,l=op['index'],op['add_index'];w=a.decode(op['weight'])
   for i in range(12):Ti[i][j]=a.sub(Ti[i][j],a.mul(w,Ti[i][l]))
  def mm(A,B):return [[a.total(a.mul(A[i][h],B[h][j])for h in range(len(B))if A[i][h][0]and B[h][j][0])for j in range(len(B[0]))]for i in range(len(A))]
  ident=[[a.O if i==j else a.Z for j in range(12)]for i in range(12)];assert mm(T,Ti)==ident and mm(Ti,T)==ident
  columns=rank['actual_remaining_columns'];j,k=rec['columns'];jf,kf=columns.index(j),columns.index(k);P=[[a.bound(fmpq_mpoly(v,a.C))for v in row]for row in rank['actual_two_by_six_rows']];Delta=a.bound(fmpq_mpoly(rec['actual_raw_minor'],a.C));assert Delta==a.bound(a.pmul(P[0][jf],P[1][kf])-a.pmul(P[0][kf],P[1][jf]));primitiveD=a.bound(fmpq_mpoly(rec['actual_primitive_minor'],a.C));a.units.append(primitiveD);sc,factors=primitiveD.factor();back=a.C.constant(sc)
  for f,e in factors:
   for exponent in range(int(e)):back=a.pmul(back,f)
   f=f/f.leading_coefficient()
   if not f.is_constant()and f not in a.units:a.units.append(f)
  assert back==primitiveD;a.unit(Delta)
  free=[v for v in columns if v not in[j,k]];BT=[[a.O if i==v else a.Z for v in free]for i in range(12)]
  for h,v in enumerate(free):
   at=columns.index(v);BT[j][h]=a.norm(a.bound(-a.pmul(P[0][at],P[1][kf])+a.pmul(P[0][kf],P[1][at])),Delta);BT[k][h]=a.norm(a.bound(-a.pmul(P[0][jf],P[1][at])+a.pmul(P[0][at],P[1][jf])),Delta)
  for i,p in enumerate(six['actual_pivot_columns']):
   for h in range(4):BT[p][h]=a.neg(a.total(a.mul(R[i][v],BT[v][h])for v in columns))
  B=mm(T,BT);L=[Ti[v][:]for v in free];assert mm(L,B)==[[a.O if i==j else a.Z for j in range(4)]for i in range(4)];assert not any(v[0]for row in mm(M,B)for v in row)
  for row in B+L:
   for v in row:a.unit(v[1])
  allrecords.append(finish(a,st,{'actual_chart_nonzero_primitive_minor':str(primitiveD),'actual_chart_raw_minor':str(Delta),'actual_two_additional_pivot_columns':[j,k],'actual_four_free_coordinates_after_column_change':free,'actual_full_original_twelve_phase_kernel':[[a.encode(v)for v in row]for row in B],'actual_full_original_kernel_left_inverse':[[a.encode(v)for v in row]for row in L],'all48_original_M_kernel_entries_exact_zero':True,'all16_left_inverse_coefficients_exact_identity':True,'all_denominators_only_known_units_and_THIS_chart_minor':True,'scope':'OpenchartTHISminor!=0, notdeclaredglobalunit. AllfivechartscoverALLclosedbasebyfivepositiveunitidentity. Originalrank8pointwise=>these4independentvectorsareFULLkernel;notASsufficiency.'}))
 return allrecords

def global_six_source_projector(six,rank):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('n','u','A','C','k'));a.units=[fmpq_mpoly(v,a.C)for v in six['working_unit_texts']];P=[[a.poly(a.bound(fmpq_mpoly(v,a.C)))for v in row]for row in rank['actual_two_by_six_rows']];U=a.bound(fmpq_mpoly(rank['actual_known_unit_target'],a.C));a.unit(U);columns=rank['actual_remaining_columns'];J=[[a.Z,a.Z]for i in range(6)];weights=[]
 for rec in rank['actual_five_positive_unit_minor_records']:
  j,k=map(columns.index,rec['columns']);wi=a.bound(fmpq_mpoly(rec['actual_positive_QQ_weight'],a.C));removed=a.bound(fmpq_mpoly(rec['actual_known_unit_removed'],a.C));scale=fmpq(rec['actual_numeric_primitive_scale']);a.unit(removed);w=a.norm(wi,a.pmul(U,removed)*scale);a.unit(w[1]);weights.append(a.encode(w));J[j][0]=a.add(J[j][0],a.mul(w,P[1][k]));J[j][1]=a.sub(J[j][1],a.mul(w,P[0][k]));J[k][0]=a.sub(J[k][0],a.mul(w,P[1][j]));J[k][1]=a.add(J[k][1],a.mul(w,P[0][j]))
 def mm(A,B):return [[a.total(a.mul(A[i][h],B[h][j])for h in range(len(B))if A[i][h][0]and B[h][j][0])for j in range(len(B[0]))]for i in range(len(A))]
 assert mm(P,J)==[[a.O if i==j else a.Z for j in range(2)]for i in range(2)];JP=mm(J,P);E=[[a.sub(a.O if i==j else a.Z,JP[i][j])for j in range(6)]for i in range(6)];assert not any(v[0]for row in mm(P,E)for v in row);assert a.total(E[i][i]for i in range(6))==a.poly(a.C.constant(4))
 # E²=E follows exactly from E=I-JP and the four verified PJ=I entries.
 # Keeping this matrix identity factored does not encode or split kappa.
 M=[[a.decode(v)for v in row]for row in six['actual_original_M']];R=[[a.decode(v)for v in row]for row in six['actual_six_pivot_R']];T=[[a.decode(v)for v in row]for row in six['actual_column_change']];Ti=[[a.O if i==j else a.Z for j in range(12)]for i in range(12)]
 for op in reversed(six['actual_elementary_Bezout_operations']):
  if op['kind']!='column':continue
  j,l=op['index'],op['add_index'];w=a.decode(op['weight'])
  for i in range(12):Ti[i][j]=a.sub(Ti[i][j],a.mul(w,Ti[i][l]))
 assert mm(T,Ti)==[[a.O if i==j else a.Z for j in range(12)]for i in range(12)];BT=[[a.Z]*6 for i in range(12)]
 for i,v in enumerate(columns):BT[v]=E[i][:]
 for i,p in enumerate(six['actual_pivot_columns']):
  for h in range(6):BT[p][h]=a.neg(a.total(a.mul(R[i][v],BT[v][h])for v in columns))
 B=mm(T,BT);L=[Ti[v][:]for v in columns];assert mm(L,B)==E;assert not any(v[0]for row in mm(M,B)for v in row)
 for row in J+E+B+L:
  for v in row:a.unit(v[1])
 return finish(a,st,{'actual_global_two_row_right_inverse':[[a.encode(v)for v in row]for row in J],'actual_five_adjugate_coefficients_with_ONLY_known_unit_denominators':weights,'all4_two_row_times_right_inverse_coefficients_exact_identity':True,'actual_global_rank_four_six_by_six_projector':[[a.encode(v)for v in row]for row in E],'all12_two_row_times_projector_coefficients_exact_zero':True,'actual_projector_trace':'4','projector_idempotence_proof':'E=I-JP and nativePJ=I imply E²=E by exact matrix multiplication/distributivity; no expanded216denseproducts claimed.','actual_global_original_twelve_phase_six_source':[[a.encode(v)for v in row]for row in B],'actual_original_to_six_free_coordinate_map':[[a.encode(v)for v in row]for row in L],'all72_original_M_times_global_source_entries_exact_zero':True,'all36_global_left_map_times_source_equal_projector':True,'all_denominators_ONLY_global_working_units_no_individual_minor_inverse':True,'scope':'Global redundant6source ofconstant rank4, ALLn/allclosedAunit/regularu/nonexceptionalk. EveryfulloriginalMkernel vector comes fromthisimage becauseknownrank8 andimage rank4; kernelofsource is rank2 imageofJ. Five local4sourcecharts remain available, but global6source needs NO unknown parent minor localization.'})

def global_four_source(six,rank,glob):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('n','u','A','C','k'));a.units=[fmpq_mpoly(v,a.C)for v in six['working_unit_texts']];J=[[a.decode(v)for v in row]for row in glob['actual_global_two_row_right_inverse']];B6=[[a.decode(v)for v in row]for row in glob['actual_global_original_twelve_phase_six_source']];L6=[[a.decode(v)for v in row]for row in glob['actual_original_to_six_free_coordinate_map']];selected=[2,4];free=[0,1,3,5];H=[J[v][:]for v in selected];D=a.sub(a.mul(H[0][0],H[1][1]),a.mul(H[0][1],H[1][0]));a.unit(D[0]);a.unit(D[1]);K=[[a.mul(a.inv(D),H[1][1]),a.neg(a.mul(a.inv(D),H[0][1]))],[a.neg(a.mul(a.inv(D),H[1][0])),a.mul(a.inv(D),H[0][0])]]
 def mm(A,B):return [[a.total(a.mul(A[i][h],B[h][j])for h in range(len(B))if A[i][h][0]and B[h][j][0])for j in range(len(B[0]))]for i in range(len(A))]
 assert mm(K,H)==[[a.O,a.Z],[a.Z,a.O]]and mm(H,K)==[[a.O,a.Z],[a.Z,a.O]];Lker=[[a.O if j==v else a.Z for j in range(6)]for v in free]
 for i,v in enumerate(free):
  for h,j in enumerate(selected):Lker[i][j]=a.neg(a.total(a.mul(J[v][l],K[l][h])for l in range(2)))
 assert not any(v[0]for row in mm(Lker,J)for v in row);B4=[[row[j]for j in free]for row in B6];L4=mm(Lker,L6);M=[[a.decode(v)for v in row]for row in six['actual_original_M']];assert mm(L4,B4)==[[a.O if i==j else a.Z for j in range(4)]for i in range(4)];assert not any(v[0]for row in mm(M,B4)for v in row)
 for row in B4+L4+K+Lker:
  for v in row:a.unit(v[1])
 return finish(a,st,{'actual_selected_right_inverse_rows':selected,'actual_right_inverse_two_row_determinant_GLOBAL_known_unit':a.encode(D),'actual_inverse_of_selected_right_inverse_two_rows':[[a.encode(v)for v in row]for row in K],'actual_global_four_complement_coordinates':free,'actual_global_six_to_four_quotient_left_map':[[a.encode(v)for v in row]for row in Lker],'actual_global_original_twelve_phase_four_source':[[a.encode(v)for v in row]for row in B4],'actual_global_original_kernel_left_inverse':[[a.encode(v)for v in row]for row in L4],'all48_original_M_times_global_four_source_entries_exact_zero':True,'all16_global_four_source_left_inverse_entries_exact_identity':True,'no_unknown_parent_minor_denominator_ANYWHERE_in_global_four_source':True,'all_closed_original_parent_kernel_is_global_free_rank_four':True,'logical_bridge':'NativefivepositiveunitidentitygivesrankM>=8. GlobalPJ=I andprojectorE=I-JP,trace4,MB6=0,LB6=E giveglobalrank4image. SelectedJrows2/4haveGLOBALknownunitdeterminant,notanextraopencondition. ComplementofJ iscoordinatevectors0,1,3,5. Eofthesevectors givesfourglobalbasisvectors; fulloriginalMB4=0andL4B4=I proveindependence/allclosedrankM<=8. Thusrankexact8/fullkernel4ALLn/Aunit/regularu/nonexceptionalk. Allsource/leftinversedenominators ONLYgloballyknownu,u±1,u²+1,A,k±1; NOindividualminorlocalization.'})

def positive_global_kernel_row_factorization(six,rank,glob,four):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('n','u','A','C','k'));a.units=[fmpq_mpoly(v,a.C)for v in six['working_unit_texts']];R=[[a.decode(v)for v in row]for row in six['actual_six_pivot_R']];J=[[a.decode(v)for v in row]for row in glob['actual_global_two_row_right_inverse']];E=[[a.decode(v)for v in row]for row in glob['actual_global_rank_four_six_by_six_projector']];Lker=[[a.decode(v)for v in row]for row in four['actual_global_six_to_four_quotient_left_map']];columns=rank['actual_remaining_columns'];base=rank['actual_independent_remaining_rows'];free=four['actual_global_four_complement_coordinates']
 def mm(A,B):return [[a.total(a.mul(A[i][h],B[h][j])for h in range(len(B))if A[i][h][0]and B[h][j][0])for j in range(len(B[0]))]for i in range(len(A))]
 assert mm([[row[j]for j in free]for row in E],Lker)==E
 D=[]
 for rec in rank['actual_row_clearing_and_unit_contents']:
  d=a.norm(a.bound(fmpq_mpoly(rec['denominator'],a.C)),a.bound(fmpq_mpoly(rec['content_known_AS_unit'],a.C)));a.unit(d[0]);a.unit(d[1]);D.append(d)
 G=[[a.Z]*12 for i in range(12)]
 for h,v in enumerate(columns):
  for j,row in enumerate(base):G[v][row]=a.mul(J[h][j],D[j])
 for i,p in enumerate(six['actual_pivot_columns']):
  G[p][i]=a.O
  for j,row in enumerate(base):G[p][row]=a.neg(a.mul(a.total(a.mul(R[i][v],J[h][j])for h,v in enumerate(columns)),D[j]))
 BT=[[a.Z]*6 for i in range(12)]
 for h,v in enumerate(columns):BT[v]=E[h][:]
 for i,p in enumerate(six['actual_pivot_columns']):
  for h in range(6):BT[p][h]=a.neg(a.total(a.mul(R[i][v],BT[v][h])for v in columns))
 target=[[a.O if i==j else a.Z for j in range(12)]for i in range(12)]
 for i in range(12):
  for h,v in enumerate(columns):target[i][v]=a.sub(target[i][v],BT[i][h])
 assert mm(G,R)==target,'positive twelve-row projector factorization, full144 coefficients'
 for row in G:
  for v in row:a.unit(v[1])
 return finish(a,st,{'actual_global_projector_positive_reduced_row_factor':[[a.encode(v)for v in row]for row in G],'all144_positive_G_R_equals_I_minus_reduced_kernel_projector_coefficients_exact':True,'all36_E_four_complement_times_quotient_left_map_equals_E':True,'actual_original_positive_factorization_circuit':'I12-B4*L4 = T*G*W*M, where actualR=W*M*T, T^{-1}verified, G*R=I-lift(E)*freeSelector, and E[:,free]*Lker=E. T,G,W allactualgloballydefinedmatrices stored. No expandedT*G*W*M product claimed.','entire_original_kernel_EQUALS_free_four_image_over_working_ring_not_only_closed_points':True,'logical_bridge':'The native144projectoridentity andactualWMT=Rcompose toI-B4L4=(T*G*W)*M. WithnativeMB4=0andL4B4=I thisgives equalitykerM=imB4andexplicitinverseL4 overtheWHOLEworkingring andafterANYcommutativebasechange preservinglistedunits. No rank-at-points sufficiency or reducedness assumption.'})
