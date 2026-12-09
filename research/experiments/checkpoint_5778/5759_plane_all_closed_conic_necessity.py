from pathlib import Path
exec(Path('work/5757_plane_P_aux_quadrics_membership.py').read_text())
# Exact four left kernels give generic rank upper for all195 original sources.
rest=[i for i in range(21)if i not in rows];assert len(rest)==4
E=[[ffld(sv[k].get(i,fmpq_poly([])))for i in rows]+[ffld(sv[k].get(i,fmpq_poly([])))for i in rest]for k in cols]
for j in range(rank):
 k=next(i for i in range(j,rank)if E[i][j]);E[j],E[k]=E[k],E[j];p=E[j][j];E[j]=[v/p for v in E[j]]
 for i in range(j+1,rank):
  a=E[i][j]
  if a:E[i]=[v-a*w for v,w in zip(E[i],E[j])]
X=[[zero]*4 for i in range(rank)]
for i in range(rank-1,-1,-1):
 for j in range(4):X[i][j]=E[i][rank+j]-sum((E[i][k]*X[k][j]for k in range(i+1,rank)),zero)
for v in sv:
 for l,i in enumerate(rest):assert sum((X[k][l]*ffld(v.get(r,fmpq_poly([])))for k,r in enumerate(rows)),zero)==ffld(v.get(i,fmpq_poly([])))
KD=fc.constant(1)
for row in X:
 for v in row:assert not v.imag;KD=KD//KD.gcd(v.den)*v.den
# Dtarget=tau times one irreducible quadratic. Check positive rank17 at one residue embedding.
Dd=fmpq_poly([D.to_dict().get((i,),0)for i in range(D.degrees()[0]+1)]);_,fac=Dd.factor();checks=[]
for f,e in fac:
 if f.degree()==1:assert f[0]==0;continue
 assert f.degree()==2;den=__import__('math').lcm(*(int(c.denominator)for c in f.coeffs()));ics=[int(c*den)for c in f.coeffs()];p=1009;found=None
 for attempt in range(50):
  from flint import nmod_poly
  if ics[-1]%p:
   _,fff=nmod_poly([c%p for c in ics],p).factor();rr=[-int(g[0])*pow(int(g[1]),-1,p)%p for g,ee in fff if g.degree()==1]
   if rr:
    at=rr[0]
    def md2(c):return int(c.numerator)%p*pow(int(c.denominator)%p,-1,p)%p
    AM2=nmod_mat([[md2(v.get(i,fmpq_poly([]))(at))for i in range(21)]for v in sv],p);rref,rk=AM2.rref()
    if rk==17:
     tr,rank2=AM2.transpose().rref();cc=[next(j for j in range(195)if tr[i,j])for i in range(rank2)];mr=[next(j for j in range(21)if rref[i,j])for i in range(rk)];found={'factor_coefficients':list(map(str,f.coeffs())),'factor_multiplicity':e,'prime':p,'tau_root':at,'positive_rank':rk,'source_columns':cc,'monomial_rows':mr};break
  p=int(S.nextprime(p))
 assert found;checks.append(found)
out={'status':'PASS_SIMPLE_R2_MARKED_PLANE_ALL_CLOSED_TAUUNIT_PUNIT_IMPLIES_BOTH_AUX_CONICS','rank17_all195_sources_by_four_independent_left_kernels':True,'left_kernel_common_denominator':str(KD),'left_kernel_numerators':[[str(v.real*(KD//v.den))for v in row]for row in X],'left_kernel_selected_rows':rows,'left_kernel_remaining_rows':rest,'all195_sources_recomputed_zero':True,'all18_minors_of_source_and_augmented_source_targets_vanish_identically':True,'generic_P_times_aux_membership':json.load(open('work/5757_plane_P_aux_quadrics_membership.json')),'all_nonzero_target_denominator_roots_covered_by_positive_rank17':checks,'all_closed_tau_nonzero_conic_necessity_by_rank_extension':True,'pencil_determinant':str(det),'flat_degree4_conic_intersection_base':'tau*(tau-4) unit; pencil contains nonsingular conic and two roots always separated49/288, hence no common component, finite flat length4','all_closed_balanced_tauunit_original_Punit_points_in_simple_plane_lie_in_764_Z':True,'all_closed_simple_plane_candidates_non_AS_by764':True,'not_original_candidate_exhaustion':True,'seconds':time.monotonic()-start};Path('work/5759_plane_all_closed_conic_necessity.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'rank checks',checks,'seconds',out['seconds'],flush=True)
