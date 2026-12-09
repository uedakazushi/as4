from pathlib import Path
import itertools,json,time
from flint import nmod_mat
s=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_global_split_linear_kernel.py').read_text();s=s[:s.index('# v4 is')];exec(compile(s,'fresh_globalunit_conditional_GF_source','exec'));st=time.monotonic();vv=u;mon2=[a*b for i,a in enumerate(vv)for b in vv[i:]];source=[q*m for q in Q for m in mon2]+Pf;mons=[]
for tup in itertools.combinations_with_replacement(range(9),4):
 ee=[0]*9
 for j in tup:ee[j]+=1
 mons.append(tuple(ee))
ds=[a.to_dict()for a in source];import gzip;global_data=json.loads(gzip.decompress(Path('work/3930_conditional_global_data.json.gz').read_bytes()));pforder=sorted(range(495),key=lambda j:(len(global_data['source'][675+j]),len(Pf[j]),j));order=list(range(675))+[675+j for j in pforder];M=nmod_mat([[int(ds[j].get(m,0))for j in order]for m in mons],p);R,rk=M.rref();assert rk==471;chosen=[order[next(j for j in range(1170)if R[i,j])]for i in range(rk)];selected=[j-675 for j in chosen if j>=675];print('SELECTED_PFAFFIANS',len(selected),'QUADRIC_M4_RANK',471-len(selected),time.monotonic()-st,flush=True)
compact_source=[q*m for q in Q for m in mon2]+[Pf[j]for j in selected];cd=[a.to_dict()for a in compact_source];MC=nmod_mat([[int(dd.get(m,0))for dd in cd]for m in mons],p);rr,rank=MC.rref();assert rank==471;cols=[next(j for j in range(len(cd))if rr[i,j])for i in range(rank)];T,rt=nmod_mat([[int(cd[j].get(m,0))for m in mons]for j in cols],p).rref();assert rt==471;rows=[next(j for j in range(495)if T[i,j])for i in range(471)];det=int(nmod_mat([[int(cd[j].get(mons[i],0))for j in cols]for i in rows],p).det());assert det
bv=list(u);bv[8]=zero;bQ=[q.compose(*bv)for q in Q];bP=[Pf[j].compose(*bv)for j in selected];bsource=[q*u[i]*u[j]for q in bQ for i in range(8)for j in range(i,8)]+bP;bm=[]
for tup in itertools.combinations_with_replacement(range(8),4):
 ee=[0]*9
 for j in tup:ee[j]+=1
 bm.append(tuple(ee))
bd=[q.to_dict()for q in bsource];MB=nmod_mat([[int(dd.get(m,0))for dd in bd]for m in bm],p);RB,rb=MB.rref();assert rb==330;bcols=[next(j for j in range(len(bd))if RB[i,j])for i in range(330)];bdet=int(nmod_mat([[int(bd[j].get(m,0))for j in bcols]for m in bm],p).det());assert bdet
report={'scope':'Compact necessary presentation: allQ15 plus selected original Pfaffians. Positive minors prove GENERIC upper24+v11 boundary empty for THIS LARGER SCHEME. No candidate equality yet.','prime':p,'point':point,'selected_Pf_indices':selected,'source_count':len(cd),'M4_minor_rows':rows,'M4_minor_source_columns':cols,'M4_minor_determinant':det,'boundary_source_count':len(bsource),'v11_boundary_minor_source_columns':bcols,'v11_boundary_minor_determinant':bdet,'seconds':time.monotonic()-st};Path('work/3944_compact_global_cost.json').write_text(json.dumps(report,indent=2)+'\n');print('COMPACT_UPPER24_MINOR_CERTIFICATES',len(selected),det,bdet,time.monotonic()-st,flush=True)
