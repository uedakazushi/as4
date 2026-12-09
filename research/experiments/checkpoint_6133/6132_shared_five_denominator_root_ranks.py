from pathlib import Path
import runpy,json,gzip,sys,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
start=time.monotonic();sys.argv=['6108'];m=runpy.run_path('work/6108_prepare_global_five_closed_membership.py');C=m['combined'];rows=m['rows'];pc=fmpq_mpoly_ctx.get(('k',));D=fmpq_mpoly(json.load(gzip.open('work/6118_frame6109_target0_normalized_witness.json.gz','rt'))['common_denominator'],pc);_,fs=D.factor();factors=[p for p,e in fs if p.total_degree()in[10,18]];assert len(factors)==2;reports=[]
for F in factors:
 chosen=None
 for prime in [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069,1087,1091]:
  for at in range(2,prime-1):
   if(at*at+1)%prime==0 or(at+2)%prime==0 or(2*at+1)%prime==0:continue
   value=F(at)
   if int(value.numerator)%prime==0 and int(value.denominator)%prime:chosen=(prime,at);break
  if chosen:break
 assert chosen;prime,at=chosen
 vectors=[[int(col.get(r,m['fmpz_poly']([]))(at))%prime for r in rows]for col in C]
 sr=nmod_mat(vectors[:708],prime).rank();ar=nmod_mat(vectors,prime).rank()
 old=json.load(open('work/6108_global_five_basis456.json'));br=nmod_mat([vectors[j]for j in old['source_indices']],prime).rank()
 row={'factor':str(F),'degree':int(F.total_degree()),'prime':prime,'k':at,'all708_source_rank':sr,'source_plus_all5_targets_rank':ar,'first456_source_rank':br};reports.append(row);print({k:v for k,v in row.items()if k!='factor'},flush=True)
report={'status':'FINITE_PRIME_SHARED_FACTOR_ROOT_FULL708_SOURCE_TARGET_RANK_CONTROLS_ONLY','records':reports,'seconds':time.monotonic()-start,'scope':'Selectors only, not char0 nonmembership or AS counterexamples. If708restoresrank456 choosealternatebasisatbothroots; ifnot, add originalPf8 beyondold33.'}
Path('work/6132_shared_denominator_root_ranks.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',report['seconds'],flush=True)
