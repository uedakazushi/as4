from pathlib import Path
import time,json,collections,sys
from flint import nmod_mpoly_ctx,nmod_mpoly
mode=sys.argv[1]if len(sys.argv)>1 else'conditional';prefix='work/3976_'+mode;Tpath=Path('work/3976_conditional_lift.txt'if mode=='conditional'else'work/3977_original_lift.txt');n=9 if mode=='conditional'else 12;C=nmod_mpoly_ctx.get(tuple(('u'if n==9 else'v')+str(j)for j in range(n)),1009);s=Path(prefix+'.sing').read_text();ss=s.split('ideal I=',1)[1].split(';',1)[0];sources=[nmod_mpoly(a,C)for a in ss.split(',')];ms=[set()for _ in sources];terms=0;st=time.monotonic()
for line in Tpath.read_text().splitlines():
 i,j,a=line.split('|',2);q=nmod_mpoly(a,C);terms+=len(q);ms[int(i)-1].update(tuple(map(int,e))for e in q.monoms())
B=[tuple(map(int,nmod_mpoly(s,C).monoms()[0]))for s in Path(prefix+'_basis.txt').read_text().splitlines()if s.strip()];Omega=set();cols=0
for q,mm in zip(sources,ms):
 mons=[tuple(map(int,e))for e in q.monoms()]
 for sh in mm:
  cols+=1
  for ex in mons:Omega.add(tuple(a+b for a,b in zip(ex,sh)))
border=set(B)
for e in B:
 for j in range(n):
  z=list(e);z[j]+=1;border.add(tuple(z))
rep={'scope':'GF support discovery ONLY; full QQ supports not yet checked','mode':mode,'n_source_multiples':cols,'n_rows_Omega':len(Omega),'basis_size':len(B),'rows_required':len(Omega-set(B)),'missing_basis_border_rows':len(border-Omega),'multiplier_term_total':terms,'multiplier_unique_counts':list(map(len,ms)),'Omega_degree_histogram':dict(sorted(collections.Counter(map(sum,Omega)).items())),'max_multiplier_degree':max(sum(e)for mm in ms for e in mm),'seconds':time.monotonic()-st,'source_multiplier_monomials':[[list(e)for e in sorted(mm)]for mm in ms],'basis_monomials':[list(e)for e in B]};Path('work/3978_'+mode+'_support.json').write_text(json.dumps(rep,separators=(',',':'))+'\n');print({k:v for k,v in rep.items()if k not in ['source_multiplier_monomials','basis_monomials']},flush=True)
