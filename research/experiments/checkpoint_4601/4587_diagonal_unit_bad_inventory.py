from pathlib import Path
import json,gzip,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();assert Path('work/4586_complete_unit_log_report.json').exists();ctx=fmpq_mpoly_ctx.get(('qq','ss','uu'));seen={};factors={};counts={}
def add(poly,origin):
 if not poly or poly.degree()==0:return
 poly=poly/poly.leading_coefficient();key=tuple(map(str,poly.coeffs()))
 if key in seen:seen[key]['origins'].append(origin);return
 co,fs=poly.factor();p=fmpq_poly([co]);entries=[]
 for f,e in fs:
  p=p*f**e;g=f/f.leading_coefficient();fk=tuple(map(str,g.coeffs()));factors.setdefault(fk,{'coefficients':list(fk),'degree':int(g.degree()),'origins':set()})['origins'].add(origin.split(':')[0]);entries.append({'factor_coefficients':list(fk),'exponent':int(e)})
 assert p==poly;seen[key]={'coefficients':list(key),'origins':[origin],'factorization':entries};counts[origin.split(':')[0]]=counts.get(origin.split(':')[0],0)+1
 if len(seen)%25==0:print('EXACT_FACTOR_SUPPORT',len(seen),len(factors),time.monotonic()-st,flush=True)
for degree in [2,3,4]:
 for j,line in enumerate(Path('work/4586_d'+str(degree)+'_replay_bad_polynomials.txt').read_text().splitlines()):
  p=fmpq_mpoly(line,ctx);dd={}
  for ex,c in p.to_dict().items():assert ex[1:]==(0,0);dd[int(ex[0])]=c
  add(fmpq_poly([dd.get(k,fmpq(0))for k in range(max(dd)+1)]),'operation_d'+str(degree)+':'+str(j))
 data=json.loads(gzip.decompress(Path('work/4582_diagonal_commutative_vectors/d'+str(degree)+'_coordinates.json.gz').read_bytes()))
 for j,rec in enumerate(data['coordinates']):add(fmpq_poly([fmpq(c)for c in rec['d']]),'coordinate_d'+str(degree)+':'+str(j))
rows=[]
for rec in factors.values():rec['origins']=sorted(rec['origins']);rows.append(rec)
rows.sort(key=lambda r:(r['degree'],r['coefficients']));report={'status':'EXACT_ALL_ACTUAL_DIAGONAL_DIVISION_PIVOT_AND_COORDINATE_DENOMINATOR_SUPPORT','polynomials':list(seen.values()),'factors':rows,'polynomial_count':len(seen),'factor_count':len(rows),'squarefree_D_degree':sum(r['degree']for r in rows),'counts':counts,'seconds':time.monotonic()-st};Path('work/4587_diagonal_unit_bad_inventory.json').write_text(json.dumps(report,indent=2)+'\n');print({k:v for k,v in report.items()if k not in ['polynomials','factors']},flush=True)
