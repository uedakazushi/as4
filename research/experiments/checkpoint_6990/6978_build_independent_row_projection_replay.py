from pathlib import Path
s=Path('work/6881_thirteen_unit_higher_sample_scalar_replay.py').read_text();a=s.index('values=list(map(int,Path(prefix+');s=s[:a]+r'''
# Independent finite replay of INITIAL augmented row identities, before all column operations.
import re
row_ops=[]
for path in Path(prefix).parent.glob(Path(prefix).name+'_row_projection_*_applied.json'):
 d=json.loads(path.read_text());assert d['before_completed_pivots']==0;d['record_path']=str(path);row_ops.append(d)
row_ops.sort(key=lambda x:x['literal_relation_index']);parsed_files={}
def polynomial_value(text):
 out=0
 for term in re.findall(r'[+-]?[^+-]+',text):
  c=-1 if term.startswith('-')else 1;ek=et=0
  for fac in term.lstrip('+-').split('*'):
   if fac=='k':ek+=1
   elif fac.startswith('k^'):ek+=int(fac[2:])
   elif fac=='tau':et+=1
   elif fac.startswith('tau^'):et+=int(fac[4:])
   else:c*=int(fac)
  out=(out+c*pow(k,ek,p)*pow(t,et,p))%p
 return out
for op in row_ops:
 file=op['literal_file']
 if file not in parsed_files:
  vals=Path(file).read_text().split();ng=int(vals[0]);at=1;rels=[]
  for _ in range(ng):
   n=int(vals[at]);drop=int(vals[at+1]);at+=2;weights=[]
   for _ in range(n-1):
    word=int(vals[at]);q=vals[at+1];num=vals[at+2];ep=tuple(map(int,vals[at+3:at+16]));at+=16;weights.append((word,polynomial_value(num)*scalar(q,ep)%p))
   rels.append((drop,weights))
  assert at==len(vals);parsed_files[file]=rels
 drop,weights=parsed_files[file][op['literal_relation_index']];assert drop==op['deleted_row'];assert op['all_augmented_columns_independent_ZZ_checked']==len(cols)
 for key,col in cols.items():
  predicted=sum(rho*col.get(word,0)for word,rho in weights)%p;assert col.get(drop,0)==predicted,('INITIAL_ROW_RELATION_FINITE_FAILED',key,drop)
  if key==op['negative_target_key']:assert(col.get(drop,0)+1)%p!=predicted
 for col in cols.values():col.pop(drop,None)
''' +s[a:]
s=s.replace("completion_events=len(events),all_residual_columns_checked", "completion_events=len(events),initial_row_projections=len(row_ops),initial_row_relation_files_sha256={f:hashlib.sha256(Path(f).read_bytes()).hexdigest()for f in parsed_files},all_residual_columns_checked")
s=s.replace('PASS_INDEPENDENT_FINITE_ALL_ACTUAL_COMPLETION_EVENTS_GAUSSIAN_PIVOTS_AND_ALL_COLUMN_VALUES_DIAGNOSTIC_ONLY','PASS_INDEPENDENT_FINITE_INITIAL_ROW_PROJECTIONS_COLUMN_COMPLETIONS_PIVOTS_AND_ALL_RESIDUAL_VALUES_DIAGNOSTIC_ONLY')
Path('work/6978_independent_row_projection_completion_replay.py').write_text(s)
