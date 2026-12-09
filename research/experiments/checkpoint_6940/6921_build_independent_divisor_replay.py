from pathlib import Path
s=Path('work/6881_thirteen_unit_higher_sample_scalar_replay.py').read_text().replace('started=time.monotonic();source,result,prefix,out=sys.argv[1:5]','started=time.monotonic();source,result,tracepath,out=sys.argv[1:5]')
a=s.index('values=list(map(int,Path(prefix+');b=s.index('assert all(cols[key]==expected[key]',a)
s=s[:a]+'''import re
trace=json.load(gzip.open(tracepath,'rt'));assert trace['input']==source
key=trace['source_key'];word=trace['deleted_row'];assert key in keys[:ns]and word in cols[key]
def ratvalue(a):
 val=0
 for term in re.findall(r'[+-]?[^+-]+',a['unknown_numerator']):
  sign=-1 if term.startswith('-')else 1;term=term.lstrip('+-');c=sign;exk=ext=0
  for fac in term.split('*'):
   if fac=='k':exk+=1
   elif fac.startswith('k^'):exk+=int(fac[2:])
   elif fac=='tau':ext+=1
   elif fac.startswith('tau^'):ext+=int(fac[4:])
   else:c*=int(fac)
  val=(val+c*pow(k,exk,p)*pow(t,ext,p))%p
 return val*scalar(a['QQscalar'],tuple(a['known_factor_powers']))%p
assert ratvalue(trace['pivot'])==cols[key][word]
pivot=cols.pop(key);saved={a['row']:ratvalue(a['value'])for a in trace['original_pivot_column']};assert{r:v for r,v in saved.items()if v}==pivot
multipliers={a['key']:ratvalue(a['multiplier'])for a in trace['all_column_multipliers']};assert set(multipliers)==set(keys)and multipliers[key]==1
for ck,c in cols.items():
 a=c.get(word,0)*pow(pivot[word],-1,p)%p;assert a==multipliers[ck]
 if not a:continue
 for r,v in pivot.items():
  new=(c.get(r,0)-a*v)%p
  if new:c[r]=new
  else:c.pop(r,None)
assert all(word not in c for c in cols.values())
npivots=1;events=[]
''' +s[b:]
s=s.replace('PASS_INDEPENDENT_FINITE_ALL_ACTUAL_COMPLETION_EVENTS_GAUSSIAN_PIVOTS_AND_ALL_COLUMN_VALUES_DIAGNOSTIC_ONLY','PASS_INDEPENDENT_FINITE_ACTUAL_UNKNOWN_DIVISOR_PIVOT_LITERAL_SNAPSHOT_MULTIPLIERS_AND_ALL_RESIDUAL_VALUES_DIAGNOSTIC_ONLY')
s=s.replace("completion_events=len(events),all_residual_columns_checked", "completion_events=len(events),literal_trace=tracepath,literal_pivot_column_and_all_multipliers_scalar_checked=True,all_residual_columns_checked")
Path('work/6921_independent_divisor_finite_replay.py').write_text(s)
