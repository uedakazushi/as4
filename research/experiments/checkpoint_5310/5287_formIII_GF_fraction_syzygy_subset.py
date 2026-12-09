from pathlib import Path
s=Path('work/5285_formIII_normalized_syzygy_subset.py').read_text().replace('work/5285_','work/5287_')
s=s.replace('def isunit(a):return a.is_constant()','def isunit(a):return bool(a)')
a=s.index(' row={j:a//unit');b=s.index(' other=list(',a)
s=s[:a]+''' # Fraction-free elimination over GF(65537)(ell); only a source SUBSET proposal.
 other=list(colrows[c]-{i})
 for k in other:
  rr=rows[k];aa=rr[c];hh=unit.gcd(aa);mult=unit//hh;aa=aa//hh
  for j in list(rr):rr[j]=rr[j]*mult
  for j,a in row.items():
   val=rr.get(j,zero)-aa*a
   if val:
    if j not in rr:colrows.setdefault(j,set()).add(k)
    rr[j]=val
   elif j in rr:del rr[j];colrows[j].discard(k)
  common=next(iter(rr.values()),None)
  if common is not None:
   for aa in rr.values():common=common.gcd(aa)
   if common and not common.is_constant():
    for j,a in rr.items():rr[j]=a//common
  versions[k]+=1;enqueue(k)
 for j in row:colrows[j].discard(i)
 rows[i]=None;versions[i]+=1
 piv.append(c)
 if len(piv)%100==0:print('SOURCE_SUBSET_GF_FIELD_PIVOTS',len(piv),time.monotonic()-st,flush=True)
 if time.monotonic()-st>55:break
 continue
'''+s[b:]
Path('work/5287_run_fraction_syzygy_subset.py').write_text(s)
