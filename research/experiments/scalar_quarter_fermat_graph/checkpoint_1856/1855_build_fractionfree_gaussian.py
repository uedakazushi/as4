from pathlib import Path
p=Path('work/1806_constant_first_Laurent.py');t=p.read_text();t=t.replace(';rec=next',";rec=next",1)
# Use the already globally verified compact kernel of the requested main chart.
t=t.replace(';params=s.symbols',";rec=json.load(open('work/1800_'+name+'_compact_unit_data.json'));params=s.symbols",1)
start=t.index('rows=[{mi[m]:co');t=t[:start]+'''import math
normalization_count=0
def primitive_integer_row(row,initial=False):
 global normalization_count
 if not row:return row
 assert all(co.den_exp==G.zero_exp for co in row.values())
 if initial:
  numeric_lcm=1
  for co in row.values():
   for cc in co.num.coeffs():numeric_lcm=math.lcm(numeric_lcm,int(cc.denominator))
  if numeric_lcm!=1:row={j:co*numeric_lcm for j,co in row.items()}
 common=None;numeric_gcd=0
 for co in row.values():
  mon=co.num.term_content().monoms()[0]
  common=mon if common is None else tuple(min(a,b) for a,b in zip(common,mon))
  for cc in co.num.coeffs():
   assert int(cc.denominator)==1
   numeric_gcd=math.gcd(numeric_gcd,abs(int(cc.numerator)))
   if numeric_gcd==1:break
  if numeric_gcd==1 and not any(common):break
 assert numeric_gcd
 if numeric_gcd!=1 or any(common):
  divisor=LocalPoly(G,G.power(common)*numeric_gcd)
  assert unit(divisor)
  row={j:co/divisor for j,co in row.items()};normalization_count+=1
  assert all(co.den_exp==G.zero_exp for co in row.values())
 return row
''' +t[start:]
t=t.replace("rows=[{mi[m]:co for m,co in row.items()} for row in source_rows]","rows=[primitive_integer_row({mi[m]:co for m,co in row.items()},initial=True) for row in source_rows]")
t=t.replace('key=(cost,len(rows[i]),i,j)','bits=abs(int(next(iter(co.num.to_dict().values())).numerator)).bit_length();key=(cost,bits,len(rows[i]),i,j)').replace(' _,_,i,j=candidate;',' _,_,_,i,j=candidate;')
start=t.index(' co=rows[rank][j];assert unit(co);');end=t.index(' piv.append(j)',start)
t=t[:start]+''' original_pivot=rows[rank];co=original_pivot[j];assert unit(co);prow={k:value/co for k,value in original_pivot.items()};rows[rank]=prow
 for other in range(rank+1,len(rows)):
  if j not in rows[other]:continue
  old=rows[other];factor=old[j];row={k:co*value for k,value in old.items()}
  for k,value in original_pivot.items():
   new=row.get(k,G.zero)-factor*value
   if new:row[k]=new
   else:row.pop(k,None)
  rows[other]=primitive_integer_row(row);units[other]={k for k,value in rows[other].items() if unit(value)}
  if time.monotonic()-start>180:raise TimeoutError('Bounded primitive fractionfree coefficient Gaussian')
''' +t[end:]
t=t.replace("'seconds',round(time.monotonic()-start,2),flush=True)\n if time.monotonic()-start>600", "'seconds',round(time.monotonic()-start,2),'primitive_normalizations',normalization_count,flush=True)\n if time.monotonic()-start>180")
t=t.replace("'work/1803_'","'work/1855_'")
Path('work/1855_primitive_fractionfree_gaussian.py').write_text(t)
