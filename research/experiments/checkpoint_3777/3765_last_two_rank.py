from pathlib import Path
s=Path('work/3763_probe_last_two_boundaries.py').read_text();needle="P=pf(tuple(range(6)));border="
extra="""M=[row[:]for row in C];rank=0
  for col in range(12):
   choice=next((i for i in range(rank,12)if M[i][col].norm()),None)
   if choice is None:assert all(not M[i][col]for i in range(rank,12));continue
   M[rank],M[choice]=M[choice],M[rank];iv=F.one/M[rank][col];M[rank]=[c*iv for c in M[rank]]
   for i in range(rank+1,12):
    c=M[i][col]
    if c:M[i]=[u-c*v for u,v in zip(M[i],M[rank])]
   rank+=1
  print('ACTUAL_FULL_C_RANK',zval,sexpr,rank,flush=True)
  """
assert needle in s;s=s.replace(needle,extra+needle);exec(compile(s,'last_boundary_rank','exec'))
