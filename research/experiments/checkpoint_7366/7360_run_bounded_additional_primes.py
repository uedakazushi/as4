from pathlib import Path
import asyncio,subprocess,json,sympy as S,time
existing=[1000000007,1000000009,998244353,1004535809,469762049,167772161];p=1000000009;primes=[]
while len(primes)<18:
 p=int(S.nextprime(p))
 if p not in existing:primes.append(p)
plan=dict(status='BOUNDED_CRT_PRECISION_EXTENSION_TO_AT_MOST24_DISTINCT_PRIMES',existing_primes=existing,new_primes=primes,max_parallel_processes=3,scope='Reconstruction search only. Any reconstructed coefficients still need exact polynomial identities; bad denominators or changed rank profile are rejected.');Path('work/7360_additional_prime_plan.json').write_text(json.dumps(plan,indent=2)+'\n');start=time.monotonic();results=[];sem=asyncio.Semaphore(3)
async def job(p):
 async with sem:
  prefix=f'work/7360_degree2_raw_p{p}';begin=time.monotonic()
  with open(prefix+'.txt','w')as log:
   process=await asyncio.create_subprocess_exec('.venv/bin/python','-u','work/7350_multprime_global_polynomial_covector_search.py','2','unscaled_rows',prefix,str(p),stdout=log,stderr=subprocess.STDOUT)
   try:rc=await asyncio.wait_for(process.wait(),timeout=500)
   except asyncio.TimeoutError:process.kill();await process.wait();rc=124
  rec=dict(prime=p,prefix=prefix,exit=rc,seconds=time.monotonic()-begin)
  if rc==0:
   d=json.load(open(prefix+'.json'));rec.update(modular_rank=d['modular_rank'],nullity=d['modular_nullity'],accepted_one_prime_QQ=len(d['accepted']))
  results.append(rec);Path('work/7360_additional_prime_progress.json').write_text(json.dumps(dict(status='BOUNDED_ADDITIONAL_PRIME_RUN_PROGRESS',completed=results,planned=primes,seconds=time.monotonic()-start),indent=2)+'\n');print('PRIME_DONE',rec,flush=True)
async def main():await asyncio.gather(*(job(p)for p in primes))
asyncio.run(main());print('DONE_BOUNDED_ADDITIONAL_PRIMES',len(results),time.monotonic()-start,flush=True)
