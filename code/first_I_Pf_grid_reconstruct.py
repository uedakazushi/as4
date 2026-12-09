#!/usr/bin/env python3
"""Bounded modular coefficient discovery; QQ all-row adoption is separate."""
import argparse,concurrent.futures as cf,hashlib,json,os,random,subprocess,time
from pathlib import Path
from flint import fmpz
from first_I_reflected_regular_points import ROOT
from analyze_first_I_cyclotomic_integral import rational_reconstruction

def run(primitive=False):
    start=time.monotonic();scratch=ROOT/('work/first_I_Pf_grid_primitive_coefficient_discovery'if primitive else'work/first_I_Pf_grid_coefficient_discovery');assert not(scratch/'reconstruction_report.json').exists(),'do not repeat stopped/completed bounded stage';meta=json.loads((scratch/'input_metadata.json').read_text());assert hashlib.sha256((scratch/'grid_input.txt').read_bytes()).hexdigest()==meta['input_sha256'];env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'grid'
    subprocess.run(['g++','-O3','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_Pf_quotient_grid.cpp'),lib,'-lgmp','-o',str(binary)],check=True,timeout=30,env=env)
    def read(p):
        rows=(scratch/f'prime_{p}/grid_coefficients.txt').read_text().splitlines();assert list(map(int,rows[0].split()))==[33,2,76,32,p];v=[int(x)for line in rows[1:]for x in line.split()];assert len(v)==33*2*76*32;return v
    def native(p):
        out=scratch/f'prime_{p}';assert not out.exists(),'do not repeat unchanged prime attempt';out.mkdir();remaining=600-(time.monotonic()-start);assert remaining>1;r=subprocess.run([str(binary),str(scratch),str(p),str(out)],capture_output=True,text=True,timeout=min(125,remaining),env=env);(out/'native.out').write_text(r.stdout+r.stderr);assert r.returncode==0,(p,r.stderr);return p,read(p),r.stdout
    first=1000000009
    if not(scratch/f'prime_{first}/grid_coefficients.txt').exists():native(first)
    residue=read(first);modulus=first;used=[first];nextp=first;samples=random.Random(33433).sample([i for i,c in enumerate(residue)if c],64);record={'status':'BOUNDED_COEFFICIENT_RECONSTRUCTION_NOT_PROOF','input_sha256':meta['input_sha256'],'primitive_integer_target_denominators':primitive,'budgets':{'stage_seconds':600,'native_prime_seconds':120,'maximum_primes':33,'arithmetic_workers':4}}
    try:
        while len(used)<33:
            assert time.monotonic()-start<580,'600-second reconstruction stage reserve';primes=[]
            for _ in range(4):
                nextp+=2
                while not fmpz(nextp).is_prime():nextp+=2
                primes.append(nextp)
            with cf.ThreadPoolExecutor(max_workers=4)as pool:results=list(pool.map(native,primes))
            for p,_,out in results:print('MODULAR_GRID_PRIME',p,out.strip().replace('\n','; '),flush=True)
            for z,(p,values,out)in enumerate(results):
                if z<3:
                    inv=pow(modulus,-1,p);residue=[a+modulus*((b-a%p)*inv%p)for a,b in zip(residue,values)];modulus*=p;used.append(p);continue
                good=True
                for i in samples:
                    r=rational_reconstruction(residue[i],modulus)
                    if r is None or r[1]%p==0 or(r[0]-values[i]*r[1])%p:good=False;break
                print('RECONSTRUCTION_SAMPLE',len(used),'primes','bits',modulus.bit_length(),'heldout',p,'pass',good,'seconds',time.monotonic()-start,flush=True)
                reconstructed=[]
                if good:
                    for index,(a,b)in enumerate(zip(residue,values)):
                        if index%4096==0:assert time.monotonic()-start<600,'600-second reconstruction gate'
                        r=(0,1)if not a else rational_reconstruction(a,modulus)
                        if r is None or r[1]%p==0 or(r[0]-b*r[1])%p:good=False;break
                        reconstructed.append(list(r))
                if good:
                    assert len(reconstructed)==len(residue)and time.monotonic()-start<600
                    candidate={'status':'RATIONAL_TWO_PARAMETER_COEFFICIENT_CANDIDATE_REQUIRES_ALL62_QQ_ROWS','shape':[33,2,76,32],'coefficients':reconstructed,'candidate_denominators':meta['candidate_denominators'],'source_input_sha256':meta['input_sha256'],'used_primes':used,'heldout_prime':p}
                    (scratch/'candidate.json').write_text(json.dumps(candidate,separators=(',',':'))+'\n');record.update(status=candidate['status'],used_primes=used,heldout_prime=p,all_coefficients=len(reconstructed),seconds=time.monotonic()-start);(scratch/'reconstruction_report.json').write_text(json.dumps(record,indent=2)+'\n');print('CANDIDATE_ONLY_ALL',len(reconstructed),'coefficients','seconds',time.monotonic()-start,flush=True);return candidate
                inv=pow(modulus,-1,p);residue=[a+modulus*((b-a%p)*inv%p)for a,b in zip(residue,values)];modulus*=p;used.append(p)
        raise RuntimeError('33-prime coefficient discovery cap')
    except BaseException as e:
        record.update(status='NO_GENERIC_MEMBERSHIP_PROOF',used_primes=used,seconds=time.monotonic()-start,error=str(e));(scratch/'reconstruction_report.json').write_text(json.dumps(record,indent=2)+'\n');raise

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--primitive-denominators',action='store_true');a=ap.parse_args();run(a.primitive_denominators)
