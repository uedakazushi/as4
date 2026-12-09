#!/usr/bin/env python3
"""Exact integer Cramer reconstruction on the small univariate quotient.

Different algorithm from the stopped120s rref/180s fraction-free solve.
Four arithmetic workers,120s per full prime grid,512-prime finite cap,
600s whole stage. Cauchy/Hadamard bounds determine the sufficient CRT;
all62 original residual polynomial rows are then verified exactly.
"""
import array,hashlib,json,math,os,signal,struct,subprocess,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from flint import fmpz_poly,nmod_mat
from sympy import prevprime
from first_I_reflected_regular_points import ROOT
from first_I_tau24_A0_probe import ep,up,Z,ONE
from first_I_cyclotomic_closed_point_lift import pivots
from exact_parameter_fraction import RF


def run():
    start=time.monotonic();deadline=start+600
    scratch=ROOT/'work/first_I_tau24_residual_cramer_grid';scratch.mkdir(exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat a completed/stopped grid stage'
    def expired(a,b):raise TimeoutError('600-second univariate Cramer grid stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    try:
        old=ROOT/'work/first_I_tau24_graded_linear/all_original_residuals.json';inp=json.loads(old.read_text())
        def decode(q):return {tuple(m):RF.decode(c)for m,c in q}
        def clear(q):
            D=ONE
            for c in q.values():d=up(c.den);D=D//D.gcd(d)*d
            values={m:up(c.num)*(D//up(c.den))for m,c in q.items()if c};g=Z
            for c in values.values():g=g.gcd(c)
            assert g;return {m:c//g for m,c in values.items()},D,g
        cols=[];ids=[];scales=[]
        for r in inp['Pf']:
            q=decode(r['residual'])
            if not q:continue
            values,D,g=clear(q);cols.append(values);ids.append(r['source']);scales.append((D,g))
        target,DT,gT=clear(decode(inp['target_residual']));mons=sorted(set(target).union(*(set(q)for q in cols)))
        p,kval=1009,4;mat=nmod_mat([[int(q.get(m,Z)(kval))%p for q in cols]for m in mons],p)
        chosen=pivots(mat);rows=pivots(nmod_mat([[mat[i,j]for j in chosen]for i in range(len(mons))],p).transpose())
        n=len(chosen);assert n==33 and len(rows)==n
        A=[[cols[j].get(mons[i],Z)for j in chosen]for i in rows];b=[target.get(mons[i],Z)for i in rows]
        def line(q):return str(len(q.coeffs()))+'  '+' '.join(map(str,q.coeffs()))+'\n'
        source=scratch/'input.txt'
        source.write_text(str(n)+'\n'+''.join(line(q)for row in A for q in row)+''.join(line(q)for q in b))
        assert source.read_bytes()==(ROOT/'work/first_I_tau24_graded_residual_solve/input.txt').read_bytes()
        degree=n*max(q.degree()for row,y in zip(A,b)for q in row+[y]);assert degree<=2400
        squared=1
        for row,y in zip(A,b):squared*=sum(sum(abs(int(c))for c in q.coeffs())**2 for q in row+[y])
        bound=math.isqrt(squared)+1
        print('CRAMER_GRID_BOUNDS',n,'degree',degree,'coefficient_bits',bound.bit_length(),'seconds',time.monotonic()-start,flush=True)
        env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0'
        env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'grid'
        subprocess.run(['g++','-O3','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_univariate_cramer_grid.cpp'),
                        lib,'-lgmp','-o',str(binary)],check=True,env=env,timeout=30)
        length=(n+1)*(degree+1);values=[0]*length;modulus=1;primes=[];bad=[];candidate=1073741789
        def one(prime):
            dest=scratch/('prime_'+str(prime)+'.bin')
            proc=subprocess.run([str(binary),str(source),str(prime),str(degree),str(dest)],
                                env=env,capture_output=True,text=True,timeout=max(.01,min(120,deadline-time.monotonic())))
            if proc.returncode==20:return prime,None
            assert proc.returncode==0,('bounded grid backend failed',prime,proc.returncode,proc.stderr[:500])
            return prime,dest
        with ThreadPoolExecutor(max_workers=4)as pool:
            while modulus<=2*bound:
                assert len(primes)+len(bad)+4<=512,'512-prime finite Cramer cap'
                batch=[]
                for h in range(4):candidate=int(prevprime(candidate));batch.append(candidate)
                futures=[pool.submit(one,p)for p in batch]
                # Consume in deterministic prime order,regardless of completion.
                for future in futures:
                    prime,path=future.result(timeout=max(.01,deadline-time.monotonic()))
                    if path is None:bad.append(prime);continue
                    data=path.read_bytes();assert struct.unpack('<4I',data[:16])==(n,degree,prime,degree+1)
                    residues=array.array('I');residues.frombytes(data[16:]);assert len(residues)==length
                    inverse=pow(modulus%prime,-1,prime)
                    for i,r in enumerate(residues):values[i]+=modulus*((int(r)-values[i]%prime)*inverse%prime)
                    modulus*=prime;primes.append(prime)
                print('CRAMER_FULL_GRIDS',len(primes),'modulus_bits',modulus.bit_length(),'needed_bits',bound.bit_length()+1,
                      'seconds',time.monotonic()-start,flush=True)
        assert modulus>2*bound
        for i,c in enumerate(values):
            if c>modulus//2:values[i]=c-modulus
            assert abs(values[i])<=bound
        polynomials=[fmpz_poly(values[j*(degree+1):(j+1)*(degree+1)])for j in range(n+1)]
        D=polynomials[0];Y=polynomials[1:];assert D
        common=D
        for q in Y:common=common.gcd(q)
        D//=common;Y=[q//common for q in Y]
        print('CRAMER_REDUCED_EXACT_SOLUTION','den_degree',D.degree(),'weight_degree_max',max(q.degree()for q in Y),
              'seconds',time.monotonic()-start,flush=True)
        for m in mons:
            assert sum((y*cols[j].get(m,Z)for j,y in zip(chosen,Y)),Z)==D*target.get(m,Z),('all original residual integer rows',m)
        physical=[]
        for j,y in zip(chosen,Y):
            Dj,gj=scales[j];physical.append(RF(ep(y*Dj*gT),ep(D*gj*DT)).encode())
        report={'status':'EXACT_TAU24_GRADED_RESIDUAL_MEMBERSHIP_ALL62_ROWS_FROM_FULL_INTEGER_CRAMER_GRID',
                'selected_original_Pf_sources':[ids[j]for j in chosen],
                'primitive_column_scales':[{'source':ids[j],'denominator':list(map(int,scales[j][0].coeffs())),
                                          'content':list(map(int,scales[j][1].coeffs()))}for j in chosen],
                'primitive_target_scale':{'denominator':list(map(int,DT.coeffs())),'content':list(map(int,gT.coeffs()))},
                'common_solution_denominator':list(map(int,D.coeffs())),
                'primitive_solution_numerators':[list(map(int,y.coeffs()))for y in Y],
                'actual_original_residual_weights':physical,'all_residual_rows_exact':len(mons),
                'full_grid_degree_bound':degree,'Cauchy_Hadamard_integer_coefficient_bound':str(bound),
                'CRT_primes':primes,'bad_primes':bad,'CRT_modulus':str(modulus),'strict_modulus_gt_twice_bound':True,
                'native_input_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
                'input_residual_sha256':hashlib.sha256(old.read_bytes()).hexdigest(),
                'limits':['Fresh original source/positive-basis and reduction-trace replay is required before adopting originalPA0 or genericAS exclusion.']}
        (scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0)
        print(report['status'],'seconds',time.monotonic()-start,flush=True);return report
    except BaseException as e:
        r={'status':'BOUNDED_UNIVARIATE_CRAMER_GRID_STOP','error':repr(e),'seconds':time.monotonic()-start}
        (scratch/'report.json').write_text(json.dumps(r,indent=2)+'\n');signal.alarm(0)
        print(r['status'],repr(e),'seconds',r['seconds'],flush=True);return r


if __name__=='__main__':run()
