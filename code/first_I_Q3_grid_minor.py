#!/usr/bin/env python3
"""Rigorous integer-height bounded tensor-grid reconstruction of a 22 minor.

The whole tensor grid proves each modular polynomial, and modulus>2B proves
the integer lift by Cauchy/Hadamard. Bounds:33 primes,120s/prime,600s/stage.
"""
import json,math,os,subprocess,time
from pathlib import Path
from sympy import prevprime
from flint import fmpz_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_Q3_S_polynomial_input import build
from exact_parameter_fraction import PC
from first_I_uniform_cubic_rank import Units,generate

COLS=[8,35,34,6,33,18,5,38,14,45,48,11,17,36,16,39,40,15,1,29,46,23]

def prepare(columns):
    inp=archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz')
    M,scales=build(inp);assert len(columns)==22 and len(set(columns))==22
    A=[[row[j]for j in columns]for row in M];constants=[[],[]]
    for axis in range(2):
        for i in range(22):
            vec=A[i]if axis==0 else[row[i]for row in A]
            g=math.gcd(*(int(c)for p in vec for c in p.to_dict().values()));assert g>0
            constants[axis].append(g)
            for j in range(22):
                if axis==0:A[i][j]//=g
                else:A[j][i]//=g
    D=[sum(max(int(p.degrees()[h])for p in row if p)for row in A)for h in range(2)]
    B2=math.prod(sum(sum(abs(int(c))for c in p.to_dict().values())**2 for p in row)for row in A)
    B=math.isqrt(B2)+1;assert B>0 and all(d<=264 for d in D)
    return A,{'columns':columns,'row_and_column_integer_contents':constants,
              'degree_bounds':D,'squared_coefficient_bound':str(B2),'coefficient_bound':str(B)}

def backend(scratch):
    exe=scratch/'det_grid'
    lib=Path('/tmp/as4-singular/usr/lib/x86_64-linux-gnu')
    inc=Path('/tmp/as4-singular/usr/include')
    subprocess.run(['g++','-O3','-std=c++17','-I'+str(inc),str(ROOT/'code/first_I_bivariate_det_grid.cpp'),str(lib/'libflint.so.17.0.0'),'-Wl,-rpath,'+str(lib),'-lgmp','-o',str(exe)],check=True,timeout=60)
    env=os.environ.copy();env['LD_LIBRARY_PATH']=str(lib)+os.pathsep+env.get('LD_LIBRARY_PATH','')
    return exe,env

def reconstruct(A,recipe,scratch,exe,env,deadline):
    Dk,Dt=recipe['degree_bounds'];B=int(recipe['coefficient_bound']);size=(Dk+1)*(Dt+1)
    source=scratch/'input.txt'
    with source.open('w')as f:
        f.write(f'22 {Dk} {Dt}\n')
        for row in A:
            for p in row:
                assert all(int(c).bit_length()<=512 for c in p.to_dict().values())
                f.write(str(len(p))+'\n')
                for(a,b),c in sorted(p.to_dict().items()):f.write(f'{a} {b} {c}\n')
    residues=[0]*size;modulus=1;primes=[];p=1073741824
    while modulus<=2*B:
        assert len(primes)<33,'33-prime bound';remaining=deadline-time.monotonic();assert remaining>0,'600-second grid stage'
        p=int(prevprime(p));output=scratch/f'prime{len(primes)}.txt';assert not output.exists()
        subprocess.run([str(exe),str(source),str(p),str(output)],env=env,check=True,timeout=min(120,remaining))
        values=list(map(int,output.read_text().split()));assert values[:3]==[Dk,Dt,p]and len(values)==size+3
        inv=pow(modulus,-1,p)
        for i,c in enumerate(values[3:]):
            assert 0<=c<p
            residues[i]+=modulus*((c-residues[i])%p*inv%p)
        modulus*=p;primes.append(p)
        print('INTEGER_GRID_MINOR_PRIME',len(primes),'modulus_bits',modulus.bit_length(),'bound_bits',B.bit_length(),flush=True)
    half=modulus//2;co={}
    for i,c in enumerate(residues):
        if c>half:c-=modulus
        assert abs(c)<=B,'integer determinant height violated'
        if c:co[(i//(Dt+1),i%(Dt+1))]=c
    det=PC.from_dict(co);assert det
    for x,y in [(4,3),(239,277),(998,611)]:
        assert int(det(x,y))==int(fmpz_mat([[int(p(x,y))for p in row]for row in A]).det())
    return det,{'primes':primes,'modulus':str(modulus),'coefficient_count':len(det),
                'actual_degree':list(map(int,det.degrees())),'exact_integer_point_controls':3}

def run(columns=COLS,label='sparse'):
    start=time.monotonic();scratch=ROOT/f'work/first_I_Q3_grid_minor_{label}';scratch.mkdir(parents=True,exist_ok=True)
    assert not(scratch/'report.json').exists(),'do not repeat completed/stopped grid minor'
    A,recipe=prepare(columns);exe,env=backend(scratch)
    report={'status':'BOUNDED_GRID_MINOR_STARTED','recipe':recipe}
    try:
        det,crt=reconstruct(A,recipe,scratch,exe,env,start+600);report.update({'status':'EXACT_INTEGER_GRID_MINOR','determinant':str(det),'CRT':crt})
        inp=archive('research_inputs/first_I_Q3_cubic_S_matrix_discovery.json.gz');units=Units(generate(scratch/'units')['S21_factors']+inp['fixed_factor_polynomials']);res=det;factors=[]
        for a in sorted(units.atoms,key=lambda f:sum(map(int,f.degrees()))):
            e=0
            while res.degrees()!=(0,0):
                q,r=divmod(res,a)
                if r:break
                res=q;e+=1
            if e:factors.append({'polynomial':str(a),'exponent':e})
        content,ff=res.factor();report.update({'known_unit_factors':factors,'residual':str(res),'residual_integer_content':str(content),'residual_factors':[{'polynomial':str(f),'exponent':int(e),'degrees':list(map(int,f.degrees()))}for f,e in ff]})
        print('EXACT_GRID_MINOR_RESIDUAL',[(r['degrees'],r['exponent'])for r in report['residual_factors']],'seconds',time.monotonic()-start,flush=True)
    except BaseException as e:report['error']=str(e);raise
    finally:report['seconds']=time.monotonic()-start;(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n')
    return report

if __name__=='__main__':run()
