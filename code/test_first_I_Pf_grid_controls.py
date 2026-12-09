#!/usr/bin/env python3
"""Independent exact rational-polynomial control and bad-degree rejection."""
import math,os,subprocess
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT

def run():
    ctx=fmpq_mpoly_ctx.get(('k','tau'));k,t=ctx.gens();one=ctx.constant(1);zero=ctx.constant(0);A=[[one/2,k],[t,one+2*k*t]]
    expected=[[k+t,(k+t)*t],[(k*k)/3,(k+t)*k]];original=[[k+t,t],[(k*k)/3,k]];B=[[sum((A[i][j]*original[j][a]for j in range(2)),zero)for a in range(2)]for i in range(2)]
    base=ROOT/'work/first_I_Pf_grid_controls';base.mkdir(parents=True,exist_ok=True);env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';env['LD_LIBRARY_PATH']=str(__import__('pathlib').Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=base/'grid'
    subprocess.run(['g++','-O3','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_Pf_quotient_grid.cpp'),lib,'-lgmp','-o',str(binary)],check=True,timeout=30,env=env)
    def write(path,bad):
        path.mkdir(exist_ok=True);polys=[A[i][j]if j<2 else B[i][j-2]for i in range(2)for j in range(4)]
        if bad:polys[2]+=k**5
        polys += [one]*19+[one,k+t]
        with(path/'grid_input.txt').open('w')as out:
            out.write('2 2 19 4 4 29\n')
            for f in polys:
                dd=f.to_dict();den=math.lcm(*(int(c.denominator)for c in dd.values()));dk,dt=map(int,f.degrees());out.write(f'{max(dk,0)} {max(dt,0)} {len(dd)} {den}\n')
                for(a,b),c in dd.items():out.write(f'{a} {b} {int(c*den)}\n')
            for i in range(8):out.write(' '.join(['0']*19)+'\n')
    good=base/'good';write(good,False);p=1000000009;r=subprocess.run([str(binary),str(good),str(p),str(good)],capture_output=True,text=True,check=True,timeout=30,env=env);lines=(good/'grid_coefficients.txt').read_text().splitlines();assert list(map(int,lines[0].split()))==[2,2,4,4,p]
    for z,line in enumerate(lines[1:]):
        got=list(map(int,line.split()));want=[0]*16
        for(a,b),c in expected[z//2][z%2].to_dict().items():want[a*4+b]=int(c.numerator)*pow(int(c.denominator),-1,p)%p
        assert got==want
    bad=base/'bad_degree';write(bad,True);failure=subprocess.run([str(binary),str(bad),str(p),str(bad)],capture_output=True,text=True,timeout=30,env=env);assert failure.returncode!=0 and 'heldout point rejects' in failure.stderr and not(bad/'grid_coefficients.txt').exists()
    print('PASS exact rational two-parameter matrix coefficients and actual insufficient-degree ansatz rejected at heldout point')

if __name__=='__main__':run()
