#!/usr/bin/env python3
import json,os,subprocess
from pathlib import Path
from flint import fmpz_poly
from first_I_reflected_regular_points import ROOT

scratch=ROOT/'work/first_I_sylvester_controls';scratch.mkdir(parents=True,exist_ok=True)
env=os.environ.copy();inc=env.get('AS4_FLINT_INCLUDE','/tmp/as4-singular/usr/include');lib=env.get('AS4_FLINT_LIBRARY','/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0');env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','')
binary=scratch/'cofactor';subprocess.run(['g++','-O2','-std=c++17','-I'+inc,str(ROOT/'code/first_I_sylvester_cofactors.cpp'),lib,'-lgmp','-o',str(binary)],check=True,timeout=30,env=env)
# F=tau-k, H=tau^2-k^2; chosen adjugate column2 has first entries1,k.
(scratch/'input.txt').write_text('3 2 6\n0 0 1 -1\n0 1 0 1\n1 1 1 -1\n1 2 0 1\n2 0 2 -1\n2 2 0 1\n')
subprocess.run([str(binary),str(scratch)],check=True,timeout=10,env=env);rows=(scratch/'cofactors.txt').read_text().splitlines();polys=[]
for line in rows:
    vals=list(map(int,line.split()));assert vals[0]==len(vals)-1;polys.append(fmpz_poly(vals[1:]))
B,A=polys;x=fmpz_poly([0,1]);assert B==1 and A==x and not A-x*B and A+1-x*B
assert json.loads((scratch/'cofactor_status.json').read_text())['status']=='EXACT_INTEGER_SYLVESTER_TWO_COFACTORS'
print('PASS_EXACT_SYLVESTER_COFACTORS_AND_CHANGED_ROOT_EQUATION')
