from pathlib import Path
s=Path('work/4641_closed_diagonal_orbit_maps.py').read_text();start=s.index("st=time.monotonic();source=");end=s.index("for value in ['2'")
pre=s[start:end];pre=pre[:pre.index(';records=')]+";records=reduced;pc=fmpq_mpoly_ctx.get(('x','y','t'));T=fmpq_poly([0,1]);reports=[]\n"
pre=pre.replace("st=time.monotonic();source=", "st=time.monotonic();source=").replace('Path.cwd()','root').replace("json.load(open('research_inputs/", "json.loads((root/'research_inputs/")
# Construct a clear setup explicitly rather than translating open() calls.
pre="""st=time.monotonic();source=fresh_diagonal_sources(root);family=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json').read_text());reflection=json.loads((root/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json').read_text());records=reduced;pc=fmpq_mpoly_ctx.get(('x','y','t'));T=fmpq_poly([0,1]);reports=[]
"""
body=s[end:];last="reports.append(r);Path('work/4641_closed_diagonal_orbit_maps.json').write_text(json.dumps(reports,indent=2)+'\\n');print('CLOSED_ORBIT_MAPS',value,int(count),fixes,time.monotonic()-st,flush=True)";assert last in body;body=body.replace(last,"reports.append(r);print('PASS_CLOSED_ORBIT_MAPS',value,int(count),fixes,time.monotonic()-st,flush=True)")
body=body.replace(" # Verify both actual generator matrices", " if value=='7':\n  doubled=fmpq_poly([1])\n  for f in sep['factors']:\n   if f['local_length']==2:doubled=doubled*fmpq_poly([fmpq(c) for c in f['coefficients']])\n  assert G.gcd(gm-T)==doubled/doubled.leading_coefficient()\n # Verify both actual generator matrices")
imports=s[:start];imports=imports.replace("sys.path.insert(0,'code')\n",'');imports=imports.replace('import sys,json,time,functools,itertools','import json,time,functools,itertools')
Path('code/diagonal_closed_orbit_maps.py').write_text('"""Exact full Klein-four orbits on the complete reduced closed candidate fibers."""\n'+imports+'\ndef verify_closed_diagonal_orbit_maps(root,reduced,seps):\n'+''.join(' '+line+'\n' for line in (pre+body).splitlines())+' return reports\n')
print('CLOSED_FULL_ORBIT_HELPER_PREPARED')
