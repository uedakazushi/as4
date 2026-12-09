import sys;sys.path.insert(0,'code')
from pathlib import Path
src=Path('work/1003_double110_torus_scan.py').read_text();a=src[:src.index('jobs=[];models=[]')].replace('1003_double110_torus_scan','1004_complement_shear_scan');tail=src[src.index("(folder/'models.json')"):];middle='''jobs=[];models=[]
for name,axis in [('double3_lambda100',8),('double3_lambda101',2)]:
 D=build_model(False,name);R=D['ring'];v=D['variables']
 for epsilon in(0,1):
  case={'name':'axis'+str(axis)+'_'+str(epsilon),'substitutions':{1:1,0:0,axis:epsilon}}
''';loop=src[src.index('    su={'):src.index("(folder/'models.json')")];loop='\n'.join('  '+line[4:] if line.startswith('    ')else line for line in loop.splitlines())+'\n';# indent loop two spaces under inner for
Path('work/1004_complement_shear_scan_generated.py').write_text(a+middle+loop+tail)
