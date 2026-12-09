from pathlib import Path
p=Path('code/verify_scalar_quarter_finite_three_simple_edge0_complete.py').read_text();prefix=p.split('data=json.loads')[0].replace('simple3_flag_edge_eps0','simple3_flag_edge_eps1').replace('SIMPLE_EDGE0','SIMPLE_EDGE1').replace('simple_edge0_elimination','simple_edge1_elimination');Path('code/verify_scalar_quarter_finite_three_simple_edge1_complete.py').write_text(prefix+'''r,m,n,p=sv[0],sv[11],sv[13],sv[12];x=m+2*n
core=[sv[j]for j in(2,3,4,5,14)]+[2*sv[10]-m+2*n,sv[9]-2*n,2*sv[7]+x,sv[6]-2*r*n,r*x*x-4*sv[6]*m-x*x-4*sv[6]*p]
chart('v0one_v1zero',{0:1,1:0,5:0},True)
chart('v1one_core',{1:1,8:0},False,core)
chart('bothzero_v2one_v6zero',{0:0,1:0,2:1,6:0},True)
chart('bothzero_v2one_v11zero',{0:0,1:0,2:1,4:s.Rational(1,2),6:1,11:0},True)
chart('bothzero_v2one_v7zero',{0:0,1:0,2:1,4:s.Rational(1,2),6:1,8:sv[5]-1,7:0},True)
chart('bothzero_v2one_last',{0:0,1:0,2:1,4:s.Rational(1,2),6:1,5:0,8:-1,10:0},True)
chart('bothzero_v2zero',{0:0,1:0,2:0,4:1,6:0,11:1+sv[5]*sv[9]},True)
print('ALL_PRIMITIVE_REPLAYS_PASS',flush=True)
''')
