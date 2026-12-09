exec(open('work/5115_X17_symmetric_projection_basepoints.py').read())
M=[]
for a in range(4):
 for b in range(4):
  for c in range(4):M.append([R[4*a+b][j]if z==c else F.zero for z in range(4)for j in range(6)]+[R[4*b+c][j]if z==a else F.zero for z in range(4)for j in range(6)])
red,pc=echelon(M);print('X17_EXACT_DEGREE3_RANK',len(pc),'A3',64-len(pc),time.monotonic()-st,flush=True)
Path('work/5120_X17_exact_degree3_obstruction.json').write_text(json.dumps({'status':'PASS_X17_EXACT_DEGREE3_RANK','rank_VR_plus_RV':len(pc),'A3_dimension':64-len(pc),'pivot_columns':pc,'seconds':time.monotonic()-st},indent=2)+'\n')
