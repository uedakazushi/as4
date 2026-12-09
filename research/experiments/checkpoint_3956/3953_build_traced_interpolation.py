from pathlib import Path
def proc_end(s,a):
 start=s.index('{',a);depth=0
 for j in range(start,len(s)):
  if s[j]=='{':depth+=1
  elif s[j]=='}':
   depth-=1
   if depth==0:return j+1
 raise AssertionError('unbalanced procedure')
s=Path('work/ff_fast/ffmodstd.lib').read_text();s=s.replace('random(100,150)','random(2,12)').replace('random(h[i-1]+2, h[i-1]+7)','random(h[i-1]+1, h[i-1]+5)');s=s.replace('r_d = random(50, 100);','r_d = random(1,4);');s=s.replace('"modStd", list(l_1[k1])','"modStd", list(l_1[k1],0)').replace('"modStd", list(l_1[k11])','"modStd", list(l_1[k11],0)')
a=s.index('static proc stdone(');b=proc_end(s,a);block=s[a:b];k=block.index('{');block=block[:k+1]+'\n    print("TRACE_UNIV_BEGIN count="+string(in_value)+" gens="+string(ncols(I))+" timer="+string(timer));'+block[k+1:];block=block.replace('        startTasks(tk(1..in_value));','        print("TRACE_NUMERIC_BATCH_BEGIN "+string(in_value)+" timer="+string(timer));\n        startTasks(tk(1..in_value));').replace('        waitAllTasks(tk(1..in_value));','        waitAllTasks(tk(1..in_value));\n        print("TRACE_NUMERIC_BATCH_DONE "+string(in_value)+" timer="+string(timer));');s=s[:a]+block+s[b:]
a=s.index('static proc generate_uniRationalFunctions(');b=proc_end(s,a);block=s[a:b];k=block.index('{');block=block[:k+1]+'\n    print("TRACE_MULTIVAR_DIRECTIONS "+string(in)+".."+string(fn)+" timer="+string(timer));'+block[k+1:];block=block.replace('    waitAllTasks(tk(1..c_z));','    waitAllTasks(tk(1..c_z));\n    print("TRACE_MULTIVAR_DIRECTIONS_DONE timer="+string(timer));');s=s[:a]+block+s[b:]
root=Path('work/ff_trace');root.mkdir(exist_ok=True);(root/'ffmodstd.lib').write_text(s)
control=Path('work/3951_fast_ffmod_control.sing').read_text().replace('/work/ff_fast/','/work/ff_trace/');Path('work/3953_traced_control.sing').write_text(control)
main=Path('work/3952_fast_interpolation.py').read_text().replace('/work/ff_fast/','/work/ff_trace/').replace('3952_fast_Pzero_quotient','3954_traced_Pzero_quotient').replace('timeout=180','timeout=900');Path('work/3954_traced_interpolation.py').write_text(main);print('PREPARED_TRACED_LOW_HEIGHT_PROPOSAL_INTERPOLATION')
