from pathlib import Path
s=Path('work/3928_export_conditional_global_M4.py').read_text();a=s.index('free=[1,3,4,5,6,7,8,9,11]');b=s.index('\ndef strip(p):',a)
replacement='''free=[0,1,3,4,5,6,8,9,11];co=[[fmpq_mpoly(c,ctx)for c in row]for row in D['linear_rows']];sub=[v[j]if j in free else zero for j in range(12)];rest=sum((co[0][j]*v[j]for j in free if j!=0),zero);sub[7]=-(delta*v[0]+rest)/4;sub[0]=v[0]-2*sub[7];sub[2]=-fmpq(3,2)*sum((co[1][j]*sub[j]for j in range(12)if j!=2),zero);sub[10]=-sum((co[2][j]*sub[j]for j in range(12)if j!=10),zero)
assert sub[0]+2*sub[7]==v[0]
assert all(not sum((c*vv for c,vv in zip(row,sub)),zero)for row in co)
Path('work/3930_global_unit_linear_substitution.json').write_text(json.dumps({'scope':'All closed parameters: polynomial isomorphism from nine coordinates to kernel of threeL; NO necessity assertion','free_variable_labels':['w0','v1','v3','v4','v5','v6','v8','v9','v11'],'free_indices':free,'inverse_w0':'v0+2*v7','substitution':list(map(str,sub)),'parameter_degrees':[max((sum(m[12:])for m in p.to_dict()),default=0)for p in sub]},indent=2,default=int)+'\\n')
print('ALL_CLOSED_UNIT_LINEAR_TRIVIALIZATION_VERIFIED',time.monotonic()-st,flush=True)'''
s=s[:a]+replacement+s[b:];s=s.replace('3928_','3930_');s=s.replace("'3930_global_unit_linear_substitution", "'3930_global_unit_linear_substitution")
# The coordinate map has no parameter denominators. Generic content removal is kept separate.
Path('work/3930_export_unit_conditional_M4.py').write_text(s);print('PREPARED_UNIT_LINEAR_COORDINATE_EXPORT')
