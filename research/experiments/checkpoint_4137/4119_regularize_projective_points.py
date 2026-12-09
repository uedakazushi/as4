from pathlib import Path
exec(compile(Path('work/4115_t_axis_alternate_pivot_filtration.py').read_text().split('qroots=')[0],'original_literal_point_setup','exec'))
normalized=[]
for index,row in enumerate(points):
 if index<2:normalized.append(row);continue
 scale=row[0]+row[3];assert scale;newrow=[v/scale for v in row];assert all(not(a-scale*b)for a,b in zip(row,newrow));assert not(newrow[0]+newrow[3]-Q.one);normalized.append(newrow);print('PROJECTIVE_A_PLUS_D_NORMALIZATION',index,time.monotonic()-begin,flush=True)
report={'status':'EXACT_PROJECTIVE_RESCALE_ONLY','scope':'Sameoriginalpointlines, a+d normalization; no newASsufficiency claim','points':[[[enc4(c.a),enc4(c.b)]for c in row]for row in normalized],'filtration':lit['filtration'],'pivot_norms':lit['pivot_norms'],'principal_Pf_norm':lit['principal_Pf_norm'],'seconds':time.monotonic()-begin};Path('work/4119_regularized_points.json').write_text(json.dumps(report,separators=(',',':'))+'\n');print('EXACT_REGULARIZED_POINTS_READY',report['seconds'],flush=True)
