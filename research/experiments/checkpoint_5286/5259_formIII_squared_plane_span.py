exec(open('work/5258_formIII_generic_necessary_plane_span.py').read().split("print('SETUP'")[0])
print('SETUP_SQUARED',parameter,time.monotonic()-st,flush=True)
sources=[p*v for p in polys for v in rv]
targets=[convert(P*f*f)for f in forms]
members,blocks=modular_members_by_blocks(sources,targets,65537)
report={'parameter':str(parameter),'target':'P*psi_i^2','necessary_planes':indices,'members_GF65537':[indices[j]for j in members],'blocks':blocks,'seconds':time.monotonic()-st,'discovery_only':True}
Path('work/5259_formIII_squared_planes_'+str(parameter).replace('/','_')+'.json').write_text(json.dumps(report,indent=2)+'\n');print(report,flush=True)
