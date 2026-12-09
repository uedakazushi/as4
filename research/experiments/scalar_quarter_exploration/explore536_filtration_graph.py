exec(open('work/explore533_apolar.py').read().split("if __name__")[0])
spaces=[mat(rows)for rows in json.loads(Path('work/535_plane_candidates.json').read_text())];lookup={key(U):j for j,U in enumerate(spaces)};records=[]
for j,U in enumerate(spaces):
 axes=[k for k in range(4)if rb(mat([list(row)for row in key(U)]+[axis[k]])).nrows()==2];assert len(axes)==1;ax=axes[0];x=next(row for row in key(U)if tuple(row)!=axis[ax] and rb(mat([axis[ax],row])).nrows()==2);C,good=colon(mat([axis[ax]]),x);II=getideal(U);Q=coordinates[2]*null(II[2]);assert Q.ncols()==1;Q=mat([[int(Q[4*a+b,0])for b in range(4)]for a in range(4)]);V=rb(null(Q.transpose()).transpose());print('PLANE',j,'AXIS',ax,'COLON',lookup.get(key(C),-1),'DUAL',lookup.get(key(V),-1),'LINEAR',good,'HQUOTIENT',[dims[n]-II[n].nrows()for n in range(5)],flush=True);records.append({'axis':ax,'colon':lookup.get(key(C),-1),'dual':lookup.get(key(V),-1),'linear':good})
closed=set(range(len(spaces)))
while True:
 new={j for j in closed if records[j]['colon']in closed and records[j]['dual']in closed and records[j]['linear']}
 if new==closed:break
 closed=new
print('CLOSED',sorted(closed),flush=True)
Path('work/536_filtration_graph.json').write_text(json.dumps({'spaces':[key(U)for U in spaces],'records':records,'closed':sorted(closed)},indent=2)+'\n')
