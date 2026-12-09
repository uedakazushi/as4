from pathlib import Path
import json
p=Path('work/7405_independent_literal_unit_row_relations.txt');d=json.load(open('work/7405_independent_unit_row_relations.json'));lines=p.read_text().splitlines();n=int(lines[0]);assert n==8 and d['drops'][0]==4144;at=1;blocks=[]
for i in range(n):
 count,drop=map(int,lines[at].split());block=lines[at:at+1+count];assert len(block)==count+1;blocks.append(block);at+=1+count
assert at==len(lines)and all(all(int(x.split()[0])!=4144 for x in b[1:])for b in blocks[1:]);out=['7']
for b in blocks[1:]:out.extend(b)
Path('work/7407_remaining_seven_cubic_literal_relations.txt').write_text('\n'.join(out)+'\n');Path('work/7407_remaining_seven_cubic_relations.json').write_text(json.dumps(dict(status='SEVEN_DERIVED_CANDIDATE_RELATIONS_ALL_FIRST_DROP_ZERO_FULL_ACTUAL_PENDING',drop_already_projected=4144,remaining_drops=d['drops'][1:],input_operator='work/7405_independent_unit_row_relations.json',supports=[int(b[0].split()[0])for b in blocks[1:]],scope='Derived from anchor positives using known-unit GJ; exact full actual validation on projected269 required.'),indent=2)+'\n');print('SEVEN_DERIVED_SUPPORTS',[int(b[0].split()[0])for b in blocks[1:]],flush=True)
