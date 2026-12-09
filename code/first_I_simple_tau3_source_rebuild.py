"""Fresh complete1665-source constant input at actual tau3."""
import hashlib,itertools,struct
from first_I_simple_xy_one_source import source_data


def rebuild(work):
    sources,targets,spec=source_data(work);mons=[tuple(w.count(i)for i in range(12))for w in itertools.combinations_with_replacement(range(12),4)];path=work/'original.bin'
    with path.open('wb')as out:
        out.write(struct.pack('<IIII',0x4153344B,0,1665,3))
        for key,col in enumerate(sources+targets):
            cells={sum(int(e)<<(4*i)for i,e in enumerate(mons[j])):int(q(3))for j,q in col.items()if q(3)};out.write(struct.pack('<II',key,len(cells)))
            for row,c in sorted(cells.items()):text=str(c).encode();out.write(struct.pack('<QIII',row,1,0,len(text)));out.write(text)
    return spec,hashlib.sha256(path.read_bytes()).hexdigest()
