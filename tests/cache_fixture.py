"""Deterministic synthetic spectrum with an independent weighted k-mer oracle."""
import random
import json
from pathlib import Path

def make_fixture(p):
    p.mkdir(exist_ok=True)
    rng=random.Random(671); k=15; n=64
    rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
    canon=lambda s:min(s,rc(s))
    unitigs=[]; colors=[]; seen=set()
    for i in range(32):
        size=[1,4,16,32,48,60,63,64][i%8]
        cs=sorted(rng.sample(range(n),size))
        while True:
            s=''.join(rng.choices('ACGT',k=120))
            kmers=[canon(s[j:j+k]) for j in range(len(s)-k+1)]
            if len(set(kmers))==len(kmers) and not seen.intersection(kmers):break
        seen.update(kmers);unitigs.append(s);colors.append(cs)
    base=p/'tiny'
    Path(str(base)+'.metadata.txt').write_text(f'k={k}\nnum_kmers={len(seen)}\nnum_colors={n}\nnum_unitigs={len(unitigs)}\nnum_color_sets={len(colors)}\n')
    Path(str(base)+'.unitigs.fa').write_text(''.join(f'> color_set_id={i}\n{s}\n' for i,s in enumerate(unitigs)))
    Path(str(base)+'.color_sets.txt').write_text(''.join(f'color_set_id={i} size={len(cs)} '+ ' '.join(map(str,cs))+'\n' for i,cs in enumerate(colors)))
    Path(str(base)+'.filenames.txt').write_text(''.join(f'reference_{i:03d}\n' for i in range(n)))
    queries=['', 'ACG', 'N'*120, unitigs[0][:k],rc(unitigs[0][:k]),unitigs[0][:k+1], unitigs[0],rc(unitigs[0]),unitigs[0][:k]+'N'+unitigs[0][:k]+'N'+unitigs[1][:k],unitigs[1][:k]+'N'+unitigs[0][:k]+'N'+unitigs[1][:k],unitigs[0][:k]+'N'+unitigs[2][:k],unitigs[7],unitigs[0][:7]+'N'+unitigs[0][8:]]
    queries+=unitigs+[rc(s) for s in unitigs]
    queries+=[''.join(rng.choices('ACGTN',k=rng.randrange(0,180))) for _ in range(128)]
    queries*=7
    (p/'queries.fa').write_text(''.join(f'>duplicate\n{s}\n' for s in queries))
    (p/'fixture.json').write_text(json.dumps(dict(k=k,num_colors=n,unitigs=unitigs,colors=colors,queries=queries),indent=2))
    return dict(k=k, num_colors=n, unitigs=unitigs, colors=colors, queries=queries)
