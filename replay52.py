"""Alternate reconstruction: polynomial division and complementary strings."""
from replaycross import pairs3,run
from pathlib import Path
import json

if __name__=='__main__':
    for m in (25,26):
        data=json.loads(Path(__file__).with_name(f'cross{2*m}.json').read_text())
        counts=[]
        for ks in pairs3(m):
            if ks==(8,9,9):continue
            counts.append(run(ks,*data.pop('-'.join(map(str,ks)))))
        print(m,len(counts),*[sum(v) for v in zip(*counts)],flush=True)
        assert not data
