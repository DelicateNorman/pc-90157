"""Alternate reconstruction: polynomial division and complementary strings."""
from replaycross import pairs3,run
from pathlib import Path
import json

if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('cross46.json').read_text())
    for m in (22,23):
        counts=[]
        for ks in pairs3(m):
            if ks==(7,8,8):continue
            counts.append(run(ks,*data.pop('-'.join(map(str,ks)))))
        print(m,len(counts),*[sum(v) for v in zip(*counts)],flush=True)
    assert not data
