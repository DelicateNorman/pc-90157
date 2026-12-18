"""Independent weighted reconstruction, starting with the mean tests."""
from pathlib import Path
import json
from replaycross import pairs3,run

if __name__=='__main__':
    data=json.loads(Path(__file__).with_name('cross54.json').read_text())
    counts=[]
    for ks in reversed(list(pairs3(27))):
        counts.append(run(ks,*data.pop('-'.join(map(str,ks)))))
        if len(counts)==10:print('checked ten leading triples',flush=True)
    assert not data
    print(27,len(counts),*[sum(v) for v in zip(*counts)],flush=True)
