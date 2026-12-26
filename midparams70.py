"""The middle split at 40 fermions in 70 orbitals."""
import extra70 as base
triples=base.triples+[(10, 10, 15)]
thresholds=base.thresholds+[(392, 597, 117)]
prefix70=base.prefix70+[{1: 24521, 2: 24068, 3: 23086, 4: 21906}]
eta70=base.eta70+[(601, 601, 495)]
params=base.params+[[736, [87, 87, 212, 78, 159], [366, 366, 1049], [19, 197], [23819, 23819, 22543, 11125, 11125, 9502, 163699, 774]]]
counts=base.counts+[(898, 131)]
ranges=base.ranges+[[(6817, 168), (7095, 142), (7220, 130), (7288, 123), (7328, 119), (7352, 117), (0, 117)]]
floors=base.floors+[[[6817, 20127, [2144, 2144, 605, 61253, 61253, 92004, 8741, 8741, 4368]], [7095, 24796, [2265, 2265, 810, 65532, 65532, 91786, 8418, 8418, 4813]], [7220, 27357, [2321, 2321, 912, 67453, 67453, 91694, 8283, 8283, 5013]], [7288, 28885, [2354, 2354, 969, 68498, 68498, 91645, 8213, 8213, 5122]], [7328, 29832, [2375, 2375, 1005, 69112, 69112, 91616, 8172, 8172, 5186]], [7352, 30417, [2386, 2386, 1025, 69480, 69480, 91600, 8148, 8148, 5224]]]]
ceilings=base.ceilings+[[[7664, 7664, 8804], [7254, 7254, 8683]]]

def read_all():
    from pathlib import Path
    import gzip,json
    with gzip.open(Path(__file__).with_name('middle70.json.gz')) as f:entries=json.load(f)
    assert len(entries)==1
    return base.read_all()+entries
