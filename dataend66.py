"""Units and branch data for the last two triples in 66 orbitals."""
from tables66 import triples,eta66
from tables66 import thresholds as prior, prefix66 as old
thresholds={13:prior[13],17:(362,608,109)}
prefix66={13:old[13],17:{1:21926,2:21495,3:20544,4:19442}}
counts={13:(937,125),17:(948,129)}
# K times 100, five caps, three contraction bounds, eight test parameters times 100000.
params={13:(694,[75,100,180,75,125],[299,392,879],[23228,23847,22510,13132,11794,9970,190000,130]),
        17:(701,[100,100,170,85,210],[392,392,775],[23113,23113,22655,11735,11735,9916,190000,193])}
# Upper endpoints in hundredths (zero for the original H), orbital thresholds in hundredths.
branches={13:((680,127),(0,115)),17:((675,132),(690,118),(0,109))}
# Lower cut in hundredths, floor in tenths and three triples of prices times 10000.
prices={13:[(680,140,[1983,1790,865,65051,66582,82367,7527,8074,5688])],
        17:[(675,134,[1708,1708,918,65999,65999,80502,7769,7769,5787]),
            (690,152,[1809,1809,984,67386,67386,82229,7815,7815,5743])]}
# Upper caps for multiplication and removal times 1000.
ceilings={13:([7092,7455,8300],[6657,7081,8171]),17:([7451,7451,8174],[7078,7078,7984])}
