"""Initial comparison parameters in the conventions of range66."""
data={32: (2540, 4110, 10900, 16600, 28290, 30, 31575, 5710), 31: (2640, 4060, 10900, 16600, 27830, 25, 31585, 5710), 30: (2750, 4000, 10900, 16600, 27330, 20, 31830, 5710), 29: (2870, 3950, 11000, 16600, 26790, 16, 31850, 5690), 28: (3010, 3900, 11200, 16600, 26190, 12, 31745, 5660)}
gain={32: 22695, 31: 21362, 30: 20029, 29: 18725, 28: 17450}
initial={32: [0, 16599890903344, 0, -7622843653797, 0, 1048966227977, 0, -68133854158, 0, 2442814993, 0, -42948090], 31: [0, 16599909460984, 0, -7622983721217, 0, 1049131134311, 0, -68200535861, 0, 2453661352, 0, -43558475], 30: [0, 16599926359394, 0, -7623115775418, 0, 1049292091617, 0, -68267914324, 0, 2465007047, 0, -44219443], 29: [0, 16599941364450, 0, -7623237613808, 0, 1049446385259, 0, -68335018031, 0, 2476746197, 0, -44929942], 28: [0, 16599954751786, 0, -7623351068043, 0, 1049596330752, 0, -68403074299, 0, 2489171068, 0, -45714737]}

# m: (upper threshold for the centered trace, third eigenvalue cap x 100)
limits={32:(96,358),31:(98,350),30:(106,342),29:(116,334),28:(108,326)}
planes=[[32,3,140,21840],[31,3,140,20490],[30,3,140,19150],[29,3,140,17810],[28,3,140,16460]]
from contextlib import contextmanager
@contextmanager
def extend(*sector_modules):
    """Supply the five new dimensions to the earlier generic checks.
    Prior tables are disjoint. Restore the earlier modules on exit."""
    import rangeparams66 as P
    assert not (set(P.data)|set(P.gain)|set(P.initial)) & set(data)
    for mod in sector_modules:assert all(r[0]>32 for r in mod.LIST)
    P.data.update(data)
    P.gain.update(gain)
    P.initial.update(initial)
    for mod in sector_modules:mod.LIST.extend(planes)
    try:yield
    finally:
        for mod in sector_modules:del mod.LIST[-len(planes):]
        for m in data:
            del P.gain[m],P.data[m],P.initial[m]
