import sys
for p in (r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\cross_session', r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\paper_figures', r'c:\Users\rbondarenko\projects\2P_Scripts\axon analysis\rb24_recordings'):
    if p not in sys.path: sys.path.insert(0, p)
