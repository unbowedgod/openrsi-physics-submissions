"""Channel-by-channel content of the two key identities (M) and (T)."""
import sympy as sp
from master import CHANNELS, channel_terms, safe
for key in [((2,3),(1,4,6,5)), ((1,4),(2,3),(5,6))]:
    print('colour', key, 'safe', safe(key))
    for T, K in CHANNELS.items():
        ct = channel_terms(T).get(key)
        if ct is not None and sp.simplify(ct) != 0:
            print('   T', T, ' K_T*2/eps =', K, '  colour-projected product =', sp.factor(ct))
