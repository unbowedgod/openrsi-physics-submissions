# P100: remaining cyclic-family computations (too big for the shared laptop)

All additive cyclic [[n,1]]_3 codes, ALL origins (syndrome x logical Wigner origin), orbit representatives.
- n=14: 196 orbits; each needs FFTs over 3^15 = 14.3M points (~230 MB complex) per grid value. Expected ~2-6 min/orbit on one core -> ~10-20 h single core; trivially parallel.
  `python orbit_scan.py 14 lean`  (writes orb_14_all.jsonl; field thr_all = highest grid e reached by any origin)
- n=16: 32,256 codes (orbit count not yet computed; expect a few hundred); FFT over 3^17 = 129M points (~2 GB complex) per grid value. Needs >= 8 GB RAM per worker; estimate 1-3 days single core.
  `python orbit_scan.py 16 lean`
- Exact certificates for n=13 (all origins) need integer (D,F) for 3^14 origins: `python cert.py 13 all` (~4-6 GB RAM).
