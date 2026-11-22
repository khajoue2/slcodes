import itertools, json
from slcode import sl_ball, Q
from route2c import lev, greedy_lev_code
out = {}
for n in (5, 6, 7):
    C = greedy_lev_code(n, 5)   # full-length dL>=5 (Clarke-Ferreira condition), no sacrificial needed
    balls = [sl_ball(w, n) for w in C]
    bad = [(C[i],C[j]) for i in range(len(C)) for j in range(i+1,len(C))
           if not balls[i].isdisjoint(balls[j])]
    print(f"n={n}: dL>=5 greedy |C|={len(C)} -> {'WINDOWED-SAFE' if not bad else f'{len(bad)} violations {bad[:1]}'}")
    out[f"n={n}"] = {"size": len(C), "violations": len(bad)}
with open("result_route2d.json","w") as f: json.dump(out,f,default=str)
