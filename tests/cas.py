"""Cas de comparaison pour compare.m : une ligne par paire de caractéristiques.

Colonnes : loi, type 1, valeur 1, ordre 1, type 2, valeur 2, ordre 2, lb, ub,
h1, h2, plusieurs, statut (0 : trouvée, 1 : aucune, 2 : trop concentrée,
3 : indéterminée). Types : 1 espérance, 2 écart type, 3 mode, 4 quantile.
"""
import random
import sys
from itertools import combinations
from math import inf, isinf, nan
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "web"))
import priors as P

R = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 21)
LOIS = ["gamma", "invgamma1", "invgamma2", "weibull", "beta", "normale", "uniforme"]
TYPE = {"mu": 1, "sigma": 2, "mode": 3, "q1": 4, "q2": 4}
STATUT = {"concentree": 2, "position": 3}
PAIRES = list(combinations(TYPE, 2))
ORDRES = [(.05, .95), (.1, .6), (.25, .75), (.1, .5)]


def ligne(loi, paire, v, p):
    try:
        h1, h2, plusieurs = P.hyperparametres(loi, list(paire), v, p)
        statut = 0
    except P.Impossible as erreur:
        h1, h2, plusieurs, statut = nan, nan, 0, STATUT.get(str(erreur), 1)
    x = [LOIS.index(loi) + 1]
    for k in paire:
        x += [TYPE[k], v[k], p[int(k[1]) - 1] if k[0] == "q" else nan]
    x += [v.get("lb", nan), v.get("ub", nan), h1, h2, int(plusieurs), statut]
    print(",".join(repr(float(y)) for y in x))


# Des lois tirées au hasard : on doit les retrouver à partir de chaque paire.
for loi, c in P.curseurs().items():
    reglages = [k for t, g in c["groupes"] if t in ("hyper", "support", "bornes") for k in g]
    n = 0
    while n < 25:
        v = {}
        for k in reglages:
            a, b, u = k["min"], k["max"], R.random()
            v[k["cle"]] = a*(b/a)**u if k["log"] else a + u*(b - a)
        if loi == "normale" and R.random() < .3:
            v["ub"] = inf
        p = R.choice(ORDRES)
        try:
            r = P.calcule({"loi": loi, "p": p, "x0": 0, "x1": 1, "paire": ["h1", "h2"], "v": v})
        except P.Impossible:
            continue
        n += 1
        for paire in PAIRES:
            x = [r[k] for k in paire]
            if any(y is None or isinstance(y, list) or isinf(y) or
                   (k == "mode" and y in (r["lb"], r["ub"])) for k, y in zip(paire, x)):
                continue
            s = {} if loi == "uniforme" else {k: v[k] for k in ("lb", "ub") if k in v}
            if loi in P.LOI:
                s["ub"] = inf
            ligne(loi, paire, {**s, **dict(zip(paire, x))}, p)

# Des paires quelconques, puis des paires presque dégénérées.
for loi in LOIS:
    for i in range(200):
        paire, p = R.choice(PAIRES), R.choice(ORDRES)
        if loi == "uniforme" and "mode" in paire:
            continue
        x = R.uniform(.05, .9)
        e = x*10**R.uniform(-7, -1) if i % 2 else R.uniform(.02, .6)
        v = {paire[0]: x, paire[1]: x + e*(1 if paire[0] == "q1" else R.choice((-1, 1)))}
        if "sigma" in paire:
            v = {k: e if k == "sigma" else x for k in paire}
        if loi != "uniforme":
            v["lb"] = 0.0
            v["ub"] = 1.0 if loi == "beta" or (loi == "normale" and i % 3) else inf
        ligne(loi, paire, v, p)
