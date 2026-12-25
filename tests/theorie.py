"""Confronte priors.py aux résultats démontrés dans la note : nombre de lois
dont l'espérance, ou le mode, et un quantile sont donnés."""
import random
import sys
from math import inf
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent / "web"))
import priors as P

R = random.Random(12)


def nombre(loi, k, x, q, p, ub):
    """Nombre de lois trouvées (2 : plusieurs), None si trop concentrée."""
    try:
        return 1 + P.hyperparametres(loi, [k, "q2"], {k: x, "q2": q, "lb": 0, "ub": ub}, (.001, p))[2]
    except P.Impossible as erreur:
        return None if str(erreur) == "concentree" else 0


def attendu(loi, k, x, q, p):
    if loi in ("beta", "normale"):
        # Limite de F(q) quand la loi se disperse.
        limite = 1 - x if (loi, k) == ("beta", "mu") else q
        if (q - x)*(p - limite) > 0:
            return {1}
        return {0, 2} if (p - 0.5)*(limite - p) > 0 and (x - 0.5)*(limite - 0.5)*(-1 if k == "mu" else 1) > 0 else {0}
    if k == "mu":
        return {1} if q < x else {0} if p <= .5 else {0, 2}
    return {1} if q > x else {0} if p >= .5 else {0, 2}


CAS = [("beta", "mu", 1), ("beta", "mode", 1), ("normale", "mode", 1), ("gamma", "mu", inf), ("gamma", "mode", inf),
       ("invgamma2", "mu", inf), ("invgamma2", "mode", inf), ("invgamma1", "mode", inf)]
essais = refus = faux = 0
for n in range(400):
    x, p = R.uniform(.05, .95), R.uniform(.03, .97)
    q = R.uniform(.02, .98) if n % 2 else x*(1 + R.choice((-1, 1))*10**R.uniform(-4, -2))
    for loi, k, ub in CAS:
        c = nombre(loi, k, x, q, p, ub)
        essais += 1
        refus += c is None
        if c is not None and c not in attendu(loi, k, x, q, p):
            faux += 1
            print("contraire :", loi, k, x, q, p, c, attendu(loi, k, x, q, p))
print(f"théorie : {essais} essais, {refus} trop concentrés, {faux} contraires")
sys.exit(faux > 0)
