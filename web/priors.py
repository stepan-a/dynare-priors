"""Lois a priori de Dynare : densités, moments et hyperparamètres.

Ce module calcule ce que montrent les graphiques interactifs de la note. Il
n'utilise que la bibliothèque standard de Python : le visiteur ne télécharge
que Python lui-même (Pyodide), sans numpy ni scipy.

Le même module écrit priors.json, qui contient la description des curseurs et
les courbes affichées avant le chargement de Python. Après une modification :

    python3 priors.py > priors.json
"""

import json
from math import cos, erfc, exp, gamma, inf, isfinite, isinf, lgamma, log, pi, sqrt


class Impossible(ValueError):
    """Pas de loi pour ces valeurs ; l'argument est le code du message."""


def racine(f, a, b, n=200):
    """Zéro de f, décroissante entre a et b, par dichotomie."""
    for _ in range(n):
        c = (a + b)/2
        if f(c) > 0:
            a = c
        else:
            b = c
    return (a + b)/2


def newton(ecart, x, limite=inf):
    """Zéro de la fonction ECART de R^2 dans R^2, à partir de X. Le pas de
    Newton est réduit tant que l'écart ne diminue pas ; LIMITE borne le
    déplacement de la première coordonnée (celui de la seconde l'est à 1)."""
    h = 1e-6
    try:
        e = ecart(x)
        for _ in range(200):
            d = e[0]**2 + e[1]**2
            if d < 1e-22:
                break
            u, v = ecart([x[0] + h, x[1]]), ecart([x[0] - h, x[1]])
            j11, j21 = (u[0] - v[0])/(2*h), (u[1] - v[1])/(2*h)
            u, v = ecart([x[0], x[1] + h]), ecart([x[0], x[1] - h])
            j12, j22 = (u[0] - v[0])/(2*h), (u[1] - v[1])/(2*h)
            det = j11*j22 - j12*j21
            dx = ((-e[0]*j22 + e[1]*j12)/det, (-e[1]*j11 + e[0]*j21)/det)
            pas = min(1, 1/max(abs(dx[1]), 1e-9), limite/max(abs(dx[0]), 1e-9))
            while pas > 1e-10:
                y = [x[0] + pas*dx[0], x[1] + pas*dx[1]]
                try:
                    ey = ecart(y)
                    if ey[0]**2 + ey[1]**2 < d:
                        break
                except Impossible:
                    pass
                pas /= 2
            else:
                break
            x, e = y, ey
        if e[0]**2 + e[1]**2 < 1e-16:
            return x
    except (Impossible, ValueError, ZeroDivisionError, OverflowError):
        pass
    raise Impossible("solution")


# --- Des moments aux hyperparamètres ---------------------------------------
# mu est mesurée à partir de la borne inférieure (mu - delta dans la note).

def gamma_hyper(mu, sigma):
    return (mu/sigma)**2, sigma**2/mu


def invgamma1_hyper(mu, sigma):
    if isinf(sigma):
        return 2.0, 2*mu**2/pi
    m2 = sigma**2 + mu**2

    def f(t):  # t = log(nu - 2)
        nu = 2 + exp(t)
        return (log(2) + 2*lgamma(nu/2) + 2*log(mu) - log(m2) - t
                - 2*lgamma((nu - 1)/2))
    nu = 2 + exp(racine(f, -40, 25))
    if nu - 2 > FORME_MAX:
        raise Impossible("concentree")
    return nu, m2*(nu - 2)


def invgamma2_hyper(mu, sigma):
    r = 0.0 if isinf(sigma) else (mu/sigma)**2
    return 2*(2 + r), 2*mu*(1 + r)


def beta_hyper(mu, sigma):
    """Loi beta sur [0, 1]."""
    k = mu*(1 - mu)/sigma**2 - 1
    if k <= 0:
        raise Impossible("variance")
    return mu*k, (1 - mu)*k


def weibull_hyper(mu, sigma):
    cible = log(1 + (sigma/mu)**2)

    def f(t):  # t = log(1/alpha)
        u = exp(t)
        return cible - lgamma(1 + 2*u) + 2*lgamma(1 + u)
    alpha = exp(-racine(f, -15, 5))
    if alpha > FORME_MAX:
        raise Impossible("concentree")
    return alpha, mu/gamma(1 + 1/alpha)


# --- Loi normale tronquée --------------------------------------------------

def phi(z):
    return 0.0 if isinf(z) else exp(-z*z/2)/sqrt(2*pi)


def masse(za, zb):
    """Phi(zb) - Phi(za), calculée dans la queue inférieure si za > 0."""
    if za > 0:
        za, zb = -zb, -za
    return (erfc(-zb/sqrt(2)) - erfc(-za/sqrt(2)))/2


def gauss_legendre(n):
    """Points et poids de la méthode de Gauss et Legendre sur [-1, 1]."""
    points = []
    for i in range(n):
        x = cos(pi*(i + 0.75)/(n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2*k - 1)*x*p1 - (k - 1)*p0)/k
            derivee = n*(x*p1 - p0)/(x*x - 1)
            x, dx = x - p1/derivee, p1/derivee
            if abs(dx) < 1e-15:
                break
        points.append((x, 2/((1 - x*x)*derivee**2)))
    return points


LEGENDRE = gauss_legendre(40)


def explicite(za, zb):
    """Les formules fondées sur Phi sont-elles précises ? Sinon, l'intervalle
    est étroit ou loin de mu, et elles soustraient des nombres trop proches."""
    return zb - za >= 1 and za < 5 and zb > -5


def noyau(mu, sigma, a, b):
    """Mode c de la loi tronquée, et points et poids pour intégrer sa densité,
    rapportée à sa valeur en c, en fonction de y = x - c."""
    c = min(max(mu, a), b)
    e = c - mu
    # Au-delà de cette distance, la densité est négligeable.
    d = 80*sigma**2/(abs(e) + sqrt(e*e + 80*sigma**2))
    y1, y2 = max(a - c, -d), min(b - c, d)
    m, h = (y1 + y2)/2, (y2 - y1)/2
    return c, [(m + h*x, h*w*exp(-(m + h*x)*(m + h*x + 2*e)/(2*sigma**2)))
               for x, w in LEGENDRE]


def normale_moments(mu, sigma, a, b):
    """Espérance et écart type de la loi normale tronquée à [a, b]."""
    za, zb = (a - mu)/sigma, (b - mu)/sigma
    if not explicite(za, zb):
        c, points = noyau(mu, sigma, a, b)
        p = sum(w for _, w in points)
        m = sum(y*w for y, w in points)/p
        return c + m, sqrt(sum((y - m)**2*w for y, w in points)/p)
    p = masse(za, zb)
    e = (phi(za) - phi(zb))/p
    v = 1 - e*e
    if isfinite(za):
        v += za*phi(za)/p
    if isfinite(zb):
        v -= zb*phi(zb)/p
    return mu + sigma*e, sigma*sqrt(max(v, 0))


def normale_logdensite(mu, sigma, a, b):
    """Log-densité de la loi normale tronquée à [a, b]."""
    za, zb = (a - mu)/sigma, (b - mu)/sigma
    if explicite(za, zb):
        k = log(sigma*sqrt(2*pi)*masse(za, zb))
        return lambda x: -((x - mu)/sigma)**2/2 - k
    c, points = noyau(mu, sigma, a, b)
    k = log(sum(w for _, w in points))
    return lambda x: -(x - c)*(x + c - 2*mu)/(2*sigma**2) - k


def normale_hyper(m, s, a, b):
    """Paramètres de la loi normale dont la troncature a pour moments m et s."""
    if isinf(a) and isinf(b):
        return m, s
    if not a < m < b:
        raise Impossible("esperance")
    return normale_paire("mu", m, "sigma", s, a, b, None)[:2]


# --- Du mode et de l'écart type aux hyperparamètres ------------------------
# m est mesuré à partir de la borne inférieure.

def gamma_mode(m, sigma):
    r = 4*(sigma/m)**2
    d = r/(sqrt(1 + r) + 1)
    return 1 + 2/d, m*d/2


def invgamma1_mode(m, sigma):
    if isinf(sigma):
        return 2.0, 3*m**2
    r = (sigma/m)**2

    def f(t):  # t = log(nu - 2)
        nu = 2 + exp(t)
        return (nu + 1)*(exp(-t) - exp(2*(lgamma((nu - 1)/2) - lgamma(nu/2)))/2) - r
    nu = 2 + exp(racine(f, -40, 14))
    if nu - 2 > FORME_MAX:
        raise Impossible("concentree")
    return nu, m**2*(nu + 1)


def invgamma2_mode(m, sigma):
    if isinf(sigma):
        return 4.0, 6*m
    k = 2*(m/sigma)**2

    def f(t):  # t = log(nu - 4) ; l'opposé du polynôme de la note
        nu = 4 + exp(t)
        return -(((nu - (8 + k))*nu + 20 - 4*k)*nu - 16 - 4*k)
    nu = 4 + exp(racine(f, -40, log(k + 20)))
    return nu, m*(nu + 2)


def weibull_mode(m, sigma):
    r = (sigma/m)**2

    def f(t):  # t = log(alpha - 1)
        a = 1 + exp(t)
        return exp(2/a*(log(a) - t))*(gamma(1 + 2/a) - gamma(1 + 1/a)**2) - r
    a = 1 + exp(racine(f, -12, 13))
    if a - 1 > FORME_MAX:
        raise Impossible("concentree")
    return a, m*(a/(a - 1))**(1/a)


def beta_mode(m, sigma):
    """Loi beta sur [0, 1], alpha = 1 + mk et beta = 1 + (1 - m)k : la variance
    décroît avec k, à partir de celle de la loi uniforme (k = 0)."""
    if sigma**2 >= 1/12:
        raise Impossible("ecart_mode")

    def f(t):
        k = exp(t)
        return (1 + m*k)*(1 + (1 - m)*k)/((k + 2)**2*(k + 3)) - sigma**2
    if f(35) > 0:
        raise Impossible("concentree")
    k = exp(racine(f, -35, 35))
    return 1 + m*k, 1 + (1 - m)*k


def normale_mode(m, sigma, a, b):
    if isinf(a) and isinf(b):
        return m, sigma
    if sigma >= (b - a)/sqrt(12):
        raise Impossible("ecart_mode")
    haut = 1e3*(b - a) if isfinite(b - a) else 10*sigma
    return m, exp(racine(lambda t: sigma - normale_moments(m, exp(t), a, b)[1],
                         log(sigma) - 1, log(haut)))


# --- Fonctions de répartition et quantiles ---------------------------------

def gamma_cdf(a, x):
    """Fonction gamma incomplète régularisée P(a, x)."""
    if x <= 0:
        return 0.0
    if isinf(x):
        return 1.0
    c = exp(a*log(x) - x - lgamma(a))
    if x < a + 1:  # série
        t = somme = 1/a
        n = a
        while t > somme*1e-16:
            n += 1
            t *= x/n
            somme += t
        return somme*c
    # Fraction continue (méthode de Lentz).
    b = x + 1 - a
    v, d = 1e300, 1/b
    h = d
    for i in range(1, 10000):
        an = -i*(i - a)
        b += 2
        d = 1/(an*d + b)
        v = b + an/v
        h *= d*v
        if abs(d*v - 1) < 1e-15:
            break
    return 1 - c*h


def beta_cdf(a, b, x):
    """Fonction bêta incomplète régularisée."""
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    if x > (a + 1)/(a + b + 2):
        return 1 - beta_cdf(b, a, 1 - x)
    v, d = 1.0, 1/(1 - (a + b)*x/(a + 1))
    h = d
    for i in range(1, 10000):
        for num in (i*(b - i)*x/((a + 2*i - 1)*(a + 2*i)),
                    -(a + i)*(a + b + i)*x/((a + 2*i)*(a + 2*i + 1))):
            d = 1/(1 + num*d)
            v = 1 + num/v
            h *= d*v
        if abs(d*v - 1) < 1e-15:
            break
    return h*exp(a*log(x) + b*log(1 - x) + lgamma(a + b) - lgamma(a) - lgamma(b))/a


def gamma_quantile(a, p):
    """Quantile de la loi gamma d'échelle unitaire : méthode de Newton sur le
    logarithme du quantile, avec une dichotomie quand elle sort de l'intervalle
    connu."""
    bas = (log(p) + lgamma(a + 1))/a  # car P(a, x) <= x^a/Gamma(a + 1)
    haut = log(2*max(a, 1))
    while gamma_cdf(a, exp(haut)) < p:
        bas = haut
        haut += 1
    # Départ : Wilson et Hilferty si a n'est pas trop petit.
    r = 1 - 1/(9*a) + Z(p)/(3*sqrt(a))
    t = log(a) + 3*log(r) if r > 0.1 else bas
    for _ in range(100):
        if not bas <= t <= haut:
            t = (bas + haut)/2
        f = gamma_cdf(a, exp(t)) - p
        if f > 0:
            haut = t
        else:
            bas = t
        d = f/max(exp(a*t - exp(t) - lgamma(a)), 1e-300)
        if abs(d) < 1e-14*max(1, abs(t)) or haut - bas < 1e-15*max(1, abs(t)):
            break
        t -= d
    return exp(t)


def normale_cdf(x, mu, sigma, a, b):
    if x <= a:
        return 0.0
    if x >= b:
        return 1.0
    za, zb = (a - mu)/sigma, (b - mu)/sigma
    if explicite(za, zb):
        return masse(za, (x - mu)/sigma)/masse(za, zb)
    c1, avant = noyau(mu, sigma, a, x)
    c2, apres = noyau(mu, sigma, x, b)
    p1, p2 = sum(w for _, w in avant), sum(w for _, w in apres)
    # Les deux intégrales sont rapportées à la densité en c1 et en c2.
    r = (c1 - c2)*(c1 + c2 - 2*mu)/(2*sigma**2)
    return p1/(p1 + exp(r)*p2) if r < 700 else 0.0


def normale_quantile(p, mu, sigma, a=-inf, b=inf):
    c = min(max(mu, a), b)
    return racine(lambda x: p - normale_cdf(x, mu, sigma, a, b),
                  max(a, c - 40*sigma), min(b, c + 40*sigma), 60)


def Z(p):
    return 0.0 if p == 0.5 else normale_quantile(p, 0, 1)


def quantile(loi, h1, h2, lb, ub, p):
    if loi == "gamma":
        return lb + h2*gamma_quantile(h1, p)
    if loi == "invgamma1":
        return lb + sqrt(h2/2/gamma_quantile(h1/2, 1 - p))
    if loi == "invgamma2":
        return lb + h2/2/gamma_quantile(h1/2, 1 - p)
    if loi == "weibull":
        return lb + h2*(-log(1 - p))**(1/h1)
    if loi == "beta":
        return lb + (ub - lb)*racine(lambda x: p - beta_cdf(h1, h2, x), 0, 1, 55)
    if loi == "normale":
        return normale_quantile(p, h1, h2, lb, ub)
    return lb + p*(ub - lb)


# --- De deux quantiles aux hyperparamètres ---------------------------------

def logit(p):
    if not 0 < p < 1:
        raise Impossible("solution")
    return log(p/(1 - p))


def deux_quantiles(cdf, x, p1, p2, limite=inf):
    """Paramètres X tels que CDF(X) = (p1, p2)."""
    c1, c2 = logit(p1), logit(p2)

    def ecart(x):
        f1, f2 = cdf(x)
        return logit(f1) - c1, logit(f2) - c2
    return newton(ecart, x, limite)


def gamma_quantiles(q1, q2, p1, p2, maximum):
    # Départ : la racine cubique d'une loi gamma est presque normale.
    z1, z2 = normale_quantile(p1, 0, 1), normale_quantile(p2, 0, 1)
    c1, c2 = q1**(1/3), q2**(1/3)
    et = (c2 - c1)/(z2 - z1)
    r = et/max(c1 - z1*et, et/3)
    a = max((1/r + sqrt(1/r**2 + 4))**2/36, 0.05)
    if a > maximum:
        raise Impossible("concentree")
    x = deux_quantiles(lambda x: (gamma_cdf(exp(x[0]), q1/exp(x[1])),
                                  gamma_cdf(exp(x[0]), q2/exp(x[1]))),
                       [log(a), log(q2/gamma_quantile(a, p2))], p1, p2, 1)
    return exp(x[0]), exp(x[1])


def hyper_quantiles(loi, q1, q2, p1, p2, lb, ub):
    if not q1 < q2:
        raise Impossible("quantiles")
    if loi == "uniforme":
        w = (q2 - q1)/(p2 - p1)
        return q1 - p1*w, q1 + (1 - p1)*w
    if not (lb < q1 and q2 < ub):
        raise Impossible("quantiles_support")
    if loi == "weibull":
        a = log(log(1 - p2)/log(1 - p1))/log((q2 - lb)/(q1 - lb))
        return a, (q1 - lb)/(-log(1 - p1))**(1/a)
    if loi == "gamma":
        return gamma_quantiles(q1 - lb, q2 - lb, p1, p2, FORME_MAX)
    if loi in ("invgamma1", "invgamma2"):
        k = 2 if loi == "invgamma1" else 1
        a, b = gamma_quantiles((q2 - lb)**-k, (q1 - lb)**-k, 1 - p2, 1 - p1,
                               FORME_MAX/2)
        return 2*a, 2/b
    # Départ : la loi normale qui a ces quantiles.
    z1, z2 = normale_quantile(p1, 0, 1), normale_quantile(p2, 0, 1)
    s = (q2 - q1)/(z2 - z1)
    m = q1 - z1*s
    if loi == "normale":
        if isinf(lb) and isinf(ub):
            return m, s
        return normale_paire("q1", q1, "q2", q2, lb, ub, p2, p1)[:2]
    w = ub - lb
    q1, q2, s = (q1 - lb)/w, (q2 - lb)/w, s/w
    m = min(max((m - lb)/w, q1), q2)
    k = max(m*(1 - m)/s**2 - 1, 0.5)
    if k > SOMME_MAX:
        raise Impossible("concentree")
    x = deux_quantiles(lambda x: (beta_cdf(exp(x[0]), exp(x[1]), q1),
                                  beta_cdf(exp(x[0]), exp(x[1]), q2)),
                       [log(m*k), log((1 - m)*k)], p1, p2, 1)
    return exp(x[0]), exp(x[1])


# --- Lois --------------------------------------------------------------------
# Chaque fonction renvoie la log-densité (de l'écart à la borne inférieure pour
# les lois décalées), l'espérance, l'écart type et le mode.

def loi_gamma(a, b):
    c = lgamma(a) + a*log(b)
    return (lambda x: (a - 1)*log(x) - x/b - c,
            a*b, sqrt(a)*b, max(a - 1, 0)*b)


def loi_invgamma1(nu, s):
    c = lgamma(nu/2) + nu/2*log(2/s) - log(2)
    m = sqrt(s/2)*exp(lgamma((nu - 1)/2) - lgamma(nu/2)) if nu > 1 else inf
    return (lambda x: -(nu + 1)*log(x) - s/(2*x*x) - c,
            m, sqrt(max(s/(nu - 2) - m*m, 0)) if nu > 2 else inf,
            sqrt(s/(nu + 1)))


def loi_invgamma2(nu, s):
    c = lgamma(nu/2) + nu/2*log(2/s)
    m = s/(nu - 2) if nu > 2 else inf
    return (lambda x: -(nu/2 + 1)*log(x) - s/(2*x) - c,
            m, m*sqrt(2/(nu - 4)) if nu > 4 else inf, s/(nu + 2))


def loi_weibull(a, b):
    m = b*gamma(1 + 1/a)
    return (lambda x: log(a/b) + (a - 1)*log(x/b) - (x/b)**a,
            m, sqrt(max(b*b*gamma(1 + 2/a) - m*m, 0)),
            b*((a - 1)/a)**(1/a) if a > 1 else 0.0)


HYPER = {"gamma": gamma_hyper, "invgamma1": invgamma1_hyper,
         "invgamma2": invgamma2_hyper, "weibull": weibull_hyper}
MODE = {"gamma": gamma_mode, "invgamma1": invgamma1_mode,
        "invgamma2": invgamma2_mode, "weibull": weibull_mode}
LOI = {"gamma": loi_gamma, "invgamma1": loi_invgamma1,
       "invgamma2": loi_invgamma2, "weibull": loi_weibull}


# --- Ce que le graphique affiche ---------------------------------------------

def palier(x):
    """Plus petit nombre rond supérieur ou égal à x : les axes ne changent que
    par paliers, pour que la déformation de la courbe reste visible."""
    p = 1.0
    while p > x:
        p /= 10
    while 10*p <= x:
        p *= 10
    return next(k*p for k in (1, 1.5, 2, 3, 4, 5, 7.5, 10) if k*p >= x*(1 - 1e-9))


def nombre(x):
    """Nombre au format de Dynare, quatre chiffres significatifs."""
    if isinf(x):
        return "inf" if x > 0 else "-inf"
    return f"{x:.4g}" if abs(x) >= 1e-4 or x == 0 else f"{x:.3e}"


def courbe(logf, debut, fin, x0, x1, n=320):
    """Points de la densité sur [debut, fin] inter [x0, x1]. La grille est
    resserrée près des bornes du support, où la densité peut diverger."""
    g, d = max(debut, x0), min(fin, x1)
    if not g < d:
        return [], []
    h = d - g
    xs = {g + h*i/n for i in range(1, n)}
    xs |= {g + h/n*0.75**i for i in range(24)} | {d - h/n*0.75**i for i in range(24)}
    if g > debut:
        xs.add(g)
    if d < fin:
        xs.add(d)
    xs = sorted(xs)
    ys = []
    for x in xs:
        try:
            ys.append(exp(min(logf(x), 25)))
        except (ValueError, ZeroDivisionError, OverflowError):
            ys.append(0.0)
    return xs, ys


# --- N'importe quelle paire ------------------------------------------------

ORDRE = ("mu", "mode", "sigma", "q1", "q2")
# Borne inférieure de la forme pour que chaque caractéristique existe.
FORME_MIN = {"gamma": {"mode": 1}, "weibull": {"mode": 1},
             "invgamma1": {"mu": 1, "sigma": 2}, "invgamma2": {"mu": 2, "sigma": 4}}


# Au-delà de cette forme (ou de cette valeur de alpha + beta pour la loi beta),
# la loi est trop concentrée : les calculs sont lents et perdent leur précision.
FORME_MAX = 1e5
SOMME_MAX = exp(13)


def premiere_racine(f, grille, limite=0):
    """Premier zéro de F le long de la GRILLE, et indicateur d'autres zéros.
    F peut ne pas être définie partout. La grille part des lois les plus
    concentrées, et LIMITE est du signe de F quand la loi se concentre encore
    (0 s'il n'est pas connu) : si F n'a pas ce signe au départ, il y a une
    solution avant la grille."""
    try:
        if limite*f(grille[0]) < 0:
            raise Impossible("concentree")
    except Impossible as erreur:
        if str(erreur) == "concentree":
            raise
    except (ValueError, ZeroDivisionError, OverflowError):
        pass
    points = []
    for x in grille:
        try:
            points.append((x, f(x)))
        except (Impossible, ValueError, ZeroDivisionError, OverflowError):
            pass
    # Deux zéros peuvent se cacher entre deux points de la grille, là où |F| a
    # un minimum local : on ajoute l'extremum de F.
    for (a, ya), (x, y), (b, yb) in list(zip(points, points[1:], points[2:])):
        if ya*y > 0 and y*yb > 0 and abs(y) <= min(abs(ya), abs(yb)):
            g = (lambda x: f(x)) if y > 0 else (lambda x: -f(x))
            try:
                for _ in range(40):
                    u, v = a + (b - a)/3, b - (b - a)/3
                    if g(u) < g(v):
                        b = v
                    else:
                        a = u
                points.append(((a + b)/2, f((a + b)/2)))
            except (Impossible, ValueError, ZeroDivisionError, OverflowError):
                pass  # au bord du domaine où F est calculable
    points.sort(reverse=grille[0] > grille[-1])
    zeros = [(a, b) for a, b in zip(points, points[1:]) if (a[1] > 0) != (b[1] > 0)]
    if not zeros:
        raise Impossible("solution")
    (a, ya), (b, _) = zeros[0]
    return racine(f if ya > 0 else (lambda x: -f(x)), a, b, 45), len(zeros) > 1


def grille(a, b, pas):
    n = max(2, int(abs(b - a)/pas))
    return [a + (b - a)*i/n for i in range(n + 1)]


def echelle(loi, k, u, l, w, p):
    """Loi à paramètre d'échelle dont les caractéristiques K et L valent U et
    W : le rapport W/U ne dépend que du paramètre de forme."""
    def unitaire(k, a):
        if k[0] == "q":
            return quantile(loi, a, 1, 0, inf, p[int(k[1]) - 1])
        return LOI[loi](a, 1)[{"mu": 1, "sigma": 2, "mode": 3}[k]]
    puissance = 2 if loi == "invgamma1" else 1  # l'échelle est la racine de s
    for x, y, autre in ((k, u, (l, w)), (l, w, (k, u))):
        if x == "sigma" and isinf(y):  # convention de Dynare : nu = 2 ou 4
            a = FORME_MIN[loi]["sigma"]
            return a, (autre[1]/unitaire(autre[0], a))**puissance, False
    mini = max(FORME_MIN[loi].get(x, 0) for x in (k, l))
    r = log(w/u)
    # Quand la loi se concentre, le rapport de deux positions tend vers 1, et
    # celui de l'écart type à une position vers 0.
    limite = 1 if k == "sigma" else -1 if l == "sigma" else -r
    if limite == 0 and l[0] == "q":
        limite = p[int(l[1]) - 1] - 0.5
    # Des grandes formes vers les petites : s'il y a plusieurs solutions, on
    # garde la loi la moins dispersée.
    t, plusieurs = premiere_racine(
        lambda t: log(unitaire(l, mini + exp(t))/unitaire(k, mini + exp(t))) - r,
        grille(log(FORME_MAX), -10 if mini else log(1e-3), 0.25), limite)
    a = mini + exp(t)
    return a, (u/unitaire(k, a))**puissance, plusieurs


def beta_paire(k, u, l, w, p):
    """Loi beta sur [0, 1] : une caractéristique et un quantile."""
    c = lambda a, b: beta_cdf(a, b, w) - p
    if k == "sigma":
        if u >= 0.5:
            raise Impossible("variance")
        r = sqrt(1 - 4*u*u)/2

        def forme(t):
            mu = 0.5 + r*(1 - exp(-abs(t)))*(1 if t > 0 else -1)
            return beta_hyper(mu, u)
        x = grille(-12, 12, 0.25)
        limite = 0
    else:
        def forme(t):
            s = exp(t)
            return (u*s, (1 - u)*s) if k == "mu" else (1 + u*s, 1 + (1 - u)*s)
        x = grille(log(SOMME_MAX), -9, 0.25)
        limite = w - u or 0.5 - p
    t, plusieurs = premiere_racine(lambda t: c(*forme(t)), x, limite)
    return (*forme(t), plusieurs)


def zero_decroissant(f, x, pas):
    """Zéro de f, décroissante, cherché autour de X : on encadre le zéro, puis
    on alterne sécante (méthode d'Illinois) et, si elle avance mal, dichotomie."""
    a, fa = x, f(x)
    if fa == 0:
        return x
    sens = 1 if fa > 0 else -1
    for _ in range(80):
        b = a + sens*pas
        fb = f(b)
        if fb*sens <= 0:
            break
        a, fa = b, fb
        pas *= 2
    else:
        raise Impossible("solution")
    for i in range(200):
        if fb == 0 or abs(b - a) <= 1e-15*(abs(a) + abs(b)):
            return b
        c = (a + b)/2 if i % 4 == 3 else b - fb*(b - a)/(fb - fa)
        if not min(a, b) < c < max(a, b):  # la sécante retombe sur un bord
            c = (a + b)/2
            if c == a or c == b:
                return b
        fc = f(c)
        if (fc > 0) != (fb > 0):
            a, fa = b, fb
        else:
            fa /= 2
        b, fb = c, fc
    return b


def normale_paire(k, u, l, w, a, b, p, p1=None):
    """Loi normale tronquée définie par deux caractéristiques, dont l'une au
    moins n'est ni le mode ni l'écart type. P est l'ordre du quantile L, et P1
    celui du quantile K. On suit la courbe où l'une des deux données est
    respectée, paramétrée par log(sigma), pour y chercher l'autre."""
    if isinf(a) and isinf(b):
        if l == "mode":
            raise Impossible("solution")
        z = Z(p)
        if k == "sigma":
            return w - z*u, u, False
        if z == 0 or (w - u)/z <= 0:
            raise Impossible("solution")
        return u, (w - u)/z, False

    def valeur(k, u, p, m, s):
        """Écart entre la caractéristique K de la loi et U."""
        if k[0] == "q":
            return normale_cdf(u, m, s, a, b) - p
        return normale_moments(m, s, a, b)[k == "sigma"] - u
    ordre = {k: p1, l: p}
    # C : la caractéristique respectée le long de la courbe ; D : l'autre.
    (c, x), (d, y) = ((l, w), (k, u)) if l == "mode" or k == "sigma" else ((k, u), (l, w))
    if c == "mode":
        mu = lambda s: x
    else:
        # La fonction de répartition décroît avec mu, l'espérance croît.
        signe = 1 if c[0] == "q" else -1
        depart = [x, 1.0]

        def mu(s):
            # Le zéro varie peu d'un point de la courbe à l'autre.
            m = zero_decroissant(lambda m: signe*valeur(c, x, ordre[c], m, s),
                                 x + (depart[0] - x)*(s/depart[1])**2, 0.1*s)
            depart[:] = m, s
            return m
    if isfinite(b - a):
        bas, haut = 1e-4*(b - a), b - a
    else:
        borne = a if isfinite(a) else b
        e = [v if n == "sigma" else abs(v - borne) for n, v in ((k, u), (l, w))]
        bas, haut = 1e-4*min(e), max(e)
    # La grille part d'une loi plus concentrée que celle que l'on cherche.
    if k == "sigma" or l == "sigma":
        bas = min(bas, (u if k == "sigma" else w)/2)
    elif l[0] == "q" and u != w:
        bas = min(bas, abs(w - u)/20)
    # Avec deux quantiles la solution est unique : une grille large suffit.
    pas = 1 if (k, l) == ("q1", "q2") else 0.25
    t, plusieurs = premiere_racine(lambda t: valeur(d, y, ordre[d], mu(exp(t)), exp(t)),
                                   grille(log(bas), log(1e3*haut), pas))
    return mu(exp(t)), exp(t), plusieurs


def uniforme_paire(k, u, l, w, p):
    if l == "sigma":
        d = sqrt(12)*w
    elif k == "sigma":
        d = sqrt(12)*u
        return w - p*d, w + (1 - p)*d
    else:
        if p == 0.5 or (w - u)/(p - 0.5) <= 0:
            raise Impossible("solution")
        d = (w - u)/(p - 0.5)
    return u - d/2, u + d/2


def verifie_position(loi, k, x, l, y, p, lb, ub):
    """L'espérance, le mode et la médiane d'une loi symétrique sont égaux, quel
    que soit l'écart type. Deux d'entre eux ne le déterminent pas s'ils sont
    (presque) égaux : la solution ne dépendrait que des arrondis. P est l'ordre
    du quantile L."""
    if loi not in ("normale", "beta", "uniforme") or k not in ("mu", "mode"):
        return
    if not (l in ("mu", "mode") or (l[0] == "q" and abs(p - 0.5) < 1e-12)):
        return
    echelle = ub - lb if isfinite(ub - lb) else min(abs(x - lb), abs(ub - x))
    if isinf(echelle):
        echelle = max(abs(x), abs(y))
    if abs(x - y) <= 1e-9*echelle:
        raise Impossible("position")


def hyperparametres(loi, paire, v, p):
    """Hyperparamètres de la loi définie par la PAIRE de valeurs, et indicateur
    d'autres solutions."""
    lb, ub = v.get("lb", -inf), v.get("ub", inf)
    if loi != "uniforme" and lb >= ub:
        raise Impossible("bornes")
    if "h1" in paire:
        if loi == "uniforme" and v["h1"] >= v["h2"]:
            raise Impossible("bornes")
        return v["h1"], v["h2"], False
    k, l = sorted(paire, key=ORDRE.index)
    x, y = v[k], v[l]
    if (k, l) == ("q1", "q2"):
        return (*hyper_quantiles(loi, x, y, p[0], p[1], lb, ub), False)
    if k == "mu" and isinf(x):
        raise Impossible("infinie")
    ordre = p[int(l[1]) - 1] if l[0] == "q" else None
    if loi == "uniforme":
        verifie_position(loi, k, x, l, y, ordre, -inf, inf)
        return (*uniforme_paire(k, x, l, y, ordre), False)

    # Les positions doivent appartenir au support.
    for c, z in ((k, x), (l, y)):
        if c != "sigma" and not lb < z < ub:
            dehors = {"mu": "esperance", "mode": "mode_support", "q": "quantiles_support"}
            if isinf(ub) and isfinite(lb) and c[0] != "q":
                raise Impossible("mode" if c == "mode" else "borne")
            raise Impossible(dehors.get(c, "quantiles_support"))

    verifie_position(loi, k, x, l, y, ordre, lb, ub)
    if loi in LOI:
        if k != "sigma":
            x -= lb
        if l != "sigma":
            y -= lb
        if (k, l) == ("mu", "sigma"):
            return (*HYPER[loi](x, y), False)
        if (k, l) == ("mode", "sigma"):
            return (*MODE[loi](x, y), False)
        if (k, l) == ("mu", "mode") and loi != "weibull":
            if y >= x:
                raise Impossible("mode_esperance")
            if loi == "gamma":
                return x/(x - y), x - y, False
            if loi == "invgamma2":
                return 2*(x + y)/(x - y), 4*x*y/(x - y), False
        return echelle(loi, k, x, l, y, p)

    if loi == "beta":
        w = ub - lb
        x = x/w if k == "sigma" else (x - lb)/w
        y = y/w if l == "sigma" else (y - lb)/w
        if (k, l) == ("mu", "sigma"):
            return (*beta_hyper(x, y), False)
        if (k, l) == ("mode", "sigma"):
            return (*beta_mode(x, y), False)
        if (k, l) == ("mu", "mode"):
            c = (2*x - 1)/(y - x) if y != x else 0
            if c <= 0:
                raise Impossible("mode_milieu")
            return 1 + y*c, 1 + (1 - y)*c, False
        return beta_paire(k, x, l, y, ordre)

    if (k, l) == ("mu", "sigma"):
        return (*normale_hyper(x, y, lb, ub), False)
    if (k, l) == ("mode", "sigma"):
        return (*normale_mode(x, y, lb, ub), False)
    return normale_paire(k, x, l, y, lb, ub, ordre)


def calcule(etat):
    """Loi décrite par ETAT : la loi, la paire de valeurs qui la définit
    (deux des caractéristiques mu, sigma, mode, q1 et q2, ou les deux
    hyperparamètres), les valeurs et les ordres des deux quantiles."""
    loi, paire, p = etat["loi"], etat["paire"], etat["p"]
    v = {k: inf if x == "inf" else -inf if x == "-inf" else float(x)
         for k, x in etat["v"].items() if k in ("lb", "ub") or k in paire}
    diverge, dynare, note = (False, False), None, None
    h1, h2, plusieurs = hyperparametres(loi, paire, v, p)
    lb, ub = (h1, h2) if loi == "uniforme" else (v["lb"], v.get("ub", inf))
    q = [quantile(loi, h1, h2, lb, ub, x) for x in p]

    if loi in LOI:
        f, mu, sigma, mode = LOI[loi](h1, h2)
        if "sigma" in paire:
            sigma = v["sigma"]
        logf = lambda x: f(x - lb)
        if loi in ("gamma", "weibull"):
            diverge = (h1 < 1, False)
        # Avec un écart type infini, Dynare fixe nu (à 2 ou à 4).
        if isinf(sigma) and h1 != {"invgamma1": 2, "invgamma2": 4}[loi]:
            note = "declaration"
        mu, mode = lb + mu, lb + mode
        x0 = min(0, lb)
        x1 = palier(max([etat["x1"], 3*mode, min(1.2*q[1], 20*etat["x1"])]
                        + [min(mu + 3*sigma, 60*etat["x1"])]*isfinite(sigma)))
        nom, cle = {"gamma": ("eta", "GAMMA_PDF"),
                    "invgamma1": ("stderr e", "INV_GAMMA1_PDF"),
                    "invgamma2": ("omega", "INV_GAMMA2_PDF"),
                    "weibull": ("eta", "WEIBULL_PDF")}[loi]
        args = [mu, sigma] + ([lb] if lb else [])
    else:
        nom = "rho"
        if loi == "beta":
            w = ub - lb
            c = lgamma(h1) + lgamma(h2) - lgamma(h1 + h2) + (h1 + h2 - 1)*log(w)
            logf = lambda x: (h1 - 1)*log(x - lb) + (h2 - 1)*log(ub - x) - c
            mu = lb + w*h1/(h1 + h2)
            sigma = w*sqrt(h1*h2/(h1 + h2 + 1))/(h1 + h2)
            if h1 > 1 and h2 > 1:
                mode = lb + w*(h1 - 1)/(h1 + h2 - 2)
            elif h1 < 1 and h2 < 1:
                mode = [lb, ub]
            elif abs(h1 - 1) < 1e-9 and abs(h2 - 1) < 1e-9:
                mode = None
            else:
                mode = lb if h1 < h2 else ub
            diverge = (h1 < 1, h2 < 1)
            cle, args = "BETA_PDF", [mu, sigma]
            if (lb, ub) != (0, 1):
                args += [lb, ub]
        elif loi == "normale":
            mu, sigma = normale_moments(h1, h2, lb, ub)
            logf = normale_logdensite(h1, h2, lb, ub)
            mode = min(max(h1, lb), ub)
            cle, args = "NORMAL_PDF", [h1, h2]
            if isfinite(lb) or isfinite(ub):
                args += [lb, ub]
        else:
            logf = lambda x: -log(ub - lb)
            mu, sigma, mode = (lb + ub)/2, (ub - lb)/sqrt(12), None
            cle, args = "UNIFORM_PDF", (["", "", lb, ub] if "h1" in paire else [mu, sigma])
        g = min(etat["x0"], lb) if isfinite(lb) else etat["x0"]
        d = max(etat["x1"], ub) if isfinite(ub) else etat["x1"]
        marge = 0.04*(d - g)
        x0, x1 = g - marge, d + marge

    xs, ys = courbe(logf, lb, ub, x0, x1)
    # Hauteur utile : sans le voisinage des bornes où la densité diverge.
    e = 0.02*(x1 - x0)
    utile = [y for x, y in zip(xs, ys)
             if not (diverge[0] and x < lb + e) and not (diverge[1] and x > ub - e)]
    if note is None:
        dynare = f"{nom}, {cle}, " + ", ".join(
            x if x == "" else nombre(x) for x in args) + ";"
    return {"xs": [round(x, 7) for x in xs], "ys": [float(f"{y:.5g}") for y in ys],
            "x0": x0, "x1": x1, "ymax": max(utile, default=1.0),
            "lb": lb, "ub": ub, "h1": h1, "h2": h2, "mu": mu, "sigma": sigma,
            "plusieurs": plusieurs, "mode": mode, "q1": q[0], "q2": q[1], "dynare": dynare, "note": note}


def texte(x):
    """JSON ne connaît pas l'infini : « inf » et « -inf » sont des chaînes."""
    if isinstance(x, dict):
        return {k: texte(y) for k, y in x.items()}
    if isinstance(x, (list, tuple)):
        return [texte(y) for y in x]
    if isinstance(x, float) and isinf(x):
        return "inf" if x > 0 else "-inf"
    return x


def calcule_json(etat):
    """Point d'entrée des graphiques : du JSON au JSON."""
    try:
        return json.dumps(texte(calcule(json.loads(etat))))
    except Impossible as erreur:
        return json.dumps({"erreur": str(erreur)})
    except (ValueError, ZeroDivisionError, OverflowError):
        return json.dumps({"erreur": "calcul"})


# --- Curseurs ----------------------------------------------------------------

def curseur(cle, symbole, bas, haut, log_=False, **options):
    return {"cle": cle, "symbole": symbole, "min": bas, "max": haut, "log": log_, **options}


def curseurs():
    mu, s = "μ", "σ"

    def tout(m, e, hyper, support, v, paire, x0, x1, infini=False, bornes=False, mode=True, etoile=""):
        """Les curseurs d'une loi ; M et E : intervalles de l'espérance (aussi
        utilisé pour le mode et les quantiles) et de l'écart type."""
        groupes = [["moments", [curseur("mu", mu + etoile, *m, bornes=bornes),
                                curseur("sigma", s + etoile, *e, infini=infini)]
                    + ([curseur("mode", "mode", *m, bornes=bornes)] if mode else [])],
                   ["quantiles", [curseur("q1", "", *m, bornes=bornes),
                                  curseur("q2", "", m[0], 1.5*m[1] if not bornes and mode else m[1], bornes=bornes)]],
                   ["hyper" if mode else "bornes", hyper]]
        if support:
            groupes.append(["support", support])
        return {"groupes": groupes, "v": v, "paire": paire, "p": [0.05, 0.95], "x0": x0, "x1": x1}

    decale = [curseur("lb", "δ", -1, 2)]
    ig = [curseur("lb", "δ", 0, 0.5)]
    ab = [curseur("lb", "a", -2, 0.9), curseur("ub", "b", 0.1, 2)]
    abn = [curseur("lb", "a", -1, 1.9, bas_infini=True), curseur("ub", "b", -0.9, 2, haut_infini=True)]
    nu_s = lambda bas: [curseur("h1", "ν", bas, 50, True), curseur("h2", "s", 0.01, 50, True)]
    a_b = lambda a0, a1, b0, b1: [curseur("h1", "α", a0, a1, True), curseur("h2", "β", b0, b1, True)]
    return {
        "gamma": tout((0.1, 6), (0.1, 4), a_b(0.3, 30, 0.05, 4), decale,
                      {"mu": 2, "sigma": 1, "lb": 0}, ["mu", "sigma"], 0, 7.5),
        "invgamma1": tout((0.05, 2), (0.05, 2), nu_s(1.2), ig,
                          {"mu": 0.5, "sigma": 0.3, "lb": 0}, ["mu", "sigma"], 0, 2, infini=True),
        "invgamma2": tout((0.05, 2), (0.05, 2), nu_s(2.2), ig,
                          {"mu": 0.5, "sigma": 0.3, "lb": 0}, ["mu", "sigma"], 0, 2, infini=True),
        "beta": tout((-1.98, 1.98), (0.02, 1.2), a_b(0.2, 50, 0.2, 50), ab,
                     {"mu": 0.7, "sigma": 0.15, "lb": 0, "ub": 1}, ["mu", "sigma"], 0, 1, bornes=True),
        "weibull": tout((0.1, 6), (0.1, 6), a_b(0.4, 30, 0.05, 8), decale,
                        {"mu": 2, "sigma": 1, "lb": 0}, ["mu", "sigma"], 0, 7.5),
        "normale": tout((-0.95, 1.95), (0.05, 1), [curseur("h1", mu, -1, 2), curseur("h2", s, 0.05, 3)], abn,
                        {"h1": 0.8, "h2": 0.2, "lb": 0, "ub": 1}, ["h1", "h2"], -1, 2,
                        bornes=True, etoile="⋆"),
        "uniforme": tout((-1, 2), (0.05, 1), [curseur("h1", "a", -1, 1.9), curseur("h2", "b", -0.9, 2)], [],
                         {"h1": 0, "h2": 1}, ["h1", "h2"], -1, 2, mode=False),
    }


if __name__ == "__main__":
    lois = curseurs()
    for nom, c in lois.items():
        c["initial"] = json.loads(calcule_json(json.dumps(
            {"loi": nom, **{k: c[k] for k in ("paire", "p", "v", "x0", "x1")}})))
    print(json.dumps(lois, ensure_ascii=False, separators=(",", ":")))
