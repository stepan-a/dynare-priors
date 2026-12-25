/*
** Graphiques interactifs des lois a priori. Chaque <div class="loi"
** data-loi="gamma"> de la note devient un graphique avec ses curseurs.
**
** Les calculs sont faits en Python, dans le navigateur, par priors.py. Python
** (Pyodide, environ 13 Mo avant compression) n'est chargé qu'à la première
** manipulation : jusque-là, on affiche les courbes de priors.json. Un seul
** interpréteur sert tous les graphiques.
**
** window.priors donne accès au graphique à une autre page (app.js) : installe()
** accepte un état de départ, une courbe de référence, et une fonction appelée
** après chaque changement.
*/
(function () {
  'use strict';

  const BASE = new URL('.', document.currentScript.src);
  const PYODIDE = new URL(document.currentScript.dataset.pyodide, document.baseURI);
  const FR = !document.documentElement.lang.startsWith('en');
  const T = FR ? {
    lois: { gamma: 'Loi gamma', invgamma1: 'Loi gamma inverse de type I', invgamma2: 'Loi gamma inverse de type II',
            beta: 'Loi bêta', weibull: 'Loi de Weibull', normale: 'Loi normale tronquée', uniforme: 'Loi uniforme' },
    groupes: { moments: 'Moments et mode', quantiles: 'Quantiles', hyper: 'Hyperparamètres', bornes: 'Bornes', support: 'Support' },
    densite: 'densité', reference: 'référence', esperance: 'espérance', mode: 'mode',
    masse: (p) => p + ' % de la masse', ordre: 'Ordre du quantile, en %', et: ' et ',
    ecart: 'écart type', infini: 'écart type infini',
    garder: 'Prendre comme référence', initial: 'Réinitialiser',
    aide: 'Les deux valeurs encadrées, les dernières touchées, définissent la loi ; les autres s’ajustent.',
    attente: 'Python se charge à la première manipulation.',
    charge: 'Chargement de Python (une seule fois)…',
    echec: 'Python n’a pas pu être chargé.',
    erreurs: { borne: 'L’espérance doit être supérieure à la borne δ.', bornes: 'La borne a doit être inférieure à la borne b.',
               esperance: 'L’espérance doit être comprise entre a et b.', variance: 'L’écart type est trop grand : il faut σ² < (μ − a)(b − μ).',
               infinie: 'L’espérance est infinie.', mode: 'Le mode doit être supérieur à la borne δ.',
               mode_support: 'Le mode doit être compris entre a et b.', ecart_mode: 'L’écart type est trop grand pour une loi à mode intérieur : il faut σ < (b − a)/√12.',
               quantiles: 'Le premier quantile doit être inférieur au second.', quantiles_support: 'Les quantiles doivent appartenir au support de la loi.',
               calcul: 'Ces valeurs sont trop extrêmes pour être calculées.', solution: 'Aucune loi de cette famille n’a ces deux caractéristiques (voir les conditions dans le texte).',
               concentree: 'Une loi convient, mais elle est trop concentrée pour être calculée : les deux valeurs sont presque égales, ou l’écart type est presque nul.',
               position: 'L’espérance, le mode et la médiane sont presque égaux : ils ne déterminent pas l’écart type. Choisissez l’écart type ou un autre quantile.',
               mode_esperance: 'Le mode doit être inférieur à l’espérance.', mode_milieu: 'Le mode doit être plus éloigné du milieu du support que l’espérance, et du même côté.', masse: 'L’intervalle est trop loin de μ : sa probabilité est nulle à la précision de la machine.' },
    plusieurs: 'Plusieurs lois ont ces deux caractéristiques : voici la moins dispersée.',
    plusieurs_sigma: 'Plusieurs lois ont ces deux caractéristiques : en voici une.',
    declaration: 'Pas de déclaration équivalente : quand l’écart type est infini, Dynare fixe ν à '
  } : {
    lois: { gamma: 'Gamma distribution', invgamma1: 'Type I inverted gamma distribution', invgamma2: 'Type II inverted gamma distribution',
            beta: 'Beta distribution', weibull: 'Weibull distribution', normale: 'Truncated normal distribution', uniforme: 'Uniform distribution' },
    groupes: { moments: 'Moments and mode', quantiles: 'Quantiles', hyper: 'Hyperparameters', bornes: 'Bounds', support: 'Support' },
    densite: 'density', reference: 'reference', esperance: 'mean', mode: 'mode',
    masse: (p) => p + '% of the mass', ordre: 'Quantile order, in %', et: ' and ',
    ecart: 'standard deviation', infini: 'infinite standard deviation',
    garder: 'Use as reference', initial: 'Reset',
    aide: 'The two framed values, the last ones touched, define the distribution; the others adjust.',
    attente: 'Python is loaded on first use.',
    charge: 'Loading Python (only once)…',
    echec: 'Python could not be loaded.',
    erreurs: { borne: 'The mean must be greater than the bound δ.', bornes: 'The bound a must be smaller than the bound b.',
               esperance: 'The mean must lie between a and b.', variance: 'The standard deviation is too large: σ² < (μ − a)(b − μ) is required.',
               infinie: 'The mean is infinite.', mode: 'The mode must be greater than the bound δ.',
               mode_support: 'The mode must lie between a and b.', ecart_mode: 'The standard deviation is too large for an interior mode: σ < (b − a)/√12 is required.',
               quantiles: 'The first quantile must be smaller than the second.', quantiles_support: 'The quantiles must belong to the support of the distribution.',
               calcul: 'These values are too extreme to be computed.', solution: 'No distribution of this family has these two characteristics (see the conditions in the text).',
               concentree: 'A distribution has these characteristics, but it is too concentrated to be computed: the two values are almost equal, or the standard deviation is almost zero.',
               position: 'The mean, the mode and the median are almost equal: they do not determine the standard deviation. Choose the standard deviation or another quantile.',
               mode_esperance: 'The mode must be smaller than the mean.', mode_milieu: 'The mode must be farther from the middle of the support than the mean, and on the same side.', masse: 'The interval is too far from μ: its probability is zero to machine precision.' },
    plusieurs: 'Several distributions have these two characteristics: this is the least dispersed one.',
    plusieurs_sigma: 'Several distributions have these two characteristics: this is one of them.',
    declaration: 'No equivalent declaration: when the standard deviation is infinite, Dynare sets ν to '
  };

  /* --- Python ------------------------------------------------------------- */
  let python = null;
  function chargePython() {
    if (!python) {
      python = Promise.all([
        import(new URL('pyodide.mjs', PYODIDE)).then((m) => m.loadPyodide({ indexURL: PYODIDE.href })),
        fetch(new URL('priors.py', BASE)).then((r) => { if (!r.ok) throw new Error(r.status); return r.text(); })
      ]).then(([py, source]) => {
        py.FS.writeFile('priors.py', source);
        return py.pyimport('priors').calcule_json;
      });
      python.catch(() => { python = null; });      // nouvel essai au geste suivant
    }
    return python;
  }

  /* --- Outils -------------------------------------------------------------- */
  const SVG = 'http://www.w3.org/2000/svg';
  function el(nom, attributs, ...enfants) {
    const e = nom.startsWith('svg:') ? document.createElementNS(SVG, nom.slice(4)) : document.createElement(nom);
    for (const [k, v] of Object.entries(attributs || {})) {
      if (k.startsWith('on')) e.addEventListener(k.slice(2), v); else if (v !== null) e.setAttribute(k, v);
    }
    e.append(...enfants);
    return e;
  }
  // « μ⋆ » s'écrit avec l'étoile en indice.
  const symbole = (s) => (s.endsWith('⋆') ? [s[0], el('sub', {}, s.slice(1))] : [s]);
  const fini = (x) => typeof x === 'number';
  function format(x, chiffres = 4) {
    if (x === 'inf') return '∞';
    if (x === '-inf') return '−∞';
    if (Math.abs(x) < 1e-12) return '0';
    return new Intl.NumberFormat(FR ? 'fr-FR' : 'en-GB', { maximumSignificantDigits: chiffres, useGrouping: false }).format(x).replace('-', '−');
  }
  function lit(texte) {
    const t = texte.trim().replace('−', '-').replace(',', '.').toLowerCase();
    if (/^\+?(∞|inf)$/.test(t)) return 'inf';
    if (/^-(∞|inf)$/.test(t)) return '-inf';
    const x = t === '' ? NaN : Number(t);
    return Number.isFinite(x) ? x : null;
  }
  function graduations(a, b, n) {
    const brut = (b - a) / n, p = 10 ** Math.floor(Math.log10(brut));
    const pas = [1, 2, 5, 10].map((k) => k * p).find((k) => k >= brut);
    const g = [];
    for (let i = Math.ceil(a / pas - 1e-9); i * pas <= b + 1e-9 * pas; i++) g.push(i * pas);
    return g;
  }
  function palier(x) {
    const p = 10 ** Math.floor(Math.log10(x));
    return [1, 1.5, 2, 3, 4, 5, 7.5, 10].map((k) => k * p).find((k) => k >= x * (1 - 1e-9));
  }

  /* --- Un graphique -------------------------------------------------------- */
  let numero = 0;
  function installe(boite, config, options = {}) {
    const loi = boite.dataset.loi, id = 'loi-' + loi + '-' + (++numero);
    const lignes = config.groupes.flatMap(([, l]) => l);
    // v : les valeurs affichées ; paire : les deux qui définissent la loi ;
    // p : les ordres des quantiles.
    let paire, p, v, r, reference, enCours = false, aRefaire = false;
    // Avec un état de départ, la référence est la première loi calculée.
    let premier = !!options.etat && !options.reference;
    const change = options.change || (() => {});

    const dessin = el('svg:svg', { viewBox: '0 0 720 300', role: 'img' });
    const curseurs = el('div', { class: 'loi-curseurs' });
    const code = el('code', { class: 'language-dynare' });
    const message = el('p', { class: 'loi-message', role: 'status' }, T.attente);
    const trait = (classe) => el('svg:svg', { viewBox: '0 0 24 10', 'aria-hidden': 'true' },
                                 el('svg:line', { class: classe, x1: 1, x2: 23, y1: 5, y2: 5 }));
    const entree = (classe, texte) => el('span', {}, trait(classe), texte);
    const legendeMode = entree('mode', T.mode);
    const legendeMasse = el('span', {});
    const codeMatlab = el('code', {}), preMatlab = el('pre', { hidden: '' }, codeMatlab);
    boite.replaceChildren(
      el('div', { class: 'loi-haut' }, el('span', { class: 'loi-titre' }, T.lois[loi])),
      dessin,
      el('div', { class: 'loi-legende' }, entree('densite', T.densite), legendeMasse, entree('reference', T.reference),
         entree('esperance', T.esperance), legendeMode),
      el('p', { class: 'loi-aide' }, T.aide), curseurs, preMatlab, el('pre', {}, code), message,
      el('div', { class: 'loi-actions' },
         el('button', { type: 'button', onclick: () => { reference = r; trace(); } }, T.garder),
         el('button', { type: 'button', onclick: initialise }, T.initial)));

    function dit(texte, erreur) {
      message.textContent = texte;
      message.classList.toggle('erreur', !!erreur);
      boite.classList.toggle('impossible', !!erreur);
    }

    function initialise() {
      paire = [...config.paire]; p = [...config.p]; r = reference = config.initial;
      ajuste(); dit('attente' in options ? options.attente : T.attente); synchronise(); affiche(); change();
    }

    /* Toutes les valeurs affichées sont celles de la loi calculée. */
    function ajuste() {
      v = {};
      for (const c of lignes) v[c.cle] = r[c.cle];
    }

    /* Les deux dernières valeurs touchées définissent la loi (dans l'ordre où
       elles l'ont été). Les hyperparamètres vont toujours ensemble. */
    function touche(cle) {
      if (cle === 'lb' || cle === 'ub') return;
      if (cle[0] === 'h') paire = ['h1', 'h2'];
      else if (paire[0] === 'h1') paire = [{ sigma: 'mu', q1: 'q2', q2: 'q1' }[cle] || 'sigma', cle];
      else paire = [paire.find((k, i) => k !== cle && (i === 1 || paire[1] === cle)), cle];
    }

    /* Une valeur vient d'être choisie : on garde les autres telles qu'elles
       sont affichées, et l'on recalcule. */
    function regle(cle, x, barre) {
      touche(cle);
      v[cle] = x;
      synchronise(barre);
      calcule();
    }

    function limites(c) {
      if (!c.bornes) return [c.min, c.max];
      const w = v.ub - v.lb;
      return w > 0 ? [v.lb + 0.01 * w, v.ub - 0.01 * w] : [c.min, c.max];
    }
    function position(c) {
      const [a, b] = limites(c), x = [].concat(v[c.cle])[0];
      if (x === null) return 500;
      if (x === 'inf') return 1000;
      if (x === '-inf') return 0;
      const t = c.log ? Math.log(x / a) / Math.log(b / a) : (x - a) / (b - a);
      return Math.round(1000 * Math.min(1, Math.max(0, t)));
    }
    function valeur(c, p) {
      if (c.bas_infini && p === 0) return '-inf';
      if (c.haut_infini && p === 1000) return 'inf';
      const [a, b] = limites(c), t = p / 1000;
      const x = c.log ? a * (b / a) ** t : a + t * (b - a);
      return Number(x.toPrecision(3)) || 0;
    }

    function acceptable(c, x) {
      if (x === null) return false;
      if (x === 'inf') return !!(c.infini || c.haut_infini);
      if (x === '-inf') return !!c.bas_infini;
      if (c.cle === 'h1' && loi === 'invgamma1') return x > 1;
      if (c.cle === 'h1' && loi === 'invgamma2') return x > 2;
      return x > 0 || !(c.log || c.cle === 'sigma' || (c.cle === 'h2' && loi === 'normale'));
    }

    for (const [groupe, l] of config.groupes) {
      const boiteGroupe = el('fieldset', { class: 'loi-groupe' }, el('legend', {}, T.groupes[groupe]));
      for (const c of l) {
        const cid = id + '-' + c.cle, quantile = c.cle[0] === 'q' ? +c.cle[1] - 1 : null;
        const nom = c.cle === 'mode' ? T.mode : c.symbole;
        c.barre = el('input', { type: 'range', id: cid, min: 0, max: 1000, step: 1,
          oninput: () => regle(c.cle, valeur(c, +c.barre.value), c.barre) });
        c.champ = el('input', { type: 'text', inputmode: 'text', autocomplete: 'off', 'aria-label': nom,
          onchange: () => {
            const x = lit(c.champ.value);
            if (acceptable(c, x)) regle(c.cle, x); else synchronise();
          } });
        let etiquette;
        if (quantile === null) {
          etiquette = el('label', { for: cid, class: c.cle === 'mode' ? 'mot' : 'symbole' }, ...symbole(nom));
        } else {
          // L'ordre du quantile : le changer ne change pas la loi.
          c.ordre = el('input', { type: 'text', inputmode: 'decimal', autocomplete: 'off', 'aria-label': T.ordre,
            onchange: () => {
              const x = lit(c.ordre.value), q = [...p];
              q[quantile] = x / 100;
              if (fini(x) && q[0] >= 0.001 && q[1] <= 0.999 && q[0] < q[1]) {
                // Les quantiles affichés deviennent faux : la loi courante est
                // reprise par ses hyperparamètres.
                p = q;
                if (paire.some((k) => k[0] === 'q')) { paire = ['h1', 'h2']; ajuste(); }
                calcule();
              }
              synchronise();
            } });
          etiquette = el('span', { class: 'ordre' }, c.ordre, ' %');
        }
        c.ligne = el('div', { class: 'loi-curseur' }, etiquette, c.barre, c.champ);
        if (c.infini) {
          c.case = el('input', { type: 'checkbox', onchange: () => {
            if (c.case.checked) { c.avant = v.sigma; regle('sigma', 'inf'); }
            else regle('sigma', fini(c.avant) ? c.avant : config.v.sigma);
          } });
          c.ligne.append(el('label', { class: 'loi-infini' }, c.case, ' ' + T.infini));
        }
        boiteGroupe.append(c.ligne);
      }
      curseurs.append(boiteGroupe);
    }

    function synchronise(saufBarre) {
      for (const c of lignes) {
        const x = v[c.cle];
        const texte = x === null ? '—' : [].concat(x).map((y) => format(y)).join(T.et);
        if (c.barre !== saufBarre) c.barre.value = position(c);
        c.champ.value = texte;
        c.barre.setAttribute('aria-valuetext', texte);
        c.ligne.classList.toggle('fixe', paire.includes(c.cle));
        if (c.infini) { c.case.checked = x === 'inf'; c.barre.disabled = c.case.checked; }
        if (c.ordre) c.ordre.value = format(100 * p[+c.cle[1] - 1]);
      }
    }

    async function calcule() {
      if (enCours) { aRefaire = true; return; }
      enCours = true;
      if (premier) boite.classList.add('premier');
      try {
        if (!python) dit(T.charge);
        const f = await chargePython();
        do {
          aRefaire = false;
          const s = JSON.parse(f(JSON.stringify({ loi, paire, p, v, x0: config.x0, x1: config.x1 })));
          if (s.erreur) dit(T.erreurs[s.erreur], true);
          else {
            // Les deux valeurs choisies et le support restent tels quels.
            r = s; if (premier) { reference = r; premier = false; }
            const choisies = v; ajuste();
            for (const k of [...paire, 'lb', 'ub']) if (k in v) v[k] = choisies[k];
            dit(r.plusieurs ? (paire.includes('sigma') ? T.plusieurs_sigma : T.plusieurs) : ''); synchronise(document.activeElement); affiche();
          }
          await new Promise(requestAnimationFrame);
        } while (aRefaire);
      } catch (e) {
        console.error(e);
        dit(T.echec, true);
      } finally { enCours = false; boite.classList.remove('premier'); change(); }
    }

    /* Appel de prior_specification.m équivalent aux deux valeurs choisies. Rien
       si ce sont celles que l'on déclare : il n'y a alors rien à calculer. */
    function matlab() {
      if (paire[0] === 'h1' || (loi !== 'normale' && paire.includes('mu') && paire.includes('sigma'))) return '';
      const n = (x) => x === 'inf' ? 'Inf' : x === '-inf' ? '-Inf' : String(Number(x.toPrecision(6)));
      const noms = { invgamma1: 'inv_gamma1', invgamma2: 'inv_gamma2', normale: 'normal', uniforme: 'uniform' };
      const args = [];
      for (const [cle, nom] of [['mu', 'mean'], ['sigma', 'std'], ['mode', 'mode']]) {
        if (paire.includes(cle)) args.push(nom + '=' + n(v[cle]));
      }
      const q = ['q1', 'q2'].filter((k) => paire.includes(k));
      if (q.length === 2 && Math.abs(p[0] + p[1] - 1) < 1e-9) {
        args.push('interval=[' + n(v.q1) + ', ' + n(v.q2) + ']', 'probability=' + n(p[1] - p[0]));
      } else if (q.length) {
        args.push('quantile=[' + q.map((k) => n(p[+k[1] - 1]) + ', ' + n(v[k])).join('; ') + ']');
      }
      const defaut = loi === 'normale' ? ['-inf', 'inf'] : [0, loi === 'beta' ? 1 : undefined];
      if (loi !== 'uniforme') {
        if (v.lb !== defaut[0]) args.push('lower_bound=' + n(v.lb));
        if (v.ub !== undefined && v.ub !== defaut[1]) args.push('upper_bound=' + n(v.ub));
      }
      const debut = '[m, s] = prior_specification(';
      return debut + "distribution='" + (noms[loi] || loi) + "', ...\n" + ' '.repeat(debut.length) + args.join(', ') + ');';
    }

    function colore(cible, texte, langage) {
      if (window.hljs && hljs.getLanguage(langage)) cible.innerHTML = hljs.highlight(texte, { language: langage }).value;
      else cible.textContent = texte;
      cible.classList.add('hljs');
    }

    function affiche() {
      legendeMode.hidden = r.mode === null;
      legendeMasse.replaceChildren(el('svg:svg', { viewBox: '0 0 24 10', 'aria-hidden': 'true' },
        el('svg:rect', { class: 'aire centrale', x: 1, y: 0, width: 22, height: 10 })), T.masse(format(100 * (p[1] - p[0]))));
      const texte = r.dynare || '// ' + T.declaration + (loi === 'invgamma1' ? 2 : 4) + '.';
      colore(code, texte, 'dynare');
      const m = matlab();
      preMatlab.hidden = !m;
      colore(codeMatlab, m, 'matlab');
      trace();
    }

    /* --- Dessin ------------------------------------------------------------ */
    const G = 46, D = 708, H = 14, B = 272;
    let echelle = null, viseur = null;

    function trace() {
      const x0 = Math.min(r.x0, reference.x0), x1 = Math.max(r.x1, reference.x1);
      const ymax = palier(1.05 * Math.max(r.ymax, reference.ymax));
      const X = (x) => G + (D - G) * (x - x0) / (x1 - x0);
      const Y = (y) => B - (B - H) * Math.min(y / ymax, 1.5);
      echelle = { X, Y, x0, x1 };
      const chemin = (s) => {
        // Saut vertical au bord du support si la densité n'y est pas nulle.
        let d = '';
        s.xs.forEach((x, i) => { d += (i ? 'L' : 'M') + X(x).toFixed(2) + ' ' + Y(s.ys[i]).toFixed(2); });
        const a = X(s.xs[0]).toFixed(2), b = X(s.xs[s.xs.length - 1]).toFixed(2);
        return 'M' + a + ' ' + B + 'L' + d.slice(1) + 'L' + b + ' ' + B;
      };
      const enfants = [el('svg:defs', {}, el('svg:clipPath', { id: id + '-cadre' },
        el('svg:rect', { x: G, y: H - 8, width: D - G, height: B - H + 9 })),
        el('svg:clipPath', { id: id + '-masse' }, el('svg:rect', { x: X(Math.max(r.q1, x0)), y: H - 8,
          width: Math.max(0, X(Math.min(r.q2, x1)) - X(Math.max(r.q1, x0))), height: B - H + 9 })))];
      for (const y of graduations(0, ymax, 4)) {
        enfants.push(el('svg:line', { class: y ? 'grille' : 'axe', x1: G, x2: D, y1: Y(y), y2: Y(y) }),
                     el('svg:text', { x: G - 8, y: Y(y) + 4, 'text-anchor': 'end' }, format(y)));
      }
      for (const x of graduations(x0, x1, 8)) {
        enfants.push(el('svg:text', { x: X(x), y: B + 20, 'text-anchor': 'middle' }, format(x)));
      }
      const g = el('svg:g', { 'clip-path': 'url(#' + id + '-cadre)' });
      const d = chemin(r);
      g.append(el('svg:path', { class: 'aire', d }),
               el('svg:g', { 'clip-path': 'url(#' + id + '-masse)' }, el('svg:path', { class: 'aire centrale', d })));
      if (reference !== r) g.append(el('svg:path', { class: 'reference', d: chemin(reference) }));
      g.append(el('svg:path', { class: 'densite', d }));
      const vertical = (classe, x) => {
        if (fini(x) && x >= x0 && x <= x1) g.append(el('svg:line', { class: classe, x1: X(x), x2: X(x), y1: H, y2: B }));
      };
      vertical('esperance', r.mu);
      if (r.mode !== null) [].concat(r.mode).forEach((x) => vertical('mode', x));
      viseur = el('svg:g', { visibility: 'hidden' },
        el('svg:line', { class: 'viseur', y1: H, y2: B }), el('svg:circle', { class: 'point', r: 5 }), el('svg:text', { class: 'lecture', y: H + 10 }));
      dessin.replaceChildren(...enfants, g, viseur);
      dessin.setAttribute('aria-label', T.lois[loi] + ', ' + T.densite + ' ; ' + T.esperance + ' ' + format(r.mu) + ', ' + T.ecart + ' ' + format(r.sigma));
    }

    dessin.addEventListener('pointermove', (e) => {
      const c = dessin.getBoundingClientRect(), px = (e.clientX - c.left) * 720 / c.width;
      if (px < G || px > D) { viseur.setAttribute('visibility', 'hidden'); return; }
      const { X, Y, x0, x1 } = echelle, x = x0 + (px - G) / (D - G) * (x1 - x0);
      let y = 0;
      const n = r.xs.findIndex((z) => z >= x);
      if (n > 0) y = r.ys[n - 1] + (r.ys[n] - r.ys[n - 1]) * (x - r.xs[n - 1]) / (r.xs[n] - r.xs[n - 1]);
      const [ligne, point, texte] = viseur.children;
      ligne.setAttribute('x1', px); ligne.setAttribute('x2', px);
      point.setAttribute('cx', px); point.setAttribute('cy', Math.max(H, Y(y)));
      const aGauche = px > (G + D) / 2;
      texte.setAttribute('x', px + (aGauche ? -8 : 8)); texte.setAttribute('text-anchor', aGauche ? 'end' : 'start');
      texte.textContent = 'x = ' + format(x, 3) + (FR ? ' ; ' : '; ') + 'f(x) = ' + format(y, 3);
      viseur.setAttribute('visibility', 'visible');
    });
    dessin.addEventListener('pointerleave', () => viseur.setAttribute('visibility', 'hidden'));

    initialise();
    if (options.etat) {
      if (options.reference) reference = options.reference;
      paire = [...options.etat.paire]; p = [...options.etat.p]; v = { ...v, ...options.etat.v };
      synchronise(); calcule();
    }
    return { etat: () => ({ paire: [...paire], p: [...p], v: { ...v } }), loi: () => r };
  }

  const lois = fetch(new URL('priors.json', BASE)).then((r) => r.json());
  window.priors = { installe, lois, charge: chargePython, format, FR };

  document.addEventListener('DOMContentLoaded', () => {
    // Seulement les graphiques écrits dans la page, pas ceux qu'elle ajoute ensuite.
    const boites = [...document.querySelectorAll('.loi[data-loi]')];
    lois.then((l) => boites.forEach((b) => installe(b, structuredClone(l[b.dataset.loi]))));
  });
})();
