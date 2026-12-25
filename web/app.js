/*
** Application : un seul graphique de priors.js, dont on choisit la loi. Quand on
** change de loi, les deux valeurs choisies sont conservées et la loi précédente
** reste en référence. L'adresse de la page décrit le réglage :
**
**   ?d=beta&q=0.05:0.6,0.95:0.95           deux quantiles, ordre:valeur
**   ?d=normal&mean=0.8&std=0.1&lb=0&ub=1   deux moments et le support
**   ?d=gamma&h=4,0.5                       les hyperparamètres
*/
(function () {
  'use strict';

  const { installe, lois, charge, FR } = window.priors;
  const NOTE = {
    fr: 'https://stephane-adjemian.fr/posts/lois-a-priori-dans-dynare/?lang=fr',
    en: 'https://stephane-adjemian.fr/en/posts/prior-distributions-in-dynare/?lang=en'
  };
  const NOMS = { beta: 'beta', gamma: 'gamma', inv_gamma1: 'invgamma1', inv_gamma2: 'invgamma2',
                 normal: 'normale', uniform: 'uniforme', weibull: 'weibull' };
  const T = FR ? {
    titre: 'Lois a priori pour Dynare', langue: 'English',
    lois: { beta: 'Bêta', gamma: 'Gamma', invgamma1: 'Gamma inverse I', invgamma2: 'Gamma inverse II',
            normale: 'Normale', uniforme: 'Uniforme', weibull: 'Weibull' },
    choix: 'Loi', copier: 'Copier', copie: 'Copié', lien: 'Copier le lien vers ce réglage',
    matlab: 'Fonction MATLAB', source: 'Code source', note: 'En savoir plus sur ces lois'
  } : {
    titre: 'Prior distributions for Dynare', langue: 'Français',
    lois: { beta: 'Beta', gamma: 'Gamma', invgamma1: 'Inverse gamma I', invgamma2: 'Inverse gamma II',
            normale: 'Normal', uniforme: 'Uniform', weibull: 'Weibull' },
    choix: 'Distribution', copier: 'Copy', copie: 'Copied', lien: 'Copy a link to these settings',
    matlab: 'MATLAB function', source: 'Source code', note: 'More about these distributions'
  };
  const MOMENTS = { mu: 'mean', sigma: 'std', mode: 'mode' };
  const $ = (s) => document.querySelector(s);

  function el(nom, attributs, ...enfants) {
    const e = document.createElement(nom);
    for (const [k, x] of Object.entries(attributs)) {
      if (k.startsWith('on')) e.addEventListener(k.slice(2), x); else e.setAttribute(k, x);
    }
    e.append(...enfants);
    return e;
  }

  /* --- Adresse ------------------------------------------------------------- */
  const ecrit = (x) => (typeof x === 'number' ? String(Number(x.toPrecision(6))) : x);
  function nombre(t) {
    if (/^-?inf$/i.test(t)) return t.toLowerCase();
    const x = t === null || t.trim() === '' ? NaN : Number(t);
    return Number.isFinite(x) ? x : null;
  }

  function adresse(loi, { paire, p, v }) {
    const q = new URLSearchParams();
    if (FR) q.set('lang', 'fr');
    q.set('d', Object.keys(NOMS).find((k) => NOMS[k] === loi));
    if (paire[0] === 'h1') q.set('h', ecrit(v.h1) + ',' + ecrit(v.h2));
    else {
      for (const k of paire) if (k in MOMENTS) q.set(MOMENTS[k], ecrit(v[k]));
      const l = ['q1', 'q2'].filter((k) => paire.includes(k));
      if (l.length) q.set('q', l.map((k) => ecrit(p[k[1] - 1]) + ':' + ecrit(v[k])).join(','));
    }
    for (const k of ['lb', 'ub']) if (k in v) q.set(k, ecrit(v[k]));
    return location.pathname + '?' + q.toString().replace(/%3A/g, ':').replace(/%2C/g, ',');
  }

  /* Réglage décrit par l'adresse ; null s'il est absent ou incomplet. */
  function lit(q, loi, config) {
    const v = {}, paire = [], connus = config.groupes.flatMap(([, l]) => l.map((c) => c.cle));
    let p = [...config.p];
    for (const [k, nom] of Object.entries(MOMENTS)) {
      if (q.has(nom) && connus.includes(k)) { v[k] = nombre(q.get(nom)); paire.push(k); }
    }
    if (q.has('q')) {
      const l = q.get('q').split(',').map((t) => t.split(':').map(nombre)).sort((a, b) => a[0] - b[0]);
      if (l.some((x) => x.length !== 2 || !(x[0] >= 0.001 && x[0] <= 0.999))) return null;
      if (l.length === 2) {
        p = [l[0][0], l[1][0]]; [v.q1, v.q2] = [l[0][1], l[1][1]]; paire.push('q1', 'q2');
      } else if (l.length === 1) {
        // L'autre quantile n'est qu'affiché : son ordre est symétrique.
        const a = l[0][0], haut = a > 0.5, b = a === 0.5 ? 0.95 : 1 - a;
        p = haut ? [b, a] : [a, b];
        v[haut ? 'q2' : 'q1'] = l[0][1]; paire.push(haut ? 'q2' : 'q1');
      }
      if (!(p[0] < p[1])) return null;
    }
    if (q.has('h')) {
      [v.h1, v.h2] = q.get('h').split(',').map(nombre);
      const positif = !['normale', 'uniforme'].includes(loi);
      if (!paire.length && (!positif || v.h1 > 0) && (loi === 'uniforme' || v.h2 > 0)) paire.push('h1', 'h2');
    }
    for (const k of ['lb', 'ub']) {
      const x = q.has(k) && connus.includes(k) ? nombre(q.get(k)) : null;
      if (x !== null && (typeof x === 'number' || loi === 'normale')) v[k] = x;
    }
    if (paire.length !== 2 || paire.some((k) => v[k] === null || v[k] === undefined)) return null;
    return admissible(loi, { paire, p, v }) ? { paire, p, v } : null;
  }

  /* Un infini n'a de sens que pour l'écart type des lois gamma inverses. */
  const admissible = (loi, { paire, v }) => paire.every((k) =>
    typeof v[k] === 'number' ? k !== 'sigma' || v[k] > 0
      : k === 'sigma' && v[k] === 'inf' && loi.startsWith('invgamma'));

  /* --- Changement de loi --------------------------------------------------- */
  function transpose(avant, apres, etat, config) {
    let { paire } = etat;
    const { p, v } = etat, connus = config.groupes.flatMap(([, l]) => l.map((c) => c.cle)), w = {};
    // Les hyperparamètres n'ont pas le même sens d'une loi à l'autre.
    if (paire[0] === 'h1' || paire.some((k) => !connus.includes(k))) paire = ['mu', 'sigma'];
    for (const k of paire) w[k] = v[k];
    const bornees = ['beta', 'normale'], decalees = ['gamma', 'weibull', 'invgamma1', 'invgamma2'];
    const memes = (l) => l.includes(avant) && l.includes(apres);
    if (memes(bornees) && (apres === 'normale' || (typeof v.lb === 'number' && typeof v.ub === 'number'))) {
      w.lb = v.lb; w.ub = v.ub;
    } else if (memes(decalees)) w.lb = v.lb;
    const e = { paire, p, v: w };
    return admissible(apres, e) ? e : null;
  }

  /* --- Page ---------------------------------------------------------------- */
  let loi, widget, minuteur;

  function bouton(texte, contenu) {
    const b = el('button', { type: 'button', class: 'copie', onclick: () => {
      navigator.clipboard.writeText(contenu()).then(() => {
        b.textContent = T.copie;
        setTimeout(() => { b.textContent = texte; }, 1500);
      });
    } }, texte);
    return b;
  }

  function montre(nouvelle, configs, etat, reference) {
    loi = nouvelle;
    const boite = el('div', { class: 'loi', 'data-loi': loi });
    $('#graphique').replaceChildren(boite);
    for (const b of document.querySelectorAll('#lois button')) b.setAttribute('aria-pressed', b.dataset.loi === loi);
    const change = () => {
      clearTimeout(minuteur);
      minuteur = setTimeout(() => { if (widget) history.replaceState(null, '', adresse(loi, widget.etat())); }, 300);
    };
    widget = installe(boite, structuredClone(configs[loi]), { etat, reference, change, attente: '' });
    // Deux colonnes : la loi et sa déclaration, puis les réglages.
    const dans = (classe, ...l) => el('div', { class: classe }, ...l.flatMap((s) => [...boite.querySelectorAll(':scope > ' + s)]));
    const gauche = dans('gauche', 'svg', '.loi-legende', 'pre');
    const droite = dans('droite', '.loi-aide', '.loi-curseurs', '.loi-message', '.loi-actions');
    boite.append(gauche, droite);
    for (const pre of gauche.querySelectorAll('pre')) pre.prepend(bouton(T.copier, () => pre.querySelector('code').textContent));
    droite.querySelector('.loi-actions').append(
      bouton(T.lien, () => location.origin + adresse(loi, widget.etat())));
  }

  document.title = T.titre;
  $('h1').textContent = T.titre;
  $('#langue').textContent = T.langue;
  $('#langue').hreflang = FR ? 'en' : 'fr';
  $('#langue').addEventListener('click', (e) => {
    const q = new URLSearchParams((widget ? adresse(loi, widget.etat()) : '?').split('?')[1]);
    if (FR) q.delete('lang'); else q.set('lang', 'fr');
    e.currentTarget.href = '?' + q;
  });
  $('footer').append(el('a', { href: NOTE[FR ? 'fr' : 'en'] }, T.note),
    el('a', { href: 'prior_specification.m', download: '' }, T.matlab + ' (prior_specification.m)'),
    el('a', { href: 'https://github.com/stepan-a/dynare-priors' }, T.source));

  lois.then((configs) => {
    $('#lois').setAttribute('aria-label', T.choix);
    $('#lois').append(...Object.values(NOMS).map((l) => el('button', { type: 'button', 'data-loi': l, onclick: () => {
      if (l === loi) return;
      const possible = !document.querySelector('.loi.impossible');
      montre(l, configs, transpose(loi, l, widget.etat(), configs[l]), possible ? widget.loi() : undefined);
    } }, T.lois[l])));
    const q = new URLSearchParams(location.search), l = NOMS[q.get('d')] || 'beta';
    montre(l, configs, lit(q, l, configs[l]));
    charge().catch(() => {});                        // sans attendre la première manipulation
  });
})();
