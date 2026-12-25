#!/bin/bash
#
# Mise en ligne de l'application (https://dynare.adjemian.eu/prior/), lancée
# sur puck par le hook post-receive à chaque push sur master. Le code de retour
# du script donne le badge du README : toute erreur doit donc l'interrompre.
#
# Pour relancer la mise en ligne sans push : /puck/git/trigger-ci.sh dynare-priors
set -euo pipefail

TARGET=${TARGET:-/puck/www/dynare.adjemian.eu/prior/}

# Le hook post-receive hérite de GIT_DIR=. (relatif à .git/) puis se place dans
# l'arbre de travail : ce GIT_DIR ne désigne alors plus le dépôt.
unset GIT_DIR GIT_WORK_TREE GIT_INDEX_FILE

cd "$(dirname "$0")"

# Le test compare priors.py à prior_specification.m, avec Octave. Il dure plus
# d'une minute : on ne le refait que si un fichier dont il dépend, ou Octave, a
# changé depuis son dernier succès. Sans MATLAB sur puck, make test reste utile
# avant le push : il compare huit fois plus de cas.
mkdir -p build
cle=$(cat web/priors.py web/prior_specification.m tests/* Makefile <(octave-cli --version) | sha256sum)
if [ "$cle" = "$(cat build/teste 2>/dev/null)" ]; then
    echo "Tests inchangés depuis leur dernier succès"
else
    make test OCTAVE=1
    echo "$cle" > build/teste
fi

# -o : priors.json est versionné, make ne doit pas le refaire. Un fichier
# modifié dans l'arbre de travail ferait refuser les push suivants
# (receive.denyCurrentBranch est à updateInstead). Pyodide n'est téléchargé
# que si web/pyodide.sha256 a changé.
make -o web/priors.json deploy TARGET="$TARGET"

echo "Déployé sur $TARGET"
