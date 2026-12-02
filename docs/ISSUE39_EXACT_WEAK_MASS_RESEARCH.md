# Issue #39 — pilote d'assemblage faible direct dans SCRIMP

## Statut et activation

**Expérimental, désactivé par défaut.** Dans une exécution de recherche :

```bash
SCRIMP_NONLINEAR_MASS_WEAK=1 python sandbox/sloshing_tank.py \
  --walls closed --initialization algebraic --mode solve \
  --mesh-size 0.25 --time-step 0.01 --save-step 0.01 \
  --final-time 0.02 --output-dir outputs/sloshing_tank/weak_mass_trial
```

Sans cette variable, l'ancien assemblage de masse + jacobien par
différences finies est strictement conservé.

## Principe physique

Pour chaque brique sélective `Q_b(z)` et son projecteur temporel `P_b` :

```text
F_mass = DQ_b(z) · P_b zdot
J_mass = D²Q_b(z)[·, P_b zdot] + shift DQ_b(z) P_b
```

SCRIMP crée les données FEM temporaires du taux `zdot`, de la
base `z` et de `shift`. `Diff` n'opère que sur les coefficients
de la forme faible, **jamais** sur une fonction test ; la tangente
GetFEM d'ordre deux fournit exactement le jacobien de Newton.

Dans `IFunction`, l'action est un vecteur faible, sans construction
de matrice de masse non linéaire. Dans `IJacobian`, on ajoute directement
la tangente GetFEM aux parties linéaire et de raideur.

## Garde-fous

- Voie faible uniquement si **toutes** les briques de masse non linéaire
  ont une sélection `dt_variables` explicite, un unique facteur
  `Test_*` et des variables de taux portées par des espaces FEM
  standards.
- Les briques complexes, non annotées, à taux localisés ou globaux,
  ou avec des normalisations après la fonction test utilisent
  le chemin matriciel qualifié **pour la masse complète**.
- Pas de changement automatique en phase d'initialisation DAE
  `algebraic` : la masse native doit y rester accessible.
- Aucun changement des API, de la physique, de CN/BDF ou de PETSc TS.
- Les identités numériques (résidu/tangente) doivent être vérifiées
  en MPI 1/2 sur masses polynomiales et rationnelles, puis sur un
  système complet et contraint.
- Aucun gain de temps **sur simulation complète** n'est revendiqué
  à partir des microbenchmarks d'une seule opération.

**Limitations ouvertes :** localisé/lumped, formes faibles générales,
normalisations dépendantes des inconnues, performances à grande échelle.

Tests : `sandbox/probe_partial_dt_mass_native.py`,
`sandbox/probe_v131_exact_partial_mass_weak.py`,
`tests/test_weak_mass_full_ts.py`.
