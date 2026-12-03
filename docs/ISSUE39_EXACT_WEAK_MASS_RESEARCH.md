# Issue #39 — pilote d'assemblage faible direct dans SCRIMP

## Statut et activation

**Livré dans SCRIMP v1.3.2, sélection automatique sur les formes admissibles.** Dans une exécution de recherche :

```bash
SCRIMP_NONLINEAR_MASS_WEAK=auto python sandbox/sloshing_tank.py \
  --walls closed --initialization algebraic --mode solve \
  --mesh-size 0.25 --time-step 0.01 --save-step 0.01 \
  --final-time 0.02 --output-dir outputs/sloshing_tank/weak_mass_trial
```

Sans cette variable, SCRIMP v1.3.2 active déjà la voie faible sur
les briques éligibles (`auto`). Pour comparer à l'ancienne voie
matricielle avec différences finies, fixer explicitement
`SCRIMP_NONLINEAR_MASS_WEAK=0`. La sélection intégrale des formes
admissibles et le repli sûr restent obligatoires.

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

## Qualification A/B native actuelle

L'activation expérimentale a été vérifiée sur **les vrais callbacks**
`DPHS.IFunction`/`IJacobian` en MPI 1 et 2, pour une masse
polynomiale et une masse rationnelle. Le nombre d'appels à
`assemble_nl_mass` est **zéro** dans les callbacks optimisés.
Les défauts de résidu sont au plus `6.85e-17` et les écarts
avec les jacobiens courants au plus `2.04e-12`.

Une simulation **complète** du réservoir à parois imperméables,
avec initialisation `algebraic` et deux pas CN, passe en MPI 1/2.
L'écart maximal des trajectoires est respectivement
`1.39e-16` et `2.43e-17`. Les observables et bilans sont
inchangés à la précision des tests.

### Benchmark des callbacks complets

À `h=0.1`, **480 DDL**, 15 appels chronométrés après
échauffement, sans solveur TS ni factorisation :

| Callback | MPI 1 (matrice → faible) | MPI 2 (matrice → faible) |
|---|---:|---:|
| `IFunction` | 30.67 ms → 8.10 ms (**×3.78**) | 30.91 ms → 6.47 ms (**×4.78**) |
| `IJacobian` | 113.99 ms → 31.81 ms (**×3.58**) | 111.20 ms → 29.85 ms (**×3.73**) |

Écarts maximum sur ces tests : `1.04e-17` (résidus),
`1.12e-15` (actions des jacobiens).

Ces temps proviennent d'une unique exécution CI sur un problème
de taille modérée. **Ce ne sont pas des gains de temps global TS**,
et ils ne couvrent pas les conséquences d'un éventuel changement
du nombre d'itérations de Newton ou du coût MUMPS.

### Mixage champs FE et variables globales

Un test supplémentaire vérifie les **mêmes** callbacks de production
avec deux masses sélectives de champs et une masse non linéaire de
port global à un seul degré de liberté, forme
`om*om*Test_om/ell`, `dt_variables=("om",)`. Le taux et l'état
de base sont enregistrés comme données scalaires GetFEM lorsque
l'inconnue appartient à `lumped_variables`.

La normalisation `/ell` est désormais incluse **dans le
coefficient différentié**, ce qui évite d'omettre les dérivées
d'une normalisation éventuellement dépendante de l'état.
Les données FEM restent utilisées pour les états distribués.

Les essais natifs passent en MPI 1 et 2 : 80 degrés de liberté,
écarts des résidus `5.02e-16` et `2.32e-16`,
écarts d'action des jacobiens contre le chemin actuel
`3.45e-13` et `4.05e-13`, et zéro assemblage
de masse non linéaire dans les callbacks optimisés.
Ces contrôles s'ajoutent aux tests polynomiaux/rationnels
et aux simulations complètes CN déjà validés.

**Limites ouvertes :** ports localisés de type FE sur une frontière
(non couverts par ce test global à un DOF), formes faibles générales,
masse non linéaire sans sélecteur explicite, performance globale de
grandes simulations et mémoire maximale.

Tests : `sandbox/probe_partial_dt_mass_native.py`,
`sandbox/probe_v131_exact_partial_mass_weak.py`,
`tests/test_weak_mass_full_ts.py`,
`sandbox/bench_issue39_callbacks.py`.
