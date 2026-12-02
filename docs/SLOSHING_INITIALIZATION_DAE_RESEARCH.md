# Sloshing tank — initialisation DAE avec `algebraic`

## Comparaison temporelle, données de recherche

Pour \(h=0{,}1\), \(\Delta t=5\times10^{-4}\), \(T=1\)
et 2001 états sauvegardés :

| Diagnostic | `pseudo` | `algebraic` |
|---|---:|---:|
| Masse | \(4{,}44\times10^{-15}\) | \(3{,}55\times10^{-15}\) |
| Contrainte globale | \(6{,}38\times10^{-16}\) | \(3{,}74\times10^{-14}\) |
| Quantité de mouvement | \(2{,}618\times10^{-8}\) | \(2{,}618\times10^{-8}\) |
| Défaut énergétique maximal | \(6{,}682342896\times10^{-7}\) | \(6{,}682341326\times10^{-7}\) |
| Vitesse relative maximale aux parois | \(1{,}83\times10^{-16}\) | \(3{,}49\times10^{-13}\) |

L'écart maximal des hauteurs sur la trajectoire vaut
\(1{,}885\times10^{-7}\), celui de la vitesse du réservoir
\(4{,}704\times10^{-8}\). L'écart entre les défauts énergétiques
maximaux n'est que \(1{,}57\times10^{-13}\).

**Conclusion** : le défaut énergétique n'est pas expliqué par la
pseudo-initialisation. Reprendre l'étude par les défauts de
règle de chaîne et de puissance pas à pas de Crank–Nicolson.

## Initialisation : la responsabilité du cœur SCRIMP

L'ancien mode `pseudo` déplace très légèrement les états
différentiels ; sur nos archives, \(v(0)/\Delta t^2\)
tend vers \(-1{,}50824\times10^{-4}\).
Avec `algebraic`, SCRIMP conserve rigoureusement les
coefficients initiaux prescrits et résout les relations constitutives,
les réactions et les contraintes différentiées.

La correction propre au réservoir (`algebraic_rest`) a
été retirée. La méthode du cœur est indépendante des états
`alpha_h, alpha_2, P, D` et des noms des deux murs.

## MPI : vérification native sur maillage pilote

Avec \(h=0{,}25\), \(T=0{,}02\), la voie PETSc sparse passe
MPI 1, 2 et 4 avec les deux solveurs LSQR et GMRES.
Avec GMRES : 179 itérations dans les trois configurations,
et résidu initial complet de l'ordre de \(10^{-14}\).

Le choix **SuperLU en série / MUMPS en parallèle** concerne le
solveur physique PETSc TS, et non l'initialiseur.

Voir `docs/DAE_INDEX_REDUCED_ALGEBRAIC.md` pour les
équations générales et les limites de qualification.

## Reproduction, sans écrasement des données

Depuis le Dev Container :

```bash
python tests/test_sloshing_generic_algebraic_init.py

python sandbox/sloshing_tank.py \
  --walls closed --initialization algebraic \
  --mode solve --scheme cn \
  --mesh-size 0.1 --time-step 0.0005 \
  --save-step 0.0005 --final-time 1 \
  --output-dir outputs/sloshing_tank/closed_1s_algebraic
```

Ne pas relancer dans un dossier existant sans en préserver
les données. Pour forcer les essais sparse en mono-processus :

```bash
SCRIMP_DAE_ALGEBRAIC_BACKEND=sparse \
python tests/test_sloshing_sparse_mpi_algebraic.py
```

Le bilan énergétique de CN est un chantier distinct.
