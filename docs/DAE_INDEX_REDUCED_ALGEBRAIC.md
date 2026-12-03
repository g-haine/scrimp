# SCRIMP — initialisation DAE cohérente avec `algebraic`

## Contrat commun

La seule stratégie publique est `init_step_ts_type="algebraic"`. Elle doit :

1. préserver exactement les coefficients des états différentiels prescrits ;
2. projeter uniquement les inconnues algébriques à l'instant initial ;
3. prendre en compte, lorsque nécessaire, les contraintes différentiées et leurs réactions ;
4. vérifier les **résidus originaux** GetFEM/PETSc et les contraintes tangentes ;
5. rejeter explicitement toute incompatibilité, sans pseudo-pas silencieux.

Le schéma de temps physique CN/BDF et ses paramètres ne sont pas modifiés.

## Trois chemins d'implémentation

| Modèle | Backend | Qualification |
|---|---|---|
| Masse et raideur linéaires, sans variable globale non prise en charge | `dae_initialization.py` | PETSc LSQR **distribué**, cas linéaires historiques préservés |
| Non linéaire/global, MPI=1 et au plus 512 DDL | `index_reduced_dae.py` | Dense SVD de référence, mono-processus |
| Non linéaire/global, MPI>1 ou plus de 512 DDL | `sparse_index_reduced_dae.py` | PETSc **AIJ distribué**, solveur GMRES et LSQR de contrôle ; pilote qualifié MPI 1/2/4 sur le sloshing tank |

En recherche, `SCRIMP_DAE_ALGEBRAIC_BACKEND=auto|dense|sparse`
permet de forcer le backend. Cela ne crée pas de nouveau
`init_step_ts_type` et ne change pas l'interface utilisateur.

## Formulation et réduction d'indice

Soit la DAE réellement assemblée :

\[
F(t,z,\dot z)=M(z)\dot z+R(t,z)=0,\qquad z=(x,a),
\]

où \(x\) regroupe les variables différentielles et \(a\) les variables
algébriques. Nous imposons \(x(t_0)=x_0\) **sans aucune correction**.

On résout d'abord

\[
R_a(t_0,x_0,a_0)=0.
\]

Si \(J_{aa}=\partial_a R_a\) est singulier, une correction algébrique
naïve ne suffit pas : certaines réactions apparaissent dans les
équations différentielles mais pas dans la contrainte algébrique.

### Backend dense de référence

Avec les noyaux gauche \(W\) et droit \(V\) de \(J_{aa}\), le schéma
résout le système réduit :

\[
\begin{pmatrix}
M_{dd}&J_{da}V\\
W^\top J_{ad}&0
\end{pmatrix}
\begin{pmatrix}
\dot x\\ \eta
\end{pmatrix}
=-
\begin{pmatrix}
R_d\\ W^\top \partial_t R_a
\end{pmatrix}.
\]

### Backend PETSc sparse/MPI

La variante creuse n'explicite pas ces noyaux par SVD globale.
Après projection distribuée de \(R_a=0\) par Newton et LSQR,
elle assemble, uniquement à partir des coefficients PETSc locaux :

\[
K=
\begin{pmatrix}
M(z_0)&J(z_0)_{:,a}\\
J(z_0)_{a,:}&0
\end{pmatrix},\qquad
K\begin{pmatrix}\dot z\\\delta_a\end{pmatrix}
=-
\begin{pmatrix}
R(t_0,z_0)\\\partial_t R_a(t_0,z_0)
\end{pmatrix}.
\]

Les lignes algébriques supérieures imposent
\(J_{aa}\delta_a=0\) et les lignes inférieures imposent
\(J_{ad}\dot x+J_{aa}\dot a+\partial_t R_a=0\).
Le solveur du système creux est **GMRES** par défaut ;
`SCRIMP_DAE_SPARSE_KSP=lsqr` reste disponible pour la
comparaison. Le vrai résidu \(KX-b\) est contrôlé, avec raffinement
itératif si nécessaire.

Ce procédé ne fait intervenir ni nom de variable physique, ni forme
spécifique de réservoir, ni élément fini imposé.

## Qualification numérique

Le cas fluide–réservoir à parois imperméables contient une masse
dépendant de l'état, des variables scalaires globales et deux
contraintes cachées. Le pilote natif, \(h=0{,}25\), obtient :

| Rangs | LSQR, itérations | GMRES, itérations | Résidu DAE avec GMRES |
|---:|---:|---:|---:|
| 1 | 2059 | 179 | \(1{,}36\times 10^{-14}\) |
| 2 | 2065 | 179 | \(4{,}63\times 10^{-15}\) |
| 4 | 2054 | 179 | \(1{,}70\times 10^{-14}\) |

La baisse du nombre d'itérations **n'est pas** une preuve de gain
équivalent en temps CPU ou en mémoire : les coûts unitaires diffèrent.
La voie dense/creuse générique est désormais livrée dans SCRIMP
v1.3.2 pour les classes de DAE explicitement qualifiées. Les
configurations de grande taille, les DAE d'indice supérieur et les
autres familles de contraintes restent des travaux de recherche;
les gains de temps et de mémoire doivent être mesurés séparément.

Voir également [l'analyse des noyaux et du conditionnement du KKT](DAE_AUGMENTED_KKT_STRUCTURE_RESEARCH.md).

## Limitations conservées explicitement

- DAE réelles, semi-explicites, masse nulle sur les lignes et colonnes
  algébriques, et contraintes rendues compatibles par **une** dérivation.
- Les DAE d'indice supérieur, systèmes singuliers dont les réactions
  ne sont pas déterminées, lois non régulières et sources explicites
  gelées restent hors du domaine de qualification.
- `MPI=1/2/4` est validé pour le pilote indiqué, pas pour
  **toutes** les DAEs ni à toute taille.
- Aucun préconditionneur Schur spécifique n'est encore proposé.
  Le GMRES actuel requiert un sous-espace de Krylov ; les gains de
  temps/mémoire doivent être mesurés sur des problèmes plus grands.
- En cas d'échec, il n'y a **aucun** recours caché à `pseudo`.

## Tests

- `tests/test_dae_index_reduced_core.py` : algèbre indépendante du modèle ;
- `tests/test_sloshing_generic_algebraic_init.py` : état initial de référence ;
- `tests/test_sloshing_sparse_mpi_algebraic.py` : vrai solveur
  GetFEM/PETSc, MPI 1/2/4 et comparaison GMRES/LSQR ;
- `.github/workflows/sloshing-tank-research.yml` : exécution et preuves numériques.

Conserver l'unique branche de recherche `research/sloshing-tank`,
sans modifier les exemples publiés.
