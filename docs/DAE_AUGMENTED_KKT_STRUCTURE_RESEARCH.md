# Analyse structurelle du système augmenté de l'initialiseur DAE

## Objet et méthode

La stratégie générique `algebraic` construit, après projection des
contraintes, le système PETSc distribué

\[
K=
\begin{pmatrix}
M(z_0)&J(z_0)_{:,a}\\
J(z_0)_{a,:}&0
\end{pmatrix},\qquad
K\binom{\dot z}{\delta_a}
=-\binom{R(t_0,z_0)}{\partial_tR_a(t_0,z_0)}.
\]

Nous souhaitons comprendre pourquoi GMRES requiert 179 itérations
à \(h=0,25\), puis 1186 à \(h=0,1\), bien que les contraintes soient
satisfaites à la précision attendue.

La diagnostic natif
`tests/test_dae_native_kkt_gauge.py` reconstruit **après une vraie
simulation** le jacobien \(J\), la masse \(M\) et la matrice PETSc
augmentée à l'état initial accepté. Une SVD dense est employée
uniquement dans ce **test borné et mono-processus**, jamais dans le
backend sparse/MPI de production. Les colonnes de masse algébriques
sont également vérifiées nulles.

## Deux directions de jauge, mathématiquement inévitables

Dans une DAE semi-explicite, \(M_{:,a}=0\). Si
\(w\in\ker J_{aa}\), alors

\[
K\begin{pmatrix}0_d\\w\\0_a\end{pmatrix}
=\begin{pmatrix}M_{:,a}w\\J_{aa}w\end{pmatrix}=0.
\]

Ce sont les **dérivées algébriques** qui restent indéterminées,
pas nécessairement les états initiaux, leurs réactions, ni les
dérivées physiques. Dans le problème fluide–réservoir fermé,
les vecteurs calculés sont presque entièrement portés par
\(\dot Y_L\) et \(\dot Y_R\).

Ne pas supprimer par erreur les réactions \(Y_L,Y_R\) elles-mêmes :
leurs **valeurs initiales** sont déterminées par les contraintes
différentiées, et leur effet sur les équations physiques est réel.

## Résultats sur les matrices natives

| Maillage | Variables GetFEM \(n\) | Taille \(K\) | \(\dim\ker J_{aa}\) | \(\dim\ker K\) | Conditionnement non nul \(\kappa_+(K)\) |
|---|---:|---:|---:|---:|---:|
| \(h=0,25\) | 61 | 94 | 2 | 2 | \(1,176\times10^4\) |
| \(h=0,10\) | 133 | 202 | 2 | 2 | \(7,877\times10^4\) |
| \(h=0,05\) | 253 | 382 | 2 | 2 | \(4,654\times10^5\) |

Les identités de noyau sont vérifiées par multiplication **avec
les matrices assemblées** : erreurs relatives au plus
\(3,29\times10^{-17}\) à \(h=0,25\) et
\(4,01\times10^{-16}\) à \(h=0,1\).

Le conditionnement non nul se dégrade d'environ \(6,70\) lorsque
\(h\) passe de 0,25 à 0,1, tandis que GMRES passe de 179 à 1186
itérations (facteur 6,63). Cette corrélation **ne démontre pas**
une relation causale, mais oriente le prochain chantier vers
un préconditionnement de la dynamique et des contraintes.

À \(h=0,05\), le conditionnement atteint
\(4,65\times10^5\) : il augmente encore d'un facteur \(5,91\)
par rapport à \(h=0,1\), **sans apparition d'une troisième
direction de noyau**. Sur les trois maillages, sa dégradation
est approximativement compatible avec une puissance comprise
entre \(h^{-2}\) et \(h^{-3}\), mais ces trois valeurs
ne constituent pas une preuve d'ordre asymptotique.

Le nombre de directions de jauge reste **constant : deux**.
Une simple élimination des directions \(\dot Y\) pourrait éviter
une non-unicité, mais ne saurait à elle seule corriger le
conditionnement dépendant du maillage.

## Prochaine phase : conditionnement sans spécialisation physique

Avant d'implémenter un préconditionneur, mesurer dans le backend
PETSc MPI :

1. les échelles et spectres des blocs différentiels \(M_{dd}\) ;
2. les couplages \(J_{da},J_{ad},J_{aa}\) et le rang du système
   de contraintes différentiées ;
3. le temps et la mémoire KSP en plus des itérations, pour éviter
   de confondre convergence algébrique et gain matériel.

Le préconditionneur futur devra être défini à partir des intervalles
différentiels et algébriques **génériques** de SCRIMP.
Il doit préserver les contraintes, les états différentiels prescrits,
les tests MPI 1/2/4, et l'absence de pseudo-pas silencieux.

Aucune modification de \(K\), de GMRES ou de la dynamique physique
n'est introduite par cette phase de diagnostic.
