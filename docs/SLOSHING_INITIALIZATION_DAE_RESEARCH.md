# Sloshing — initialisation algébrique des contraintes

## État des lieux

Le mode historique `pseudo` (par défaut) effectue un pas fictif de durée
\(\delta t_{\mathrm{init}}=\Delta t^2\) qui déplace légèrement l'état initial.

Dans les archives à h=0,1, `v(0)/dt²` converge vers
\(-1,50824\times10^{-4}\), valeur retrouvée par le système discret
d'accélération compatible avec les deux parois.

L'initialiseur générique SCRIMP `nonlinear_affine` ne traite pas
les réactions de bord d'indice supérieur, qui imposent la dérivation
des contraintes de vitesse relative.

## Pilote `algebraic_rest` (opt-in)

**Restriction explicite :** \(q_0=\alpha_{2,0}=0,\ P_0=D_0=0,\ 
F_{\mathrm{ext}}(0)=0\), parois imperméables, \(CG_2/CG_1\).
Les variables algébriques initiales sont
\(v=e_u=e_P=e_D=0\),
\(e_h=\rho g\alpha_h/b\).
Les coefficients différentiels d'origine sont conservés *bit à bit*.

Avec \(M_{ij}=\int a_0\phi_i\phi_j\),
\(m_i=\int a_0\phi_i\), et
\(f_i=-\int a_0\partial_xe_{h,0}\phi_i\),
les accélérations et réactions sont définies par

\[
\begin{bmatrix}M&-B\\C&0\end{bmatrix}
\begin{bmatrix}\dot q_0\\Y_0\end{bmatrix}
=\begin{bmatrix}f\\0\end{bmatrix},
\]
\[
C_{L,:}=m^\top/M_t+\phi(0)^\top/\rho,\quad
C_{R,:}=m^\top/M_t+\phi(L)^\top/\rho.
\]

Les deux dernières lignes imposent les contraintes de vitesse
relative *différentiées* en tenant compte de la dépendance de \(v\).

Le test natif sur l'état initial (h = 0,25 ; T = 0,02) valide l'IFunction
GetFEM/PETSc : norme du résidu complet 1,08e-14, KKT 8,99e-17,
contraintes de dérivées aux parois 5,25e-17 et aucun pas rejeté.
Cette qualification locale ne constitue pas encore une validation de
la convergence énergétique à T = 1 s.

## Test de qualification et comparaison

```bash
python tests/test_sloshing_algebraic_rest_init.py
python sandbox/sloshing_tank.py \
  --walls closed --initialization algebraic_rest --mode solve \
  --scheme cn --mesh-size 0.1 --time-step 0.0005 \
  --save-step 0.0005 --final-time 1 \
  --output-dir outputs/sloshing_tank/closed_1s_algebraic_rest
```

Comparer à `closed_1s_dt0005` (mode `pseudo` par défaut).
Le moteur SCRIMP et les intégrateurs CN/BDF restent inchangés.

**Ne pas conclure automatiquement que l'initialisation explique
le défaut de bilan énergétique restant** : mesurer l'évolution
du défaut et le résidu de puissance pas à pas.
